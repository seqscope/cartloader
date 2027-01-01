"""
update_deployed.py -- change a cartloader output that is already deployed to S3, in place.

What to change is chosen with action flags. The available action is AI annotation (--anno or --anno-deep): label
the factor models listed in the catalog again and replace their AI labels (`alias_ai`). Official labels (`alias`)
are never changed.

--s3-dir is either one dataset (a folder with catalog.yaml) or a joint run (a folder with multi-catalog.yaml, whose
samples are updated together: a model of the joint run is annotated once, and every sample gets the same labels).

Order of a run:
  1. read the catalog(s) from S3 and decide what will change          (--dry-run stops here)
  2. copy everything that will be replaced into --backup-dir
  3. make the new files in --work-dir                                 (--skip-upload stops here)
  4. upload the new files, then the catalogs that changed
Nothing is uploaded unless step 3 succeeded for every model. Labels that were made but not uploaded yet are kept in
--work-dir and used by the next run with the same settings, so a failed or --skip-upload run is not paid for twice.

S3 is only accessed through the aws command-line tool (--aws, --profile).

Adding an action: write a function that returns a `Changes` (new files and catalog fields); backup, the check that S3
did not change in the meantime, and upload work on `Changes` and need no edits.
"""

import argparse, copy, csv, datetime, json, os, posixpath, shlex, shutil, subprocess, sys, threading
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from types import SimpleNamespace

import yaml

from cartloader.scripts.anno_cartload_folder import bulk_cmd, deep_cmd, iter_factors
from cartloader.utils.utils import create_custom_logger

logger = create_custom_logger(__name__)

CATALOG = "catalog.yaml"
MULTI_CATALOG = "multi-catalog.yaml"
AI_KEY = "alias_ai"        # catalog key of the AI labels
OFFICIAL_KEY = "alias"     # catalog key of the official labels: read, never written
S3_THREADS = 8
# Labels the annotators write when they have no answer (duplicates carry a _<n> suffix)
NO_ANSWER = ("Unknown", "Unresolved", "InsufficientMarkerGenes")


def fail(msg):
    sys.exit(f"ERROR: {msg}")


def new_time_dir(parent):
    """Path of a directory named after the current time that does not exist yet."""
    base = os.path.join(parent, datetime.datetime.now().strftime("%Y%m%d_%H%M%S"))
    out, n = base, 1
    while os.path.exists(out):
        n += 1
        out = f"{base}_{n}"
    return out


def norm_id(model_id):
    """Model id as used in file names, and to match a model across catalogs (t12_f48 -> t12-f48)."""
    return str(model_id).replace("_", "-")


# ---------------------------------------------------------------------------
# S3, through the aws CLI
# ---------------------------------------------------------------------------
class S3Error(RuntimeError):
    pass


class S3Dir:
    """One S3 folder, accessed with the aws command-line tool. Paths are relative to the folder."""

    def __init__(self, url, aws, profile):
        self.url = url.rstrip("/")
        self.bucket, _, self.prefix = self.url[len("s3://"):].partition("/")
        self.aws, self.profile = aws, profile
        cmd = [aws] if shutil.which(aws) else shlex.split(aws)   # a path (may hold spaces), or a command with options
        if not cmd or not shutil.which(cmd[0]):
            fail(f"cannot find the aws command-line tool '{aws}'. Install it, or give its path with --aws.")
        self.base = cmd + (["--profile", profile] if profile else [])

    def parent(self):
        """The folder above, or None at the top of the bucket."""
        return S3Dir(self.url.rsplit("/", 1)[0], self.aws, self.profile) if self.prefix else None

    def _aws(self, *cmd):
        p = subprocess.run(self.base + list(cmd), capture_output=True, text=True)
        if p.returncode != 0:
            raise S3Error(f"{' '.join(shlex.quote(c) for c in self.base + list(cmd))}\n{p.stderr.strip()}")
        return p.stdout

    def list(self, rel=""):
        """{file name: ETag} of the files directly in a sub-folder (empty when there are none)."""
        prefix = posixpath.join(self.prefix, rel).strip("/")
        prefix = prefix + "/" if prefix else ""
        out = self._aws("s3api", "list-objects-v2", "--bucket", self.bucket, "--prefix", prefix,
                        "--delimiter", "/", "--output", "json")
        found = (json.loads(out) if out.strip() else {}).get("Contents") or []
        return {o["Key"][len(prefix):]: o["ETag"] for o in found if o["Key"] != prefix}

    def get(self, rel, path):
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        self._aws("s3", "cp", "--only-show-errors", f"{self.url}/{rel}", path)

    def put(self, path, rel):
        self._aws("s3", "cp", "--only-show-errors", path, f"{self.url}/{rel}")

    def restore_cmd(self, local_dir):
        return " ".join(shlex.quote(c) for c in self.base + ["s3", "cp", "--recursive", local_dir + "/", self.url + "/"])


def in_parallel(fn, items):
    """fn over items with S3_THREADS threads; the first error is raised after the running calls end."""
    with ThreadPoolExecutor(max_workers=S3_THREADS) as ex:
        return list(ex.map(fn, items))


# ---------------------------------------------------------------------------
# The deployed dataset
# ---------------------------------------------------------------------------
@dataclass
class Folder:
    """A deployed folder with a catalog: the root (rel == "") or one sample of a joint run."""
    rel: str
    catalog_name: str
    files: dict                     # file name -> ETag, as listed on S3
    catalog: dict = None
    sample: str = None              # sample id in the multi-catalog; None for the root

    def path(self, name):
        return posixpath.join(self.rel, name)

    @property
    def catalog_path(self):
        return self.path(self.catalog_name)

    def models(self):
        return {norm_id(i): entry for i, entry in iter_factors(self.catalog)}


@dataclass
class Dataset:
    s3: S3Dir
    root: Folder
    samples: list = field(default_factory=list)   # [Folder]; empty unless joint

    @property
    def name(self):
        return posixpath.basename(self.s3.url)

    @property
    def joint(self):
        return self.root.catalog_name == MULTI_CATALOG

    @property
    def folders(self):
        return [self.root] + self.samples

    def etags(self):
        """ETag of every file, by path relative to --s3-dir."""
        return {f.path(name): tag for f in self.folders for name, tag in f.files.items()}


def load_dataset(s3, tmp_dir):
    """Read the catalog(s) under --s3-dir, keeping a copy of each in tmp_dir."""
    files = s3.list()
    name = next((c for c in (MULTI_CATALOG, CATALOG) if c in files), None)
    if name is None:
        fail(f"no {CATALOG} or {MULTI_CATALOG} in {s3.url}/. Give --s3-dir the folder of one dataset, or the folder "
             f"of a joint run that holds {MULTI_CATALOG}.")
    root = Folder("", name, files)

    def read(folder):
        local = os.path.join(tmp_dir, folder.catalog_path)
        s3.get(folder.catalog_path, local)
        with open(local, encoding="utf-8") as f:
            folder.catalog = yaml.safe_load(f) or {}
        ids = [norm_id(i) for i, _ in iter_factors(folder.catalog)]
        dup = sorted({i for i in ids if ids.count(i) > 1})
        if dup:
            fail(f"{s3.url}/{folder.catalog_path} lists more than one model as {', '.join(dup)}.")
        return folder

    read(root)
    ds = Dataset(s3, root)
    if ds.joint:
        def read_sample(item):
            sid, rel = str(item[0]), item[1]
            folder = Folder(posixpath.dirname(rel), posixpath.basename(rel), s3.list(posixpath.dirname(rel)), sample=sid)
            if folder.catalog_name not in folder.files:
                fail(f"{MULTI_CATALOG} lists sample '{sid}', but {s3.url}/{rel} does not exist.")
            return read(folder)
        ds.samples = in_parallel(read_sample, (root.catalog.get("samples") or {}).items())
        if not ds.samples:
            fail(f"{s3.url}/{MULTI_CATALOG} lists no samples.")
    return ds


# ---------------------------------------------------------------------------
# Changes: what an action wants to have on S3
# ---------------------------------------------------------------------------
@dataclass
class Changes:
    files: dict = field(default_factory=dict)     # path relative to --s3-dir -> new local file
    fields: list = field(default_factory=list)    # (Folder, model id, catalog key, new value)

    def edited_catalogs(self):
        """[(Folder, new catalog)] for the catalogs that really change."""
        out = []
        for folder in {id(f): f for f, *_ in self.fields}.values():
            catalog = copy.deepcopy(folder.catalog)
            entries = {norm_id(i): entry for i, entry in iter_factors(catalog)}
            for f, model_id, key, value in self.fields:
                if f is folder:
                    entries[model_id][key] = value
            if catalog != folder.catalog:
                out.append((folder, catalog))
        return out

    def replaced(self, ds):
        """Existing S3 files that are overwritten, or that a changed catalog field used to name."""
        on_s3 = ds.etags()
        old = [folder.path(str(folder.models()[mid][key])) for folder, mid, key, _ in self.fields
               if folder.models()[mid].get(key)]
        for path in sorted(set(old) - set(on_s3)):
            logger.warning(f"The catalog names {path}, which is not on S3; there is nothing to back up for it")
        paths = list(self.files) + old + [folder.catalog_path for folder, _ in self.edited_catalogs()]
        return sorted({p for p in paths if p in on_s3})


def back_up(ds, changes, backup_dir, unfinished=None):
    """Copy what will be replaced to <backup_dir>/<dataset>/<time>/, with the same layout as on S3. After an upload
    that stopped partway (`unfinished`, see WorkState), S3 holds some of the new files, so its backup is the one with
    the old files: keep it, and add only what that upload was not going to replace."""
    paths = changes.replaced(ds)
    out = None
    if unfinished and unfinished["backup"] and os.path.isdir(unfinished["backup"]):
        out = unfinished["backup"]
        paths = [p for p in paths if p not in unfinished["files"] and not os.path.exists(os.path.join(out, p))]
        logger.info(f"The last upload did not finish; keeping its backup of the old files: {out}")
    elif unfinished and unfinished["backup"]:
        logger.warning(f"The last upload did not finish, and its backup {unfinished['backup']} is gone. The new backup "
                       "holds S3 as it is now, which may include labels from that upload")
    if paths:
        out = out or os.path.abspath(new_time_dir(os.path.join(backup_dir, ds.name)))
        os.makedirs(out, exist_ok=True)
        in_parallel(lambda p: ds.s3.get(p, os.path.join(out, p)), paths)
        logger.info(f"Backed up {len(paths)} file(s) to {out}")
    elif not out:
        logger.info("Nothing to back up: no existing file will be replaced")
    return out


def check_unchanged(ds, paths):
    """Stop when one of `paths` was changed on S3 since the catalogs were read."""
    now = {}
    for folder, files in zip(ds.folders, in_parallel(lambda f: ds.s3.list(f.rel), ds.folders)):
        now.update({folder.path(name): tag for name, tag in files.items()})
    before = ds.etags()
    changed = sorted(p for p in paths if now.get(p) != before.get(p))
    if changed:
        fail("these files changed on S3 while this command was running: " + ", ".join(changed[:10])
             + (f" and {len(changed) - 10} more" if len(changed) > 10 else "") + ". Nothing was uploaded. Repeat the "
             "same command: it reads S3 again and uses the labels that were already made.")


def upload(ds, changes, tmp_dir):
    """New files first, then sample catalogs, then the root catalog, so a catalog never names a missing file."""
    logger.info(f"Uploading {len(changes.files)} file(s) to {ds.s3.url}/")
    in_parallel(lambda item: ds.s3.put(item[1], item[0]), changes.files.items())
    catalogs = []
    for folder, catalog in changes.edited_catalogs():
        local = os.path.join(tmp_dir, "updated", folder.catalog_path)
        os.makedirs(os.path.dirname(local), exist_ok=True)
        with open(local, "w", encoding="utf-8") as f:
            yaml.dump(catalog, f, Dumper=yaml.SafeDumper, default_flow_style=False, sort_keys=False)
        catalogs.append((local, folder))
    in_parallel(lambda c: ds.s3.put(c[0], c[1].catalog_path), [c for c in catalogs if c[1].rel])
    for local, folder in [c for c in catalogs if not c[1].rel]:
        ds.s3.put(local, folder.catalog_path)
    logger.info(f"Updated {len(catalogs)} catalog(s)" if catalogs else
                "The catalogs already name these files; no catalog had to change")


# ---------------------------------------------------------------------------
# Action: AI annotation (--anno / --anno-deep)
# ---------------------------------------------------------------------------
@dataclass
class AnnoJob:
    """One annotation of one model. `folder` holds its evidence; `targets` receive its labels."""
    model: str
    folder: Folder
    entry: dict
    tissue: str                                   # None for a joint model with per-sample tissues
    targets: list
    samples: list = field(default_factory=list)   # joint model, --anno-deep: [(Folder, pseudobulk, tissue)]
    out: str = None                               # local alias TSV
    draft: str = None                             # where the annotator writes it, until it has passed the checks

    @property
    def key(self):
        return self.folder.path(self.model)

    def inputs(self, deep):
        """Paths (relative to --s3-dir) of the files the annotator reads."""
        keys = ("model", "post", "de", "rgb") if deep else ("de",)
        own = [self.folder.path(self.entry[k]) for k in keys if self.entry.get(k)]
        return list(dict.fromkeys(own + [f.path(pb) for f, pb, _ in self.samples]))


def is_joint_entry(entry):
    """True for a sample's entry of a model that was fitted on several samples."""
    return entry.get("analysis_type") == "multi-sample" or any(k.startswith("shared_") for k in entry)


def joint_root_of(ds):
    """(S3 URL, ids of its models) of the joint run that the dataset is a sample of, or (None, empty set)."""
    parent = ds.s3.parent()
    if parent is None:
        return None, set()
    try:
        if MULTI_CATALOG not in parent.list():
            return None, set()
        text = parent._aws("s3", "cp", "--only-show-errors", f"{parent.url}/{MULTI_CATALOG}", "-")
    except S3Error as e:
        logger.warning(f"Could not check whether this dataset belongs to a joint run: {e}")
        return None, set()
    catalog = yaml.safe_load(text) or {}
    if ds.name not in {posixpath.dirname(rel) for rel in (catalog.get("samples") or {}).values()}:
        return None, set()
    return parent.url, {norm_id(i) for i, _ in iter_factors(catalog)}


def select_models(ds, wanted):
    """{model id: True if it is a model of the joint run}, for all models or the --model-ids ones."""
    shared = ds.root.models()
    found = {m: ds.joint for m in shared}
    for s in ds.samples:
        for m in s.models():
            found.setdefault(m, False)
    if not found:
        fail(f"the catalog of {ds.s3.url} lists no factor models.")
    if not wanted:
        return found
    ids = list(dict.fromkeys(norm_id(m.strip()) for w in wanted for m in w.split(",") if m.strip()))
    if not ids:
        fail(f"--model-ids names no model. Available: {', '.join(found)}")
    unknown = [m for m in ids if m not in found]
    if unknown:
        fail(f"--model-ids: {', '.join(unknown)} not in the catalog. Available: {', '.join(found)}")
    return {m: found[m] for m in ids}


def sample_tissues(ds, args):
    """Sample id -> tissue: --sample-sheet, else --tissue. Every sample of a joint run must have one."""
    sheet, out = dict(args.sheet_tissues), {}
    for s in ds.samples:
        key = next((k for k in (s.sample, posixpath.basename(s.rel)) if k in sheet), None)
        out[s.sample] = (sheet.pop(key) if key else None) or args.tissue
    if sheet:
        logger.warning(f"--sample-sheet: no such sample in this joint run: {', '.join(sheet)}")
    missing = [sid for sid, tissue in out.items() if not tissue]
    if missing:
        fail(f"no tissue for sample(s) {', '.join(missing)}: pass --tissue, or (with --anno-deep) a --sample-sheet "
             "with `id` and `tissue` columns.")
    return out


def check_entry(folder, model, entry, deep):
    """Copy of a model's catalog entry without the optional files missing on S3; stop if evidence is missing."""
    entry = dict(entry)
    where = f"model {model} in {folder.catalog_path}"
    for k in ("de", "model", "post", "rgb"):
        if entry.get(k) and entry[k] not in folder.files:
            if k == "rgb" or not deep and k != "de":
                entry.pop(k)
            else:
                fail(f"{where}: {folder.path(entry[k])} is listed in the catalog but not on S3.")
    if not entry.get("de") and not (deep and (entry.get("model") or entry.get("post"))):
        fail(f"{where} has no differential-expression table (`de`), so it cannot be annotated. "
             "Leave it out with --model-ids.")
    return entry


def plan_jobs(ds, args):
    """The annotations to make."""
    deep = args.anno_deep
    selected = select_models(ds, args.model_ids)
    jobs = []
    if not ds.joint:
        entries = ds.root.models()
        joint_root, shared = joint_root_of(ds)
        joint_models = [m for m in selected if m in shared or is_joint_entry(entries[m])]
        if joint_models and not args.force_single_sample:
            fail(f"{ds.name} is one sample of a joint run, and its samples share the labels of "
                 f"{', '.join(joint_models)}. "
                 + (f"Update all samples together with --s3-dir {joint_root}, or pass" if joint_root else
                    f"The folder above it has no {MULTI_CATALOG}, so they cannot be updated together. Pass")
                 + " --force-single-sample to change the labels of this sample only.")
        if joint_models:
            logger.warning(f"--force-single-sample: the labels of {', '.join(joint_models)} will differ from those of "
                           "the other samples of the joint run")
        for m in selected:
            entry = check_entry(ds.root, m, entries[m], deep)
            if m in joint_models and entry.get("post"):
                entry.pop("model", None)   # this sample's own pseudobulk, not the model of all samples
            jobs.append(AnnoJob(m, ds.root, entry, args.tissue, [ds.root]))
        return jobs

    tissues = sample_tissues(ds, args)
    for m, shared in selected.items():
        holders = [s for s in ds.samples if m in s.models()]
        if not shared:   # only in the samples' own catalogs (e.g. xeniumranger): one annotation per sample
            for s in holders:
                jobs.append(AnnoJob(m, s, check_entry(s, m, s.models()[m], deep), tissues[s.sample], [s]))
            continue
        job = AnnoJob(m, ds.root, check_entry(ds.root, m, ds.root.models()[m], deep), args.tissue, [ds.root] + holders)
        if deep:
            for s in holders:
                post = s.models()[m].get("post")
                if not post or post not in s.files:
                    fail(f"model {m}: the pseudobulk of sample '{s.sample}' ({post or 'no `post` in its catalog'}) is "
                         "not on S3, and --anno-deep needs it for the enrichment per sample.")
                job.samples.append((s, post, tissues[s.sample]))
            if not job.samples:
                fail(f"model {m} is in {MULTI_CATALOG} but in no sample. Leave it out with --model-ids.")
            job.tissue = None
        jobs.append(job)
    return jobs


def describe_plan(ds, jobs, args):
    kind = f"joint run, {len(ds.samples)} samples" if ds.joint else "one dataset"
    logger.info(f"{ds.s3.url} ({kind})")
    logger.info(f"Annotating with {'annotate_factors_with_llm' if args.anno_deep else 'annotate_bulk_de_with_ai'}: "
                f"{args.anno_api_type}, {args.anno_model}" + (f", effort {args.anno_effort}" if args.anno_deep else ""))
    by_model = {}
    for job in jobs:
        by_model.setdefault(job.model, []).append(job)
    for model, group in by_model.items():
        entries = [t.models()[model] for job in group for t in job.targets]
        n_ai = sum(bool(e.get(AI_KEY)) for e in entries)
        n_official = sum(bool(e.get(OFFICIAL_KEY)) for e in entries)
        state = ("replaces the AI labels" if n_ai == len(entries) else "adds AI labels" if not n_ai else
                 f"replaces the AI labels in {n_ai} of {len(entries)} catalogs and adds them in the others")
        if ds.joint:
            state += (f", annotated once for {len(group[0].targets) - 1} sample(s)" if group[0].folder is ds.root else
                      f", annotated separately in {len(group)} sample(s)")
        if n_official:
            state += "; the official labels stay as they are"
        logger.info(f"  {model}: {state}")
    unit = "at least one LLM request each" if args.anno_deep else "one LLM request per factor"
    logger.info(f"{len(by_model)} model(s), {len(jobs)} annotation(s), {unit}")


class WorkState:
    """<work-dir>/state.json. `anno`: which labels were made, with which settings, and whether they were uploaded.
    `upload`: an upload that was started and not finished: its backup, files and annotations."""

    def __init__(self, work_dir, s3_url):
        self.path = os.path.join(work_dir, "state.json")
        self.lock = threading.Lock()
        self.data = {"s3_dir": s3_url, "anno": {}, "upload": None}
        if os.path.exists(self.path):
            try:
                with open(self.path, encoding="utf-8") as f:
                    self.data = json.load(f)
                used_for = self.data["s3_dir"]
            except (ValueError, KeyError, TypeError) as e:
                fail(f"{self.path} is damaged ({e}). Give --work-dir another directory.")
            if used_for != s3_url:
                fail(f"{work_dir} was used for {used_for}. Give --work-dir another directory.")

    def pending(self, key):
        """Record of labels that were made but not uploaded, else None."""
        rec = self.data["anno"].get(key)
        return rec if rec and not rec["uploaded"] else None

    def record(self, key, settings, factors):
        with self.lock:
            self.data["anno"][key] = {"settings": settings, "factors": factors, "uploaded": False}
            self._save()

    def forget(self, key):
        with self.lock:
            self.data["anno"].pop(key, None)
            self._save()

    def upload_started(self, backup, files, keys):
        """Add to an unfinished upload, if there is one: its backup still holds the old files."""
        old = self.data["upload"] or {"files": [], "keys": []}
        self.data["upload"] = {"backup": backup, "files": sorted({*old["files"], *files}),
                               "keys": sorted({*old["keys"], *keys})}
        self._save()

    def upload_finished(self, keys):
        for k in keys:
            self.data["anno"][k]["uploaded"] = True
        if not any(self.pending(k) for k in self.data["upload"]["keys"]):
            self.data["upload"] = None
        self._save()

    def _save(self):
        with open(self.path + ".tmp", "w", encoding="utf-8") as f:
            json.dump(self.data, f, indent=1)
        os.replace(self.path + ".tmp", self.path)


def read_labels(path):
    """[(factor, label)] of an alias TSV."""
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not {"index", "alias"} <= set(reader.fieldnames or []):
            raise ValueError(f"{path} has no `index` and `alias` columns")
        return [(row["index"], row["alias"] or "") for row in reader]


def too_few_markers(path, labels):
    """True when the annotator asked no LLM because no factor has enough marker genes."""
    table = path.removesuffix(".tsv") + ".annotations.tsv"
    if os.path.exists(table):   # written by --anno-deep only
        with open(table, newline="", encoding="utf-8") as f:
            return all(row["rationale"] == "too few marker genes" for row in csv.DictReader(f, delimiter="\t"))
    return all(a.startswith("InsufficientMarkerGenes") for _, a in labels)


def check_labels(path, factors=None):
    """Factors of an alias TSV. Raises ValueError unless the file is fit to be deployed; `factors` are the ones it
    must have."""
    labels = read_labels(path)
    found = [f for f, _ in labels]
    if not labels:
        raise ValueError(f"{path} has no labels")
    if len(set(found)) != len(found):
        raise ValueError(f"{path} lists a factor more than once")
    if factors is not None and set(found) != set(factors):
        raise ValueError(f"{path} does not have the same factors as when it was made (missing: "
                         f"{', '.join(f for f in factors if f not in found) or 'none'}; extra: "
                         f"{', '.join(f for f in found if f not in factors) or 'none'})")
    blank = [f for f, a in labels if not a.strip()]
    if blank:
        raise ValueError(f"{path} has no label for factor(s) {', '.join(blank)}")
    empty = [f for f, a in labels if a.partition("_")[0] in NO_ANSWER]
    if len(empty) == len(labels) and not too_few_markers(path, labels):
        raise ValueError(f"{path}: the LLM gave no usable label for any factor")
    if empty:
        logger.warning(f"{path}: {len(empty)} of {len(labels)} factors have no real label (factors {', '.join(empty)})")
    return found


class Annotation:
    """The annotation action: planned once, then run."""

    def __init__(self, ds, args, work_dir):
        from cartloader.scripts.annotate_factors_with_llm import ALIAS_SUFFIX
        self.ds, self.args, self.work = ds, args, work_dir
        self.input_dir = os.path.join(work_dir, "input")
        self.jobs = plan_jobs(ds, args)
        self.changes = Changes()
        for job in self.jobs:
            name = job.model + ALIAS_SUFFIX
            job.out = os.path.join(work_dir, "new", job.folder.path(name))
            job.draft = os.path.join(work_dir, "draft", job.folder.path(name))
            for target in job.targets:
                owner = next((m for m, e in target.models().items() if e.get(OFFICIAL_KEY) == name), None)
                if owner:
                    fail(f"{name} is the official label file (`{OFFICIAL_KEY}`) of model {owner} in "
                         f"{target.catalog_path}, so new AI labels would overwrite it. Leave {job.model} out with "
                         "--model-ids, or give the official labels another file name first.")
                updated = {j.model for j in self.jobs if target in j.targets}
                other = next((m for m, e in target.models().items() if e.get(AI_KEY) == name and m not in updated), None)
                if other:
                    fail(f"{name} in {target.catalog_path} also holds the AI labels of model {other}, which is not being "
                         f"updated. Add {other} to --model-ids.")
                self.changes.files[target.path(name)] = job.out
                self.changes.fields.append((target, job.model, AI_KEY, name))

    def input_paths(self):
        return {p for job in self.jobs for p in job.inputs(self.args.anno_deep)}

    def settings(self, job):
        """Everything that decides the labels: saved labels are only used when all of it is the same."""
        a, tags = self.args, self.ds.etags()
        out = {"annotator": "deep" if a.anno_deep else "per-factor", "api_type": a.anno_api_type,
               "model": a.anno_model, "organism": a.organism, "tissue": job.tissue,
               "inputs": {p: tags[p] for p in job.inputs(a.anno_deep)}}
        if a.anno_deep:
            out.update(effort=a.anno_effort, sample_tissues={f.sample: t for f, _, t in job.samples})
        return out

    def command(self, job):
        a = self.args
        opts = SimpleNamespace(organism=a.organism, tissue=job.tissue, api_type=a.anno_api_type, model=a.anno_model,
                               effort=a.anno_effort, threads=a.anno_threads, overwrite=True, multi_catalog=MULTI_CATALOG)
        cat_dir = os.path.join(self.input_dir, job.folder.rel) if job.folder.rel else self.input_dir
        if not a.anno_deep:
            return bulk_cmd(cat_dir, job.entry["de"], job.draft, opts)
        sheet = None
        if job.samples:   # the pseudobulks carry the enrichment of each factor in each sample
            sheet = os.path.join(self.work, "logs", job.model + ".samples.tsv")
            with open(sheet, "w", newline="", encoding="utf-8") as f:
                rows = csv.writer(f, delimiter="\t", lineterminator="\n")
                rows.writerow(["id", "tissue", "pseudobulk"])
                for s, pb, tissue in job.samples:
                    rows.writerow([s.sample, tissue, os.path.abspath(os.path.join(self.input_dir, s.path(pb)))])
        title = f"{posixpath.basename(job.folder.rel) or self.ds.name} · {job.model}"
        return (deep_cmd(cat_dir, job.model, job.entry, job.draft, opts, tissue=job.tissue, sample_sheet=sheet)
                + f" --title {shlex.quote(title)}")

    def run_job(self, job):
        """Make the labels of one job. Returns None, or (error message, end of the log)."""
        os.makedirs(os.path.dirname(job.draft), exist_ok=True)
        log = os.path.join(self.work, "logs", job.key.replace("/", ".") + ".log")
        cmd = self.command(job)
        logger.info(f"Annotating {job.key} (log: {log})")
        with open(log, "w", encoding="utf-8") as f:
            f.write(cmd + "\n\n")
            f.flush()
            code = subprocess.run(cmd, shell=True, stdout=f, stderr=subprocess.STDOUT).returncode
        if code != 0:
            with open(log, encoding="utf-8", errors="replace") as f:
                tail = "".join(f.readlines()[-5:]).strip()
            return f"{job.key}: the annotator failed (exit code {code}); see {log}", tail
        try:
            factors = check_labels(job.draft)
        except (OSError, ValueError) as e:
            return f"{job.key}: {e}; see {log}", ""
        self.keep_old(job)
        self.state.forget(job.key)   # from here until record(), the file does not match a record
        os.makedirs(os.path.dirname(job.out), exist_ok=True)
        for draft, out in zip(self.label_files(job.draft), self.label_files(job.out)):
            if os.path.isdir(out):
                shutil.rmtree(out)
            elif os.path.exists(out):
                os.remove(out)
            if os.path.exists(draft):
                os.replace(draft, out)
        self.state.record(job.key, self.settings(job), factors)
        logger.info(f"Annotated {job.key}")
        return None

    @staticmethod
    def label_files(path):
        """An alias TSV and what --anno-deep writes next to it."""
        return [path.removesuffix(".tsv") + suffix for suffix in (".tsv", ".annotations.tsv", ".html", ".llm")]

    def keep_old(self, job):
        """Labels that were never uploaded may have been edited by hand: move them aside, do not delete them."""
        if self.state.pending(job.key) and os.path.exists(job.out):
            kept = os.path.join(self.replaced_dir, job.folder.path(os.path.basename(job.out)))
            os.makedirs(os.path.dirname(kept), exist_ok=True)
            os.replace(job.out, kept)
            logger.info(f"{job.key}: the earlier labels, which were not uploaded, are kept in {kept}")

    def prepare(self):
        """Decide which labels have to be made (self.todo); the others were made earlier and not uploaded."""
        os.makedirs(os.path.join(self.work, "logs"), exist_ok=True)
        self.replaced_dir = new_time_dir(os.path.join(self.work, "replaced"))
        self.state = WorkState(self.work, self.ds.s3.url)
        self.todo = []
        for job in self.jobs:
            saved = self.state.pending(job.key)
            if not saved or not os.path.exists(job.out):
                self.todo.append(job)
                continue
            now = self.settings(job)
            if saved["settings"] != now:
                differ = [k for k in {**saved["settings"], **now} if saved["settings"].get(k) != now.get(k)]
                logger.warning(f"{job.key}: {job.out} was made with other settings ({', '.join(differ)}); annotating "
                               "again")
                self.todo.append(job)
                continue
            try:
                check_labels(job.out, saved["factors"])   # may have been edited by hand since
            except ValueError as e:
                fail(f"{e}. Correct the file, or delete it to annotate {job.key} again.")
            logger.info(f"{job.key}: using the labels already made and not uploaded yet ({job.out})")
        if self.todo and self.args.missing_key:
            fail(self.args.missing_key)

    def run(self, backup):
        """Make the labels of self.todo; stop before any upload if one fails."""
        if self.todo:
            deep = self.args.anno_deep
            shutil.rmtree(os.path.join(self.work, "draft"), ignore_errors=True)   # left by a run that was stopped
            paths = dict.fromkeys(p for job in self.todo for p in job.inputs(deep))
            logger.info(f"Downloading {len(paths)} input file(s)")
            in_parallel(lambda p: self.ds.s3.get(p, os.path.join(self.input_dir, p)), paths)
            # A deep annotation is one long request, so several run at once; the per-factor
            # annotator runs --anno-threads requests at once on its own.
            with ThreadPoolExecutor(max_workers=max(1, self.args.anno_threads) if deep else 1) as ex:
                errors = [e for e in ex.map(self.run_job, self.todo) if e]
            if errors:
                fail(f"{len(errors)} of {len(self.todo)} annotation(s) failed. Nothing was uploaded. The labels that "
                     "were made are kept: repeat the same command to make only the missing ones, or leave a model out "
                     "with --model-ids.\n" + "\n".join(msg for msg, _ in errors)
                     + (f"\nEnd of the first log:\n{errors[0][1]}" if errors[0][1] else ""))
        self.write_comparison(backup)

    def write_comparison(self, backup):
        """<work-dir>/label_changes.tsv: old and new label of every factor."""
        path = os.path.join(self.work, "label_changes.tsv")
        n = changed = 0
        with open(path, "w", newline="", encoding="utf-8") as f:
            rows = csv.writer(f, delimiter="\t", lineterminator="\n")
            rows.writerow(["folder", "model", "factor", "old_label", "new_label"])
            for job in self.jobs:
                old, name = {}, job.entry.get(AI_KEY)
                local = os.path.join(backup, job.folder.path(name)) if backup and name else None
                if local and os.path.exists(local):
                    try:
                        old = dict(read_labels(local))
                    except ValueError as e:
                        logger.warning(f"Old labels not compared: {e}")
                for factor, label in read_labels(job.out):
                    rows.writerow([job.folder.rel or ".", job.model, factor, old.get(factor, ""), label])
                    n += 1
                    changed += old.get(factor) != label
        logger.info(f"{changed} of {n} labels are new or different; old and new side by side: {path}")

    @property
    def keys(self):
        return [job.key for job in self.jobs]


def check_anno_args(args):
    """Fill in the annotation defaults (those of run_together) and check what can be checked before reading S3."""
    from cartloader.scripts.annotate_factors_with_llm import API_KEY_ENV, read_sample_sheet
    from cartloader.scripts.run_together import ANNO_DEFAULTS
    deep = args.anno_deep
    if not args.organism:
        fail("--anno and --anno-deep need --organism.")
    if args.sample_sheet and not deep:
        fail("--sample-sheet (a tissue per sample) is used by --anno-deep only; --anno takes one --tissue.")
    if not args.tissue and not args.sample_sheet:
        fail("--tissue is missing" + (" (or, for a joint run, --sample-sheet)." if deep else "."))
    default = ANNO_DEFAULTS[deep]
    args.anno_api_type = args.anno_api_type or default["api_type"]
    if args.anno_api_type not in API_KEY_ENV:
        fail(f"--anno-api-type must be one of {', '.join(API_KEY_ENV)}.")
    if not args.anno_model:
        if args.anno_api_type != default["api_type"]:
            fail(f"--anno-api-type {args.anno_api_type} also needs --anno-model.")
        args.anno_model = default["model"]
    args.sheet_tissues = {}
    if args.sample_sheet:
        try:
            args.sheet_tissues = {row["name"]: row["tissue"] for row in read_sample_sheet(args.sample_sheet)}
        except (OSError, ValueError) as e:
            fail(f"--sample-sheet: {e}")
    args.missing_key = None
    env = API_KEY_ENV[args.anno_api_type]
    if not os.environ.get(env) and not (deep and args.anno_api_type == "claude" and os.environ.get("ANTHROPIC_AUTH_TOKEN")):
        # only an error when labels have to be made (Annotation.prepare)
        args.missing_key = f"{env} is not set (the API key for --anno-api-type {args.anno_api_type})."
        if args.dry_run:
            logger.warning(args.missing_key)


# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------
def parse_arguments(_args):
    from cartloader.scripts.run_together import ANNO_DEFAULTS
    p = argparse.ArgumentParser(
        prog=f"cartloader {os.path.splitext(os.path.basename(__file__))[0]}",
        description="Change a cartloader output that is already deployed to S3, in place. What is replaced is first "
                    "copied to --backup-dir. Available action: make the AI labels of the factor models again (--anno "
                    "or --anno-deep); official labels (`alias`) are never changed.")
    key = p.add_argument_group("Key parameters")
    key.add_argument("--s3-dir", type=str, required=True,
                     help="Deployed folder (s3://...): one dataset (holds catalog.yaml) or a joint run (holds "
                          "multi-catalog.yaml; all of its samples are updated together)")
    key.add_argument("--backup-dir", type=str, help="Local directory for copies of the files that are replaced, in "
                     "<backup-dir>/<dataset>/<date_time>/ (required, except with --dry-run)")
    key.add_argument("--work-dir", type=str, help="Local directory for downloads, new files, reports and logs "
                     "(default: ./<dataset>.update_deployed)")

    act = p.add_argument_group("Actions")
    how = act.add_mutually_exclusive_group()
    how.add_argument("--anno", action="store_true",
                     help="Make the AI labels again with annotate_bulk_de_with_ai: one LLM request per factor")
    how.add_argument("--anno-deep", action="store_true",
                     help="Make the AI labels again with annotate_factors_with_llm: all factors of a model together, "
                          "with the enrichment of each factor in each sample for a joint run, and an HTML report")

    anno = p.add_argument_group("Annotation (--anno, --anno-deep)")
    anno.add_argument("--model-ids", type=str, nargs="+", metavar="ID",
                      help="Annotate only these models, e.g. t12-f24 t12-f48 (default: every model in the catalog)")
    anno.add_argument("--organism", type=str, help="Organism/species (required)")
    anno.add_argument("--tissue", type=str, help="Tissue (required, unless --sample-sheet gives one for every sample)")
    anno.add_argument("--sample-sheet", type=str, help="--anno-deep, joint run: TSV with `id` and `tissue` columns, for "
                      "samples of different tissues; samples without a tissue use --tissue")
    anno.add_argument("--anno-api-type", type=str, help="LLM provider: claude, openai, google or umgpt (default: "
                      f"{ANNO_DEFAULTS[False]['api_type']}; {ANNO_DEFAULTS[True]['api_type']} with --anno-deep)")
    anno.add_argument("--anno-model", type=str, help="LLM model (default: "
                      f"{ANNO_DEFAULTS[False]['model']}; {ANNO_DEFAULTS[True]['model']} with --anno-deep; required with "
                      "another --anno-api-type than the default)")
    anno.add_argument("--anno-effort", type=str, default="high",
                      help="--anno-deep: reasoning effort: low, medium, high, xhigh or max (default: high)")
    anno.add_argument("--anno-threads", type=int, default=10, help="LLM requests at the same time (default: 10)")
    anno.add_argument("--force-single-sample", action="store_true",
                      help="Allow --s3-dir to be one sample of a joint run and change the labels of that sample only; "
                           "they then differ from those of the other samples")

    aws = p.add_argument_group("AWS")
    aws.add_argument("--aws", type=str, default="aws", help="Path to the aws command-line tool (default: aws)")
    aws.add_argument("--profile", type=str, help="AWS profile for downloads and uploads (default: the aws tool's own)")

    run = p.add_argument_group("Run options")
    run.add_argument("--dry-run", action="store_true", help="Show what would change; no LLM request, no upload")
    run.add_argument("--skip-upload", action="store_true",
                     help="Stop before uploading, to review the new files in --work-dir. Repeating the command without "
                          "this flag uploads them without new LLM requests")
    if len(_args) == 0:
        p.print_help()
        sys.exit(1)
    args = p.parse_args(_args)
    if not (args.anno or args.anno_deep):
        p.error("nothing to do: choose an action (--anno or --anno-deep)")
    if not args.backup_dir and not args.dry_run:
        p.error("--backup-dir is required (except with --dry-run)")
    if not args.s3_dir.startswith("s3://"):
        p.error("--s3-dir must start with s3://")
    args.s3_dir = args.s3_dir.rstrip("/")
    if posixpath.basename(args.s3_dir) in (CATALOG, MULTI_CATALOG):
        args.s3_dir = posixpath.dirname(args.s3_dir)
    return args


def update_deployed(_args):
    args = parse_arguments(_args)
    check_anno_args(args)
    s3 = S3Dir(args.s3_dir, args.aws, args.profile)
    if args.dry_run:
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            run_update(s3, args, tmp)
    else:
        run_update(s3, args, args.work_dir or f"{posixpath.basename(args.s3_dir)}.update_deployed")


def run_update(s3, args, work_dir):
    backup = None
    try:
        ds = load_dataset(s3, os.path.join(work_dir, "input"))
        if args.force_single_sample and ds.joint:
            fail("--force-single-sample needs --s3-dir to be the folder of one sample, not of the joint run.")
        if args.sample_sheet and not ds.joint:
            fail("--sample-sheet is for joint runs; this is one dataset, so pass --tissue.")
        action = Annotation(ds, args, work_dir)
        changes = action.changes
        describe_plan(ds, action.jobs, args)
        catalogs = [f.catalog_path for f, _ in changes.edited_catalogs()]
        if args.dry_run:
            replaced = changes.replaced(ds)
            logger.info(f"Would back up {len(replaced)} file(s): " + (", ".join(replaced) or "none"))
            logger.info(f"Would upload {len(changes.files)} file(s): " + ", ".join(changes.files))
            logger.info(f"Would change {len(catalogs)} catalog(s): " + (", ".join(catalogs) or "none"))
            logger.info("Dry run: nothing was changed")
            return
        action.prepare()
        backup = back_up(ds, changes, args.backup_dir, action.state.data["upload"])
        action.run(backup)
        if args.skip_upload:
            logger.info(f"Not uploaded (--skip-upload). Review the files in {os.path.join(work_dir, 'new')}, then repeat "
                        "the same command without --skip-upload to upload them")
            return
        check_unchanged(ds, action.input_paths() | set(changes.replaced(ds)) | set(changes.files)
                        | {f.catalog_path for f, *_ in changes.fields})
        action.state.upload_started(backup, changes.files, action.keys)
        try:
            upload(ds, changes, work_dir)
        except S3Error:
            logger.error("The upload stopped partway. Repeat the same command to finish it (no new LLM requests)"
                         + (f", or put the old files back with:\n  {s3.restore_cmd(backup)}" if backup else ""))
            raise
        action.state.upload_finished(action.keys)
    except S3Error as e:
        fail(f"the aws command failed: {e}")
    except OSError as e:   # e.g. --backup-dir or --work-dir is a file, is not writable, or the disk is full
        fail(str(e))
    logger.info(f"Done: {args.s3_dir} is updated")
    if backup:
        logger.info(f"To put the old files back:\n  {s3.restore_cmd(backup)}")


if __name__ == "__main__":
    # Get the base file name without extension
    script_name = os.path.splitext(os.path.basename(__file__))[0]

    # Dynamically get the function based on the script name
    func = getattr(sys.modules[__name__], script_name)

    # Call the function with command line arguments
    func(sys.argv[1:])

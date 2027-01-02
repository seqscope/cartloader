"""
update_deployed.py -- change a cartloader output that is already deployed to S3, in place.

What to change is chosen with action flags, which can be combined:
  --anno, --anno-deep   AI annotation: label the factor models listed in the catalog again and replace their AI labels
                        (`alias_ai`). Official labels (`alias`) are never changed.
  --image               add or replace background images (`assets.basemap`), given as ready PMTiles files.
  --upload-only         upload what an earlier --skip-upload run prepared in --out-dir; never asks the LLM.

--s3-dir is either one dataset (a folder with catalog.yaml) or a joint run (a folder with multi-catalog.yaml, whose
samples are updated together: a model of the joint run is annotated once, and every sample gets the same labels).

Order of a run:
  1. read the catalog(s) from S3 and decide what will change          (--dry-run stops here)
  2. copy everything that will be replaced into <out-dir>/backup
  3. make the new files in <out-dir>/new                              (--skip-upload stops here)
  4. upload the new files, then the catalogs that changed
Nothing is uploaded unless step 3 succeeded for every model. Labels that were made but not uploaded yet are kept in
--out-dir and used by the next run with the same settings, so a failed or --skip-upload run is not paid for twice.
Images are often many GB, so they are uploaded from where they are, not copied to <out-dir>/new, and the old ones are
downloaded for the backup only when the upload is next.

S3 is only accessed through the aws command-line tool (--aws, --profile).

Adding an action: fill in the `Changes` of the run (new files and catalog entries); backup, the check that S3 did not
change in the meantime, and upload work on `Changes`.
"""

import argparse, copy, csv, datetime, filecmp, json, os, posixpath, re, shlex, shutil, struct, subprocess, sys
import tempfile, threading, uuid, zlib
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from types import SimpleNamespace

import yaml

from cartloader.scripts.anno_cartload_folder import bulk_cmd, deep_cmd, iter_factors
from cartloader.utils.spatial_evidence import ZoomLevel, spatial_file
from cartloader.utils.utils import create_custom_logger

logger = create_custom_logger(__name__)

CATALOG = "catalog.yaml"
MULTI_CATALOG = "multi-catalog.yaml"
AI_KEY = "alias_ai"        # catalog key of the AI labels
OFFICIAL_KEY = "alias"     # catalog key of the official labels: read, never written
S3_THREADS = 8
UPLOAD_ID = "cartloader-upload"   # S3 metadata of the uploaded files: tells our own file after an interrupted upload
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
        self.sizes = {}             # path relative to the folder -> bytes, of every file listed so far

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
        self.sizes.update({posixpath.join(rel, o["Key"][len(prefix):]): o.get("Size", 0) for o in found})
        return {o["Key"][len(prefix):]: o["ETag"] for o in found if o["Key"] != prefix}

    def get(self, rel, path):
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        self._aws("s3", "cp", "--only-show-errors", f"{self.url}/{rel}", path)

    def read(self, rel, offset, length):
        """Part of a file; less at its end."""
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "head")
            self._aws("s3api", "get-object", "--bucket", self.bucket, "--key", posixpath.join(self.prefix, rel),
                      "--range", f"bytes={offset}-{offset + length - 1}", path)
            with open(path, "rb") as f:
                return f.read()

    def etag(self, rel):
        """ETag of a file now, or None when there is none."""
        key = posixpath.join(self.prefix, rel)
        out = self._aws("s3api", "list-objects-v2", "--bucket", self.bucket, "--prefix", key, "--delimiter", "/",
                        "--output", "json")
        found = (json.loads(out) if out.strip() else {}).get("Contents") or []
        return next((o["ETag"] for o in found if o["Key"] == key), None)

    def info(self, rel):
        """(ETag, id of the upload that wrote the file, or None)"""
        out = json.loads(self._aws("s3api", "head-object", "--bucket", self.bucket, "--key",
                                   posixpath.join(self.prefix, rel), "--output", "json"))
        return out["ETag"], (out.get("Metadata") or {}).get(UPLOAD_ID)

    def put(self, path, rel, upload_id):
        """Upload a file, marked with an id; returns its ETag."""
        self._aws("s3", "cp", "--only-show-errors", "--metadata", f"{UPLOAD_ID}={upload_id}", path, f"{self.url}/{rel}")
        return self.info(rel)[0]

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
    before: dict = None             # the catalog before an upload that stopped after changing it, else `catalog`

    def path(self, name):
        return posixpath.join(self.rel, name)

    @property
    def catalog_path(self):
        return self.path(self.catalog_name)

    def models(self, before=False):
        return {norm_id(i): entry for i, entry in iter_factors(self.before if before else self.catalog)}

    def images(self, before=False):
        """{image id: file name, or a dict of them} from the catalog. YAML may read an id such as 1 as a number."""
        assets = (self.before if before else self.catalog).get("assets") or {}
        return {str(i): entry for i, entry in (assets.get("basemap") or {}).items()}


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
            folder.catalog = folder.before = yaml.safe_load(f) or {}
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
    images: list = field(default_factory=list)    # (Folder, image id, file name)

    def folders(self):
        """The folders whose catalog may have to change."""
        return list({id(f): f for f, *_ in self.fields + self.images}.values())

    def edited_catalogs(self):
        """[(Folder, new catalog)] for the catalogs that really change."""
        out = []
        for folder in self.folders():
            catalog = copy.deepcopy(folder.catalog)
            entries = {norm_id(i): entry for i, entry in iter_factors(catalog)}
            for f, model_id, key, value in self.fields:
                if f is folder:
                    entries[model_id][key] = value
            for f, image_id, name in self.images:
                if f is folder:
                    for k in ("assets", "basemap"):   # the parents of the entry, missing or empty in the catalog
                        parent = catalog if k == "assets" else catalog["assets"]
                        parent[k] = parent.get(k) or {}
                    basemap = catalog["assets"]["basemap"]
                    basemap[next((k for k in basemap if str(k) == image_id), image_id)] = name
            if catalog != folder.catalog:
                out.append((folder, catalog))
        return out

    def replaced(self, ds):
        """Existing S3 files that are overwritten, or that a changed catalog entry used to name; and every catalog that
        changes, or was already changed by an upload that stopped."""
        on_s3 = ds.etags()
        old = [folder.path(str(entry[key])) for folder, mid, key, _ in self.fields
               for entry in [folder.models(before=True).get(mid, {})] if entry.get(key)]
        old += [p for paths in self.old_images() for p in paths]
        for path in sorted(set(old) - set(on_s3)):
            logger.warning(f"The catalog names {path}, which is not on S3; there is nothing to back up for it")
        edited = [folder.catalog_path for folder, _ in self.edited_catalogs()]
        edited += [folder.catalog_path for folder in self.folders() if folder.before is not folder.catalog]
        return sorted({p for p in [*self.files, *old, *edited] if p in on_s3})

    def old_images(self):
        """Per new image, the paths of the files it takes the place of."""
        return [[folder.path(name) for name in image_files(folder.images(before=True).get(image_id))]
                for folder, image_id, _ in self.images]

    def replaced_images(self, ds):
        """The part of `replaced` that is replaced by --image."""
        old = {folder.path(name) for folder, _, name in self.images} | {p for paths in self.old_images() for p in paths}
        return [p for p in self.replaced(ds) if p in old]


class Backup:
    """Copies of what the run replaces, in <out-dir>/backup/<time>/ with the same layout as on S3.

    They are the files as they were before the run or, when an earlier upload stopped partway, before that upload:
    WorkState knows which files on S3 are its own. A version (ETag) that was saved by an earlier run is linked, not
    downloaded again."""

    def __init__(self, ds, state, out_dir):
        self.s3, self.state, self.etags = ds.s3, state, ds.etags()
        self.parent = os.path.join(os.path.abspath(out_dir), "backup")
        self.dir = None             # made when there is something to put in it
        self.missing = []           # files without a copy of the old version

    @staticmethod
    def check_names(paths):
        """On a disk that ignores upper/lower case, one copy would overwrite the other."""
        same = {}
        for p in paths:
            if same.setdefault(p.lower(), p) != p:
                fail(f"{same[p.lower()]} and {p} on S3 differ only in upper/lower case, so they cannot be in one "
                     "backup. For image files, copy them yourself and use --skip-image-backup.")

    def add(self, paths, images=False, download=True):
        """`paths` are on S3. With download=False, only copies that an earlier run made are used."""
        saved, fetch, late = [], [], []
        for p in paths:
            now = self.etags[p]
            old = self.state.before_upload(p, now)
            if old is None:
                continue            # a new file of the upload that stopped
            copy = self.state.saved_copy(p, old)
            if copy:
                saved.append((p, copy))
            elif old == now and download:
                fetch.append(p)
            elif images:
                self.missing.append(p)
            else:                   # small: better the version of the upload that stopped than none
                fetch.append(p)
                late.append(p)
        if late:
            logger.warning(f"There is no copy of {', '.join(late)} from before the last upload, which did not finish; "
                           "backing up what is on S3 now")
        if not saved and not fetch:
            return
        if self.dir is None:
            self.dir = new_time_dir(self.parent)
        for p, _ in saved + [(p, None) for p in fetch]:
            os.makedirs(os.path.dirname(os.path.join(self.dir, p)), exist_ok=True)
        for p, copy in saved:
            try:
                os.link(copy, os.path.join(self.dir, p))
            except OSError:         # a disk without hard links
                shutil.copyfile(copy, os.path.join(self.dir, p))
        logger.info(f"Backing up {len(saved) + len(fetch)} file(s) to {self.dir}"
                    + (f"; downloading {size_text(sum(self.s3.sizes.get(p, 0) for p in fetch))}" if fetch else "")
                    + (f"; {len(saved)} saved by an earlier run" if saved else ""))
        in_parallel(lambda p: self.s3.get(p, os.path.join(self.dir, p)), fetch)
        # A file that was replaced on S3 during the download is not the version that was listed
        now = dict(zip(fetch, in_parallel(self.s3.etag, fetch)))
        self.state.record_saved({p: (now[p], os.path.join(self.dir, p)) for p in fetch if now[p] == self.etags[p]})


def check_unchanged(ds, paths, done="Nothing was uploaded"):
    """Stop when one of `paths` was changed on S3 since the catalogs were read."""
    now = {}
    for folder, files in zip(ds.folders, in_parallel(lambda f: ds.s3.list(f.rel), ds.folders)):
        now.update({folder.path(name): tag for name, tag in files.items()})
    before = ds.etags()
    changed = sorted(p for p in paths if now.get(p) != before.get(p))
    if changed:
        fail("these files changed on S3 while this command was running: " + ", ".join(changed[:10])
             + (f" and {len(changed) - 10} more" if len(changed) > 10 else "") + f". {done}. Repeat the same command: "
             "it reads S3 again, and uses the labels that were already made.")


def upload(ds, changes, state, tmp_dir):
    """New files first, then sample catalogs, then the root catalog, so a catalog never names a missing file."""
    catalogs = {}
    for folder, catalog in changes.edited_catalogs():
        local = catalogs[folder.catalog_path] = os.path.join(tmp_dir, "updated", folder.catalog_path)
        os.makedirs(os.path.dirname(local), exist_ok=True)
        with open(local, "w", encoding="utf-8") as f:
            yaml.dump(catalog, f, Dumper=yaml.SafeDumper, default_flow_style=False, sort_keys=False)
    etags = ds.etags()
    state.upload_started({p: etags.get(p) for p in [*changes.files, *catalogs]})

    def put(item):
        rel, local = item
        if ds.s3.etag(rel) != etags.get(rel):   # other files may have taken hours
            fail(f"{rel} changed on S3 during the upload, and was left as it is. Other files may have been uploaded. "
                 "Repeat the same command: it reads S3 again, and uses the labels that were already made.")
        upload_id = state.sending(rel, local)
        state.uploaded(rel, ds.s3.put(local, rel, upload_id))

    files = {p: local for p, local in changes.files.items() if not state.is_uploaded(p, etags.get(p), local)}
    if len(files) < len(changes.files):
        logger.info(f"{len(changes.files) - len(files)} file(s) are already on S3, from the upload that stopped")
    logger.info(f"Uploading {len(files)} file(s), {size_text(sum(os.path.getsize(p) for p in files.values()))}, to "
                f"{ds.s3.url}/")
    in_parallel(put, files.items())
    if catalogs:    # no catalog is changed when one of them was edited meanwhile
        check_unchanged(ds, catalogs, done="The new files were uploaded, but not the catalogs that name them")
    root = ds.root.catalog_path
    in_parallel(put, [c for c in catalogs.items() if c[0] != root])
    in_parallel(put, [c for c in catalogs.items() if c[0] == root])
    # also the catalogs that an earlier, stopped upload had already changed
    state.upload_finished({*changes.files, *catalogs, *(f.catalog_path for f in changes.folders())})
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
    spatial: list = field(default_factory=list)   # --spatial: paths of the hexagon, cell or square-bin files
    out: str = None                               # local alias TSV
    draft: str = None                             # where the annotator writes it, until it has passed the checks

    @property
    def key(self):
        return self.folder.path(self.model)

    def inputs(self, deep):
        """Paths (relative to --s3-dir) of the files the annotator reads."""
        keys = ("model", "post", "de", "rgb") if deep else ("de",)
        own = [self.folder.path(self.entry[k]) for k in keys if self.entry.get(k)]
        return list(dict.fromkeys(own + [f.path(pb) for f, pb, _ in self.samples] + self.spatial))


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


def add_spatial_files(jobs):
    """--spatial: find the file with the locations of each model; those without one are annotated without them."""
    for job in jobs:
        folders = [f for f, *_ in job.samples] or [job.folder]
        absent = []
        for f in folders:
            name = spatial_file(f.models()[job.model].get("pmtiles"))
            if name and name in f.files:
                job.spatial.append(f.path(name))
            else:
                absent.append(f.sample or f.rel or "this dataset")
        if absent:
            logger.warning(f"--spatial: {job.key} has no hexagon, cell or square-bin file in {', '.join(absent)}"
                           + ("" if job.spatial else "; it is annotated without spatial evidence"))


def plan_saved(ds, args, made, with_images):
    """--upload-only: the annotations whose labels are in --out-dir. `made`: their records (WorkState). Without
    --model-ids, those that were not uploaded yet; there may be none when the run has images to upload."""
    jobs = []
    for m, shared in select_models(ds, args.model_ids).items():
        holders = [s for s in ds.samples if m in s.models()]
        if shared:
            jobs.append(AnnoJob(m, ds.root, ds.root.models()[m], None, [ds.root] + holders))
        else:
            jobs += [AnnoJob(m, f, f.models()[m], None, [f]) for f in (holders if ds.joint else [ds.root])]
    absent = [j.key for j in jobs if j.key not in made]
    if absent and args.model_ids:
        fail(f"{args.out_dir} has no labels for {', '.join(absent)}. It has labels for: {', '.join(made) or 'none'}")
    if absent:
        logger.warning(f"No labels in {args.out_dir} for {', '.join(absent)}; left as they are on S3")
    jobs = [j for j in jobs if j.key in made and (args.model_ids or not made[j.key]["uploaded"])]
    if not jobs and not with_images:
        fail(f"{args.out_dir} has no labels or images that wait for an upload. To upload labels again, for example after "
             "editing them, name the models with --model-ids.")
    now = ds.etags()
    for j in jobs:
        changed = [p for p, tag in made[j.key]["settings"]["inputs"].items() if now.get(p) != tag]
        if changed:
            fail(f"{j.key}: {', '.join(changed)} changed on S3 after the labels were made, so they may not fit the "
                 "factors any more. Annotate it again, or leave it out with --model-ids.")
    return jobs


def describe_annotations(ds, jobs, args):
    if args.upload_only:
        logger.info(f"Uploading the labels in {args.out_dir}; no LLM request")
    else:
        logger.info(f"Annotating with {'annotate_factors_with_llm' if args.anno_deep else 'annotate_bulk_de_with_ai'}: "
                    f"{args.anno_api_type}, {args.anno_model}"
                    + (f", effort {args.anno_effort}" if args.anno_deep else "")
                    + (", with spatial evidence" if args.spatial else ""))
        spatial = {p for job in jobs for p in job.spatial}
        if spatial:
            logger.info(f"Spatial evidence: one zoom level of each of {len(spatial)} hexagon or cell file(s)")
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
    unit = ("already made" if args.upload_only else "at least one LLM request each" if args.anno_deep else
            "one LLM request per factor")
    logger.info(f"{len(by_model)} model(s), {len(jobs)} annotation(s), {unit}")


class WorkState:
    """<out-dir>/state.json.
    `anno`: which labels were made, with which settings, and whether they were uploaded.
    `images`: images of --skip-upload runs that wait for --upload-only; the files stay where they are.
    `upload`: the files of uploads that did not finish: {path: {old: ETag before, new: ETag of our file, source: the
    local file that is, sending: [upload id, local file] of the last attempt}}.
    `saved`: copies in backup/: {path: {ETag: local path, relative to <out-dir>}}. `input`: {path: [ETag, local
    size]} of the files in input/."""

    def __init__(self, out_dir, s3_url):
        self.out_dir = os.path.abspath(out_dir)
        self.path = os.path.join(out_dir, "state.json")
        self.lock = threading.Lock()
        self.data = {"s3_dir": s3_url, "anno": {}}
        if os.path.exists(self.path):
            try:
                with open(self.path, encoding="utf-8") as f:
                    self.data = json.load(f)
                used_for = self.data["s3_dir"]
            except (ValueError, KeyError, TypeError) as e:
                fail(f"{self.path} is damaged ({e}). Give --out-dir another directory.")
            if used_for != s3_url:
                fail(f"{out_dir} was used for {used_for}. Give --out-dir another directory.")
        for key in ("images", "upload", "saved", "input"):   # not in the files of earlier versions, or null
            self.data[key] = self.data.get(key) or {}

    def recover(self, ds):
        """Compare the record of an unfinished upload with S3."""
        up, etags = self.data["upload"], ds.etags()
        if isinstance(up.get("files"), list):   # recorded by the first version of this command
            fail("an earlier version of this command started an upload from this directory and did not finish it. Put "
                 "the old files back" + (f" with:\n  {ds.s3.restore_cmd(up['backup'])}\nT" if up.get("backup") else ", t")
                 + "hen give --out-dir another directory.")
        for p, rec in up.items():
            # Our file may have arrived although the command was stopped before it could note that
            if rec["sending"] and etags.get(p) not in (None, rec["old"], rec["new"]):
                etag, upload_id = ds.s3.info(p)
                if upload_id == rec["sending"][0] and etag == etags[p]:
                    rec.update(new=etag, source=rec["sending"][1])
        for folder in ds.folders:
            now = folder.files[folder.catalog_name]
            copy = self.saved_copy(folder.catalog_path, self.before_upload(folder.catalog_path, now))
            if copy and self.before_upload(folder.catalog_path, now) != now:
                with open(copy, encoding="utf-8") as f:
                    folder.before = yaml.safe_load(f) or {}

    def pending(self, key):
        """Record of labels that were made but not uploaded, else None."""
        rec = self.data["anno"].get(key)
        return rec if rec and not rec["uploaded"] else None

    def waiting_labels(self):
        return [k for k in self.data["anno"] if self.pending(k)]

    def record_images(self, items):
        """Images to upload later. One that differs only in upper/lower case takes the place of the other."""
        self.drop_images(items)
        for im in items:
            self.data["images"][im.key] = {"folder": im.folder.rel, "id": im.id, "source": im.source}
        self._save()

    def drop_images(self, items):
        keys = {im.key.lower() for im in items}
        self.data["images"] = {k: rec for k, rec in self.data["images"].items() if k.lower() not in keys}

    def record(self, key, settings, factors):
        with self.lock:
            self.data["anno"][key] = {"settings": settings, "factors": factors, "uploaded": False}
            self._save()

    def forget(self, key):
        with self.lock:
            self.data["anno"].pop(key, None)
            self._save()

    def before_upload(self, path, now):
        """ETag of the file before an upload that stopped and had already replaced it (None: there was no file);
        `now`, its ETag, when S3 does not hold a file of such an upload."""
        rec = self.data["upload"].get(path)
        return rec["old"] if rec and rec["new"] == now else now

    def saved_copy(self, path, etag):
        rel = self.data["saved"].get(path, {}).get(etag)
        copy = os.path.join(self.out_dir, rel) if rel else None
        return copy if copy and os.path.isfile(copy) else None

    def record_input(self, files):
        self.data["input"].update(files)
        self._save()

    def record_saved(self, copies):
        """{path: (ETag, local path)}"""
        for p, (etag, copy) in copies.items():
            self.data["saved"].setdefault(p, {})[etag] = os.path.relpath(copy, self.out_dir)
        self._save()

    def upload_started(self, etags):
        """{path: ETag now, or None}"""
        for p, now in etags.items():
            rec = self.data["upload"].get(p)
            if not rec or now is None or rec["new"] != now:
                self.data["upload"][p] = {"old": now, "new": None, "source": None, "sending": None}
        self._save()

    def sending(self, path, local):
        """Note that a file is about to be uploaded; returns the id to mark it with."""
        upload_id = uuid.uuid4().hex
        with self.lock:
            self.data["upload"][path]["sending"] = [upload_id, self.source_id(local)]
            self._save()
        return upload_id

    def uploaded(self, path, etag):
        with self.lock:
            rec = self.data["upload"][path]
            rec.update(new=etag, source=rec["sending"][1])
            self._save()

    def is_uploaded(self, path, now, local):
        """True when S3 holds this very file, from an upload that stopped later."""
        rec = self.data["upload"][path]
        return now is not None and rec["new"] == now and rec["source"] == self.source_id(local)

    @staticmethod
    def source_id(local):
        st = os.stat(local)
        return [os.path.abspath(local), st.st_size, st.st_mtime_ns]

    def upload_finished(self, paths):
        for p in paths:
            self.data["upload"].pop(p, None)
        self._save()

    def items_uploaded(self, keys, images):
        for k in keys:
            self.data["anno"][k]["uploaded"] = True
        self.drop_images(images)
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

    def __init__(self, ds, args, out_dir, state, changes):
        from cartloader.scripts.annotate_factors_with_llm import ALIAS_SUFFIX
        self.ds, self.args, self.work = ds, args, out_dir
        self.input_dir = os.path.join(out_dir, "input")
        self.state, self.changes = state, changes
        self.jobs = plan_saved(ds, args, state.data["anno"], bool(changes.images)) if args.upload_only else plan_jobs(ds, args)
        if args.spatial and not args.upload_only:
            add_spatial_files(self.jobs)
        for job in self.jobs:
            name = job.model + ALIAS_SUFFIX
            job.out = os.path.join(out_dir, "new", job.folder.path(name))
            job.draft = os.path.join(out_dir, "draft", job.folder.path(name))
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
            if args.upload_only:
                self.check_saved(job)

    def check_saved(self, job):
        """Stop unless the saved labels of a job, which may have been edited by hand, can be deployed."""
        if not os.path.exists(job.out):
            fail(f"{job.key}: {job.out} is missing.")
        try:
            check_labels(job.out, self.state.data["anno"][job.key]["factors"])
        except ValueError as e:
            fail(f"{e}. Correct the file"
                 + ("." if self.args.upload_only else f", or delete it to annotate {job.key} again."))

    def input_paths(self):
        if self.args.upload_only:
            return {p for key in self.keys for p in self.state.data["anno"][key]["settings"]["inputs"]}
        return {p for job in self.jobs for p in job.inputs(self.args.anno_deep)}

    def settings(self, job):
        """Everything that decides the labels: saved labels are only used when all of it is the same."""
        a, tags = self.args, self.ds.etags()
        out = {"annotator": "deep" if a.anno_deep else "per-factor", "api_type": a.anno_api_type,
               "model": a.anno_model, "organism": a.organism, "tissue": job.tissue,
               "inputs": {p: tags[p] for p in job.inputs(a.anno_deep)}}
        if a.anno_deep:
            from cartloader.scripts.annotate_factors_with_llm import PROMPT_VERSION
            if a.spatial:       # left out otherwise, so that labels made before --spatial existed still count
                out["spatial"] = True
            out.update(prompt=PROMPT_VERSION, effort=a.anno_effort, sample_tissues={f.sample: t for f, _, t in job.samples})
        return out

    def command(self, job):
        a = self.args
        opts = SimpleNamespace(organism=a.organism, tissue=job.tissue, api_type=a.anno_api_type, model=a.anno_model,
                               effort=a.anno_effort, threads=a.anno_threads, overwrite=True, multi_catalog=MULTI_CATALOG,
                               spatial=bool(job.spatial))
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
        """Move the labels and reports of an earlier run aside; they may be needed later, or edited by hand."""
        old = [p for p in self.label_files(job.out) if os.path.exists(p)]
        if old:
            kept = os.path.join(self.previous_dir, job.folder.rel)
            os.makedirs(kept, exist_ok=True)
            for p in old:
                os.replace(p, os.path.join(kept, os.path.basename(p)))
            logger.info(f"{job.key}: the labels of an earlier run are kept in {kept}")

    def prepare(self):
        """Decide which labels have to be made (self.todo); the others were made earlier and not uploaded."""
        os.makedirs(os.path.join(self.work, "logs"), exist_ok=True)
        self.previous_dir = new_time_dir(os.path.join(self.work, "previous"))
        self.todo = []
        for job in [] if self.args.upload_only else self.jobs:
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
            self.check_saved(job)
            logger.info(f"{job.key}: using the labels already made and not uploaded yet ({job.out})")
        if self.todo and self.args.missing_key:
            fail(self.args.missing_key)

    def run(self, backup):
        """Make the labels of self.todo; stop before any upload if one fails."""
        if self.todo:
            deep = self.args.anno_deep
            shutil.rmtree(os.path.join(self.work, "draft"), ignore_errors=True)   # left by a run that was stopped
            self.download(list(dict.fromkeys(p for job in self.todo for p in job.inputs(deep))))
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

    def download(self, paths):
        """Get the input files, except those that an earlier run downloaded and that did not change."""
        etags, have = self.ds.etags(), self.state.data["input"]
        local = {p: os.path.join(self.input_dir, p) for p in paths}
        spatial = {p for job in self.jobs for p in job.spatial}
        todo = [p for p in paths if not os.path.isfile(local[p])
                or have.get(p) != [etags[p], os.path.getsize(local[p])]]
        logger.info(f"Downloading {len(todo)} input file(s)"
                    + (f"; {len(paths) - len(todo)} downloaded earlier" if len(todo) < len(paths) else ""))
        in_parallel(lambda p: self.get_level(p, local[p]) if p in spatial else self.ds.s3.get(p, local[p]), todo)
        if todo:
            logger.info(f"Downloaded {size_text(sum(os.path.getsize(local[p]) for p in todo))}")
        now = dict(zip(todo, in_parallel(self.ds.s3.etag, todo)))
        self.state.record_input({p: [tag, os.path.getsize(local[p])] for p, tag in now.items() if tag == etags[p]})

    def get_level(self, path, local):
        """Get the one zoom level of a hexagon or cell file that --spatial reads, often a tenth of the file."""
        os.makedirs(os.path.dirname(local), exist_ok=True)
        try:
            ZoomLevel(lambda offset, length: self.ds.s3.read(path, offset, length)).save(local)
        except (ValueError, KeyError, EOFError, zlib.error) as e:
            logger.warning(f"{path}: cannot read one zoom level ({e}); downloading the whole file")
            self.ds.s3.get(path, local)

    def write_comparison(self, backup):
        """<out-dir>/label_changes.tsv: old and new label of every factor."""
        path = os.path.join(self.work, "label_changes.tsv")
        n = changed = 0
        with open(path + ".tmp", "w", newline="", encoding="utf-8") as f:
            rows = csv.writer(f, delimiter="\t", lineterminator="\n")
            rows.writerow(["folder", "model", "factor", "old_label", "new_label"])
            for job in self.jobs:
                old, name = {}, job.folder.models(before=True).get(job.model, {}).get(AI_KEY)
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
        if os.path.exists(path) and not filecmp.cmp(path, path + ".tmp", shallow=False):
            os.makedirs(self.previous_dir, exist_ok=True)
            os.replace(path, os.path.join(self.previous_dir, os.path.basename(path)))
        os.replace(path + ".tmp", path)
        logger.info(f"{changed} of {n} labels are new or different; old and new side by side: {path}")

    @property
    def keys(self):
        return [job.key for job in self.jobs]


def check_anno_args(args):
    """Fill in the annotation defaults (those of run_together) and check what can be checked before reading S3."""
    from cartloader.scripts.annotate_factors_with_llm import API_KEY_ENV, read_sample_sheet
    from cartloader.scripts.run_together import ANNO_API_TYPE, ANNO_MODEL
    deep = args.anno_deep
    if not args.organism:
        fail("--anno and --anno-deep need --organism.")
    if args.spatial and not deep:
        fail("--spatial is used by --anno-deep only.")
    if args.sample_sheet and not deep:
        fail("--sample-sheet (a tissue per sample) is used by --anno-deep only; --anno takes one --tissue.")
    if not args.tissue and not args.sample_sheet:
        fail("--tissue is missing" + (" (or, for a joint run, --sample-sheet)." if deep else "."))
    args.anno_api_type = args.anno_api_type or ANNO_API_TYPE[deep]
    if args.anno_api_type not in API_KEY_ENV:
        fail(f"--anno-api-type must be one of {', '.join(API_KEY_ENV)}.")
    args.anno_model = args.anno_model or ANNO_MODEL[args.anno_api_type]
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
# Action: background images (--image)
# ---------------------------------------------------------------------------
PMTILES_HEADER = 127                                # bytes, PMTiles version 3
PMTILES_IMAGE_TYPES = (0, 2, 3, 4, 5)               # unknown, png, jpeg, webp, avif; the others are vector tiles


def size_text(n):
    for unit in ("bytes", "KB", "MB"):
        if n < 1000:
            return f"{n:.0f} {unit}" if unit == "bytes" else f"{n:.1f} {unit}"
        n /= 1000
    return f"{n:.1f} GB"


def image_files(entry):
    """File names in the catalog entry of an image: one name, or {"default": id, id: name, ...}."""
    if isinstance(entry, dict):
        return list(dict.fromkeys(str(v) for k, v in entry.items() if k != "default" and v))
    return [str(entry)] if entry else []


def names_in(node):
    """Every text value in a catalog."""
    if isinstance(node, dict):
        return {n for v in node.values() for n in names_in(v)}
    if isinstance(node, list):
        return {n for v in node for n in names_in(v)}
    return {node} if isinstance(node, str) else set()


def read_pmtiles_header(head, size=None):
    """Bounds (west, south, east, north) from the first bytes of a PMTiles file of raster tiles. Raises ValueError for
    anything else and, when its `size` is given, for a file that is cut short."""
    if len(head) < PMTILES_HEADER or head[:7] != b"PMTiles" or head[7] != 3:
        raise ValueError("is not a PMTiles file (version 3)")
    if head[99] not in PMTILES_IMAGE_TYPES:
        raise ValueError("holds vector tiles, not an image")
    parts = struct.unpack_from("<8Q", head, 8)      # offset and length of each part of the file
    end = max(offset + length for offset, length in zip(parts[::2], parts[1::2]))
    if size is not None and size < end:
        raise ValueError(f"is incomplete: {size} bytes, but its header says {end}")
    return struct.unpack_from("<4i", head, 102)


@dataclass
class Image:
    folder: Folder
    id: str
    source: str                                     # local PMTiles file
    bounds: tuple = None                            # its position, from its header

    @property
    def name(self):
        return self.id + ".pmtiles"

    @property
    def key(self):
        return self.folder.path(self.id)

    @property
    def label(self):
        """The image as it is named on the command line."""
        return f"{self.folder.sample}:{self.id}" if self.folder.sample else self.id


class Images:
    """The image action. All checks are made when it is planned; there is nothing to make."""

    def __init__(self, ds, state, changes, specs, upload_only):
        """`specs`: the values of --image. With --upload-only they name images of earlier --skip-upload runs (none:
        all of them)."""
        self.ds, self.state, self.changes = ds, state, changes
        self.items = self.waiting(specs) if upload_only else [self.parse(s) for s in specs]
        seen = {}
        for im in self.items:
            other = seen.setdefault(im.key.lower(), im)   # the backup may be on a disk that ignores upper/lower case
            if other is not im:
                fail(f"--image gives {im.key} more than once." if other.key == im.key else
                     f"--image: {other.key} and {im.key} differ only in upper/lower case.")
            self.check(im)
            changes.files[im.folder.path(im.name)] = im.source
            changes.images.append((im.folder, im.id, im.name))

    @property
    def keys(self):
        return [im.key for im in self.items]

    def parse(self, spec):
        """An --image value: id:file, or sample:id:file for a joint run."""
        ds, folder = self.ds, self.ds.root
        rest = spec
        if ds.joint:
            sample, _, rest = spec.partition(":")
            folder = next((s for s in ds.samples if sample in (s.sample, posixpath.basename(s.rel))), None)
            if folder is None or ":" not in rest:
                fail(f"--image {spec}: for a joint run, give sample:id:file. Samples: "
                     + ", ".join(s.sample for s in ds.samples))
        image_id, _, source = rest.partition(":")
        source = os.path.abspath(os.path.expanduser(source))   # the shell leaves a ~ after a colon as it is
        if not os.path.isfile(source):
            fail(f"--image {spec}: there is no file {source}"
                 + ("" if ds.joint else " (for a dataset that is not a joint run, give id:file)"))
        return Image(folder, image_id, source)

    def waiting(self, names):
        folders = {f.rel: f for f in self.ds.folders}
        found = {}
        for key, rec in self.state.data["images"].items():
            if rec["folder"] in folders:
                im = Image(folders[rec["folder"]], rec["id"], rec["source"])
                found[im.label] = im
            else:
                logger.warning(f"image {key} waits for an upload, but {self.ds.s3.url} no longer has the folder "
                               f"{rec['folder']}; left out")
        if names:
            unknown = [n for n in names if n not in found]
            if unknown:
                fail(f"--upload-only --image {unknown[0]}: no such image waits for an upload. Waiting: "
                     f"{', '.join(found) or 'none'}. To upload a file directly, leave --upload-only out.")
            found = {n: found[n] for n in names}
        for name, im in found.items():
            if not os.path.isfile(im.source):
                fail(f"image {name}: {im.source} is missing. Put it back, or upload only other things by naming them "
                     "with --image ID and --model-ids.")
        return list(found.values())

    def check(self, im):
        """Stop unless the image can be deployed under its id."""
        where, entries = im.folder.catalog_path, im.folder.images()
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", im.id):
            fail(f"--image: '{im.id}' cannot be an image id: use letters, digits, '.', '_' and '-'.")
        if im.id == "sge":
            fail("--image: 'sge' is the background made from the transcripts, and cannot be replaced.")
        try:
            with open(im.source, "rb") as f:
                im.bounds = read_pmtiles_header(f.read(PMTILES_HEADER), os.path.getsize(im.source))
        except ValueError as e:
            fail(f"image {im.key}: {im.source} {e}.")
        except OSError as e:
            fail(f"image {im.key}: {e}")
        owner = next((i for i, entry in entries.items() if i != im.id and im.name in image_files(entry)), None)
        if owner:
            fail(f"image {im.key}: {im.name} is the file of image '{owner}' in {where}, which would be overwritten. "
                 f"Use {owner} as the id to replace that image, or choose another id.")
        rest = copy.deepcopy(im.folder.catalog)
        if im.id in entries:
            rest["assets"]["basemap"] = {i: entry for i, entry in entries.items() if i != im.id}
        if im.name in names_in(rest):
            fail(f"image {im.key}: {where} uses {im.name} for something else, which would be overwritten. Choose "
                 "another id.")
        similar = [i for i in entries if i != im.id and str(i).lower() == im.id.lower()]
        if similar and im.id not in entries:
            logger.warning(f"image {im.key} is new, but {where} already has '{similar[0]}'. To replace that one, use "
                           "its id as it is written there")
        if im.id not in entries and im.name in im.folder.files:
            logger.warning(f"image {im.key}: {im.folder.path(im.name)} is already on S3, but not in the catalog; it "
                           "will be overwritten")
        self.check_place(im)

    def check_place(self, im):
        """Warn when the image lies outside the transcripts."""
        sge = im.folder.images().get("sge")
        name = next((n for n in image_files(sge) if n in im.folder.files), None)
        if not name:
            logger.warning(f"image {im.key}: could not check that it lies on the tissue: the catalog has no background "
                           "made from the transcripts")
            return
        try:
            tissue = read_pmtiles_header(self.ds.s3.read(im.folder.path(name), 0, PMTILES_HEADER))
        except (S3Error, OSError, ValueError) as e:
            logger.warning(f"image {im.key}: could not check that it lies on the tissue: {e}")
            return
        (w, s, e, n), (w2, s2, e2, n2) = im.bounds, tissue
        if min(e, e2) <= max(w, w2) or min(n, n2) <= max(s, s2):
            logger.warning(f"image {im.key} DOES NOT OVERLAP THE TISSUE: its position in {im.source} is outside the "
                           f"area of the transcripts ({name}). Check that it was aligned to this dataset")

    def describe(self):
        used = {id(folder): names_in(catalog) for folder, catalog in self.changes.edited_catalogs()}
        for im in self.items:
            old = image_files(im.folder.images().get(im.id))
            sizes = [self.ds.s3.sizes[p] for p in map(im.folder.path, old) if p in self.ds.s3.sizes]
            state = f"replaces {', '.join(old)}" + (f" ({size_text(sum(sizes))})" if sizes else "") if old else "new image"
            unused = [n for n in old if n not in used.get(id(im.folder), old) and im.folder.path(n) in self.ds.s3.sizes]
            if unused:
                state += f"; leaves {', '.join(unused)} on S3, unused"
            logger.info(f"  image {im.key}: {im.source} ({size_text(os.path.getsize(im.source))}) -> "
                        f"{im.folder.path(im.name)}; {state}")
        logger.info(f"{len(self.items)} image(s)")


# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------
def parse_arguments(_args):
    from cartloader.scripts.run_together import ANNO_API_TYPE, ANNO_MODEL
    p = argparse.ArgumentParser(
        prog=f"cartloader {os.path.splitext(os.path.basename(__file__))[0]}",
        description="Change a cartloader output that is already deployed to S3, in place. What is replaced is first "
                    "copied to <out-dir>/backup. Available actions: make the AI labels of the factor models again (--anno "
                    "or --anno-deep; official labels, `alias`, are never changed), and add or replace background "
                    "images (--image).")
    key = p.add_argument_group("Key parameters")
    key.add_argument("--s3-dir", type=str, required=True,
                     help="Deployed folder (s3://...): one dataset (holds catalog.yaml) or a joint run (holds "
                          "multi-catalog.yaml; all of its samples are updated together)")
    key.add_argument("--out-dir", type=str, help="Local directory for the new files (new/), copies of the files that "
                     "are replaced on S3 (backup/<date_time>/), reports and logs. Use one per dataset (required, except "
                     "with --dry-run)")

    act = p.add_argument_group("Actions")
    how = act.add_mutually_exclusive_group()
    how.add_argument("--anno", action="store_true",
                     help="Make the AI labels again with annotate_bulk_de_with_ai: one LLM request per factor")
    how.add_argument("--anno-deep", action="store_true",
                     help="Make the AI labels again with annotate_factors_with_llm: all factors of a model together, "
                          "with the enrichment of each factor in each sample for a joint run, and an HTML report")
    how.add_argument("--upload-only", action="store_true",
                     help="Upload what an earlier run (--skip-upload) prepared in --out-dir: labels, with your edits, and "
                          "images. Never asks the LLM. Needs only --s3-dir and --out-dir. To upload only some of it, name "
                          "the models with --model-ids and the images with --image ID (or SAMPLE:ID)")
    act.add_argument("--image", type=str, nargs="+", action="extend", metavar="[SAMPLE:]ID:FILE",
                     help="Add background images, or replace those with the same ID in the catalog. FILE is a PMTiles file "
                          "already aligned to the dataset, e.g. hne:/path/hne.pmtiles; it is uploaded as ID.pmtiles. "
                          "For a joint run, start with the sample, e.g. s1:hne:/path/s1_hne.pmtiles. Can be combined "
                          "with --anno or --anno-deep")

    img = p.add_argument_group("Images (--image)")
    img.add_argument("--skip-image-backup", action="store_true",
                     help="Do not download the old image files before they are replaced; they can be many GB. The "
                          "catalogs are still backed up")

    anno = p.add_argument_group("Annotation (--anno, --anno-deep)")
    anno.add_argument("--model-ids", type=str, nargs="+", metavar="ID",
                      help="Annotate only these models, e.g. t12-f24 t12-f48 (default: every model in the catalog)")
    anno.add_argument("--organism", type=str, help="Organism/species (required)")
    anno.add_argument("--tissue", type=str, help="Tissue (required, unless --sample-sheet gives one for every sample)")
    anno.add_argument("--sample-sheet", type=str, help="--anno-deep, joint run: TSV with `id` and `tissue` columns, for "
                      "samples of different tissues; samples without a tissue use --tissue")
    anno.add_argument("--anno-api-type", type=str, help="LLM provider: claude, openai, google or umgpt (default: "
                      f"{ANNO_API_TYPE[False]}; {ANNO_API_TYPE[True]} with --anno-deep)")
    anno.add_argument("--anno-model", type=str, help="LLM model (default by --anno-api-type: "
                      + ", ".join(f"{m} for {a}" for a, m in ANNO_MODEL.items()) + ")")
    anno.add_argument("--anno-effort", type=str, default="high",
                      help="--anno-deep: reasoning effort: low, medium, high, xhigh or max (default: high)")
    anno.add_argument("--spatial", action="store_true",
                      help="--anno-deep: add where the factors lie to the evidence (the factors next to each one, and how "
                           "clustered it is). Downloads one zoom level of the hexagon or cell file of each model "
                           "and sample, often about 10 MB each")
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
                     help="Stop before uploading, to review the new files in --out-dir. Upload them with --upload-only")
    if len(_args) == 0:
        p.print_help()
        sys.exit(1)
    args = p.parse_args(_args)
    if not (args.anno or args.anno_deep or args.upload_only or args.image):
        p.error("nothing to do: choose an action (--anno, --anno-deep, --image or --upload-only)")
    bad = [s for s in args.image or [] if ":" not in s and not args.upload_only]
    if bad:
        p.error(f"--image {bad[0]}: give id:file, or sample:id:file for a joint run")
    if args.upload_only and args.skip_upload:
        p.error("--upload-only and --skip-upload contradict each other")
    if args.upload_only and not args.out_dir:
        p.error("--upload-only needs --out-dir, the directory of the earlier run")
    if not args.out_dir and not args.dry_run:
        p.error("--out-dir is required (except with --dry-run)")
    if not args.s3_dir.startswith("s3://"):
        p.error("--s3-dir must start with s3://")
    args.s3_dir = args.s3_dir.rstrip("/")
    if posixpath.basename(args.s3_dir) in (CATALOG, MULTI_CATALOG):
        args.s3_dir = posixpath.dirname(args.s3_dir)
    return args


def update_deployed(_args):
    args = parse_arguments(_args)
    if args.anno or args.anno_deep:
        check_anno_args(args)
    if args.upload_only and not os.path.exists(os.path.join(args.out_dir, "state.json")):
        fail(f"{args.out_dir} is not the --out-dir of an earlier run (it has no state.json).")
    s3 = S3Dir(args.s3_dir, args.aws, args.profile)
    if args.dry_run:
        with tempfile.TemporaryDirectory() as tmp:
            run_update(s3, args, args.out_dir if args.upload_only else tmp, tmp)
    else:
        run_update(s3, args, args.out_dir, os.path.join(args.out_dir, "input"))


def upload_only_cmd(args, models, images):
    """The command that uploads what a --skip-upload run prepared, and nothing else."""
    cmd = ["cartloader", "update_deployed", "--upload-only", "--s3-dir", args.s3_dir, "--out-dir", args.out_dir]
    for flag, value in (("--profile", args.profile), ("--aws", args.aws if args.aws != "aws" else None)):
        cmd += [flag, value] if value else []
    cmd += ["--skip-image-backup"] if args.skip_image_backup else []
    cmd += ["--model-ids", *models] if models else []
    cmd += ["--image", *images] if images else []
    return " ".join(shlex.quote(c) for c in cmd)


def run_update(s3, args, out_dir, input_dir):
    anno, images = None, None
    try:
        ds = load_dataset(s3, input_dir)
        if args.force_single_sample and ds.joint:
            fail("--force-single-sample needs --s3-dir to be the folder of one sample, not of the joint run.")
        if args.sample_sheet and not ds.joint:
            fail("--sample-sheet is for joint runs; this is one dataset, so pass --tissue.")
        state, changes = WorkState(out_dir, s3.url), Changes()
        state.recover(ds)
        # --upload-only: the named models and images or, when none are named, everything that waits
        everything = args.upload_only and not args.image and not args.model_ids
        if args.image or everything and state.data["images"]:
            images = Images(ds, state, changes, args.image, args.upload_only)
        if (args.anno or args.anno_deep or args.upload_only and args.model_ids
                or everything and (state.waiting_labels() or not changes.images)):
            anno = Annotation(ds, args, out_dir, state, changes)
            anno = anno if anno.jobs else None
        logger.info(f"{s3.url} (" + (f"joint run, {len(ds.samples)} samples)" if ds.joint else "one dataset)"))
        if anno:
            describe_annotations(ds, anno.jobs, args)
        if images:
            images.describe()
        catalogs = [f.catalog_path for f, _ in changes.edited_catalogs()]
        replaced, old_images = changes.replaced(ds), changes.replaced_images(ds)
        others = [p for p in replaced if p not in old_images]
        Backup.check_names(others if args.skip_image_backup else replaced)
        if args.dry_run:
            saved = others if args.skip_image_backup else replaced
            logger.info(f"Would back up {len(saved)} file(s), {size_text(sum(s3.sizes.get(p, 0) for p in saved))}: "
                        + (", ".join(saved) or "none"))
            logger.info(f"Would upload {len(changes.files)} file(s): " + ", ".join(changes.files))
            logger.info(f"Would change {len(catalogs)} catalog(s): " + (", ".join(catalogs) or "none"))
            logger.info("Dry run: nothing was changed")
            return
        os.makedirs(out_dir, exist_ok=True)
        if anno:
            anno.prepare()
        backup = Backup(ds, state, out_dir)
        backup.add(others)
        if anno:
            anno.run(backup.dir)
        if args.skip_upload:
            if images:
                state.record_images(images.items)
            if old_images and not args.skip_image_backup:
                logger.info("The old image files are backed up just before the upload, not now")
            models = list(dict.fromkeys(job.model for job in anno.jobs)) if anno else []
            logger.info("Not uploaded (--skip-upload)."
                        + (f" Review the files in {os.path.join(out_dir, 'new')}." if anno else "")
                        + (" Leave the image file(s) where they are." if images else "")
                        + " To upload:\n  " + upload_only_cmd(args, models, [im.label for im in images.items] if images else []))
            return
        backup.add(old_images, images=True, download=not args.skip_image_backup)
        lost = [p for p in backup.missing if p in changes.files]
        if lost:
            logger.warning(f"There is no copy of the old {', '.join(lost)} (--skip-image-backup), so it cannot be put back")
        elif backup.dir is None:
            logger.info("Nothing to back up: no existing file will be replaced")
        check_unchanged(ds, (anno.input_paths() if anno else set()) | set(replaced) | set(changes.files)
                        | {f.catalog_path for f in changes.folders()})
        restore = (f"put the old files back{' (except ' + ', '.join(lost) + ')' if lost else ''} with:\n  "
                   f"{s3.restore_cmd(backup.dir)}") if backup.dir else None
        try:
            upload(ds, changes, state, out_dir)
        except S3Error:
            logger.error("The upload stopped partway. Repeat the same command to finish it (no new LLM requests)"
                         + (f", or {restore}" if restore else ""))
            raise
        state.items_uploaded(anno.keys if anno else [], images.items if images else [])
    except S3Error as e:
        fail(f"the aws command failed: {e}")
    except OSError as e:   # e.g. --out-dir is a file, is not writable, or the disk is full
        fail(str(e))
    logger.info(f"Done: {args.s3_dir} is updated")
    if restore:
        logger.info(f"You can {restore}")


if __name__ == "__main__":
    # Get the base file name without extension
    script_name = os.path.splitext(os.path.basename(__file__))[0]

    # Dynamically get the function based on the script name
    func = getattr(sys.modules[__name__], script_name)

    # Call the function with command line arguments
    func(sys.argv[1:])

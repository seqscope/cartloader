import sys, os, argparse, json, copy, csv, datetime, difflib, glob, gzip, math, shlex, re, shutil, importlib.util

from cartloader.utils.minimake import minimake
from cartloader.utils.utils import execute_makefile
from cartloader.utils.ficture2_helper import resolve_tile_size

repo_dir = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PROFILE_DIR = os.path.join(repo_dir, "assets", "run_together_profiles")
SPATULA_BIN = os.path.join(repo_dir, "submodules", "spatula", "bin", "spatula")
IMAGE_TYPES_FILE = os.path.join(repo_dir, "assets", "run_together_image_types.json")

# Global fallbacks (a profile or --config may override; a CLI flag wins over both).
# The two feature-exclusion defaults split the work by what the feature is:
#  * technical artifacts (negative controls, blanks, unassigned/deprecated codewords) have
#    no biological meaning at all, so they are dropped at ingest and never enter the data;
#  * genes that are real but dominate or distort a factorization (predicted Gm* models,
#    mitochondrial, ribosomal) stay in the data — visible in the browser, packaged in the
#    tiles — and are only kept out of the model fitting.
# Both apply to every platform; a profile or --config may override either per run.
DEFAULT_INGEST_EXCLUDE_REGEX = "^(Unassigned|Neg|BLANK|Blank|Intergenic|Deprecated|System|NCS-|NCP-)"
DEFAULT_EXCLUDE_REGEX = "^(Gm[0-9]|MT-|mt-|Rps|Rpl)"
DEFAULT_MIN_CT_PER_UNIT_HEXAGON = 50
# Sample id for a single-sample --out-dir run that names no id. Deliberately generic:
# the descriptive name lives in --out-dir, and the packaged directory / catalog id
# compose as <out_dir_basename>-<sample_id>, matching joint runs (see resolve_sample).
DEFAULT_SAMPLE_ID = "rep1"

# Ingest methods that replace sge_convert with a platform-specific `cartloader <method>`
# step writing the transcript TSV plus companion role files (declared in ingest.produces).
REFORMAT_METHODS = ("reformat_cosmx", "reformat_atera")
# Files import_visiumhd_square reads under a binned_outputs/square_<N>um folder.
VISIUMHD_SQUARE_FILES = ("spatial/scalefactors_json.json", "spatial/tissue_positions.parquet",
                         "filtered_feature_bc_matrix/barcodes.tsv.gz",
                         "filtered_feature_bc_matrix/features.tsv.gz",
                         "filtered_feature_bc_matrix/matrix.mtx.gz",
                         "analysis/clustering/gene_expression_graphclust/clusters.csv",
                         "analysis/umap/gene_expression_2_components/projection.csv")
# ingest.produces roles that a reformat writes only when the named optional input is given.
REFORMAT_PRODUCES_FROM_INPUT = {"reformat_cosmx": {"xy": "--meta", "boundaries": "--poly"}}
# The --platform choices of `cartloader sge_convert` (mirrors sge_convert.py).
SGE_CONVERT_PLATFORMS = ("10x_visium_hd", "seqscope", "illumina", "10x_xenium", "bgi_stereoseq",
                         "cosmx_smi", "vizgen_merscope", "pixel_seq", "nova_st", "generic")

# Publish (S3 upload) defaults for the CartoStore project.
DEFAULT_S3_PREFIX = "s3://cartostore/data"
DEFAULT_S3_PROFILE = "default"

# Sample-level input roles. A sample provides these either explicitly (sample
# sheet columns / JSON), by auto-detection inside its `in_dir` (a profile role's
# `file`), or by suffixing its `in_prefix` (a profile role's `suffix`).
ROLE_KEYS = ["transcript", "xy", "boundaries", "clusters", "mex", "cellxgene",
             "cell_tsv", "gef", "cellbin_gef"]
# Friendly sample-sheet column aliases (the generic platform advertises these
# names; each maps onto a canonical role key above).
ROLE_ALIASES = {
    "tsv": "transcript",
    "cell_xy": "xy",
    "cell_boundary": "boundaries",
    "cell_boundaries": "boundaries",
    "mex_dir": "mex",
    "cell_by_gene": "cellxgene",
}
# role -> the run_ficture2_multi_cells flag that consumes it
ROLE_LIST_FLAG = {
    "boundaries": "--list-boundaries",
    "xy": "--list-xy",
    "clusters": "--list-cluster",
    "mex": "--mex-list",
    "cell_tsv": "--tsv-list",
}


def explicit_lists(ca):
    """Ready-made --list-* files named for a cell analysis, as role -> path. run_together
    normally derives each list from the samples' resolved roles; naming one supplies it
    verbatim instead, either per analysis (`lists` in a cell_analyses entry) or run-wide
    (top-level `cell_lists` / the --list-* CLI flags, merged in by build_config).

    An explicitly named list also satisfies that role's requirement in the analysis's
    uses/any_uses gating, and is passed even for a role the analysis does not declare at
    all: the list was supplied directly, so no sample has to carry the role on disk. That
    is what makes externally assigned cluster labels reachable on a multi-sample run —
    without --list-cluster, run_ficture2_multi_cells computes Leiden clusters on demand,
    which is not always what the run wants. Same escape hatch for a curated xy/boundaries
    list that should replace the auto-detected per-sample files.
    """
    return ca.get("lists") or {}


# An external per-cell table as the cluster source of a cell analysis (`metadata` in a
# cell_analyses entry), optionally with a UMAP embedding (see cell_metadata_spec).
# Default column names; `metadata_colnames` / `umap_colnames` override them key by key.
CELL_METADATA_COLNAMES = {"sample": "sample_id", "cell": "cell_id", "cluster": "cluster",
                          "umap_x": "umap_1", "umap_y": "umap_2"}
CELL_UMAP_COLNAMES = {"sample": "sample_id", "cell": "cell_id", "x": "umap_1", "y": "umap_2"}
CELL_METADATA_KEYS = ("metadata", "metadata_colnames", "umap", "umap_colnames")
# Keys a metadata-only entry takes over from the platform's own cell analysis.
CELL_METADATA_INHERITED_KEYS = ("uses", "any_uses", "optional_uses", "generic_cell")
CELL_METADATA_NO_VALUE = {"", "na", "nan"}   # compared case-insensitively
# assets/default_color_map.tsv has this many colours; a cluster beyond it gets none.
CELL_METADATA_MAX_CLUSTERS = 512
# UMAP coordinates are tiled as longitude/latitude without rescaling, so they have to
# stay inside what Web Mercator tiles can hold.
UMAP_MAX_ABS_X, UMAP_MAX_ABS_Y = 170.0, 80.0
# Recognized top-level keys in a --config JSON. Anything else aborts build_config
# (unless --allow-unknown-config-keys), since unknown keys are otherwise silently
# dropped. Nested/per-file overrides (e.g. csv_colnames) live under these, not here.
KNOWN_CONFIG_KEYS = frozenset({
    # sample selection / output
    "platform", "samples", "out_dir", "out_root", "saw",
    # scalar decode override consumed directly from cfg
    "colname_cell", "exclude_feature_regex", "include_feature_list", "exclude_feature_list",
    "ingest_include_feature_regex", "ingest_exclude_feature_regex",
    "ingest_include_feature_list", "ingest_exclude_feature_list",
    # ready-made --list-* files applied to every cell analysis (role -> path)
    "cell_lists",
    # dict blocks deep-merged into the profile (Layer 2)
    "ingest", "roles", "cartload", "ficture_defaults", "cell_defaults", "squares", "cell_import",
    "hne", "image_transform", "image_defaults", "publish", "resources",
    # list blocks merged by id
    "ficture", "cell_analyses", "images",
    # 10x MEX export of the hexagon files: true, or { "widths": "12,24" }
    "segment_10x",
    # FICTURE tiling knobs (run-wide; forwarded to run_ficture2_multi only when set)
    "tile_size", "tile_buffer",
    # per-sample minimum count for a feature to enter the joint model (run-wide; forwarded
    # to run_ficture2_multi only when set)
    "min_ct_per_feature_prepare",
})
# Recognized keys inside a `samples[]` entry. Anything else is a typo that would be
# silently dropped (a misspelled role looks provided but is never read), so build_config
# rejects it unless --allow-unknown-config-keys is set. Covers the canonical roles, their
# friendly aliases, the explicit mex triple, per-sample images, and the addressing keys.
KNOWN_SAMPLE_KEYS = frozenset(
    {"id", "in_dir", "in_prefix", "raw_transcript", "images", "dapi", "hne",
     "mex_bcd", "mex_ftr", "mex_mtx",
     # GeoJSON polygon(s) in post-ingest um coordinates; only transcripts inside are kept
     "geojson",
     # tissue context of the sample, used by --anno-deep (pan-tissue runs)
     "tissue"}
    | set(ROLE_KEYS) | set(ROLE_ALIASES)
)
# Recognized sub-keys for the closed-schema nested config blocks. An unknown key here is
# deep_merged into the profile and then never read, so a typo (e.g. "bin_counts") looks
# applied but has no effect; build_config rejects it (same --allow-unknown-config-keys
# escape hatch). Only blocks with a fixed key schema are listed: open maps whose sub-keys
# are data, not schema (roles, csv_colnames, ficture_defaults per-entry fields, publish,
# hne, image_transform, cell_import, squares), are deliberately omitted.
KNOWN_SUBKEYS = {
    "ingest": frozenset({
        "method", "sge_platform", "units_per_um", "gef_suffix", "feature_file",
        "in_dir_flag", "raw_input_flag", "input_roles", "inputs", "produces",
        "autodetect", "assign_cell_id", "csv_colname_cell", "csv_colname_cell_auto", "csv_colnames",
        "csv_colnames_others", "cellxgene_blank_prefix", "jitter_xy", "extra_flags",
    }),
    "cartload": frozenset({"pmtiles", "tile_format", "use_pmpoint", "sge_scale", "bin_count",
                          "bin_pmtiles_from_joined", "max_point_tile_bytes",
                          "max_point_feature_counts", "point_max_zoom"}),
    "resources": frozenset({"threads", "n_jobs", "max_ram_gb"}),
    "image_defaults": frozenset({
        "um_per_pixel", "um_per_pixel_json", "um_per_pixel_key", "georeferenced",
        "georef_detect", "shrink_factor", "high_memory", "rescale", "rescale_range",
        "rescale_min", "rescale_max", "nodata",
        "swapxy", "rotate", "flip_vertical", "flip_horizontal",
    }),
}
# Keys of a `roles` entry (how a role's file is found and read). Unknown ones are only
# reported, not rejected, since `roles` is otherwise an open block.
KNOWN_ROLE_SPEC_KEYS = frozenset({"file", "suffix", "colname_cell", "colname_x", "colname_y", "format",
                                  "cell_id_format", "cell_id_prop", "units_json", "units_key"})
# Backends that build the molecule (point) PMTiles, selected by `cartload.pmtiles` or the
# --pmtiles-* CLI flags, mapped to the run_cartload2 / run_cartload2_multi flags that select
# them. "ficture2" builds every molecule layer with punkst (FICTURE2) alone, and the
# hexagon and cell-boundary layers too.
PMTILES_BACKENDS = {
    "pmpoint": ["--pmtiles-pmpoint"],
    "tippecanoe": [],
    "ficture2": ["--pmtiles-ficture2"],
}
DEFAULT_PMTILES_BACKEND = "pmpoint"
# Per-tile limits of the molecule (point) PMTiles (`cartload.<key>` / --<key>), passed to
# run_cartload2 / run_cartload2_multi under the same names. They bound each tile of the
# pyramid built by any of the backends.
POINT_TILE_LIMITS = ("max_point_tile_bytes", "max_point_feature_counts")


def point_tile_limit_flags(cart):
    flags = [f"--{key.replace('_', '-')} {cart[key]}" for key in POINT_TILE_LIMITS
             if cart.get(key) is not None]
    # Maximum zoom of the molecule PMTiles (`cartload.point_max_zoom` / --point-max-zoom;
    # ficture2 backend only, checked in build_config). Unset leaves run_cartload2's default.
    if cart.get("point_max_zoom") is not None:
        flags.append(f"--point-max-zoom {cart['point_max_zoom']}")
    return flags


# Tile format of the molecule (point) PMTiles (`cartload.tile_format` / --tile-format).
# pmpoint and punkst write either; tippecanoe writes MVT only.
TILE_FORMATS = ("MVT", "MLT")
DEFAULT_TILE_FORMAT = "MVT"


def pmtiles_backend_flags(cart):
    """run_cartload2 / run_cartload2_multi flags selecting the molecule PMTiles backend and
    tile format. The format flag is emitted only when it differs from the default."""
    flags = list(PMTILES_BACKENDS[cart.get("pmtiles", DEFAULT_PMTILES_BACKEND)])
    fmt = cart.get("tile_format", DEFAULT_TILE_FORMAT)
    if fmt != DEFAULT_TILE_FORMAT:
        flags.append(f"--tile-format {fmt}")
    if cart.get("bin_pmtiles_from_joined"):
        flags.append("--bin-pmtiles-from-joined")
    return flags


def legacy_pmtiles_backend(cart):
    """Translate the legacy boolean `cartload.use_pmpoint` into `cartload.pmtiles` in place
    (an explicit `pmtiles` in the same block wins), and drop the legacy key."""
    if isinstance(cart, dict) and "use_pmpoint" in cart:
        legacy = cart.pop("use_pmpoint")
        cart.setdefault("pmtiles", "pmpoint" if legacy else "tippecanoe")
    return cart


# transcript column-override key -> the sge_convert flag that names that input column
CSV_COLNAME_FLAGS = {
    "x": "--csv-colname-x",
    "y": "--csv-colname-y",
    "feature": "--csv-colname-feature-name",
    "count": "--csv-colname-count",
}
# Image modality registry: `type` -> its default colorize hex and kind. A single
# (colorized) type's `color` is overridable per image; an `rgb` type (e.g. hne) is a
# multi-channel passthrough (no colorize). Loaded from assets/ so it can be edited
# without touching code; keys beginning with '_' (e.g. "_comment") are ignored.
def load_image_types():
    if not os.path.exists(IMAGE_TYPES_FILE):
        sys.exit(f"ERROR: image type registry not found: {IMAGE_TYPES_FILE}")
    with open(IMAGE_TYPES_FILE) as f:
        return {k: v for k, v in json.load(f).items() if not k.startswith("_")}

IMAGE_TYPES = load_image_types()

# ---------------------------------------------------------------------------
# Merge helpers (the three-layer assembly: profile -> CLI -> JSON)
# ---------------------------------------------------------------------------

def deep_merge(base, override):
    """Recursively merge dicts; non-dict values (incl. lists) are replaced."""
    if not isinstance(base, dict) or not isinstance(override, dict):
        return copy.deepcopy(override)
    out = copy.deepcopy(base)
    for k, v in override.items():
        if k in out and isinstance(out[k], dict) and isinstance(v, dict):
            out[k] = deep_merge(out[k], v)
        else:
            out[k] = copy.deepcopy(v)
    return out


def merge_id_list(base, override):
    """Merge two id-keyed lists: same id -> deep-merge, new id -> append.

    ``override`` may instead be ``{"replace": [...]}`` to discard the base list.
    """
    if isinstance(override, dict):
        if "replace" in override:
            return copy.deepcopy(override["replace"])
        override = override.get("add", [])
    out = copy.deepcopy(base)
    index = {e["id"]: i for i, e in enumerate(out) if "id" in e}
    for e in override:
        eid = e.get("id")
        if eid is not None and eid in index:
            out[index[eid]] = deep_merge(out[index[eid]], e)
        else:
            out.append(copy.deepcopy(e))
            if eid is not None:
                index[eid] = len(out) - 1
    return out


def merge_images(base, override):
    """Images allow same-id fallback entries. An override id replaces every base
    entry sharing that id, then the overrides are appended."""
    if isinstance(override, dict):
        if "replace" in override:
            return copy.deepcopy(override["replace"])
        override = override.get("add", [])
    override_ids = {e["id"] for e in override if "id" in e}
    kept = [e for e in base if e.get("id") not in override_ids]
    return copy.deepcopy(kept) + copy.deepcopy(override)


def load_json(path):
    with open(path) as f:
        return json.load(f)


def load_builtin_profile(platform):
    path = os.path.join(PROFILE_DIR, f"{platform}.json")
    if not os.path.exists(path):
        avail = sorted(os.path.splitext(f)[0] for f in os.listdir(PROFILE_DIR) if f.endswith(".json"))
        sys.exit(f"ERROR: no built-in profile for platform '{platform}'. "
                 f"Available: {', '.join(avail)}. Use one of these with --platform; to change its "
                 f"settings, add --platform-json <file> or --config <file>.")
    return load_json(path)


def first_existing(*paths):
    for p in paths:
        if p and os.path.exists(p):
            return p
    return None


def first_glob(in_dir, pattern, advice="Name the image explicitly with --images/--image to choose another."):
    """First (sorted) path under in_dir matching `pattern`, or None; a plain path matches
    itself. `advice` ends the warning printed when several files match."""
    matches = sorted(glob.glob(os.path.join(in_dir, pattern)))
    if len(matches) > 1:
        print(f"WARNING: '{pattern}' matches {len(matches)} files in {in_dir} "
              f"({', '.join(os.path.relpath(m, in_dir) for m in matches)}); using the first. "
              f"{advice}", file=sys.stderr)
    return matches[0] if matches else None


# ---------------------------------------------------------------------------
# Planning messages. Anything the run was given but does not use is reported on stderr
# (WARNING: / NOTE:), once per cause rather than once per sample or --out-root group.
# ---------------------------------------------------------------------------

# The messages of one run_together call. Kept at module level rather than in the config
# dict, so that what build_config queues is still printed when build_config itself stops
# with an ERROR (run_together flushes on every exit). The `cfg` argument of the helpers
# is unused and kept for the call sites.
_SAID = set()
_SAY_FOR = {}


def reset_messages():
    _SAID.clear()
    _SAY_FOR.clear()


def say_once(cfg, msg):
    """Print a planning message unless this run already printed the same one."""
    if msg not in _SAID:
        _SAID.add(msg)
        print(msg, file=sys.stderr)


def warn_if_no_jq(cfg):
    """The H&E steps read their pixel size from a JSON file with an inlined jq call."""
    if shutil.which("jq") is None and cfg.get("_report_images", True):
        say_once(cfg, "WARNING: jq is not on PATH; the H&E step reads its pixel size with jq and "
                      "will fail. Install jq (apt-get install jq / brew install jq).")


def say_for(cfg, head, item, tail=""):
    """Queue `item` (usually a sample id) under a message that flush_messages prints once,
    as head + the comma-joined items + tail, so one cause is one line however many samples
    it affects."""
    items = _SAY_FOR.setdefault((head, tail), [])
    if item not in items:
        items.append(item)


def flush_messages(cfg=None):
    queued = dict(_SAY_FOR)
    _SAY_FOR.clear()
    for (head, tail), items in queued.items():
        say_once(cfg, f"{head}{', '.join(items)}{tail}")


SHEET_UNSET = {"", "-", ".", "NA"}


def read_sheet(path):
    """Read a wide sample sheet (TSV). Columns are input roles; the values
    '', '-', '.', 'NA' all mean unset."""
    rows, overlong = [], []
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        names = [n.strip() for n in (reader.fieldnames or [])]
        dup = sorted({n for n in names if n and names.count(n) > 1})
        if dup:
            print(f"WARNING: {path}: column(s) {', '.join(dup)} appear more than once in the "
                  f"header; only the last one of each is read.", file=sys.stderr)
        for row in reader:
            if any((v or "").strip() for v in row.get(None) or []):
                overlong.append(str(reader.line_num))
            clean = {}
            for k, v in row.items():
                if k is None:
                    continue
                v = (v or "").strip()
                if v not in SHEET_UNSET:
                    clean[k.strip()] = v
            if clean:
                rows.append(clean)
    if overlong:
        print(f"WARNING: {path}: line(s) {', '.join(overlong[:10])}{', ...' if len(overlong) > 10 else ''} "
              f"have more fields than the {len(names)} header columns; the extra values are "
              f"ignored.", file=sys.stderr)
    return rows


# ---------------------------------------------------------------------------
# FICTURE analysis resolution (the two tier-1 modes)
# ---------------------------------------------------------------------------

# Manifests a FICTURE directory may carry, in the order they are looked for.
#   ficture.multi.params.json  run_together's own fic/ directory (run_ficture2_multi): models
#                              under shared.train_params, paths relative to the directory.
#   ficture.params.json        a single-sample FICTURE directory (the retired run_ficture2):
#                              models under train_params, paths as given to that run.
PROJECT_MANIFESTS = (("ficture.multi.params.json", lambda data: (data.get("shared") or {}).get("train_params")),
                     ("ficture.params.json", lambda data: data.get("train_params")))


def find_projection_manifest(d):
    """(fic_dir, manifest path, train_params list) for one --project-models entry: a
    FICTURE directory, or a run_together output directory holding one as fic/."""
    tried = []
    for fic_dir in (d, os.path.join(d, "fic")):
        for name, models_of in PROJECT_MANIFESTS:
            path = os.path.join(fic_dir, name)
            tried.append(path)
            if os.path.exists(path):
                return fic_dir, path, models_of(load_json(path)) or []
    sys.exit(f"ERROR: --project-models expects a FICTURE directory (the fic/ directory of a "
             f"run_together output, or that output directory itself) containing "
             f"{' or '.join(name for name, _ in PROJECT_MANIFESTS)}; none found for {d} "
             f"(looked for: {', '.join(tried)})")


def resolve_projection_model(fic_dir, tp, manifest):
    """Absolute path of a manifest entry's model file. Anchored on the FICTURE directory:
    ficture.multi.params.json records paths relative to it, while the older
    ficture.params.json records them as given to the run that wrote it (relative to that
    run's working directory, or absolute), so the directory may since have been moved."""
    recorded = tp.get("model_path") or f"{tp['model_id']}.model.tsv"
    candidates = [os.path.join(fic_dir, recorded),                    # relative to the directory (or absolute)
                  os.path.join(fic_dir, os.path.basename(recorded)),  # recorded elsewhere; the file sits in the directory
                  recorded]                                           # as recorded, from the current directory
    for path in candidates:
        if os.path.isfile(path):
            return os.path.abspath(path)
    sys.exit(f"ERROR: --project-models: model file of '{tp['model_id']}' not found (listed as "
             f"{recorded!r} in {manifest}; looked for: {', '.join(dict.fromkeys(candidates))})")


def build_projection_analyses(project_dirs, width):
    """Projection-only mode: read the manifest of each existing FICTURE directory and
    reuse every trained model it lists as a projection analysis."""
    analyses, seen = [], {}
    for d in [x for x in project_dirs.split(",") if x]:
        fic_dir, manifest, train_params = find_projection_manifest(d)
        for tp in train_params:
            if tp["model_id"] in seen:
                sys.exit(f"ERROR: --project-models: model id '{tp['model_id']}' is listed in both "
                         f"{seen[tp['model_id']]} and {manifest}. Each model is projected into "
                         f"<out>/fic/<model id>.*, so the ids must differ.")
            seen[tp["model_id"]] = manifest
            analyses.append({
                "id": tp["model_id"],
                "mode": "project",
                "model": resolve_projection_model(fic_dir, tp, manifest),
                "width": str(width) if width else str(tp.get("train_width")),
                "n_factor": tp.get("n_factor"),
            })
    if not analyses:
        sys.exit(f"ERROR: --project-models found no models in the manifest(s) of {project_dirs}.")
    return analyses


def resolved_models(analyses):
    """Return (list of {model_id, n_factor, width}, default_model_id).

    A de-novo entry with widths W and factors F expands to model ids t{w}_f{f} (or its
    `model_id`, for an entry training a single model); a projection entry contributes its own id. `width` is the hexagon width (um) the
    model's pixels are decoded at.
    """
    models = []
    for a in analyses:
        if a.get("mode") == "prepare":
            continue           # tiling only (--no-ficture): no models exist
        if a.get("mode") == "project":
            models.append({"model_id": a["id"], "n_factor": int(a.get("n_factor") or 0),
                           "width": str(a["width"]).split(",")[0]})
        else:
            widths = str(a["width"]).split(",")
            factors = str(a["n_factor"]).split(",")
            for w in widths:
                for nf in factors:
                    models.append({"model_id": a.get("model_id") or f"t{w}_f{nf}", "n_factor": int(nf), "width": w})
    default = max(models, key=lambda m: m["n_factor"])["model_id"] if models else None
    return models, default


# How a model trained with cooc_init pairs nearby molecules (`cooc_graph`), as accepted by
# run_ficture2_multi --cooc-graph; "pixel" also needs `cooc_pixel_size`.
COOC_GRAPHS = ("delaunay", "knn", "pixel")


def cooc_init_choice(value, where):
    """Normalize a `cooc_init` value to True (all models), False (none), or a list of model
    ids. Accepted: true/false, "all", and model ids as a list or a comma-separated string."""
    if value is None or isinstance(value, bool):
        return bool(value)
    ids = value.split(",") if isinstance(value, str) else value
    if not isinstance(ids, list) or not all(isinstance(i, str) for i in ids):
        sys.exit(f"ERROR: cooc_init ({where}) must be true, false, or model ids such as "
                 f"[\"t12_f24\", \"t12_f48\"]; got {value!r}.")
    ids = [i.strip() for i in ids if i.strip()]
    return True if ids == ["all"] else ids


def resolve_cooc_init(analyses, run_wide, from_cli):
    """Decide which models start their LDA training from punkst cooc-init, and set each
    training entry's `cooc_init` to its list of them.

    `run_wide` is ficture_defaults.cooc_init (or --cooc-init, `from_cli`), which covers the
    models of every training entry; a `cooc_init` of an entry's own replaces it there. A
    model id that names nothing is an error, as the model meant would silently get a random
    start. So is a model id trained by two entries: they would overwrite each other."""
    where = "--cooc-init" if from_cli else "ficture_defaults"
    run_wide = cooc_init_choice(run_wide, where)
    trained = {}    # model id -> entry id
    for a in analyses:
        eid = a.get("id", "?")
        if a.get("mode", "train") != "train":
            if a.get("cooc_init"):
                sys.exit(f"ERROR: ficture entry '{eid}' sets cooc_init, but it trains no model "
                         f"(mode '{a['mode']}'); cooc_init is the starting point of a training.")
            continue
        if a.get("model_id") is not None:
            a["model_id"] = str(a["model_id"])
        ids = [m["model_id"] for m in resolved_models([a])[0]]
        if a.get("model_id") and not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", a["model_id"]):
            sys.exit(f"ERROR: model_id {a['model_id']!r} of ficture entry '{eid}' may hold letters, "
                     f"digits, '_', '-' and '.' only.")
        if a.get("model_id") and len(ids) > 1:
            sys.exit(f"ERROR: ficture entry '{eid}' sets model_id '{a['model_id']}' but trains "
                     f"{len(ids)} models; model_id needs a single width and n_factor.")
        own = "cooc_init" in a
        choice = cooc_init_choice(a["cooc_init"], f"ficture entry '{eid}'") if own else run_wide
        if own and isinstance(choice, list) and set(choice) - set(ids):
            sys.exit(f"ERROR: cooc_init of ficture entry '{eid}' names "
                     f"{', '.join(i for i in choice if i not in ids)}, which it does not train. "
                     f"Its models: {', '.join(ids)}.")
        a["cooc_init"] = [i for i in ids if choice is True or (choice and i in choice)]
        for i in ids:
            if i in trained and any(e["cooc_init"] or e.get("model_id") for e in (a, trained[i])):
                sys.exit(f"ERROR: ficture entries '{trained[i].get('id', '?')}' and '{eid}' both train a "
                         f"model named {i}, so one would overwrite the other. Give one of them its own "
                         f"\"model_id\" (with a single width and n_factor), for example to compare a "
                         f"cooc_init model with a random start.")
            trained.setdefault(i, a)
        if a["cooc_init"]:
            graph, size = a.get("cooc_graph"), a.get("cooc_pixel_size")
            if graph is not None and graph not in COOC_GRAPHS:
                sys.exit(f"ERROR: cooc_graph of ficture entry '{eid}' must be one of "
                         f"{', '.join(COOC_GRAPHS)}; got {graph!r}.")
            if graph == "pixel" and (isinstance(size, bool) or not isinstance(size, (int, float)) or size <= 0):
                sys.exit(f"ERROR: cooc_graph \"pixel\" (ficture entry '{eid}') needs cooc_pixel_size, the "
                         f"pixel side length in um (a positive number); got {size!r}.")
    if run_wide and not trained:
        msg = "sets the starting point of models trained from scratch, and this run trains none"
        if from_cli:
            sys.exit(f"ERROR: --cooc-init {msg}.")
        print(f"WARNING: ficture_defaults.cooc_init {msg}; not used.", file=sys.stderr)
    elif isinstance(run_wide, list) and set(run_wide) - set(trained):
        sys.exit(f"ERROR: cooc_init ({where}) names {', '.join(i for i in run_wide if i not in trained)}, "
                 f"which this run does not train. Its models: {', '.join(trained)}.")


# ---------------------------------------------------------------------------
# Configuration assembly
# ---------------------------------------------------------------------------

def _consumable_roles(ingest, cell_analyses):
    """Roles this platform can consume, given its ingest method and cell analyses. A
    sample role outside this set is read by no code path on this platform, so it is inert.

    Deliberately a question of platform *capability*, not of one run: `cell_analyses` here
    is the platform's (profile + config) declared set, NOT the run-mode-mutated one, so a
    --no-ficture / prepare-only run (which skips cells) does not make its cell roles look
    invalid. Verified against every role consumption site to be exact for a normal run
    (never under-reports), which is what lets the caller treat a miss as a hard error."""
    method = ingest.get("method")
    roles = {"transcript"}                                  # always the pixel transcript
    roles |= set(ingest.get("input_roles", {}).values())   # e.g. illumina mex -> --in-mex
    if method == "stereoseq":
        roles |= {"gef", "cellbin_gef", "cell_tsv"}         # SAW ingest + its cellbin cells
    if ingest.get("assign_cell_id"):
        roles.add("boundaries")                             # tsv-add-cell-id
    if method != "stereoseq" and method not in REFORMAT_METHODS:
        roles.add("cellxgene")                              # cellxgene -> mex on the generic path
    for ca in cell_analyses:
        roles |= set(ca.get("uses", [])) | set(ca.get("any_uses", [])) | set(ca.get("optional_uses", []))
        if ca.get("generic_cell"):
            roles.add("mex")
    return roles & set(ROLE_KEYS)


def build_config(args):
    cfg = load_json(args.config) if args.config else {}

    # Reject unrecognized top-level config keys: they are otherwise silently dropped,
    # so a misplaced key (e.g. a top-level "csv_colnames" that belongs under "ingest")
    # looks applied but has no effect. --allow-unknown-config-keys downgrades this to
    # the old ignore-and-continue behavior.
    unknown = [k for k in cfg if k not in KNOWN_CONFIG_KEYS]
    if unknown and not args.allow_unknown_config_keys:
        sys.exit(f"ERROR: unrecognized top-level key(s) in --config: {', '.join(sorted(unknown))}. "
                 f"Recognized keys: {', '.join(sorted(KNOWN_CONFIG_KEYS))}. "
                 f"(Per-file column overrides like 'csv_colnames' go under 'ingest'.) "
                 f"Pass --allow-unknown-config-keys to ignore unknown keys instead of failing.")

    if cfg.get("publish"):
        print("WARNING: the 'publish' block of --config is not read; publishing is driven by the "
              "command line (--anno, --anno-deep, --s3-upload, --collection, ...).", file=sys.stderr)
    for role, spec in (cfg.get("roles") or {}).items():
        if role not in ROLE_KEYS:
            print(f"WARNING: --config 'roles' has an entry for '{role}', which is not a role and is "
                  f"ignored. Roles: {', '.join(ROLE_KEYS)}.", file=sys.stderr)
            continue
        bad = sorted(k for k in (spec if isinstance(spec, dict) else {}) if k not in KNOWN_ROLE_SPEC_KEYS)
        if bad:
            print(f"WARNING: --config 'roles.{role}' has key(s) {', '.join(bad)}, which are not read. "
                  f"Recognized keys: {', '.join(sorted(KNOWN_ROLE_SPEC_KEYS))}.", file=sys.stderr)

    # Reject unknown keys one level down, in the same spirit: a misspelled key inside a
    # sample entry or a closed-schema block is deep_merged in and then never read, so it
    # looks applied but silently does nothing.
    if not args.allow_unknown_config_keys:
        for block, allowed in KNOWN_SUBKEYS.items():
            bad = [k for k in (cfg.get(block) or {}) if k not in allowed]
            if bad:
                sys.exit(f"ERROR: unrecognized key(s) in --config '{block}': {', '.join(sorted(bad))}. "
                         f"Recognized keys: {', '.join(sorted(allowed))}. "
                         f"Pass --allow-unknown-config-keys to ignore unknown keys instead of failing.")
        for i, samp in enumerate(cfg.get("samples") or []):
            if not isinstance(samp, dict):
                sys.exit(f"ERROR: --config 'samples[{i}]' must be an object, got {type(samp).__name__}.")
            bad = [k for k in samp if k not in KNOWN_SAMPLE_KEYS]
            if bad:
                sid = samp.get("id", f"index {i}")
                sys.exit(f"ERROR: unrecognized key(s) in --config sample '{sid}': {', '.join(sorted(bad))}. "
                         f"Recognized keys: {', '.join(sorted(KNOWN_SAMPLE_KEYS))}. "
                         f"Pass --allow-unknown-config-keys to ignore unknown keys instead of failing.")

    platform = args.platform or cfg.get("platform")
    if not platform:
        sys.exit("ERROR: --platform (or a 'platform' field in --config) is required.")

    # Layer 0: profile
    prof = load_builtin_profile(platform)
    if args.platform_json:
        pj = load_json(args.platform_json)
        # resolve the legacy use_pmpoint within this layer too, so it still overrides
        # the built-in profile's `pmtiles`
        legacy_pmtiles_backend(prof.get("cartload"))
        legacy_pmtiles_backend(pj.get("cartload"))
        prof = deep_merge(prof, pj)
    prof["platform"] = platform
    prof.setdefault("ficture_defaults", {})
    prof.setdefault("cell_defaults", {})
    prof.setdefault("ficture", [])
    prof.setdefault("cell_analyses", [])
    prof.setdefault("images", [])
    prof.setdefault("roles", {})
    # The platform's structural cell analyses, captured before Layer 1 can wipe them
    # (--no-ficture). Used only for the inert-role capability check, so a prepare-only run
    # does not make otherwise-valid cell roles look invalid. The actual run still uses the
    # (possibly cleared) prof["cell_analyses"].
    _profile_cell_analyses = list(prof["cell_analyses"])

    # The cell analyses this run's --config names (id -> entry): the ones somebody asked
    # for, as opposed to the platform profile's own, when reporting one that does not run.
    user_cas = cfg.get("cell_analyses") or []
    if isinstance(user_cas, dict):
        user_cas = user_cas.get("replace", user_cas.get("add", []))
    user_cas = {ca["id"]: ca for ca in user_cas if isinstance(ca, dict) and "id" in ca}
    prof["_user_cell_analyses"] = user_cas
    list_flags = [flag for flag, val in (("--list-cluster", args.list_cluster), ("--list-xy", args.list_xy),
                                         ("--list-boundaries", args.list_boundaries),
                                         ("--list-mex", args.list_mex), ("--list-cell-tsv", args.list_cell_tsv))
                  if val] + (["'cell_lists' of --config"] if cfg.get("cell_lists") else [])

    # Layer 1: tier-1 CLI selects the base FICTURE mode
    cli_train = None
    if args.no_ficture:
        if args.project_models or args.n_factor:
            sys.exit("ERROR: --no-ficture runs no factor analysis, so it cannot be combined "
                     "with --project-models or --n-factor.")
        if "ficture" in cfg:
            sys.exit("ERROR: --no-ficture runs no factor analysis, but --config has a 'ficture' "
                     "block, which asks for one. Drop one of the two.")
        unused = ([f"cell analysis {', '.join(repr(c) for c in user_cas)} of --config"] if user_cas else []) + list_flags
        if unused:
            print(f"WARNING: --no-ficture fits no model, and a cell analysis decodes against one, so "
                  f"no cell analysis runs: {', '.join(unused)} not used.", file=sys.stderr)
        # Only the tiling step runs. A width is still needed: prepare builds the hexagon
        # files alongside the tiles, so a later full FICTURE run in the same directory
        # resumes from them instead of re-tiling.
        width = args.width or next((str(a["width"]) for a in prof["ficture"] if a.get("width")), "12")
        prof["ficture"] = [{"id": "prepare", "mode": "prepare", "width": width}]
        prof["cell_analyses"] = []
    elif args.project_models:
        if args.n_factor:
            sys.exit("ERROR: --n-factor sets the factor counts of a de-novo model, but "
                     "--project-models reuses existing models, each with its own. Drop one of the two.")
        prof["ficture"] = build_projection_analyses(args.project_models, args.width)
    elif args.n_factor or args.width:
        # override the (single) de-novo entry, or create one
        train = next((a for a in prof["ficture"] if a.get("mode", "train") == "train"), None)
        if train is None:
            train = {"id": "denovo", "mode": "train"}
            prof["ficture"].append(train)
        if args.width:
            train["width"] = args.width
        if args.n_factor:
            train["n_factor"] = args.n_factor
        cli_train = train

    # Layer 2: tier-2 JSON augments (lists append/override-by-id by default)
    for k in ("exclude_feature_regex", "include_feature_list", "exclude_feature_list",
              "ingest_include_feature_regex", "ingest_exclude_feature_regex",
              "ingest_include_feature_list", "ingest_exclude_feature_list",
              "ingest", "roles", "cartload", "ficture_defaults", "cell_defaults",
              "squares", "cell_import", "hne", "image_transform", "image_defaults",
              "publish", "resources", "segment_10x", "tile_size", "tile_buffer",
              "min_ct_per_feature_prepare"):
        if k in cfg:
            if k == "ingest" and isinstance(cfg[k], dict) and "extra_flags" in cfg[k]:
                # deep_merge replaces lists, so the config's list drops the profile's flags.
                user_flags = cfg[k]["extra_flags"] or []
                dropped = [f for f in (prof.get("ingest") or {}).get("extra_flags", [])
                           if f not in user_flags]
                if dropped:
                    print(f"WARNING: --config ingest.extra_flags replaces the platform profile's "
                          f"list, so these profile flags are no longer passed: {', '.join(dropped)}. "
                          f"Repeat any you still want in your list.", file=sys.stderr)
            if k == "cartload" and isinstance(cfg[k], dict):
                # resolve the legacy use_pmpoint within each layer, so a config's
                # use_pmpoint still overrides the profile's `pmtiles`
                legacy_pmtiles_backend(prof.get(k))
                cfg[k] = legacy_pmtiles_backend(dict(cfg[k]))
            prof[k] = deep_merge(prof.get(k), cfg[k]) if isinstance(cfg[k], dict) else cfg[k]
    if "ficture" in cfg:
        prof["ficture"] = merge_id_list(prof["ficture"], cfg["ficture"])
        # The config is merged over the entry --width / --n-factor were written into.
        if cli_train is not None:
            now = next((a for a in prof["ficture"] if a.get("id") == cli_train.get("id")), {})
            for flag, key, val in (("--width", "width", args.width), ("--n-factor", "n_factor", args.n_factor)):
                if val and str(now.get(key)) != str(val):
                    print(f"WARNING: {flag} {val} is not used: the 'ficture' block of --config "
                          + (f"sets {key} {now[key]} on the same entry ('{now['id']}')." if now.get(key) else
                             f"replaces the entry ('{cli_train.get('id')}') it applies to.")
                          + f" Set {key} in the config instead.", file=sys.stderr)
    if "cell_analyses" in cfg:
        prof["cell_analyses"] = merge_id_list(prof["cell_analyses"], cfg["cell_analyses"])
    if "images" in cfg:
        prof["images"] = merge_images(prof["images"], cfg["images"])

    ing_cfg = prof.get("ingest") or {}
    # sge_convert takes a fixed set of --platform values; a misspelled one would otherwise
    # pass the dry run and fail only when the ingest step runs.
    if ing_cfg.get("method", "sge_convert") in ("sge_convert", "stereoseq"):
        sge_plat = ing_cfg.get("sge_platform", platform)
        if sge_plat not in SGE_CONVERT_PLATFORMS:
            sys.exit(f"ERROR: ingest.sge_platform '{sge_plat}' is not a sge_convert platform; "
                     f"choose one of: {', '.join(SGE_CONVERT_PLATFORMS)}.")
    # A reformat output that is written only from an optional input: nulling that input in
    # --config (e.g. CosMx "--meta": null) means the file is never written, so the role it
    # would fill must not be planned either.
    for role, flag in REFORMAT_PRODUCES_FROM_INPUT.get(ing_cfg.get("method"), {}).items():
        if flag in ing_cfg.get("inputs", {}) and not ing_cfg["inputs"][flag]:
            ing_cfg.get("produces", {}).pop(role, None)

    # A `metadata` table belongs to one analysis; in cell_defaults it would be applied to
    # every analysis of the run.
    bad = [k for k in CELL_METADATA_KEYS if k in prof["cell_defaults"]]
    if bad:
        sys.exit(f"ERROR: 'cell_defaults' cannot carry {', '.join(bad)}: a per-cell metadata "
                 f"table is set on a single cell_analyses entry.")
    # An entry that only names a `metadata` table is a separate factor over the same cells
    # as the platform's own analysis, so it takes that analysis's input wiring.
    base_ca = next((ca for ca in _profile_cell_analyses if not ca.get("multi_import")), None)
    for ca in prof["cell_analyses"]:
        if ca.get("metadata") and base_ca and not any(k in ca for k in CELL_METADATA_INHERITED_KEYS):
            ca.update({k: copy.deepcopy(base_ca[k]) for k in CELL_METADATA_INHERITED_KEYS if k in base_ca})

    # `role_from` / `alias_from` name outputs of a reformat ingest (ingest.produces keys); a
    # misspelled one would otherwise just make the analysis look like it lacks its input.
    produced = set(prof.get("ingest", {}).get("produces", {}))
    for ca in prof["cell_analyses"]:
        refs = [(f"role_from.{role}", key) for role, key in (ca.get("role_from") or {}).items()]
        if ca.get("alias_from"):
            refs.append(("alias_from", ca["alias_from"]))
        for field, key in refs:
            if key not in produced:
                sys.exit(f"ERROR: cell analysis '{ca.get('id')}': {field} names '{key}', which is not "
                         f"an output of this platform's ingest (ingest.produces: "
                         f"{', '.join(sorted(produced)) or 'none'}).")
        bad = [r for r in (ca.get("role_from") or {}) if r not in ROLE_KEYS]
        if bad:
            sys.exit(f"ERROR: cell analysis '{ca.get('id')}': role_from maps unknown role(s) "
                     f"{', '.join(bad)}; roles are {', '.join(ROLE_KEYS)}.")

    # Reject explicit sample roles the platform can never consume (e.g. cell_tsv on
    # 10x_xenium): the value resolves but no ingest step or cell analysis on this platform
    # reads it, so it silently has no effect — almost always a wrong --platform, a copy-paste
    # leftover, or a typo. Judged by platform *capability* (profile + config cell analyses,
    # not the run-mode-mutated set) so a --no-ficture / prepare-only run does not fail on
    # cell roles it merely skips. Checks explicit JSON `samples` keys only (auto-detected
    # roles are not second-guessed). Same --allow-unknown-config-keys escape hatch.
    cap_cas = (merge_id_list(_profile_cell_analyses, cfg["cell_analyses"])
               if "cell_analyses" in cfg else _profile_cell_analyses)
    consumable = _consumable_roles(prof.get("ingest", {}), cap_cas)
    role_of = {**{r: r for r in ROLE_KEYS}, **ROLE_ALIASES}
    if not args.allow_unknown_config_keys:
        for samp in (cfg.get("samples") or []):
            inert = sorted({role_of[k] for k in samp
                            if k in role_of and role_of[k] not in consumable})
            if inert:
                sys.exit(f"ERROR: sample '{samp.get('id', '?')}' provides role(s) "
                         f"{', '.join(inert)} that platform '{platform}' cannot consume; they "
                         f"would have no effect (wrong --platform, or a leftover/misplaced role?). "
                         f"Recognized roles for this platform: {', '.join(sorted(consumable))}. "
                         f"Pass --allow-unknown-config-keys to ignore instead of failing.")

    # --- resolve common decode defaults (CLI > config/profile > hardcoded) ---
    # Feature filters. These apply to the factor analyses only (pixel FICTURE and the
    # cell-based analysis): ingest keeps every gene, so the transcript TSV, the feature
    # list and the packaged tiles stay complete regardless of what is filtered here.
    # Passing an empty string turns the default off without substituting anything.
    if args.exclude_feature_regex is not None:
        prof["exclude_feature_regex"] = args.exclude_feature_regex
    elif "exclude_feature_regex" not in prof:
        prof["exclude_feature_regex"] = DEFAULT_EXCLUDE_REGEX
    # Ingest-level filters are a separate, independent knob: they drop features from the
    # transcript TSV itself (the "very first process"), so a feature removed here is gone
    # from every later stage, packaging included.
    # Which of them this run actually asked for (rather than inherited from the default),
    # so that "these had no effect" is reported only for a filter someone chose. Recorded
    # here because `cfg` is merged into `prof` and the two become indistinguishable after.
    prof["_ingest_filters_explicit"] = [
        f"--{k.replace('_', '-')}"
        for k in ("ingest_include_feature_list", "ingest_exclude_feature_list",
                  "ingest_include_feature_regex", "ingest_exclude_feature_regex")
        if getattr(args, k) is not None or k in cfg]
    if args.ingest_exclude_feature_regex is not None:
        prof["ingest_exclude_feature_regex"] = args.ingest_exclude_feature_regex
    elif "ingest_exclude_feature_regex" not in prof:
        prof["ingest_exclude_feature_regex"] = DEFAULT_INGEST_EXCLUDE_REGEX
    if args.ingest_include_feature_regex is not None:
        prof["ingest_include_feature_regex"] = args.ingest_include_feature_regex
    for key, val in (("include_feature_list", args.include_feature_list),
                     ("exclude_feature_list", args.exclude_feature_list),
                     ("ingest_include_feature_list", args.ingest_include_feature_list),
                     ("ingest_exclude_feature_list", args.ingest_exclude_feature_list)):
        if val is not None:
            prof[key] = val
        if prof.get(key):
            path = os.path.abspath(os.path.expanduser(prof[key]))
            if not os.path.exists(path):
                sys.exit(f"ERROR: file not found: {prof[key]} (--{key.replace('_', '-')})")
            prof[key] = path
    # Ingest-time coordinate jitter, in um: each transcript's X and Y independently get a
    # uniform random offset in [-jitter, +jitter] as the transcript TSV is written. It is for
    # coarse-resolution platforms whose molecules all land on the same lattice points (e.g.
    # Visium HD's 2um bins): without it every transcript in a bin shares one coordinate, and
    # hexagon/pixel-level analysis and rendering see a grid rather than a distribution. Like
    # the ingest filters this changes the data itself, so every later stage sees the jittered
    # coordinates. A CLI flag wins over `ingest.jitter_xy` from the profile/config.
    if args.jitter_xy is not None:
        prof.setdefault("ingest", {})["jitter_xy"] = args.jitter_xy
    jitter = prof.get("ingest", {}).get("jitter_xy")
    if jitter is not None:
        try:
            jitter = float(jitter)
        except (TypeError, ValueError):
            sys.exit(f"ERROR: 'ingest.jitter_xy' (--jitter-xy) must be a number, got {jitter!r}.")
        if jitter < 0:
            sys.exit(f"ERROR: --jitter-xy is a half-width in um and must be >= 0 (got {jitter}).")
        prof["ingest"]["jitter_xy"] = jitter
    # Only the sge_convert ingest path can apply jitter. The CosMx/Atera reformats write their
    # transcript TSV themselves and have no jitter option, so asking for it there is an error
    # rather than a flag that is silently dropped.
    ingest_method = prof.get("ingest", {}).get("method", "sge_convert")
    if ingest_method == "reformat_atera" and importlib.util.find_spec("zarr") is None:
        print("WARNING: the 10x_atera ingest needs zarr>=3 (Python >= 3.11), which is not installed "
              "here; install it with pip install 'cartloader[atera]' before running.", file=sys.stderr)
    if jitter and ingest_method in REFORMAT_METHODS:
        sys.exit(f"ERROR: --jitter-xy is not supported on platform '{platform}': its ingest "
                 f"('{ingest_method}') writes the transcript TSV without going through "
                 f"sge_convert. Drop the flag, or jitter the transcript yourself and supply it "
                 f"with --in-transcript.")
    # Stereo-seq ingests bin1 through sge_convert (so jitter applies) but writes its cell-bin
    # TSV with convert_stereoseq_cellbin, which has no jitter option.
    if jitter and ingest_method == "stereoseq":
        print("WARNING: --jitter-xy applies to the Stereo-seq bin1 pixel transcript only. The "
              "cell-bin TSV (the cell_tsv role) is written by convert_stereoseq_cellbin, which "
              "has no jitter option, so its coordinates stay on the original grid.",
              file=sys.stderr)
    # An explicit jitter, like an explicit ingest filter, silently does nothing for a sample
    # that supplies an already-ingested transcript; report it there alongside the filters.
    if jitter:
        prof["_ingest_filters_explicit"].append("--jitter-xy")
    # Coordinate units per um in the raw input, i.e. how many input units make one micron
    # (1000 for nanometer coordinates, 1 for microns, 2 for Stereo-seq's 500nm bins). Left
    # unset, each platform's sge_convert preset decides -- including Illumina, which reads
    # its barcode file to tell nanometer barcodes ("SBC:433503:2393851") from micron ones
    # ("SBC:686.951:4668.15"). A CLI flag wins over `ingest.units_per_um`.
    if args.units_per_um is not None:
        prof.setdefault("ingest", {})["units_per_um"] = args.units_per_um
    units_per_um = prof.get("ingest", {}).get("units_per_um")
    if units_per_um is not None:
        try:
            units_per_um = float(units_per_um)
        except (TypeError, ValueError):
            sys.exit(f"ERROR: 'ingest.units_per_um' (--units-per-um) must be a number, got "
                     f"{units_per_um!r}.")
        if units_per_um <= 0:
            sys.exit(f"ERROR: --units-per-um is input units per micron and must be > 0 (got "
                     f"{units_per_um}).")
        prof["ingest"]["units_per_um"] = units_per_um
        # Same story as jitter: only the sge_convert ingest path takes a coordinate scale.
        if ingest_method in REFORMAT_METHODS:
            sys.exit(f"ERROR: --units-per-um is not supported on platform '{platform}': its "
                     f"ingest ('{ingest_method}') writes the transcript TSV without going "
                     f"through sge_convert. Drop the flag, or rescale the transcript yourself "
                     f"and supply it with --in-transcript.")
        # Only a value this run chose is worth reporting as "had no effect" on a
        # pre-ingested sample; a profile's own default (e.g. Stereo-seq's 2) is not.
        if args.units_per_um is not None or "units_per_um" in cfg.get("ingest", {}):
            prof["_ingest_filters_explicit"].append("--units-per-um")
            # A profile extra flag (Seq-Scope's "--units-per-um 1000") is appended after
            # this value and argparse keeps the last one, so drop it in favour of the
            # explicit value.
            kept, flags = [], list(prof["ingest"].get("extra_flags", []))
            while flags:
                f = flags.pop(0)
                if f == "--units-per-um":
                    if flags:
                        flags.pop(0)      # its value, given as a separate entry
                    continue
                if str(f).startswith("--units-per-um ") or str(f).startswith("--units-per-um="):
                    continue
                kept.append(f)
            if "extra_flags" in prof["ingest"]:
                prof["ingest"]["extra_flags"] = kept
    # min count per unit hexagon / per unit trained (both apply to the pixel FICTURE analyses)
    fd = prof.setdefault("ficture_defaults", {})
    if args.min_ct_per_unit_hexagon is not None:
        fd["min_ct_per_unit_hexagon"] = args.min_ct_per_unit_hexagon
    elif "min_ct_per_unit_hexagon" not in fd:
        fd["min_ct_per_unit_hexagon"] = DEFAULT_MIN_CT_PER_UNIT_HEXAGON
    if args.min_ct_per_unit_train is not None:
        fd["min_ct_per_unit_train"] = args.min_ct_per_unit_train
    if args.min_ct_per_feature_hexagon is not None:
        fd["min_ct_per_feature_hexagon"] = args.min_ct_per_feature_hexagon
    # which models start from punkst cooc-init; kept out of ficture_defaults so that an
    # entry's own cooc_init can be told from the run-wide one (see resolve_cooc_init)
    cooc_run_wide = fd.pop("cooc_init", None)
    if args.cooc_init is not None:
        cooc_run_wide = args.cooc_init
    # per-cell count thresholds (applied by the cell analyses after feature filtering)
    cd = prof.setdefault("cell_defaults", {})
    if args.min_ct_per_unit_cell is not None:
        cd["min_ct_per_unit_cell"] = args.min_ct_per_unit_cell
    if args.min_ct_per_feature_cell_sample is not None:
        cd["min_ct_per_feature_cell_sample"] = args.min_ct_per_feature_cell_sample
    # single-molecule: default ON for pixel FICTURE, OFF for cell decode;
    # --always/--never force the same value for both.
    if args.always_single_molecule and args.never_single_molecule:
        sys.exit("ERROR: --always-single-molecule and --never-single-molecule are mutually exclusive.")
    if args.always_single_molecule:
        prof["_sm_pixel"], prof["_sm_cells"] = True, True
    elif args.never_single_molecule:
        prof["_sm_pixel"], prof["_sm_cells"] = False, False
    else:
        prof["_sm_pixel"], prof["_sm_cells"] = True, False
    fd.pop("single_molecule", None)   # now controlled by _sm_pixel/_sm_cells

    # Packaging knobs: a CLI flag wins over the profile's `cartload` block.
    if args.bin_count is not None:
        prof.setdefault("cartload", {})["bin_count"] = args.bin_count
    cart = legacy_pmtiles_backend(prof.setdefault("cartload", {}))
    # Per-tile limits of the molecule (point) PMTiles; unset leaves run_cartload2's defaults.
    for key in POINT_TILE_LIMITS:
        if getattr(args, key) is not None:
            cart[key] = getattr(args, key)
        val = cart.get(key)
        if val is not None and (isinstance(val, bool) or not isinstance(val, int) or val <= 0):
            sys.exit(f"ERROR: cartload.{key} (--{key.replace('_', '-')}) must be a positive "
                     f"integer; got {val!r}.")
    cli_backends = [b for b, on in (("pmpoint", args.pmtiles_pmpoint),
                                    ("tippecanoe", args.pmtiles_tippecanoe),
                                    ("ficture2", args.pmtiles_ficture2)) if on]
    if len(cli_backends) > 1:
        sys.exit("ERROR: --pmtiles-pmpoint, --pmtiles-tippecanoe and --pmtiles-ficture2 "
                 "are mutually exclusive.")
    if cli_backends:
        cart["pmtiles"] = cli_backends[0]
    cart.setdefault("pmtiles", DEFAULT_PMTILES_BACKEND)
    if not isinstance(cart["pmtiles"], str) or cart["pmtiles"] not in PMTILES_BACKENDS:
        sys.exit(f"ERROR: cartload.pmtiles must be one of {', '.join(PMTILES_BACKENDS)}; "
                 f"got {cart['pmtiles']!r}.")
    if args.tile_format is not None:
        cart["tile_format"] = args.tile_format
    fmt = cart.setdefault("tile_format", DEFAULT_TILE_FORMAT)
    if not isinstance(fmt, str) or fmt.upper() not in TILE_FORMATS:
        sys.exit(f"ERROR: cartload.tile_format must be one of {', '.join(TILE_FORMATS)}; got {fmt!r}.")
    cart["tile_format"] = fmt.upper()
    if args.bin_pmtiles_from_joined:
        cart["bin_pmtiles_from_joined"] = True
    if not isinstance(cart.setdefault("bin_pmtiles_from_joined", False), bool):
        sys.exit(f"ERROR: cartload.bin_pmtiles_from_joined must be true or false; "
                 f"got {cart['bin_pmtiles_from_joined']!r}.")
    # Maximum zoom of the molecule PMTiles: the level holding every molecule. Only the
    # ficture2 backend takes it (punkst tile-op --pmtiles-zoom, which accepts up to 31).
    if args.point_max_zoom is not None:
        cart["point_max_zoom"] = args.point_max_zoom
    pmz = cart.get("point_max_zoom")
    if pmz is not None:
        if isinstance(pmz, bool) or not isinstance(pmz, int) or not 1 <= pmz <= 31:
            sys.exit(f"ERROR: cartload.point_max_zoom (--point-max-zoom) must be an integer "
                     f"from 1 to 31; got {pmz!r}.")
        if cart["pmtiles"] != "ficture2":
            sys.exit("ERROR: cartload.point_max_zoom (--point-max-zoom) applies only to the "
                     "ficture2 backend (cartload.pmtiles / --pmtiles-ficture2); "
                     f"the backend is {cart['pmtiles']!r}.")
    if cart["tile_format"] == "MLT" and cart["pmtiles"] == "tippecanoe":
        sys.exit("ERROR: tile format MLT is not available with the tippecanoe backend "
                 "(cartload.pmtiles); use pmpoint or ficture2.")

    # Packaging without any factor analysis (tiling only; see cmd_ficture_analysis).
    prof["_no_ficture"] = args.no_ficture

    # 10x MEX export of the hexagon files (run_ficture2_multi --segment-10x). A top-level
    # key rather than a per-analysis one so it survives --no-ficture, which rebuilds the
    # ficture list; it applies to every analysis (targets are per width, and idempotent).
    # Normalized to None (off) or {"widths": "12,24" | None} (on; None = each analysis'
    # own --width). Config: `"segment_10x": true` or `{"widths": "..."}`; CLI wins.
    s10 = prof.get("segment_10x")
    if isinstance(s10, bool) or s10 is None:
        s10 = {} if s10 else None
    elif isinstance(s10, dict):
        bad = [k for k in s10 if k != "widths"]
        if bad and not args.allow_unknown_config_keys:
            sys.exit(f"ERROR: unrecognized key(s) in 'segment_10x': {', '.join(sorted(bad))}. "
                     f"Recognized keys: widths. Pass --allow-unknown-config-keys to ignore "
                     f"unknown keys instead of failing.")
        s10 = {"widths": str(s10["widths"])} if s10.get("widths") is not None else {}
    else:
        sys.exit("ERROR: 'segment_10x' must be true/false or an object like {\"widths\": \"12,24\"}.")
    if args.segment_10x:
        s10 = s10 if s10 is not None else {}
    if args.segment_width_10x is not None:
        if s10 is None:
            sys.exit("ERROR: --segment-width-10x requires --segment-10x (or 'segment_10x' in the config).")
        s10["widths"] = args.segment_width_10x
    prof["_segment_10x"] = s10

    # --min-ct-per-feature-prepare (else the config's min_ct_per_feature_prepare, else
    # run_ficture2_multi's default of 1). Run-wide: every analysis shares the hexagon files
    # it shapes, so a per-analysis value would rebuild them between analyses.
    if args.min_ct_per_feature_prepare is not None:
        prof["min_ct_per_feature_prepare"] = args.min_ct_per_feature_prepare
    mcp = prof.get("min_ct_per_feature_prepare")
    if mcp is not None and (isinstance(mcp, bool) or not isinstance(mcp, int) or mcp < 0):
        sys.exit(f"ERROR: min_ct_per_feature_prepare must be a non-negative integer (got {mcp!r}).")

    # FICTURE tiling: --tile-size / --tile-buffer (else the config's tile_size / tile_buffer,
    # else run_ficture2_multi's tile_buffer default of 1000 lines; an unset tile_size is
    # chosen from the widths at the end of build_config). Run-wide, since
    # multisample-prepare tiles each output directory once for every analysis.
    for key in ("tile_size", "tile_buffer"):
        val = getattr(args, key)
        if val is None:
            val = prof.get(key)
        if val is not None:
            try:
                val = int(val)
            except (TypeError, ValueError):
                sys.exit(f"ERROR: '{key}' must be an integer (got {val!r}).")
            if val <= 0:
                sys.exit(f"ERROR: '{key}' must be positive (got {val}).")
        prof[key] = val

    # Tolerate corrupt histology images in the images stage (opt-in; see plan_images).
    prof["_skip_image_errors"] = args.skip_image_errors

    # Explicit cell-analysis selection for the generic platform (see plan_cell_analyses):
    # --colname-cell names the transcript's cell-id column and turns on cell_id-based
    # clustering; mex columns turn on mex-based clustering; neither -> cells skipped.
    prof["colname_cell"] = args.colname_cell or cfg.get("colname_cell")

    # Per-file column-name overrides (CLI). The inputs may be arbitrarily-named
    # individual files, so their column names are not fixed by the profile: the
    # transcript columns flow to sge_convert, the xy/boundary columns into their
    # roles (consumed by run_ficture2_multi_cells / spatula tsv-add-cell-id).
    tx_cols = {"x": args.colname_transcript_x, "y": args.colname_transcript_y,
               "feature": args.colname_transcript_feature, "count": args.colname_transcript_count}
    tx_cols = {k: v for k, v in tx_cols.items() if v}
    if tx_cols:
        tx_flags = [f"--colname-transcript-{k}" for k in tx_cols]
        if ingest_method in REFORMAT_METHODS:
            sys.exit(f"ERROR: {', '.join(tx_flags)} cannot be used on platform '{platform}': the "
                     f"flag names a raw transcript column for sge_convert, and this platform's "
                     f"ingest ('{ingest_method}') does not go through it. Drop the flag.")
        prof.setdefault("ingest", {}).setdefault("csv_colnames", {}).update(tx_cols)
        # Like the ingest filters, these do nothing for an already-ingested transcript.
        prof["_ingest_filters_explicit"] += tx_flags
    # A transcript CSV that already carries a per-molecule cell-id column (rare for
    # MERFISH): naming it here carries the column through ingest to transcript column 5
    # (X, Y, gene, count, cell_id) and turns on cell analysis from that column, so
    # spatula tsv-add-cell-id is not needed. A cellxgene MEX, if also present, still
    # drives the clustering (mex2sptsv). Applies to every sge_convert sample in the run.
    if (args.colname_transcript_cell or "").lower() == "none":
        # opt out of the profile's automatic pick-up (ingest.csv_colname_cell_auto)
        prof.setdefault("ingest", {}).pop("csv_colname_cell", None)
        prof["ingest"].pop("csv_colname_cell_auto", None)
        prof["_tx_cell_none"] = True   # to say so where a cell analysis is skipped for it
    elif args.colname_transcript_cell:
        prof.setdefault("ingest", {})["csv_colname_cell"] = args.colname_transcript_cell
    # cell-id colnames use `is not None` because "" is meaningful (an unnamed
    # pandas-index first column, e.g. MERFISH cell metadata).
    xy_over = {}
    if args.colname_xy_cell is not None: xy_over["colname_cell"] = args.colname_xy_cell
    if args.colname_xy_x: xy_over["colname_x"] = args.colname_xy_x
    if args.colname_xy_y: xy_over["colname_y"] = args.colname_xy_y
    if xy_over:
        prof.setdefault("roles", {}).setdefault("xy", {}).update(xy_over)
    # --colname-cell switches on the generic platform's cell analysis. Elsewhere it does not
    # select a transcript column; all it still reaches is the cell-id column of the cell xy
    # file (cmd_cells), and only when the xy role does not name that column itself.
    if prof["colname_cell"] and not any(ca.get("generic_cell") for ca in cap_cas):
        cc = prof["colname_cell"]
        xy_cell = prof.get("roles", {}).get("xy", {}).get("colname_cell")
        if xy_cell is not None:
            print(f"WARNING: --colname-cell (config 'colname_cell') {cc} is ignored on platform "
                  f"'{platform}': it names the transcript's cell-id column for the generic "
                  f"platform's cell analysis only, and the cell-id column of the cell xy file is "
                  f"already set here ('{xy_cell}', roles.xy.colname_cell / --colname-xy-cell). To "
                  f"name the cell-id column of a raw transcript, use --colname-transcript-cell {cc}.",
                  file=sys.stderr)
        else:
            print(f"WARNING: --colname-cell (config 'colname_cell') {cc} does not select a transcript "
                  f"column on platform '{platform}' (that is the generic platform's cell analysis "
                  f"only). Here it is used only as the cell-id column of the cell xy file "
                  f"(--xy-colname-cell-id {cc}) when a cell analysis reads one. If that is what "
                  f"you mean, say it with --colname-xy-cell {cc}; to name the cell-id column of a "
                  f"raw transcript, use --colname-transcript-cell {cc}.", file=sys.stderr)
    bnd_over = {}
    if args.colname_boundary_cell is not None: bnd_over["colname_cell"] = args.colname_boundary_cell
    if args.colname_boundary_x: bnd_over["colname_x"] = args.colname_boundary_x
    if args.colname_boundary_y: bnd_over["colname_y"] = args.colname_boundary_y
    if bnd_over:
        prof.setdefault("roles", {}).setdefault("boundaries", {}).update(bnd_over)
    # role -> the flag family that renamed its columns, to report one no sample has a file for
    prof["_colname_flags"] = {role: flag for role, flag, over in (
        ("xy", "--colname-xy-*", xy_over), ("boundaries", "--colname-boundary-*", bnd_over)) if over}

    # Apply ficture_defaults / cell_defaults to every analysis (per-entry keys win).
    prof["ficture"] = [deep_merge(prof["ficture_defaults"], a) for a in prof["ficture"]]
    resolve_cooc_init(prof["ficture"], cooc_run_wide, args.cooc_init is not None)
    prof["cell_analyses"] = [deep_merge(prof["cell_defaults"], ca) for ca in prof["cell_analyses"]]

    # Ready-made --list-* files (see explicit_lists). A run-wide default comes from the
    # top-level `cell_lists` block or the --list-* CLI flags (CLI wins) and applies to
    # every cell analysis; a per-analysis `lists` entry overrides it role by role.
    run_lists = dict(cfg.get("cell_lists") or {})
    for role, val in (("clusters", args.list_cluster), ("xy", args.list_xy),
                      ("boundaries", args.list_boundaries), ("mex", args.list_mex),
                      ("cell_tsv", args.list_cell_tsv)):
        if val:
            run_lists[role] = val
    # Validate the merged overrides in one place, before any planning: an unknown role
    # would otherwise be a --list-* flag that never appears, and a missing file would
    # surface as a make failure deep inside the cells stage. Paths are made absolute here
    # so they do not depend on where make is invoked from.
    clusters_list_used = False
    for ca in prof["cell_analyses"]:
        # A display `name` is recorded into the catalogs by a generated make recipe, so
        # reject the characters that would break out of its quoting (or be eaten by make)
        # rather than emitting a recipe that fails or, worse, runs something else.
        name = ca.get("name")
        if name is not None:
            bad = [c for c in "'\"$`\\\n" if c in str(name)]
            if bad:
                sys.exit(f"ERROR: cell analysis '{ca.get('id', '?')}' has a name containing "
                         f"unsupported character(s) {' '.join(repr(c) for c in bad)}: {name!r}. "
                         f"Plain text (letters, digits, spaces, -_.,()/:) only.")
        # Validated before the run-wide lists are merged in, so that only a clusters list
        # the entry names itself is a conflict; a run-wide one simply does not apply.
        has_metadata = cell_metadata_spec(ca) is not None
        clusters_list_used |= not has_metadata
        if run_lists:
            ca["lists"] = {**{r: p for r, p in run_lists.items()
                              if not (has_metadata and r == "clusters")}, **explicit_lists(ca)}
        lists = explicit_lists(ca)
        if not isinstance(lists, dict):
            sys.exit(f"ERROR: 'lists' in cell analysis '{ca.get('id', '?')}' must be a map "
                     f"of role -> list file path (got {type(lists).__name__}).")
        for role, path in lists.items():
            if role not in ROLE_LIST_FLAG:
                sys.exit(f"ERROR: cell analysis '{ca.get('id', '?')}' names a list for role "
                         f"'{role}', which feeds no --list-* flag. Roles that take a list: "
                         f"{', '.join(sorted(ROLE_LIST_FLAG))}.")
            full = os.path.abspath(os.path.expanduser(path))
            if not os.path.exists(full):
                sys.exit(f"ERROR: file not found: {path} (cell analysis "
                         f"'{ca.get('id', '?')}', lists.{role})")
            lists[role] = full
        # A companion cluster-label file (see write_cell_alias); parsed at planning time.
        if ca.get("alias"):
            full = os.path.abspath(os.path.expanduser(ca["alias"]))
            if not os.path.exists(full):
                sys.exit(f"ERROR: file not found: {ca['alias']} (cell analysis "
                         f"'{ca.get('id', '?')}', alias)")
            ca["alias"] = full
    if list_flags and not args.no_ficture:
        if not prof["cell_analyses"]:
            print(f"WARNING: {', '.join(list_flags)} not used: platform '{platform}' has no cell "
                  f"analysis to take a list (add one under 'cell_analyses' in --config).", file=sys.stderr)
        elif "clusters" in run_lists and not clusters_list_used:
            print(f"WARNING: the run-wide clusters list {run_lists['clusters']} (--list-cluster / "
                  f"cell_lists.clusters) is not used: every cell analysis of this run takes its "
                  f"clusters from its own 'metadata' table.", file=sys.stderr)

    # out_dir (one shared output directory) and out_root (one directory per sample) are
    # mutually exclusive. The command line wins over --config, as everywhere else, and says
    # so when that drops the other key of the config.
    for where, od, orr in (("on the command line (--out-dir / --out-root)", args.out_dir, args.out_root),
                           ("in --config", cfg.get("out_dir"), cfg.get("out_root"))):
        if od and orr:
            sys.exit(f"ERROR: out_dir (one shared output directory: {od}) and out_root (one "
                     f"directory per sample: {orr}) are mutually exclusive, and both are given "
                     f"{where}. Keep one.")
    if args.out_dir or args.out_root:
        prof["out_dir"], prof["out_root"] = args.out_dir, args.out_root
        # the config's key of the other kind (the same key is an ordinary override)
        other = "out_root" if args.out_dir else "out_dir"
        if cfg.get(other):
            flag, val = ("--out-dir", args.out_dir) if args.out_dir else ("--out-root", args.out_root)
            print(f"WARNING: '{other}' of --config ({cfg[other]}) is not used: {flag} {val} on the "
                  f"command line takes its place"
                  + (", so the samples share one output directory and one joint model."
                     if args.out_dir else ", so each sample gets its own output directory and model."),
                  file=sys.stderr)
    else:
        prof["out_dir"], prof["out_root"] = cfg.get("out_dir"), cfg.get("out_root")
    prof.setdefault("resources", {})
    for key, flag, val, default in (("n_jobs", "-j/--n-jobs", args.n_jobs, 1),
                                    ("threads", "--threads", args.threads, 4)):
        have = prof["resources"].get(key)
        if have is None:
            prof["resources"][key] = default if val is None else val
        elif val is not None and val != have:
            print(f"WARNING: {flag} {val} does not reach the pipeline's commands: 'resources.{key}' "
                  f"({have}) of --config / the platform profile takes precedence there. Remove it "
                  f"from the config to use the flag.", file=sys.stderr)
    # Unlike n_jobs/threads, an explicit --max-ram-gb wins over resources.max_ram_gb.
    if args.max_ram_gb is not None:
        prof["resources"]["max_ram_gb"] = args.max_ram_gb
    # --skip-umap-png: no UMAP figure is drawn by the analyses or packaged (run-wide)
    prof["_skip_umap_png"] = bool(getattr(args, "skip_umap_png", False))

    # Samples: --in-dir / explicit per-file flags (one), --samples sheet (many),
    # or JSON 'samples'. The single-sample CLI accepts either a directory (--in-dir,
    # roles auto-detected inside it) or individual files by explicit path
    # (--in-transcript raw CSV to ingest, --in-cell-xy, --in-cell-boundary) which
    # need not share a directory or use any standard filename.
    # The SAW binary (Stereo-seq): the GEF inputs are binary and only SAW can read
    # them. It is required only when a GEF is actually being converted, so the check
    # lives in cmds_stereoseq_ingest (a sample that supplies a pre-converted transcript
    # + cell_tsv skips SAW entirely, and should not need the binary).
    prof["saw"] = args.saw or cfg.get("saw")
    if prof["saw"] and ingest_method != "stereoseq":
        print(f"WARNING: --saw (config 'saw') is used by the stereoseq platform only; it is "
              f"ignored on platform '{platform}'.", file=sys.stderr)

    raw_samples = list(cfg.get("samples", []))
    if args.samples:
        sheet_rows = read_sheet(args.samples)
        raw_samples += sheet_rows
        # Columns nothing reads. A near-miss of a real column is most likely a typo that
        # drops an input; anything else is taken for the sheet's own bookkeeping.
        unknown = sorted({k for row in sheet_rows for k in row} - KNOWN_SAMPLE_KEYS)
        typos = {k: difflib.get_close_matches(k, sorted(KNOWN_SAMPLE_KEYS), n=1, cutoff=0.75) for k in unknown}
        if any(typos.values()):
            print(f"WARNING: sample sheet {args.samples}: column(s) "
                  + ", ".join(f"'{k}' (did you mean '{m[0]}'?)" for k, m in typos.items() if m)
                  + f" are not recognized and are ignored. Recognized columns: "
                  f"{', '.join(sorted(KNOWN_SAMPLE_KEYS))}.", file=sys.stderr)
        prof["_sheet_unknown_reported"] = set(unknown)
        if not all(typos.values()):
            print(f"NOTE: sample sheet {args.samples}: column(s) "
                  f"{', '.join(k for k, m in typos.items() if not m)} are not read by run_together.",
                  file=sys.stderr)
    if args.in_transcript and args.raw_transcript:
        sys.exit("ERROR: --in-transcript (a pre-converted transcript that skips ingest) and "
                 "--raw-transcript (a raw CSV that goes through sge_convert) are mutually "
                 "exclusive; provide only one.")
    if (args.in_dir or args.in_prefix or args.in_transcript or args.raw_transcript
            or args.in_cell_xy or args.in_cell_boundary or args.in_cellxgene):
        s = {}
        if args.in_dir: s["in_dir"] = args.in_dir
        if args.in_prefix: s["in_prefix"] = args.in_prefix
        if args.id: s["id"] = args.id
        # --in-transcript is an already-converted pixel transcript (the transcripts.unsorted.tsv.gz
        # layout: X, Y, gene, count[, cell_id]); it skips ingest entirely via the `transcript`
        # role, on every platform. A raw platform CSV that still needs sge_convert is passed with
        # --raw-transcript instead (raw_transcript). Stereo-seq has no raw-CSV path (SAW expands
        # the binary GEF), so only --in-transcript applies there.
        if args.in_transcript: s["transcript"] = args.in_transcript
        if args.raw_transcript: s["raw_transcript"] = args.raw_transcript
        if args.in_cell_xy: s["xy"] = args.in_cell_xy
        if args.in_cell_boundary: s["boundaries"] = args.in_cell_boundary
        if args.in_cellxgene: s["cellxgene"] = args.in_cellxgene
        if args.geojson: s["geojson"] = args.geojson
        raw_samples.append(s)
        prof["_cli_sample"] = s
    else:
        if args.id:
            print("WARNING: --id names the single sample given by --in-dir/--in-prefix/the "
                  "--in-*/--raw-transcript file flags and is ignored here: with --samples or a "
                  "'samples' config block each sample's id comes from its 'id' column/key.", file=sys.stderr)
        if args.geojson:
            sys.exit("ERROR: --geojson applies to the single sample given by --in-dir/--in-prefix/the "
                     "--in-*/--raw-transcript file flags. For a --samples sheet or a 'samples' config "
                     "block, give each sample's polygon in its 'geojson' column/key instead.")
    if not raw_samples:
        sys.exit("ERROR: no samples. Use --in-dir, --in-prefix, the "
                 "--in-transcript/--raw-transcript/--in-cell-xy/--in-cell-boundary file flags, "
                 "--samples <sheet>, or a 'samples' config block.")
    prof["_raw_samples"] = raw_samples

    def label(raw):   # the samples themselves are resolved later (resolve_sample)
        return sample_label(raw, prof)

    # A raw transcript CSV is an sge_convert input. The other ingests read their own files
    # from in_dir / in_prefix, so the run would ingest something other than the file named.
    bad = [label(raw) for raw in raw_samples if raw.get("raw_transcript")]
    if bad and ingest_method != "sge_convert":
        sys.exit(f"ERROR: raw_transcript (--raw-transcript) is not supported on platform "
                 f"'{platform}': its ingest ('{ingest_method}') reads the platform's own files from "
                 f"{'in_prefix' if ingest_method == 'stereoseq' else 'in_dir'} and would ignore it "
                 f"(sample(s) {', '.join(bad)}). Drop it, or supply an already-ingested transcript "
                 f"as 'transcript' (--in-transcript).")
    # The inert-role check above stops on a JSON sample; a sheet column or --in-* flag is
    # reported instead. A cell-by-gene matrix is only worth converting when something reads
    # the resulting MEX.
    readable = consumable - (set() if "mex" in consumable else {"cellxgene"})
    for raw in raw_samples[len(cfg.get("samples", [])):]:
        for role in sorted({role_of[k] for k in raw if k in role_of} - readable):
            say_for(prof, f"WARNING: nothing on platform '{platform}' reads the '{role}' input (wrong "
                          f"--platform, or a leftover column/flag?); it is ignored for sample(s) ",
                    label(raw), f". Roles this platform reads: {', '.join(sorted(readable))}.")

    # Per-image specs: the --images TSV (one row per image) plus any repeatable
    # --image CLI entries (each a comma-separated key=value row, for the single-sample
    # case). Both attach to samples by the `sample` column during resolve_sample.
    # (`_from` records where a row was written, for the messages about it)
    prof["_image_rows"] = [{**row, "_from": "--images"} for row in (read_sheet(args.images) if args.images else [])]
    prof["_image_rows"] += [{**parse_image_arg(s), "_from": "--image"} for s in (args.image or [])]
    check_image_rows(prof["_image_rows"], prof)
    # The image entries --config itself writes (not the profile's own) get the same check.
    cfg_images = cfg.get("images") or []
    if isinstance(cfg_images, dict):
        cfg_images = cfg_images.get("replace", cfg_images.get("add", []))
    check_image_rows(list(cfg_images) + [im for samp in cfg.get("samples") or []
                                         for im in samp.get("images") or []], prof, config=True)

    if not prof["out_dir"] and not prof["out_root"]:
        sys.exit("ERROR: --out-dir (or --out-root for independent per-sample models) is required.")

    # One tile size for the whole run, large enough for every hexagon width of every
    # analysis and 10x export. Each analysis is a separate run_ficture2_multi call into
    # the same fic dir, so letting each choose from its own widths would re-tile (and
    # invalidate the others) whenever two analyses' widths differ.
    widths = [w for a in prof["ficture"] for w in str(a.get("width") or "").split(",") if w.strip()]
    widths += [w for w in str((prof["_segment_10x"] or {}).get("widths") or "").split(",") if w.strip()]
    try:
        prof["tile_size"] = resolve_tile_size(widths, prof.get("tile_size"))
    except ValueError as e:
        sys.exit(f"ERROR: {e}")
    return prof


def _abs_in_dir(path, in_dir):
    """Resolve a possibly-relative sheet path against the sample's in_dir."""
    if in_dir and not os.path.isabs(path) and not os.path.exists(path):
        cand = os.path.join(in_dir, path)
        return cand if os.path.exists(cand) else path
    return path


def sheet_image_specs(raw, in_dir, cfg):
    """Turn friendly single-file image columns (dapi/hne) into image specs the
    image stage understands. `dapi` is a single-channel colorized layer; `hne` is
    an RGB layer (unless the profile already provides a dedicated hne handler,
    e.g. Visium HD, which needs scale metadata and is left to that path)."""
    specs = []
    if raw.get("dapi"):
        src = _abs_in_dir(raw["dapi"], in_dir)
        is_ome = src.lower().endswith((".ome.tif", ".ome.tiff"))
        specs.append({"id": "dapi", "source": src, "kind": "single",
                      "color": "0F73E6", "convert": "ome2png" if is_ome else "none",
                      "_given": f"{raw['dapi']}, the sample's 'dapi' column/key"})
    if raw.get("hne") and not cfg.get("hne"):
        specs.append({"id": "hne", "source": _abs_in_dir(raw["hne"], in_dir), "kind": "rgb",
                      "_given": f"{raw['hne']}, the sample's 'hne' column/key"})
    return specs


# Per-image fields of an --images row / --image value beyond its addressing columns, and
# the ones each image kind reads (plan_images / _cmd_rgb_image); `transform` stands for the
# platform's transform column too.
IMAGE_ROW_FIELDS = ("shrink_factor", "high_memory", "use_middle_page", "convert", "um_per_pixel",
                    "georef_plain", "georeferenced", "georef_detect",
                    "swapxy", "rotate", "flip_vertical", "flip_horizontal",
                    "rescale", "rescale_range", "rescale_min", "rescale_max", "nodata", "flip_y")
IMAGE_KIND_FIELDS = {
    "single": {"color", "transform", "shrink_factor", "high_memory", "use_middle_page", "convert",
               "um_per_pixel"},
    "rgb": {"um_per_pixel", "georef_plain", "georeferenced", "georef_detect", "swapxy", "rotate",
            "flip_vertical", "flip_horizontal", "rescale", "rescale_range", "rescale_min",
            "rescale_max", "nodata"},
    "prebuilt": {"flip_y"},
}
# An image entry written in --config (top-level `images`, a sample's `images`) is a spec in
# the profile's own layout, which has a few keys an --images row does not: how the file is
# found (match / suffix), raw importer flags, and the keys of the profile-only kinds.
CONFIG_IMAGE_KIND_FIELDS = {
    "single": {"extra_flags", "transform_flag", "transform_path"},
    "rgb": {"um_per_pixel_json", "um_per_pixel_key"},
    "prebuilt": set(),
    "xenium_hne": {"alignment", "morphology_px_json", "morphology_px_key"},
}


def check_image_rows(rows, cfg, config=False):
    """Report what the --images rows / --image values (or, with `config`, the image entries
    of --config) give that will not be used: unknown columns/keys, a transform on a platform
    that has none, and fields their image kind does not read. Whether an image that is
    actually imported lacks the transform its platform places images by is reported where
    the import is planned (plan_images)."""
    where = "--config image entries" if config else "--images/--image"
    tr = cfg.get("image_transform") or {}
    tcols = {"transform"} | ({tr["column"]} if tr else set())
    kind_fields = {k: set(v) for k, v in IMAGE_KIND_FIELDS.items()}
    known = ({"sample", "sample_id", "type", "kind", "id", "img_id", "source", "src", "tif", "color"}
             | tcols | set(IMAGE_ROW_FIELDS))
    if config:
        for k, v in CONFIG_IMAGE_KIND_FIELDS.items():
            kind_fields.setdefault(k, set()).update(v)
        kind_fields["single"].discard("transform")   # reported on its own below
        known = (known - {"sample", "sample_id", "img_id", "src", "tif"}) | {"match", "suffix"} \
            | set().union(*CONFIG_IMAGE_KIND_FIELDS.values())
    all_fields = set().union(*kind_fields.values())
    unknown = set()
    for row in rows:
        if not isinstance(row, dict):
            sys.exit(f"ERROR: an image entry in --config must be an object, got {row!r}.")
        itype = row.get("type")
        if not itype and not config:
            continue   # reported by image_row_to_spec
        iid = row.get("id") or row.get("img_id") or itype
        # (a config entry's kind is not derived from its type: plan_images reads `kind` alone)
        kind = row.get("kind") or ("single" if config else IMAGE_TYPES.get(itype, {}).get("kind", "single"))
        if kind not in kind_fields:
            sys.exit(f"ERROR: image '{iid}': unknown kind '{kind}' in {where}. "
                     f"Kinds: {', '.join(kind_fields)}.")
        if config:
            if not iid:
                sys.exit(f"ERROR: an image entry in --config has no 'id': {row}")
            if not any(row.get(k) for k in ("source", "match", "suffix")):
                sys.exit(f"ERROR: image '{iid}' in --config names no file: give 'source' (a path), "
                         f"'match' (a name or glob under in_dir) or 'suffix' (appended to in_prefix).")
            if kind == "single" and not row.get("color"):
                sys.exit(f"ERROR: image '{iid}' in --config is a single-channel image and needs a "
                         f"'color' (hex, e.g. 0F73E6).")
        given = {"transform" if k in tcols or (not tr and k.endswith("_csv")) else k
                 for k in row if not k.startswith("_")}
        unknown |= given - known
        if "transform" in given and not tr:
            say_once(cfg, f"WARNING: image '{iid}' is given a transform, but platform "
                          f"'{cfg['platform']}' defines none for images (profile 'image_transform'); "
                          f"it is ignored and the image is imported without it.")
            given.discard("transform")
        elif "transform" in given and config:
            # only an --images row / --image value is translated (image_row_to_spec)
            say_once(cfg, f"WARNING: image '{iid}': the transform key "
                          f"({', '.join(sorted(k for k in row if k in tcols))}) is not read in a --config "
                          f"image entry and is ignored, so the image is imported without the transform. "
                          f"Pass it as \"extra_flags\": [\"{tr['flag']}\", \"<path>\"], or give the "
                          f"image as an --images row / --image value.")
            given.discard("transform")
        unread = sorted((given & all_fields) - kind_fields[kind])
        if unread:
            say_once(cfg, f"WARNING: image '{iid}': {', '.join(unread)} "
                          f"{'is' if len(unread) == 1 else 'are'} not read for a '{kind}' image and "
                          f"{'is' if len(unread) == 1 else 'are'} ignored (a '{kind}' image reads: "
                          f"{', '.join(sorted(kind_fields[kind]))}).")
    if unknown:
        say_once(cfg, f"WARNING: {where}: {'key' if config else 'column'}(s) "
                      f"{', '.join(sorted(unknown))} are not "
                      f"recognized and are ignored. Recognized: "
                      f"{', '.join(sorted(known - tcols if config else known))}.")


def image_row_to_spec(row, cfg, in_dir):
    """Turn one --images TSV row into an image spec. The `type` sets the default
    color and kind (from IMAGE_TYPES); `id` defaults to `type`; `source`/`src` is
    the image path (.tif or .png). A platform's transform column (declared by the
    profile's `image_transform`, e.g. MERFISH `merfish_csv` -> --micron2pixel-csv)
    is carried as transform_flag/transform_path. Blank cells were already dropped
    by read_sheet, so any present key is meaningful."""
    itype = row.get("type")
    if not itype:
        sys.exit(f"ERROR: {row.get('_from', '--images')} row is missing the required 'type' column: "
                 f"{ {k: v for k, v in row.items() if not k.startswith('_')} }")
    reg = IMAGE_TYPES.get(itype, {})
    kind = row.get("kind") or reg.get("kind", "single")
    src = row.get("source") or row.get("src") or row.get("tif")
    if not src:
        sys.exit(f"ERROR: --images row for type '{itype}' is missing an image path "
                 f"('source'/'src' column): {row}")
    spec = {"id": row.get("id") or row.get("img_id") or itype, "type": itype,
            "kind": kind, "source": _abs_in_dir(src, in_dir),
            "_given": f"{src}, {row.get('_from', '--images')}"}
    if kind not in ("rgb", "prebuilt"):
        # colorized single-channel: explicit column wins, else the type's default.
        # (A prebuilt PMTiles is copied as-is, so it takes no color.)
        color = row.get("color") or reg.get("color")
        if not color:
            sys.exit(f"ERROR: image type '{itype}' has no default color and the --images row "
                     f"gives none. Add a 'color' column (hex) or register the type in IMAGE_TYPES.")
        spec["color"] = color
    # Platform-specific geometric transform: the profile declares its column name
    # and import_image flag; a generic `transform` key is also accepted so the same
    # spelling works across platforms (the platform-named column wins).
    tr = cfg.get("image_transform")
    if tr:
        val = row.get(tr["column"]) or row.get("transform")
        if val:
            spec["transform_flag"] = tr["flag"]
            spec["transform_path"] = _abs_in_dir(val, in_dir)
    for k in IMAGE_ROW_FIELDS:
        if row.get(k):
            spec[k] = row[k]
    # Type-level field defaults from the registry (e.g. sbcd: a plain 1 um/pixel PNG, not
    # an upstream-registered TIF), filled in under the row's own values. They sit above the
    # profile's image_defaults, which _cmd_rgb_image/plan_images consult only for unset keys.
    for k, v in reg.get("defaults", {}).items():
        spec.setdefault(k, v)
    # A plain .png needs no OME->PNG conversion; a .tif/.ome.tif does (default).
    spec.setdefault("convert", "none" if spec["source"].lower().endswith(".png") else "ome2png")
    return spec


# OME-TIFFs known to be multi-page z-stacks: Xenium's morphology.ome.tif is the 3D DAPI
# stack (the 2D projections are morphology_focus*.ome.tif). import_image refuses a
# multi-page file without a page, so these default to --use-middle-page wherever the
# image comes from (profile match, sample sheet `dapi` column, --images row, --image,
# config). Matched by suffix so renamed copies (e.g. GEO's GSM123_rep1_morphology.ome.tif)
# qualify too, while morphology_focus.ome.tif does not (its stem ends in "_focus"). A
# `use_middle_page` key/column on the image (true/false) overrides the default.
ZSTACK_OME_SUFFIXES = ("morphology.ome.tif", "morphology.ome.tiff")


def default_use_middle_page(src):
    return os.path.basename(src).lower().endswith(ZSTACK_OME_SUFFIXES)


def _truthy(v):
    """Coerce a sheet string ('true'/'1'/…) or a JSON bool to a boolean."""
    return str(v).strip().lower() in ("1", "true", "yes", "t", "y") if v is not None else False


def _image_orient_flags(settings, idef):
    """Rotate/flip flags for image_png2pmtiles, from a per-image spec (else image_defaults).

    `swapxy` is the friendly spelling of an x/y transpose — a reflection about the main
    diagonal, which is what a histology image needs when its axes are stored swapped relative
    to the transcript coordinates. The rotate/flip vocabulary already expresses it as a 90
    degree rotation followed by a vertical flip (orient_helper's orient2axisorder maps that
    pair to the gdalwarp axisswap order "2,1"), so it is expanded here rather than carried
    any further: downstream there stays exactly one orientation mechanism.
    """
    def get(k):
        return settings.get(k, idef.get(k))

    rotate = get("rotate")
    vflip = _truthy(get("flip_vertical"))
    hflip = _truthy(get("flip_horizontal"))
    if _truthy(get("swapxy")):
        if rotate or vflip or hflip:
            sys.exit("ERROR: image 'swapxy' is shorthand for rotate=90 plus flip_vertical, so it "
                     "cannot be combined with an explicit rotate/flip_vertical/flip_horizontal. "
                     "Drop swapxy and spell the orientation out instead.")
        rotate, vflip = "90", True
    parts = []
    if rotate:
        parts.append(f"--rotate {rotate}")
    if vflip:
        parts.append("--flip-vertical")
    if hflip:
        parts.append("--flip-horizontal")
    return (" " + " ".join(parts)) if parts else ""


def parse_image_arg(s):
    """Parse one --image value (comma-separated key=value pairs) into an image row,
    the CLI equivalent of a single --images TSV row (same field vocabulary)."""
    row = {}
    for tok in s.split(","):
        tok = tok.strip()
        if not tok:
            continue
        k, sep, v = tok.partition("=")
        if not sep:
            sys.exit(f"ERROR: --image expects comma-separated key=value pairs (e.g. "
                     f"type=dapi,source=/p/dapi.tif,transform=/p/x.csv); got '{tok}' in '{s}'.")
        row[k.strip()] = v.strip()
    return row


def sample_id_of(raw, cfg):
    """The id sample `raw` resolves to, or None when it has none (see resolve_sample)."""
    if cfg.get("out_dir") and len(cfg["_raw_samples"]) == 1 and "id" not in raw:
        # A lone --out-dir sample takes the generic id rather than the out-dir basename,
        # which is typically a long collection-style name and uninformative as a sample
        # id. The out-dir name is not lost: the packaged directory and catalog id become
        # <out_dir_basename>-rep1. An --out-root run keeps naming each sample after its
        # input instead, since those ids distinguish samples from one another.
        return DEFAULT_SAMPLE_ID
    sid = raw.get("id")
    if not sid and raw.get("in_dir"):
        sid = os.path.basename(os.path.normpath(raw["in_dir"]))
    # A prefix-addressed sample (Stereo-seq) has no directory of its own; its
    # trailing path component is the chip/sample name (e.g. .../C04687E314).
    if not sid and raw.get("in_prefix"):
        sid = os.path.basename(raw["in_prefix"])
    return sid or None


def sample_label(raw, cfg):
    """How a message names sample `raw` before the samples are resolved: its id, else
    where it came from."""
    return str(sample_id_of(raw, cfg) or ("the sample given by the --in-*/--raw-transcript flags"
                                           if raw is cfg.get("_cli_sample") else f"a sample without id ({raw})"))


def resolve_sample(raw, cfg):
    """Resolve one sample's id, out_dir, and input roles."""
    sid = sample_id_of(raw, cfg)
    if not sid:
        if raw is cfg.get("_cli_sample"):
            # --in-transcript/--in-cell-xy/... describe one more sample of their own; next
            # to --samples or a 'samples' config block they do not apply to those samples.
            sys.exit(f"ERROR: cannot determine an id for the sample given by the --in-*/"
                     f"--raw-transcript file flags ({', '.join(f'{k}={v}' for k, v in raw.items())}). "
                     f"These flags describe one sample of their own and do not apply to the "
                     f"samples of --samples or of a 'samples' config block: there, give each "
                     f"sample's files in its own columns/keys and drop the flags. To add this "
                     f"sample to the run as well, give it --id.")
        sys.exit(f"ERROR: cannot determine id for sample {raw}: give it an 'id' (or an in_dir / "
                 f"in_prefix, whose basename is used).")

    out_dir = cfg["out_dir"] if cfg.get("out_dir") else os.path.join(cfg["out_root"], sid)
    in_dir = raw.get("in_dir")
    in_prefix = raw.get("in_prefix")
    role_specs = cfg.get("roles", {})
    if in_dir and not os.path.isdir(in_dir):
        say_for(cfg, "WARNING: in_dir is not a directory, so no input file or image is "
                     "auto-detected from it, for sample(s) ", f"{sid} ({in_dir})", ".")
    if in_prefix and not any(e.get("suffix") for e in list(role_specs.values()) + cfg.get("images", [])):
        say_for(cfg, f"WARNING: in_prefix (--in-prefix) only names the sample on platform "
                     f"'{cfg['platform']}', which locates no input by a file-name suffix (give a "
                     f"directory as in_dir / --in-dir); no file is read from it for sample(s) ", sid, ".")

    def sheet_value(role):
        # explicit role column wins, else a friendly alias column (e.g. tsv -> transcript)
        if raw.get(role):
            return raw[role]
        for alias, target in ROLE_ALIASES.items():
            if target == role and raw.get(alias):
                return raw[alias]
        return None

    # Resolve roles: explicit column/alias/JSON value wins; else auto-detect, either as
    # a named `file` inside in_dir or as a `suffix` appended to in_prefix.
    roles = {}
    for role in ROLE_KEYS:
        val = sheet_value(role)
        if val:
            roles[role] = _abs_in_dir(val, in_dir)
            continue
        spec = role_specs.get(role, {})
        cand = None
        if spec.get("file") and in_dir:
            cand = os.path.join(in_dir, spec["file"])
        elif spec.get("suffix") and in_prefix:
            cand = in_prefix + spec["suffix"]
        if cand and os.path.exists(cand):
            roles[role] = cand

    # The mex role may instead be given as an explicit bcd/ftr/mtx triple (a dict
    # value, written as a 4-column --mex-list line) when a single directory does
    # not apply. An explicit `mex`/`mex_dir` column (handled above) takes precedence.
    triple = [k for k in ("mex_bcd", "mex_ftr", "mex_mtx") if raw.get(k)]
    if "mex" not in roles and len(triple) == 3:
        roles["mex"] = {k: _abs_in_dir(raw[f"mex_{k}"], in_dir) for k in ("bcd", "ftr", "mtx")}
    elif "mex" not in roles and triple:
        say_for(cfg, "WARNING: mex_bcd, mex_ftr and mex_mtx are read only as a complete triple; an "
                     "incomplete one is ignored for sample(s) ", f"{sid} (has only {', '.join(triple)})", ".")
    if sheet_value("transcript") and raw.get("raw_transcript"):
        say_for(cfg, "WARNING: both 'transcript' (already ingested) and 'raw_transcript' are given; "
                     "the transcript is used as-is and the raw one is not ingested, for sample(s) ", sid, ".")

    # Images from the --images TSV whose `sample` targets this sample (an exact id,
    # or '*'/blank meaning every sample).
    tsv_images = [image_row_to_spec(row, cfg, in_dir)
                  for row in cfg.get("_image_rows", [])
                  if (row.get("sample") or row.get("sample_id") or "*") in ("*", sid)]

    return {
        "id": sid, "in_dir": in_dir, "in_prefix": in_prefix, "out_dir": out_dir,
        "roles": roles,
        # The transcript already carries a cell-id column (declared via
        # ingest.csv_colname_cell / --colname-transcript-cell): use it directly for cell
        # analysis and skip tsv-add-cell-id. See build_config / add_targets.
        "has_tx_cell_id": bool(cfg.get("ingest", {}).get("csv_colname_cell")),
        # raw transcript CSV to ingest (sge_convert --in-csv); distinct from the
        # `transcript` role, which is an already-ingested TSV that skips ingest.
        "raw_transcript": raw.get("raw_transcript"),
        # GeoJSON polygon filter (um, post-ingest coordinates); unset in the sheet as
        # ''/'-'/'.'/'NA', which a JSON sample may also use (or null) to opt out.
        "geojson": (None if (raw.get("geojson") or "").strip() in SHEET_UNSET else
                    _abs_in_dir(raw["geojson"].strip(), in_dir)),
        "hne": raw.get("hne"),
        # tissue context for --anno-deep (sample sheet / JSON `tissue`; falls back to --tissue)
        "tissue": raw.get("tissue"),
        "images": list(raw.get("images", [])) + tsv_images + sheet_image_specs(raw, in_dir, cfg),
    }


# Pipeline stages, in order, as named in --only / --skip. Both FICTURE stages fit a model and
# decode pixels; they differ in the unit the model is fitted on (hexagons or cells). The code
# and the mk/*.done markers keep the earlier names `ficture` and `cells`, which are still
# accepted on the command line.
STAGES = ("ingest", "ficture-hex", "ficture-cells", "cartload", "images", "anno", "upload")
STAGE_KEYS = {"ficture-hex": "ficture", "ficture-cells": "cells"}   # stage name -> internal key


def parse_stages(value, flag):
    """Internal stage keys named by an --only / --skip value (None when the flag is unset)."""
    if not value:
        return None
    names = [x.strip() for x in value.split(",") if x.strip()]
    known = set(STAGES) | set(STAGE_KEYS.values())
    bad = [x for x in names if x not in known]
    if bad:
        sys.exit(f"ERROR: {flag}: unknown stage(s) {', '.join(bad)}. Stages: {', '.join(STAGES)}.")
    return {STAGE_KEYS.get(x, x) for x in names}


def stage_selected(args, stage):
    """True when `stage` (an internal key) runs under the --only / --skip selection."""
    stages = parse_stages(args.only, "--only")
    skip = parse_stages(args.skip, "--skip") or set()
    return stage not in skip and (stages is None or stage in stages)


def ingest_source_problem(s, cfg):
    """Why sample `s` has no usable transcript source, or None when it has one.

    Every sample needs a transcript: an already-converted one (the `transcript` role,
    which skips ingest) or the platform's raw input that the ingest stage converts. The
    routes mirror add_targets' ingest branches, so a sample that passes here is one the
    ingest stage can build. Without this check a missing source plans an ingest command
    with no input, which fails only once make runs. A future run type without
    transcripts (e.g. H&E only) would relax this check."""
    ing = cfg.get("ingest", {})
    method = ing.get("method", "sge_convert")
    in_dir = s.get("in_dir")
    tx = s["roles"].get("transcript")
    if tx:
        return None if os.path.exists(tx) else f"transcript file not found: {tx}"
    # A raw transcript CSV is a complete source for sge_convert on its own (cmd_sge_convert),
    # so a bad in_dir does not leave such a sample without one; resolve_sample reports it.
    raw_tx = s.get("raw_transcript") if method == "sge_convert" else None
    if in_dir and not os.path.isdir(in_dir) and not (raw_tx and not ing.get("inputs")):
        return f"in_dir is not a directory: {in_dir}"
    if method in REFORMAT_METHODS:
        return None if in_dir else f"no in_dir ({cfg['platform']} ingest reads its input files from in_dir)"
    if method == "stereoseq":
        gef = s["roles"].get("gef")
        if not gef:
            return f"no {ing.get('gef_suffix', '.tissue.gef')} input (give in_prefix or a 'gef' column)"
        return None if os.path.exists(gef) else f"gef file not found: {gef}"
    if raw_tx:
        return None if os.path.exists(raw_tx) else f"raw_transcript file not found: {raw_tx}"
    if ing.get("input_roles"):
        for role in ing["input_roles"].values():
            val = s["roles"].get(role)
            if not val:
                return (f"no '{role}' input: give it as a '{role}' (or '{role}_dir') column of a "
                        f"--samples sheet" + (" or put it in in_dir" if _role_detectable(cfg, role)
                                              else "; this platform does not look for it inside in_dir"))
            for p in (val.values() if isinstance(val, dict) else [val]):
                if not os.path.exists(p):
                    return f"{role} input not found: {p}"
        return None
    if ing.get("in_dir_flag"):
        return None if in_dir else f"no in_dir ({cfg['platform']} ingest reads in_dir directly)"
    if ing.get("autodetect"):
        names = ", ".join(c["file"] for c in ing["autodetect"])
        if not in_dir:
            return f"no in_dir to search for a raw transcript ({names})"
        if any(os.path.exists(os.path.join(in_dir, c["file"])) for c in ing["autodetect"]):
            return None
        return f"none of {names} found in {in_dir}"
    if ing.get("inputs"):
        if not in_dir:
            return "no in_dir (ingest reads " + ", ".join(ing["inputs"].values()) + " under it)"
        missing = [rel for rel in ing["inputs"].values() if not os.path.exists(os.path.join(in_dir, rel))]
        return f"missing under {in_dir}: {', '.join(missing)}" if missing else None
    return "no transcript input"


def _role_detectable(cfg, role):
    """Whether the platform looks for this role's file inside in_dir (roles.<role>.file)."""
    spec = (cfg.get("roles") or {}).get(role)
    return isinstance(spec, dict) and bool(spec.get("file"))


def check_ingest_sources(samples, raw_samples, cfg):
    """Stop, naming every affected sample, when any sample has no transcript source (see
    ingest_source_problem). Sample-sheet columns are not validated on their own, so a
    misspelled column (e.g. `transcripts`) is dropped silently and surfaces here; the
    unrecognized columns of the failing samples are listed as the likely cause."""
    missing = [f"  {s['id']}: {s['geojson']}" for s in samples
               if s.get("geojson") and not os.path.exists(s["geojson"])]
    if missing:
        sys.exit("ERROR: geojson polygon file not found for sample(s):\n" + "\n".join(missing))
    problems, unknown = [], set()
    for s, raw in zip(samples, raw_samples):
        why = ingest_source_problem(s, cfg)
        if why:
            problems.append(f"  {s['id']}: {why}")
            unknown |= {k for k in raw if k not in KNOWN_SAMPLE_KEYS}
    if not problems:
        return
    method = cfg.get("ingest", {}).get("method", "sge_convert")
    ways = ["a 'transcript' column (alias 'tsv'; --in-transcript for one sample): an "
            "already-converted TSV (X, Y, gene, count[, cell_id]) that skips ingest"]
    if method == "sge_convert":
        ways.append("a 'raw_transcript' column (--raw-transcript): a raw transcript CSV to ingest")
    in_roles = list(cfg.get("ingest", {}).get("input_roles", {}).values())
    if in_roles and not any(_role_detectable(cfg, r) for r in in_roles):
        ways.extend(f"a '{r}' (or '{r}_dir') column of a --samples sheet: the platform's raw input"
                    for r in in_roles)
    else:
        ways.append("the platform's raw input via 'in_dir' (--in-dir)"
                    + (" or 'in_prefix' (--in-prefix)" if method == "stereoseq" else ""))
    msg = (f"ERROR: {len(problems)} sample(s) have no transcript source:\n" + "\n".join(problems)
           + "\nEach sample needs one of:\n" + "\n".join(f"  - {w}" for w in ways))
    # Sheet columns were already reported in full when the sheet was read (build_config).
    reported = unknown & cfg.get("_sheet_unknown_reported", set())
    if reported:
        msg += (f"\nThe unrecognized sample-sheet column(s) reported above "
                f"({', '.join(sorted(reported))}) are ignored, and are the likely cause.")
    if unknown - reported:
        msg += (f"\nUnrecognized sample key(s), ignored: {', '.join(sorted(unknown - reported))}. "
                f"Check the spelling against the recognized ones: {', '.join(sorted(KNOWN_SAMPLE_KEYS))}.")
    sys.exit(msg)


# ---------------------------------------------------------------------------
# Command builders
# ---------------------------------------------------------------------------

def ingest_feature_filter_flags(cfg, single_filter=False, sge_platform=None):
    """Feature filters for the ingest step (sge_convert / reformat_cosmx / reformat_atera /
    the Stereo-seq cell-bin conversion), i.e. the step that writes the transcript TSV.

    A feature dropped here never reaches any later stage — it is absent from the transcript
    TSV, the feature list, the packaged tiles and the browser's gene list. That is the whole
    difference from the factor-analysis filters (see feature_filter_flags), which leave the
    data complete and narrow only the model fitting; the two are independent.

    With no ingest filter set, an empty exclude regex is passed explicitly so that
    sge_convert's per-platform default (e.g. Xenium's negative-probe pattern) does not
    silently reintroduce filtering.

    With `single_filter` (the MEX routes of sge_convert, where spatula convert-sge takes one
    include and one exclude filter), a feature list and a regex of the same polarity cannot
    both be passed: an explicitly chosen regex is an error, and the default exclude regex
    gives way to the list.
    """
    keys = {"--include-feature-list": "ingest_include_feature_list",
            "--exclude-feature-list": "ingest_exclude_feature_list",
            "--include-feature-regex": "ingest_include_feature_regex",
            "--exclude-feature-regex": "ingest_exclude_feature_regex"}
    vals = {key: cfg.get(key) for key in keys.values()}
    if single_filter:
        for pol in ("include", "exclude"):
            lkey, rkey = f"ingest_{pol}_feature_list", f"ingest_{pol}_feature_regex"
            if not (vals[lkey] and vals[rkey]):
                continue
            if f"--ingest-{pol}-feature-regex" in cfg.get("_ingest_filters_explicit", []):
                sys.exit(f"ERROR: --ingest-{pol}-feature-list and --ingest-{pol}-feature-regex cannot "
                         f"be combined on platform '{sge_platform}' (spatula convert-sge takes one "
                         f"{pol} filter). Use one, or merge them into one list with "
                         f"'cartloader feature_select'.")
            vals[rkey] = None
            if not cfg.get("_ingest_default_regex_noted"):
                cfg["_ingest_default_regex_noted"] = True
                print(f"NOTE: the default ingest exclude regex is not applied on {sge_platform}: an "
                      f"--ingest-exclude-feature-list is given and this platform takes one exclude "
                      f"filter.", file=sys.stderr)
    parts = [f'{flag} "{vals[key]}"' if "regex" in flag else f"{flag} {vals[key]}"
             for flag, key in keys.items() if vals[key]]
    if not vals["ingest_exclude_feature_regex"]:
        parts.append('--exclude-feature-regex ""')
    return parts


# Sample inputs whose consumers read CSV/TSV only: the raw transcript goes to sge_convert
# --in-csv, and the cell roles to spatula / the per-sample importers' --csv-* readers. A
# `.parquet` given for one of them (Xenium ships transcripts.parquet, cells.parquet and
# cell_boundaries.parquet beside the .csv.gz files) is converted to .csv.gz first.
PARQUET_CONVERTIBLE_ROLES = ("xy", "boundaries", "clusters")


def _is_parquet(path):
    return isinstance(path, str) and path.lower().endswith(".parquet")


def plan_parquet_conversions(s, sge_dir, cfg):
    """Convert this sample's .parquet inputs (raw_transcript and the CSV-only roles) to
    .csv.gz under <sge_dir>/parquet2csv/ with `cartloader parquet_to_csv_rapid`, rewriting
    the sample's paths to the converted files. Returns the shell commands (empty when
    nothing needs converting); the caller makes them an ingest-stage target that every
    consumer depends on. A failed or empty conversion aborts the run with an explicit
    error rather than letting a downstream reader choke on the parquet."""
    res = cfg["resources"]
    out_dir = os.path.join(sge_dir, "parquet2csv")
    cmds = []
    items = [("raw_transcript", s.get("raw_transcript"))] + \
            [(r, s["roles"].get(r)) for r in PARQUET_CONVERTIBLE_ROLES]
    for role, path in items:
        if not _is_parquet(path):
            continue
        out = os.path.join(out_dir, os.path.basename(path)[:-len(".parquet")] + ".csv.gz")
        print(f"NOTE: sample {s['id']}: '{role}' is a parquet file ({path}); it will be converted "
              f"to {out} with 'cartloader parquet_to_csv_rapid' before it is used.", file=sys.stderr)
        cmds.append(f"echo 'Converting parquet to csv.gz ({role}): {path} -> {out}'")
        cmds.append(f"cartloader parquet_to_csv_rapid --in-parquet {path} --out-csv-gz {out} "
                    f"--threads {res['threads']} || {{ rm -f {out}; "
                    f"echo 'ERROR: parquet -> csv.gz conversion failed for {path} ({role} of sample {s['id']})' >&2; exit 1; }}")
        cmds.append(f"[ -s {out} ] || {{ echo 'ERROR: parquet -> csv.gz conversion of {path} produced no output ({out})' >&2; exit 1; }}")
        if role == "raw_transcript":
            s["raw_transcript"] = out
        else:
            s["roles"][role] = out
    return cmds


def cmd_sge_convert(cfg, sge_dir, s):
    ing = cfg.get("ingest", {})
    res = cfg["resources"]
    in_dir = s.get("in_dir")
    sp = ing.get('sge_platform', cfg['platform'])
    parts = ["cartloader", "sge_convert",
             f"--platform {sp}",
             f"--out-dir {sge_dir}", f"--n-jobs {res['n_jobs']}",
             f"--pigz-threads {res['threads']}", "--gzip pigz"]
    # An explicit raw transcript CSV (single-sample --in-transcript) is ingested
    # directly and takes precedence over in_dir autodetection.
    raw_tx = s.get("raw_transcript")
    # sge_convert reads MEX input (one include/exclude filter each) on these routes.
    mex_route = sp in ("10x_visium_hd", "illumina") or (sp == "seqscope" and not raw_tx)
    parts.extend(ingest_feature_filter_flags(cfg, single_filter=mex_route, sge_platform=sp))
    if raw_tx:
        parts.append(f"{ing.get('raw_input_flag', '--in-csv')} {raw_tx}")
        # A parquet raw transcript was converted to a comma-separated .csv.gz (see
        # plan_parquet_conversions); platforms whose preset reads tab-separated input
        # need the delimiter spelled out.
        from_parquet = os.path.dirname(raw_tx) == os.path.join(sge_dir, "parquet2csv")
        if (from_parquet and sp not in ("10x_xenium", "cosmx_smi", "vizgen_merscope")
                and not any(str(f).startswith("--csv-delim") for f in ing.get("extra_flags", []))):
            parts.append("--csv-delim ,")
    # inputs taken from resolved sample roles, e.g. illumina's --in-mex from the
    # `mex` role (a mex_dir sample-sheet column) since its layout is not standardized.
    for flag, role in ing.get("input_roles", {}).items():
        val = s["roles"].get(role)
        if not val:
            sys.exit(f"ERROR: {cfg['platform']} ingest needs the '{role}' role for {flag}; give it "
                     f"as a '{role}' (or '{role}_dir') column of a --samples sheet"
                     + (" or put it in in_dir." if _role_detectable(cfg, role)
                        else "; this platform does not look for it inside in_dir."))
        if isinstance(val, dict):
            sys.exit(f"ERROR: {cfg['platform']} ingest expects a single path for the '{role}' role "
                     f"for {flag}, not a bcd/ftr/mtx triple.")
        parts.append(f"{flag} {val}")
    # A platform whose whole input IS the directory (SeqScope: --in-dir is the MEX
    # directory holding barcodes/features/matrix, with no standard parent layout).
    # Skipped when the sample names a raw transcript instead: that is a second, complete
    # input route (SeqScope's raw per-molecule TSV via --raw-transcript), not a supplement
    # to the directory, so requiring --in-dir as well would be wrong.
    if ing.get("in_dir_flag") and not raw_tx:
        if not in_dir:
            sys.exit(f"ERROR: {cfg['platform']} ingest reads its input directory directly; "
                     f"provide it with --in-dir <dir> (or an 'in_dir' sample-sheet column).")
        parts.append(f"{ing['in_dir_flag']} {in_dir}")
    if not raw_tx and "autodetect" in ing:
        if not in_dir:
            names = ", ".join(c["file"] for c in ing["autodetect"])
            sys.exit(f"ERROR: {cfg['platform']} ingest needs a transcript input. Provide it explicitly "
                     f"with --in-transcript <raw CSV>, or point --in-dir at a directory containing one "
                     f"of: {names}.")
        chosen = None
        for cand in ing["autodetect"]:
            p = os.path.join(in_dir, cand["file"])
            if os.path.exists(p):
                chosen = (cand["flag"], p); break
        if chosen is None:
            cand = ing["autodetect"][0]
            chosen = (cand["flag"], os.path.join(in_dir, cand["file"]))
        parts.append(f"{chosen[0]} {chosen[1]}")
    for flag, rel in ing.get("inputs", {}).items():
        if in_dir:
            parts.append(f"{flag} {os.path.join(in_dir, rel)}")
    # Per-input-column name overrides (the input files may use non-standard column names).
    for key, val in ing.get("csv_colnames", {}).items():
        flag = CSV_COLNAME_FLAGS.get(key)
        if flag and val:
            parts.append(f"{flag} {val}")
    # Columns to carry through beyond X/Y/gene/count. A declared transcript cell-id
    # column is kept first so it lands at column 5 (X, Y, gene, count, cell_id) — the
    # position the cell decode reads (run_ficture2_multi_cells --colidx-cell-id 5).
    others = list(ing.get("csv_colnames_others", []))
    if ing.get("csv_colname_cell"):
        others = [ing["csv_colname_cell"]] + [c for c in others if c != ing["csv_colname_cell"]]
    if others:
        parts.append("--csv-colnames-others " + " ".join(others))
    # Read the transcript cell-id column as text, so a numeric id column with missing
    # values is not turned into floats (17 -> "17.0").
    if ing.get("csv_colname_cell"):
        parts.append(f"--csv-colnames-str {ing['csv_colname_cell']}")
    # Random jitter (um) added to X and Y as the transcript TSV is written. Both
    # sge_convert routes accept it -- spatula convert-sge for MEX input, sge_format_generic
    # for CSV input -- so every platform whose ingest method is sge_convert supports it
    # (build_config rejects the platforms whose ingest is something else).
    if ing.get("jitter_xy"):
        parts.append(f"--jitter-xy {ing['jitter_xy']}")
    # Coordinate units per um in the raw input. Only passed when the profile/config/CLI
    # names one: left out, sge_convert applies its own per-platform default (e.g. the
    # Illumina barcode-unit detection), which is the better answer than a blanket 1.
    if ing.get("units_per_um") is not None:
        parts.append(f"--units-per-um {ing['units_per_um']}")
    parts.extend(ing.get("extra_flags", []))
    return " ".join(p for p in parts if p)


def cmd_reformat(cfg, sge_dir, sid, in_dir):
    """Custom reformat ingest (`cartloader <ingest.method>`, see REFORMAT_METHODS): turn the
    platform's raw files into the transcript TSV + companion role files declared in
    ingest.produces -- CosMx *_tx_file/*_metadata_file/*-polygons CSVs, or an Atera bundle's
    *.zarr.zip files. `in_dir_flag` passes the sample's in_dir itself (Atera reads a fixed
    bundle layout); `inputs` patterns are globbed against in_dir at plan time so a missing
    file fails early."""
    ing = cfg.get("ingest", {})
    method = ing["method"]
    if not in_dir:
        sys.exit(f"ERROR: {cfg['platform']} ingest requires a sample 'in_dir'.")
    parts = ["cartloader", method]
    if ing.get("in_dir_flag"):
        parts.append(f"{ing['in_dir_flag']} {in_dir}")
    for flag, pattern in ing.get("inputs", {}).items():
        if not pattern:      # a config may null out an optional input to drop it
            continue
        matches = sorted(glob.glob(os.path.join(in_dir, pattern)))
        if not matches:
            avail = ", ".join(sorted(os.listdir(in_dir))) if os.path.isdir(in_dir) else "(not a directory)"
            sys.exit(f"ERROR: {cfg['platform']} ingest: no file matching '{pattern}' for {flag} in {in_dir}.\n"
                     f"       Files present: {avail}\n"
                     f"       Override the glob via the config 'ingest.inputs' block (e.g. "
                     f"{{\"ingest\": {{\"inputs\": {{\"{flag}\": \"*your_suffix.csv.gz\"}}}}}}).")
        if len(matches) > 1:
            names = ", ".join(os.path.basename(m) for m in matches)
            sys.exit(f"ERROR: {cfg['platform']} ingest: pattern '{pattern}' for {flag} matched multiple files in "
                     f"{in_dir}: {names}.\n       Make the pattern more specific in 'ingest.inputs'.")
        parts.append(f"{flag} {matches[0]}")
    parts.append(f"--out {os.path.join(sge_dir, sid)}")
    # The Atera reformat converts transcript chunks in parallel.
    if method == "reformat_atera":
        parts.append(f"--threads {cfg['resources']['threads']}")
    # Same ingest-level feature filters as sge_convert; this step writes the transcript TSV,
    # so a filtered feature never enters the run. (No platform default to suppress here, so
    # an empty exclude regex is simply a no-op.)
    parts.extend(ingest_feature_filter_flags(cfg))
    parts.extend(ing.get("extra_flags", []))
    return " ".join(parts)


def cmds_stereoseq_ingest(cfg, sge_dir, s):
    """Stereo-seq ingest: SAW expands the binary GEFs into text GEMs, which are then
    read by the ordinary pixel path. Returns (commands, cell_tsv or None).

    Two GEMs are produced from the same run:

      * `{prefix}.tissue.gef` -> a bin1 GEM (one row per 0.5um position per gene). This
        is the pixel-level transcript; sge_convert ingests it with --units-per-um 2 so
        the 0.5um grid lands in um.
      * `{prefix}.cellbin.gef` -> a cell-bin GEM, the subset of MIDs that segmentation
        placed inside a cell. Its coordinates cannot be mapped back onto the bin1 rows,
        so it is NOT merged into the transcript: it becomes a standalone pixel TSV that
        the cells stage feeds to run_ficture2_multi_cells as a --tsv-list entry.

    The GEMs are tens of GB of text, so each is deleted as soon as it has been read.
    A re-run therefore re-invokes SAW; that is the tradeoff for not parking the
    intermediates on disk for the life of the output tree.
    """
    ing = cfg.get("ingest", {})
    saw = cfg["saw"]
    gef = s["roles"].get("gef")
    if not gef:
        sys.exit(f"ERROR: stereo-seq ingest for sample '{s['id']}' found no "
                 f"{ing.get('gef_suffix', '.tissue.gef')} input. Point --in-prefix at the "
                 f"sample prefix (e.g. --in-prefix /data/C04687E314), or give the path in a "
                 f"'gef' sample-sheet column. To skip SAW entirely, supply a pre-converted "
                 f"'transcript' TSV (and a 'cell_tsv' for cell analysis) instead.")
    # SAW is needed only here, where a GEF is actually converted; a sample that
    # supplies a pre-converted transcript never reaches this function.
    if not saw:
        sys.exit(f"ERROR: converting the .gef inputs for sample '{s['id']}' needs the SAW "
                 f"binary; provide it via --saw <path to saw>. To skip SAW, supply a "
                 f"pre-converted 'transcript' TSV (and 'cell_tsv') instead of a GEF.")

    bin1_gem = os.path.join(sge_dir, "bin1.gem")
    cmds = [f"{saw} convert gef2gem --bin-size 1 --gef {gef} --gem {bin1_gem}",
            cmd_sge_convert(cfg, sge_dir, {**s, "raw_transcript": bin1_gem}),
            f"rm -f {bin1_gem}"]

    cellbin_gef = s["roles"].get("cellbin_gef")
    if not cellbin_gef:
        return cmds, None

    # The cell clusters are projected onto the model trained from the bin1 features, so
    # --check-features fails the run on a feature-naming mismatch between the two GEMs
    # rather than letting it surface as a decode over near-empty cells.
    cellbin_gem = os.path.join(sge_dir, "cellbin.gem")
    cell_tsv = os.path.join(sge_dir, "cellbin.tsv")
    # Must match sge_convert's --out-feature default (singular "feature.clean.tsv.gz").
    feature_f = os.path.join(sge_dir, ing.get("feature_file", "feature.clean.tsv.gz"))
    conv = ["cartloader", "convert_stereoseq_cellbin",
            f"--in-gem {cellbin_gem}", f"--out {cell_tsv}",
            f"--units-per-um {ing.get('units_per_um', 2)}",
            f"--check-features {feature_f}"]
    # The cell-bin GEM is a second ingest product of the same run, so it takes the same
    # ingest filters as bin1: without them the cells would carry features the pixel-level
    # transcript (and the model trained on it) no longer has.
    conv.extend(ingest_feature_filter_flags(cfg))
    # Carry the same feature/count column overrides sge_convert used for bin1 so the
    # cellbin GEM is read with matching columns (e.g. protein GEFs use MIDCount, not
    # the ExonCount default).
    feature_col = ing.get("csv_colnames", {}).get("feature")
    if feature_col:
        conv.append(f"--colname-feature {feature_col}")
    count_col = ing.get("csv_colnames", {}).get("count")
    if count_col:
        conv.append(f"--colname-count {count_col}")
    cmds += [f"{saw} convert gef2gem --cellbin-gef {cellbin_gef} --gef {gef} --cellbin-gem {cellbin_gem}",
             " ".join(conv),
             f"rm -f {cellbin_gem}"]
    return cmds, cell_tsv


def cmd_tsv_add_cell_id(cfg, in_tsv, out_tsv, boundaries):
    """Append a cell_id column to the ingested transcript by assigning each transcript
    to the cell-boundary polygon that contains it (point-in-polygon). MERFISH
    transcripts carry no per-transcript cell assignment (unlike CosMx, whose reformat
    writes one), so this reproduces the CosMx transcript contract (X, Y, gene, count,
    cell_id) that the standard cell decode (run_ficture2_multi_cells) consumes. The
    boundary CSV's cell-id/vertex columns come from the profile's roles.boundaries."""
    ing = cfg.get("ingest", {})
    ac = ing.get("assign_cell_id")
    ac = ac if isinstance(ac, dict) else {}
    bnd = cfg.get("roles", {}).get("boundaries", {})
    res = cfg["resources"]
    parts = [SPATULA_BIN, "tsv-add-cell-id",
             f"--tsv {in_tsv}", f"--out {out_tsv}",
             f"--boundaries-csv {boundaries}",
             f"--colname-x {ac.get('colname_x', 'X')}",
             f"--colname-y {ac.get('colname_y', 'Y')}",
             f"--csv-colname-cell-id {bnd.get('colname_cell', 'cell_id')}",
             f"--csv-colname-x {bnd.get('colname_x', 'vertex_x')}",
             f"--csv-colname-y {bnd.get('colname_y', 'vertex_y')}",
             f"--threads {res['threads']}"]
    if ac.get("expand_um"):
        # assign a transcript outside every polygon to the nearest cell within this
        # distance (µm); off by default (transcripts outside all cells stay UNASSIGNED).
        parts.append(f"--expand-um {ac['expand_um']}")
    return " ".join(parts)


def cmd_filter_tsv_polygon(in_tsv, out_prefix, geojson):
    """Keep only the transcripts inside the sample's GeoJSON polygon(s) (spatula filter-tsv
    --polygon), writing <out_prefix>.tsv.gz with every input column intact (cell_id etc.).
    The polygon must be in the ingested transcript's coordinates (um, after units-per-um
    scaling), since it is applied to the X/Y columns of the ingested TSV. filter-tsv also
    writes <out_prefix>.features.tsv.gz and <out_prefix>.minmax.tsv; neither is consumed
    here, as FICTURE tiling recomputes both from the filtered transcript."""
    return " ".join([SPATULA_BIN, "filter-tsv", f"--in-tsv {in_tsv}",
                     f"--out-prefix {out_prefix}", "--tsv-suffix .tsv.gz",
                     f"--polygon {geojson}"])


def cmd_convert_cellxgene(cfg, csv_path, mex_dir):
    """Convert a cell-by-gene matrix CSV (e.g. MERSCOPE cell_by_gene.csv) into a MEX
    directory (barcodes/features/matrix). The produced dir becomes the sample's `mex`
    role, which drives the cell decode's clustering (mex2sptsv) — independent of, and
    taking precedence over, the transcript/boundary cell-count path."""
    res = cfg["resources"]
    ing = cfg.get("ingest", {})
    parts = ["cartloader", "convert_cellxgene",
             f"--csv {csv_path}", f"--out-dir {mex_dir}",
             "--gzip pigz", f"--threads {res['threads']}"]
    if ing.get("cellxgene_blank_prefix"):
        parts.append(f"--blank-prefix {ing['cellxgene_blank_prefix']}")
    return " ".join(parts)


def feature_filter_flags(cfg):
    """FICTURE feature restriction for the pixel factor analysis (run_ficture2_multi).

    run_ficture2_multi resolves these into a feature list and passes it to `lda4hex
    --features`, so they restrict the *model* only: the tiled transcript, the packaged
    feature list, and the hexagon counts keep every gene. A list and a regex combine.

    Deliberately NOT forwarded to the cell path. There the same FICTURE restriction reaches
    clustering through projection onto this (already --features-restricted) pixel model,
    while the cell *counts* get the ingest filter instead (see cells_count_filter_flags), so
    FICTURE-excluded and non-HVG genes stay in the cell pseudobulk and DE.
    """
    parts = []
    if cfg.get("include_feature_list"):
        parts.append(f"--include-feature-list {cfg['include_feature_list']}")
    if cfg.get("exclude_feature_list"):
        parts.append(f"--exclude-feature-list {cfg['exclude_feature_list']}")
    if cfg.get("exclude_feature_regex"):
        parts.append(f"--exclude-feature-regex \"{cfg['exclude_feature_regex']}\"")
    return parts


def cells_count_filter_flags(cfg):
    """Ingest-level feature filters for the cell count matrices (run_ficture2_multi_cells).

    These flags reach `mex2sptsv` / `pixel2sptsv`, i.e. the per-cell COUNTS, so they must be
    the *ingest* exclusions (technical artifacts), never the FICTURE ones. Two reasons:
      * a MEX-derived cell (cell_by_gene, or an external mex role) never passes through
        sge_convert, so this is the only place its Neg/BLANK/etc. are removed — closing the
        gap where the transcript was ingest-filtered but the MEX was not;
      * omitting the FICTURE exclude/include keeps those genes in the cell counts, so they
        reappear in the pseudobulk (sptsv2model, unrestricted) and DE, per design. The
        FICTURE restriction still governs clustering, via the projected pixel model.
    """
    keys = {"--include-feature-list": "ingest_include_feature_list",
            "--exclude-feature-list": "ingest_exclude_feature_list",
            "--include-feature-regex": "ingest_include_feature_regex",
            "--exclude-feature-regex": "ingest_exclude_feature_regex"}
    parts = []
    for flag, key in keys.items():
        if cfg.get(key):
            parts.append(f'{flag} "{cfg[key]}"' if "regex" in flag else f"{flag} {cfg[key]}")
    return parts


def cmd_ficture_analysis(a, in_list, fic_dir, cfg):
    res = cfg["resources"]
    parts = ["cartloader", "run_ficture2_multi",
             f"--in-list {in_list}", f"--out-dir {fic_dir}",
             f"--width {a['width']}", f"--threads {res['threads']}",
             f"--n-jobs {res['n_jobs']}", "--gzip pigz"]
    if res.get("max_ram_gb") is not None:
        parts.append(f"--max-ram-gb {res['max_ram_gb']}")
    if cfg.get("_skip_umap_png"):
        parts.append("--skip-umap-png")
    if a.get("mode") == "prepare":
        # Tiling only: no model is trained or projected, and the manifest it writes
        # carries just the tiled transcript for packaging (--no-ficture).
        parts.append("--prepare-only")
    elif a.get("mode") == "project":
        parts += [f"--pretrained-model {a['model']}", f"--model-id {a['id']}"]
    else:
        parts.append(f"--n-factor {a['n_factor']}")
        if a.get("model_id"):
            parts.append(f"--model-id {a['model_id']}")
        if a["cooc_init"]:
            parts.append(f"--cooc-init {','.join(a['cooc_init'])}")
            if a.get("cooc_graph"):
                parts.append(f"--cooc-graph {a['cooc_graph']}")
            if a.get("cooc_graph") == "pixel":
                parts.append(f"--cooc-pixel-size {a['cooc_pixel_size']}")
    if a.get("min_ct_per_unit_hexagon") is not None:
        parts.append(f"--min-ct-per-unit-hexagon {a['min_ct_per_unit_hexagon']}")
    if a.get("min_ct_per_unit_train") is not None:
        parts.append(f"--min-ct-per-unit-train {a['min_ct_per_unit_train']}")
    if a.get("min_ct_per_feature_hexagon") is not None and a.get("mode") != "prepare":
        parts.append(f"--min-ct-per-feature-hexagon {a['min_ct_per_feature_hexagon']}")
    if a.get("decode_scale"):
        parts.append(f"--decode-scale {a['decode_scale']}")
    if cfg.get("_sm_pixel"):   # single-molecule for pixel FICTURE (default ON)
        parts.append("--single-molecule")
    s10 = cfg.get("_segment_10x")
    if s10 is not None:        # 10x MEX export of the hexagon files (see build_config)
        parts.append("--segment-10x")
        if s10.get("widths"):
            parts.append(f"--segment-width-10x {s10['widths']}")
    if cfg.get("tile_size") is not None:
        parts.append(f"--tile-size {cfg['tile_size']}")
    if cfg.get("tile_buffer") is not None:
        parts.append(f"--tile-buffer {cfg['tile_buffer']}")
    if cfg.get("min_ct_per_feature_prepare") is not None:
        parts.append(f"--min-ct-per-feature-prepare {cfg['min_ct_per_feature_prepare']}")
    parts.extend(feature_filter_flags(cfg))
    return " ".join(parts)


def cmd_cells(ca, list_files, fic_dir, model_path, cfg, fit_width=None, meta=None):
    res = cfg["resources"]
    parts = ["cartloader", "run_ficture2_multi_cells", "--all",
             f"--out-prefix {ca['id']}", f"--out-dir {fic_dir}",
             f"--threads {res['threads']}", f"--n-jobs {res['n_jobs']}",
             f"--pretrained-model {model_path}", "--gzip pigz"]
    if fit_width is not None:
        # decode the cell factors at the projected model's hexagon width, as the pixel
        # FICTURE decode does (run_ficture2_multi_cells' own default is 18 um)
        parts.append(f"--decode-fit-width {fit_width}")
    if res.get("max_ram_gb") is not None:
        parts.append(f"--max-ram-gb {res['max_ram_gb']}")
    if cfg.get("_skip_umap_png"):
        parts.append("--skip-umap-png")
    xy_cfg = cfg.get("roles", {}).get("xy", {})
    for role, path in list_files.items():
        parts.append(f"{ROLE_LIST_FLAG[role]} {path}")
        if role == "xy":
            parts.append(f"--xy-colname-x {xy_cfg.get('colname_x', 'X')}")
            parts.append(f"--xy-colname-y {xy_cfg.get('colname_y', 'Y')}")
            # Cell-id column of the xy metadata file: a role-level colname_cell wins
            # (may be "" for an unnamed pandas-index first column, e.g. MERFISH cell
            # metadata), else the global --colname-cell, else the tool default (cell_id).
            cell_col = xy_cfg.get("colname_cell", cfg.get("colname_cell"))
            if cell_col is not None:
                parts.append(f"--xy-colname-cell-id '{cell_col}'")
        if role == "boundaries":
            # A boundaries `format` opts the decode into deriving per-cell centroids from
            # the polygons (for samples that have boundaries but no cell XY, e.g. default
            # Visium HD segmentation). Without it, boundaries stay pass-through.
            bnd = cfg.get("roles", {}).get("boundaries", {})
            if bnd.get("format"):
                parts.append(f"--boundaries-format {bnd['format']}")
                if bnd.get("cell_id_format"):
                    parts.append(f"--boundaries-cell-id-format '{bnd['cell_id_format']}'")
                if bnd.get("cell_id_prop"):
                    parts.append(f"--boundaries-cell-id-prop {bnd['cell_id_prop']}")
                if bnd.get("units_key"):
                    parts.append(f"--boundaries-units-key {bnd['units_key']}")
    if cfg.get("_sm_cells"):   # single-molecule for cell decode (default OFF)
        parts.append("--single-molecule")
    # Count thresholds are applied after feature filtering, so a run restricted to a small
    # panel usually wants them lowered (see cell_defaults / --min-ct-per-unit-cell).
    for old, new in (("min_cell_count", "min_ct_per_unit_cell"), ("min_feature_count", "min_ct_per_feature_cell_sample")):
        if old in ca:
            sys.exit(f"ERROR: cell analysis '{ca['id']}': '{old}' was renamed to '{new}' "
                     "(cell_analyses / cell_defaults).")
    if ca.get("min_ct_per_unit_cell") is not None:
        parts.append(f"--min-ct-per-unit-cell {ca['min_ct_per_unit_cell']}")
    if ca.get("min_ct_per_feature_cell_sample") is not None:
        parts.append(f"--min-ct-per-feature-cell-sample {ca['min_ct_per_feature_cell_sample']}")
    # Cell counts get the ingest filter, NOT the FICTURE filter: FICTURE-excluded / non-HVG
    # genes must survive into the cell pseudobulk and DE (the FICTURE restriction reaches
    # clustering via the projected pixel model instead). See cells_count_filter_flags.
    parts.extend(cells_count_filter_flags(cfg))
    if meta:
        # Clusters converted from a `metadata` table (convert_cell_metadata): the ids are
        # 0-based, and cells without a label are not part of the analysis.
        if "--zero-based-clust-id" not in (ca.get("extra_flags") or []):
            parts.append("--zero-based-clust-id")
        parts.append("--drop-unclustered-cells")
        if meta.get("umap"):
            parts.append(f"--umap-tsv {meta['umap']}")
    # Escape hatch for run_ficture2_multi_cells flags this builder does not model. Needed
    # in practice by `lists`-supplied clusters: cluster ids are assumed 1-based and are
    # decremented, so externally assigned 0-based labels need --zero-based-clust-id here.
    parts.extend(ca.get("extra_flags", []))
    return " ".join(parts)


def cmd_cartload(fic_sample_dir, cart_dir, sid, cfg, cell_params, cell_fit=False):
    cart = cfg.get("cartload", {})
    res = cfg["resources"]
    parts = ["cartloader", "run_cartload2",
             f"--fic-dir {fic_sample_dir}", f"--out-dir {cart_dir}",
             f"--id {sid}", f"--n-jobs {res['n_jobs']}", f"--threads {res['threads']}",
             "--colname-count count", "--gzip pigz"]
    if res.get("max_ram_gb"):   # also bounds the punkst tile-op jobs of packaging
        parts.append(f"--max-ram-gb {res['max_ram_gb']}")
    if cell_params:
        parts.append("--in-cell-params " + " ".join(cell_params))
    parts.extend(pmtiles_backend_flags(cart))
    if cart.get("sge_scale"):
        parts.append(f"--sge-scale {cart['sge_scale']}")
    if cart.get("bin_count") is not None:
        parts.append(f"--bin-count {cart['bin_count']}")
    parts.extend(point_tile_limit_flags(cart))
    if cell_fit:   # --cell-fit: package the fit named by the cell manifests
        parts.append("--cell-fit")
    if cfg.get("_skip_umap_png"):
        parts.append("--skip-umap-png")
    return " ".join(parts)


def cmd_record_alias(cart_dir, catalog_path, oid, alias_path):
    """Deploy a companion alias (manual factor labels) beside a projection model or a
    cell analysis: copy it into `cart_dir` as `<oid>-alias.tsv` and record it under the
    factor's `alias` key in `catalog_path`. Distinct from the AI-generated `alias_ai` that
    anno_cartload_folder writes (which skips a factor already carrying `alias`); supplied
    via an `alias` field on a ficture or cell_analyses entry."""
    dst = f"{oid}-alias.tsv"
    return [
        f"cp {alias_path} {os.path.join(cart_dir, dst)}",
        f"python3 -c \"from cartloader.utils.cartload_helper import record_catalog_alias; "
        f"record_catalog_alias('{catalog_path}', '{oid}', '{dst}')\"",
    ]


def cmd_record_catalog_name(catalog_path, fid, name):
    """Set a factor's human-readable `name` in a catalog. The factor **id** is untouched —
    every file name, asset key and cross-reference keeps using it; this is only the label
    shown for the layer. Without it a cell analysis displays its bare id (factor_id_to_name
    passes a non-FICTURE id through), and the multi-catalog's cell factors carry no name at
    all. Unrelated to `alias`, which points at a companion factor-label TSV."""
    return (f"python3 -c \"from cartloader.utils.cartload_helper import record_catalog_name; "
            f"record_catalog_name('{catalog_path}', '{fid}', '{name}')\"")


def cell_display_names(active_cells):
    """(analysis_id, name) for the active cell analyses that declare a display name."""
    return [(c["id"], c["name"]) for c in active_cells if c.get("name")]


def cell_aliases(active_cells):
    """(analysis_id, normalized alias path, contributing sample ids) for the active cell
    analyses that declare an alias (see write_cell_alias)."""
    return [(c["id"], c["alias"], c["sids"]) for c in active_cells if c.get("alias")]


def cmd_cartload_multi(fic_dir, cart_root, multi_id, cfg, cell_fit=False):
    """Package all samples of a joint run via run_cartload2_multi (one call,
    parallel internally, writes per-sample dirs + multi-catalog.yaml)."""
    cart = cfg.get("cartload", {})
    res = cfg["resources"]
    parts = ["cartloader", "run_cartload2_multi",
             f"--fic-dir {fic_dir}", f"--out-dir {cart_root}", f"--id {multi_id}",
             f"-j {res['n_jobs']}", f"--threads {res['threads']}",
             "--colname-count count", "--gzip pigz"]
    if res.get("max_ram_gb"):   # also bounds the punkst tile-op jobs of packaging
        parts.append(f"--max-ram-gb {res['max_ram_gb']}")
    parts.extend(pmtiles_backend_flags(cart))
    if cart.get("sge_scale"):
        parts.append(f"--sge-scale {cart['sge_scale']}")
    if cart.get("bin_count") is not None:
        parts.append(f"--bin-count {cart['bin_count']}")
    parts.extend(point_tile_limit_flags(cart))
    if cell_fit:   # --cell-fit: package the fit named by the cell manifests
        parts.append("--cell-fit")
    if cfg.get("_skip_umap_png"):
        parts.append("--skip-umap-png")
    return " ".join(parts)


# ---------------------------------------------------------------------------
# Image / import planning
# ---------------------------------------------------------------------------

def resolve_image_ops(cfg, s):
    """Return concrete image operations (source resolved, deduped by id)."""
    ops = []
    # Per-sample images take precedence over the profile's for the same id. They were named
    # for this sample (--images/--image, a sheet dapi/hne column, a sample's `images`), so
    # one that is dropped is reported; a profile entry that matches nothing is not.
    own = s.get("images", [])
    report = cfg.get("_report_images", True)   # off when the images stage is not selected
    seen = {}

    def named(spec):   # the file of an image as its entry names it, and where it was given
        return spec.get("_given") or f"{spec.get('source') or spec.get('match') or spec.get('suffix')}, --config"
    for n, spec in enumerate(own + cfg.get("images", [])):
        iid = spec.get("id")
        if iid in seen:
            if n < len(own) and report:
                say_for(cfg, f"WARNING: more than one image given for a sample has id '{iid}' "
                             f"(the id defaults to the type): the first ({seen[iid]}) is "
                             f"imported and the other ({named(spec)}) is not, for sample(s) ", s["id"],
                        ". Give each image its own 'id' to import both.")
            continue
        if "source" in spec:
            src = spec["source"]
            if s.get("in_dir") and not os.path.isabs(src) and not os.path.exists(src):
                cand = os.path.join(s["in_dir"], src)
                src = cand if os.path.exists(cand) else src
            if not os.path.exists(src):
                if n < len(own) and report:
                    say_for(cfg, f"WARNING: image '{iid}' ({spec['source']}) was not found (a relative "
                                 f"path is looked up in the working directory, then in the sample's "
                                 f"in_dir) and is not imported for sample(s) ", s["id"], ".")
                continue
        elif "suffix" in spec:   # appended to the sample's in_prefix
            src = first_existing(s["in_prefix"] + spec["suffix"]) if s.get("in_prefix") else None
            if not src:
                continue
        else:  # match relative to in_dir (a glob picks its first match, e.g. *_he_image.ome.tif)
            src = first_glob(s["in_dir"], spec["match"]) if s.get("in_dir") else None
            if not src:
                continue
        seen[iid] = named(spec)
        ops.append({**{k: v for k, v in spec.items() if k != "_given"}, "source": src,
                    "_own": n < len(own), "_named": named(spec)})
    return ops


def catalog_image_line(cfg, catalog, iid, cart_dir):
    """Append an image entry to the catalog. When --skip-image-errors is on, only
    add it if the PMTiles actually exists, so a skipped corrupt image is left out
    of the catalog instead of leaving a dangling reference."""
    line = f"echo '    {iid}: {iid}.pmtiles' >> {catalog}"
    if cfg.get("_skip_image_errors"):
        pmt = os.path.join(cart_dir, f"{iid}.pmtiles")
        return f"[ -f {pmt} ] && {line} || echo 'WARNING: image {iid} skipped; omitted from catalog' >&2"
    return line


def plan_images(cfg, s, cart_dir, multi, transcript=None):
    cmds = []
    catalog = os.path.join(cart_dir, "catalog.yaml")
    skip_img = "--skip-image-errors " if cfg.get("_skip_image_errors") else ""

    for op in resolve_image_ops(cfg, s):
        iid, kind, src = op["id"], op.get("kind", "single"), op["source"]
        if kind == "prebuilt":
            dst = os.path.join(cart_dir, iid + '.pmtiles')
            if _truthy(op.get("flip_y")):
                # Built with the GeoTIFF north-up convention (row r at y = -r): mirror it
                # about y = 0 so it lines up with cartloader's layers (row r at y = +r).
                cmds.append(f"cartloader image_pmtiles_flip_y --in-pmtiles {src} --out-pmtiles {dst} "
                            f"--threads {cfg['resources']['threads']}")
            else:
                cmds.append(f"cp {src} {dst}")
        elif kind == "xenium_hne":
            # H&E placed by a 10x alignment CSV (3x3 affine from H&E pixels onto morphology
            # pixels; `alignment` is a glob under in_dir). `morphology_px_json`/`_key` name the
            # morphology pixel size (um), from which the H&E pixel size follows; without them
            # it is read from the H&E OME-TIFF metadata.
            aln = first_glob(s["in_dir"], op["alignment"],
                             f"It is the alignment CSV of H&E image '{iid}'; keep only the one "
                             f"that belongs to it in the directory.") if s.get("in_dir") else None
            if not aln:
                print(f"WARNING: sample {s['id']}: H&E image '{iid}' ({src}) is not imported: no "
                      f"alignment CSV matching '{op['alignment']}' in its in_dir.", file=sys.stderr)
                continue
            parts = [f"cartloader image_xenium_hne2pmtiles --tif {src} --csv {aln}",
                     f"--out-prefix {os.path.join(cart_dir, iid)}",
                     f"--threads {cfg['resources']['threads']} --remove-intermediate-files"]
            if cfg["resources"].get("max_ram_gb"):
                parts.append(f"--max-ram-gb {cfg['resources']['max_ram_gb']}")
            if op.get("morphology_px_json"):
                # Inlined: make runs each recipe line in its own shell.
                jpath = os.path.join(s["in_dir"], op["morphology_px_json"])
                warn_if_no_jq(cfg)
                parts.append(f"--morphology-px-size \"$(jq -r '.{op.get('morphology_px_key', 'pixel_size')}' {jpath})\"")
            cmds.append(" ".join(parts))
        elif kind == "rgb":
            cmds += _cmd_rgb_image(cfg, s, iid, src, cart_dir, op)
            continue  # _cmd_rgb_image appends its own catalog line
        else:  # single-channel colorized
            conv = "--ome2png " if op.get("convert", "ome2png") == "ome2png" else ""
            idef = cfg.get("image_defaults", {})
            # platform geometric transform (e.g. MERFISH --micron2pixel-csv), and
            # shrink/high-memory (per-image, else profile image_defaults for big mosaics).
            transform = f"{op['transform_flag']} {op['transform_path']} " if op.get("transform_path") else ""
            sfval = op.get("shrink_factor", idef.get("shrink_factor"))
            sf = f"--shrink-factor {sfval} " if sfval is not None else ""
            # multi-page z-stack: pick the middle page (by file name unless overridden). A
            # z-stack is large, so it also takes the high-memory path unless `high_memory`
            # is explicitly false.
            ump = op.get("use_middle_page")
            ump = default_use_middle_page(src) if ump is None else _truthy(ump)
            hm_val = op.get("high_memory", idef.get("high_memory"))
            hm_on = _truthy(hm_val) if hm_val is not None else ump
            hm = "--high-memory " if hm_on else ""
            # A plain (non-OME) TIFF carries no pixel size, so state the scale directly:
            # a Stereo-seq *_regist.tif at 0.5 um/pixel georeferences as px_per_um = 2.
            upp = op.get("um_per_pixel", idef.get("um_per_pixel"))
            tr = cfg.get("image_transform")
            if (tr and op.get("_own") and not transform and not upp and cfg.get("_report_images", True)
                    and tr["flag"] not in " ".join(op.get("extra_flags", []))):
                say_for(cfg, f"WARNING: image '{iid}' ({op['_named']}) has no transform ('{tr['column']}' / "
                             f"'transform'), which is what places a single-channel image on platform "
                             f"'{cfg['platform']}'; it is imported in its own pixel coordinates and "
                             f"will likely not line up with the transcripts, for sample(s) ", s["id"],
                        f". Give the image as an --images row / --image value with a '{tr['column']}' "
                        f"(or 'transform') field (in a --config image entry: \"extra_flags\": "
                        f"[\"{tr['flag']}\", \"<path>\"]), or state its um_per_pixel.")
            if upp:
                ppu = 1.0 / float(upp)
                transform += f"--px-per-um-x {ppu:g} --px-per-um-y {ppu:g} "
            extra_flags = list(op.get("extra_flags", []))
            if ump and "--use-middle-page" not in extra_flags:
                extra_flags.append("--use-middle-page")
            if hm_on and "--high-memory" in extra_flags:   # already emitted via hm
                extra_flags.remove("--high-memory")
            extra = " ".join(extra_flags)
            cmds.append(
                f"cartloader import_image {conv}{skip_img}--png2pmtiles --georeference "
                f"--in-img {src} --out-dir {cart_dir} --img-id {iid} "
                f"--upper-thres-quantile 0.95 --level 0 --colorize {op['color']} "
                f"--transparent-below 5 {transform}{sf}{hm}{extra}".strip() + image_limit_flags(cfg))
        cmds.append(catalog_image_line(cfg, catalog, iid, cart_dir))

    # Visium HD H&E (rgb via a per-sample path + profile hne settings)
    if s.get("hne") and cfg.get("hne"):
        # Checked only when the images stage is selected, so --only ingest etc. still plan.
        if not os.path.exists(s["hne"]) and cfg.get("_report_images", True):
            sys.exit(f"ERROR: sample {s['id']}: H&E image not found: {s['hne']} (the sample's "
                     f"'hne' column/key).")
        cmds += _cmd_rgb_image(cfg, s, cfg["hne"].get("out_id", "hne"), s["hne"], cart_dir, cfg["hne"])

    # Visium HD square-bin imports
    for sq in cfg.get("squares", []):
        sub = os.path.join(s["in_dir"], sq["subdir"]) if s.get("in_dir") else None
        missing = [f for f in VISIUMHD_SQUARE_FILES if not os.path.exists(os.path.join(sub, f))] \
            if sub and os.path.exists(sub) else []
        if missing:
            if cfg.get("_report_images", True):
                say_for(cfg, f"NOTE: {sq['subdir']} is incomplete (missing {', '.join(missing)}), so the "
                             f"{sq['bin_size']} um square-bin layer ({sq['suffix']}) is not imported for "
                             f"sample(s) ", s["id"], ".")
        elif sub and os.path.exists(sub):
            cmds.append(f"cartloader import_visiumhd_square --in-dir {sub} "
                        f"--outprefix {os.path.join(cart_dir, sq['suffix'])} "
                        f"--bin-size {sq['bin_size']} --update-catalog")
        elif sub:
            say_for(cfg, f"NOTE: no {sq['subdir']} under in_dir, so the {sq['bin_size']} um square-bin "
                         f"layer ({sq['suffix']}) is not imported for sample(s) ", s["id"], ".")
    ci = cfg.get("cell_import")
    if ci and s.get("in_dir") and os.path.exists(os.path.join(s["in_dir"], ci["detect_dir"])):
        cmds.append(f"cartloader import_visiumhd_cell --in-dir {s['in_dir']} "
                    f"--outprefix {os.path.join(cart_dir, ci['suffix'])} --all --update-catalog")
    elif ci and s.get("in_dir"):
        say_for(cfg, f"NOTE: no {ci['detect_dir']} under in_dir, so the platform's own cell "
                     f"segmentation ({ci['suffix']}) is not imported for sample(s) ", s["id"], ".")

    # Per-sample cluster imports for joint runs (e.g. Xenium Ranger clusters):
    # a cell analysis flagged with `multi_import` is imported per sample here
    # instead of being jointly decoded by run_ficture2_multi_cells. Sheet-provided
    # role paths are forwarded as --csv-* overrides so GEO-style layouts (with
    # non-standard filenames or scattered paths) also work on joint runs.
    IMPORT_ROLE_FLAG = {"xy": "--csv-cells", "boundaries": "--csv-boundaries",
                        "clusters": "--csv-clust"}
    if multi:
        for ca in cfg.get("cell_analyses", []):
            imp = ca.get("multi_import")
            if not imp:
                continue
            # A sample supplies the inputs via sheet role columns, or a Ranger-style
            # --in-dir whose standard files were auto-detected into the same roles (a role
            # is only resolved from in_dir when its file exists). The import needs every
            # role in `uses` -- e.g. import_xenium_cell cannot run without the clusters
            # CSV -- so it is skipped, with a note, when any is missing.
            has_indir = bool(s.get("in_dir"))
            uses = ca.get("uses", [])
            roles = samples_for_analysis(ca, [s])[0]["roles"]
            role_paths = {r: roles[r] for r in uses if roles.get(r)}
            missing = [r for r in uses if r not in role_paths]
            if missing:
                if role_paths or has_indir:
                    print(f"NOTE: sample {s['id']}: skipping the per-sample import '{ca['id']}' "
                          f"({imp}); missing input role(s): {', '.join(missing)}.", file=sys.stderr)
                continue
            parts = [f"cartloader {imp}",
                     f"--in-dir {s['in_dir'] if has_indir else '.'}",
                     f"--outprefix {os.path.join(cart_dir, ca['id'])}",
                     "--all --update-catalog"]
            for role, path in role_paths.items():
                flag = IMPORT_ROLE_FLAG.get(role)
                if flag:
                    parts.append(f"{flag} {path}")
            # Regenerate pseudobulk/DE from the run_together transcript TSV (carries
            # cell_id + gene + count, matching the importer's --pixel defaults) so a
            # separate cell-feature MEX directory is not required.
            if imp == "import_xenium_cell" and transcript:
                parts.append(f"--pixel {transcript}")
            cmds.append(" ".join(parts))
    return cmds


def image_limit_flags(cfg):
    """Resource caps for the image importers, with a leading space: --threads and
    --max-ram-gb, which they hand to geotiff2pmtiles as --concurrency and --mem-limit.
    Uncapped, geotiff2pmtiles uses every core and ~90% of RAM per image, and several
    images run at once under make -j."""
    res = cfg.get("resources", {})
    flags = ""
    if res.get("threads"):
        flags += f" --threads {res['threads']}"
    if res.get("max_ram_gb"):
        flags += f" --max-ram-gb {res['max_ram_gb']}"
    return flags


def _cmd_rgb_image(cfg, s, iid, src, cart_dir, settings):
    catalog = os.path.join(cart_dir, "catalog.yaml")
    prefix = os.path.join(cart_dir, iid)
    cmds, upp = [], ""
    idef = cfg.get("image_defaults", {})
    # Rescale controls for 16-bit imagery (e.g. some Stereo-seq H&E TIFs), forwarded to
    # image_png2pmtiles -> geotiff2pmtiles, which rejects 16-bit input without a range.
    # The range is either rescale_range ("min,max", for JSON/TSV) or rescale_min +
    # rescale_max (so it survives the comma split in a --image CLI value). Applies to
    # every branch below (all run geotiff2pmtiles).
    rs = settings.get("rescale", idef.get("rescale"))
    rrange = settings.get("rescale_range", idef.get("rescale_range"))
    if not rrange:
        rmin = settings.get("rescale_min", idef.get("rescale_min"))
        rmax = settings.get("rescale_max", idef.get("rescale_max"))
        if rmin is not None and rmax is not None:
            rrange = f"{rmin},{rmax}"
    rescale = ""
    if rs:
        rescale += f" --rescale {rs}"
    if rrange:
        rescale += f" --rescale-range {rrange}"
    # Pixels whose bands all equal `nodata` become transparent in the tiles (e.g. the black
    # no-barcode background of a Seq-Scope sbcd image). "none" opts out of a type default.
    nd = settings.get("nodata", idef.get("nodata"))
    if nd is not None and str(nd).strip().lower() != "none":
        rescale += f" --nodata {nd}"
    # Rotate/flip (incl. swapxy, the x/y transpose). Orthogonal to how the bounds are
    # obtained, so it applies to every branch below.
    orient = _image_orient_flags(settings, idef)
    # An image that already carries the geotransform we want (e.g. a Seq-Scope H&E TIF
    # registered upstream, whose corner coordinates are already the transcript um extent):
    # its bounds are taken as-is, so no bounds have to be synthesized and --georef-plain/
    # --um-per-pixel do not apply. It still goes through the georeference step, because
    # such a TIF typically carries no CRS, and the tilers derive their zoom range from one
    # — given none, geotiff2pmtiles settles on max zoom 0 and writes an empty PMTiles
    # without failing. --georef-detect gtiff assigns the CRS and touches nothing else.
    if _truthy(settings.get("georeferenced", idef.get("georeferenced"))):
        cmds.append(f"cartloader image_png2pmtiles --in-img {src} --out-prefix {prefix} "
                    f"--geotif2mbtiles --mbtiles2pmtiles --georeference "
                    f"--georef-detect gtiff{orient}{rescale}{image_limit_flags(cfg)}")
        cmds.append(catalog_image_line(cfg, catalog, iid, cart_dir))
        return cmds
    # Bounds source. An OME-TIFF carries its pixel size in embedded metadata, so the
    # bounds are read from it (--georef-detect ome) — this is the default for an
    # .ome.tif(f) RGB image (e.g. an Illumina registered H&E) unless the profile/sheet
    # gives an explicit scale instead. A plain image has no such metadata and needs
    # --georef-plain with a stated um/pixel below.
    detect = settings.get("georef_detect", idef.get("georef_detect"))
    if (not detect and not settings.get("georef_plain")
            and not settings.get("um_per_pixel") and not settings.get("um_per_pixel_json")
            and src.lower().endswith((".ome.tif", ".ome.tiff"))):
        detect = "ome"
    if detect:
        cmds.append(f"cartloader image_png2pmtiles --in-img {src} --out-prefix {prefix} "
                    f"--geotif2mbtiles --mbtiles2pmtiles --georeference --georef-detect {detect}"
                    f"{orient}{rescale}{image_limit_flags(cfg)}")
        cmds.append(catalog_image_line(cfg, catalog, iid, cart_dir))
        return cmds
    jrel = settings.get("um_per_pixel_json")
    if jrel and s.get("in_dir"):
        jpath = os.path.join(s["in_dir"], jrel)
        key = settings.get("um_per_pixel_key", "microns_per_pixel")
        # Inline the substitution: make runs each recipe line in its own shell,
        # so a UPP=... on a separate line would not survive to this command.
        warn_if_no_jq(cfg)
        upp = f"--um-per-pixel \"$(jq -r '.{key}' {jpath})\""
    elif settings.get("um_per_pixel"):
        # A fixed scale, for a registered image whose um/pixel is a property of the
        # platform rather than of the run (e.g. Stereo-seq *_regist.tif at 0.5).
        upp = f"--um-per-pixel {settings['um_per_pixel']}"
    elif jrel:
        sys.exit(f"ERROR: sample {s['id']}: image '{iid}' ({src}) takes its scale (um/pixel) from "
                 f"{jrel} under the sample's in_dir, but the sample has no in_dir, so it would be "
                 f"placed at 1 um/pixel. Give the sample its in_dir.")
    plain = "--georef-plain" if settings.get("georef_plain") else ""
    cmds.append(f"cartloader image_png2pmtiles --in-img {src} --out-prefix {prefix} "
                f"--geotif2mbtiles --mbtiles2pmtiles --georeference {plain} {upp}{orient}{rescale}".strip() + image_limit_flags(cfg))
    cmds.append(catalog_image_line(cfg, catalog, iid, cart_dir))
    return cmds


# Annotation tool defaults: --anno runs annotate_bulk_de_with_ai (one call per factor),
# --anno-deep runs annotate_factors_with_llm (all factors in one deep-reasoning call + report).
ANNO_API_TYPE = {False: "umgpt", True: "claude"}   # default --anno-api-type: --anno, --anno-deep
ANNO_MODEL = {"claude": "claude-opus-5-6", "openai": "gpt-6.2-sol", "google": "gemini-4-neon",
              "umgpt": "claude-opus-5-6"}          # default --anno-model of each --anno-api-type


def anno_tissue_sheet(mkdir, grp, args):
    """--anno-deep, joint run: write <mk>/anno.tissues.tsv (id, tissue) so the annotator reads each
    sample's tissue (sample sheet / JSON `tissue`, else --tissue). Returns its path."""
    path = os.path.join(mkdir, "anno.tissues.tsv")
    with open(path, "w") as f:
        f.write("id\ttissue\n")
        for s in grp:
            f.write(f"{s['id']}\t{s.get('tissue') or args.tissue}\n")
    return path


def cmd_anno(cart_dir, args, multi=False, tissue=None, tissue_sheet=None):
    """AI-annotate a packaged directory. For a joint run (multi=True) point at the
    cartl/ root: shared factors are annotated once and reused into every sample.
    With --anno-deep, `tissue_sheet` (joint run) or `tissue` (one sample) give the
    tissue context; otherwise --tissue applies to every sample."""
    deep = bool(args.anno_deep)
    api_type = args.anno_api_type or ANNO_API_TYPE[deep]
    model = args.anno_model or ANNO_MODEL.get(api_type)
    if not model:
        sys.exit(f"ERROR: --anno-api-type must be one of {', '.join(ANNO_MODEL)} (got {api_type}).")
    tissue = tissue or args.tissue
    cmd = (f"cartloader anno_cartload_folder --cartl-dir {cart_dir} "
           + ("--multi-sample " if multi else "")
           + (f"--tissue {shlex.quote(tissue)} " if tissue else "")
           + f"--organism {shlex.quote(args.organism)} "
           f"--api-type {api_type} --model {model} --threads {args.anno_threads} --profile {args.aws_profile}")
    if args.redo_anno:
        cmd += " --overwrite"
    if deep:
        cmd += f" --deep --effort {args.anno_effort or 'high'}"
        if args.spatial:
            cmd += " --spatial"
        if tissue_sheet:
            cmd += f" --sample-sheet {tissue_sheet}"
    return cmd


def cmd_upload(cart_dir, args, batch):
    """Upload one sample's packaged directory to S3.

    Destination: <s3_prefix>/batch=<YYYY_MM>/<collection>/<dir>, where <dir> is the
    self-contained sample directory name (<sample_id> or <multi_id>-<sample_id>).
    For a joint --out-dir run <collection> is the out-dir basename; for a
    single-sample --out-dir run it is the out-dir's PARENT basename, so the
    sample dir does not repeat as <collection>/<collection>. See run_together().
    """
    dest_id = os.path.basename(os.path.normpath(cart_dir))
    dest = f"{args.s3_prefix.rstrip('/')}/batch={batch}/{args.collection}/{dest_id}"
    catalog = os.path.join(cart_dir, "catalog.yaml")
    listing = ("(grep -E \"\\.\" " + catalog + " | perl -lane 'print $F[$#F]' | sort | uniq; "
               "echo catalog.yaml;)")
    return _cmd_s3_sync(listing, cart_dir, dest, args)


def _cmd_s3_sync(listing, src_dir, dest, args):
    """`aws s3 sync` of the files named by `listing` (a shell command printing one path per
    line, relative to `src_dir`) to `dest`. sync uploads a file only when it is missing on
    S3, differs in size, or is newer locally than the S3 copy, so repeating an upload
    (e.g. after --redo-anno) sends just the files that changed. Every other file under
    `src_dir` is excluded; a later --include overrides the leading --exclude."""
    # sync ignores an --include that matches nothing, so check first that every listed
    # file exists: an incomplete directory must fail rather than be marked as uploaded.
    check = (listing + " | while read f; do [ -e " + src_dir + "/\"$f\" ] || "
             "{ echo \"ERROR: " + src_dir + "/$f is listed in the catalog but missing; not uploading\" >&2; exit 1; }; done")
    return (check + " && " + args.aws + " s3 sync " + src_dir + " " + dest + " --exclude '*' "
            "$( " + listing + " | sed 's/^/--include /') --profile " + args.aws_profile)


def cmd_upload_multi_catalog(cart_root, args, batch):
    """Upload multi-catalog.yaml and the shared factor files at the cartl/ root to
    <s3_prefix>/batch=<YYYY_MM>/<collection>/ — the parent of the per-sample dirs,
    so the catalog's relative pointers resolve on S3."""
    mc = os.path.join(cart_root, "multi-catalog.yaml")
    dest = f"{args.s3_prefix.rstrip('/')}/batch={batch}/{args.collection}"
    # Shared files are the flat (no-slash) basenames in multi-catalog.yaml; the
    # per-sample 'samples:' entries contain '/' and are already uploaded elsewhere.
    listing = ("(grep -E \"\\.\" " + mc + " | perl -lane 'print $F[$#F]' | grep -v / | sort | uniq; "
               "echo multi-catalog.yaml;)")
    return _cmd_s3_sync(listing, cart_root, dest, args)


# ---------------------------------------------------------------------------
# Makefile assembly
# ---------------------------------------------------------------------------

def add_targets(mm, samples, cfg, args):
    def on(stage):
        return stage_selected(args, stage)

    _, default_model_id = resolved_models(cfg["ficture"])
    # Every sample id in the run (not just this group's): a user-supplied list file may
    # legitimately cover the whole run while each --out-root group sees one sample.
    cfg["_all_sids"] = [s["id"] for s in samples]
    # What a stage would report is only worth saying when that stage is part of this run.
    cfg["_report_images"] = on("images")

    groups = {}
    for s in samples:
        groups.setdefault(s["out_dir"], []).append(s)

    for out_dir, grp in groups.items():
        sge_root = os.path.join(out_dir, "tsv")
        fic_dir = os.path.join(out_dir, "fic")
        cart_root = os.path.join(out_dir, "cartl")
        mkdir = os.path.join(out_dir, "mk")
        os.makedirs(mkdir, exist_ok=True)
        os.makedirs(sge_root, exist_ok=True)

        # --- ingest (skipped for samples that already provide a transcript) ---
        # A reformat ingest 'method' (REFORMAT_METHODS) replaces sge_convert with a custom
        # step that emits multiple role files (transcript + xy + boundaries ...); their
        # produced paths are injected as this sample's roles so the cells stage picks
        # them up (unless the sample already supplies that role explicitly).
        ing = cfg.get("ingest", {})
        method = ing.get("method", "sge_convert")
        produces = ing.get("produces", {})
        sge_flags, transcript = [], {}
        preingested = []
        for s in grp:
            sge_dir = os.path.join(sge_root, s["id"])
            # .parquet inputs are converted to .csv.gz first (see plan_parquet_conversions);
            # the conversion is its own ingest-stage target that the sample's ingest and,
            # through sge_flags, every later stage depend on.
            conv_flags = []
            conv_cmds = plan_parquet_conversions(s, sge_dir, cfg)
            if conv_cmds:
                cflag = os.path.join(mkdir, f"parquet2csv.{s['id']}.done")
                if on("ingest"):
                    mm.add_target(cflag, [], [f"mkdir -p {os.path.join(sge_dir, 'parquet2csv')}"]
                                  + conv_cmds + [f"touch {cflag}"])
                conv_flags.append(cflag)
            if s["roles"].get("transcript"):
                transcript[s["id"]] = s["roles"]["transcript"]
                preingested.append(s["id"])
                if method == "sge_convert" and s["roles"].get("cellxgene") and not s["roles"].get("mex"):
                    say_for(cfg, "WARNING: a cell-by-gene matrix (cellxgene) is converted to a MEX only "
                                 "while a raw transcript is ingested; it is not used for sample(s) ", s["id"],
                            ", which supply an already-ingested transcript. Convert it beforehand and "
                            "give the result as 'mex', or supply the raw transcript instead.")
                # Likewise the assignment of molecules to cells from the boundaries.
                if (ing.get("assign_cell_id") and s["roles"].get("boundaries") and not s.get("has_tx_cell_id")
                        and not s["roles"].get("mex") and not cfg.get("_no_ficture") and on("cells")):
                    cols = _transcript_columns(s["roles"]["transcript"])
                    if cols is None or len(cols[0]) < 5:
                        say_for(cfg, "WARNING: molecules are assigned to cells from the cell boundaries "
                                     "(spatula tsv-add-cell-id) only while a raw transcript is ingested; "
                                     "that step is skipped for sample(s) ",
                                s["id"] + ("" if cols is None else f" (its transcript has {len(cols[0])} columns)"),
                                ", which supply an already-ingested transcript. The cell analysis is "
                                "still planned and reads each molecule's cell id from the 5th column "
                                "of that transcript (X, Y, gene, count, cell_id), so it finds no cells "
                                "unless the file carries one. Supply the raw transcript instead, or a "
                                "transcript that already has the cell-id column.")
                # A ready-made transcript needs no ingest target, unless it is to be
                # polygon-filtered (below), which is then its only ingest step.
                if not s.get("geojson"):
                    sge_flags.extend(conv_flags)
                    continue
                ingest_cmds = []
            elif method in REFORMAT_METHODS:
                prefix = os.path.join(sge_dir, s["id"])
                transcript[s["id"]] = prefix + produces["transcript"]
                # A produced key naming a role fills that role (unless the sample supplies
                # it); any other key (e.g. Atera's extra cluster sets and their labels) is a
                # named output a cell analysis can draw on via `role_from` / `alias_from`.
                for key, suffix in produces.items():
                    if key == "transcript":
                        continue
                    if key in ROLE_KEYS:
                        if not s["roles"].get(key):
                            s["roles"][key] = prefix + suffix
                    else:
                        s.setdefault("produced", {})[key] = prefix + suffix
                ingest_cmds = [cmd_reformat(cfg, sge_dir, s["id"], s["in_dir"])]
            elif method == "stereoseq":
                # SAW-driven ingest. The bin1 GEM becomes the ordinary pixel transcript;
                # the cell-bin GEM, when present, becomes a standalone `cell_tsv` role
                # that the cells stage passes as --tsv-list (the cell assignment cannot
                # be carried on the transcript itself). An explicit role still wins.
                transcript[s["id"]] = os.path.join(sge_dir, "transcripts.unsorted.tsv.gz")
                ingest_cmds, cell_tsv = cmds_stereoseq_ingest(cfg, sge_dir, s)
                if cell_tsv and not s["roles"].get("cell_tsv"):
                    s["roles"]["cell_tsv"] = cell_tsv
            else:
                base_tx = os.path.join(sge_dir, "transcripts.unsorted.tsv.gz")
                ingest_cmds = [cmd_sge_convert(cfg, sge_dir, s)]
                # The transcript already carries a cell_id column (carried to column 5 by
                # sge_convert): use it directly and skip boundary assignment.
                if s.get("has_tx_cell_id"):
                    transcript[s["id"]] = base_tx
                # Otherwise optionally assign each transcript to its overlapping cell
                # boundary so the transcript gains a cell_id column (MERFISH ships no
                # per-transcript cell assignment). Only when the sample supplies a
                # boundaries role; without it the run stays pixel-level (no cell decode).
                elif ing.get("assign_cell_id") and s["roles"].get("boundaries"):
                    tx_cellid = os.path.join(sge_dir, "transcripts.cell_id.tsv.gz")
                    ingest_cmds.append(cmd_tsv_add_cell_id(cfg, base_tx, tx_cellid, s["roles"]["boundaries"]))
                    transcript[s["id"]] = tx_cellid
                else:
                    transcript[s["id"]] = base_tx
                # A cell-by-gene matrix CSV (e.g. MERSCOPE cell_by_gene.csv) is converted
                # to a MEX directory that becomes this sample's `mex` role. It drives the
                # cell decode's clustering (mex2sptsv), so cell-based analysis works with
                # no cell boundaries; when boundaries are also present they still supply
                # the transcript cell_id column (above) and polygon rendering, while the
                # MEX overrides the clustering source. An explicit mex role wins.
                if s["roles"].get("cellxgene") and not s["roles"].get("mex"):
                    mex_dir = os.path.join(sge_dir, "cellxgene_mex")
                    ingest_cmds.append(cmd_convert_cellxgene(cfg, s["roles"]["cellxgene"], mex_dir))
                    s["roles"]["mex"] = mex_dir
            # Polygon filter, the last ingest step on every route, so it applies to the
            # final transcript (incl. a cell_id column added above) whatever produced it.
            if s.get("geojson"):
                roi_prefix = os.path.join(sge_dir, "transcripts.roi")
                ingest_cmds.append(cmd_filter_tsv_polygon(transcript[s["id"]], roi_prefix, s["geojson"]))
                transcript[s["id"]] = roi_prefix + ".tsv.gz"
            flag = os.path.join(mkdir, f"sge.{s['id']}.done")
            sge_flags.append(flag)
            if on("ingest"):
                mm.add_target(flag, conv_flags, [f"mkdir -p {sge_dir}"] + ingest_cmds + [f"touch {flag}"])

        # The ingest filters act while the transcript TSV is written, so a sample that
        # supplies a ready-made transcript never sees them: its TSV is taken as given.
        # Only filters this run explicitly asked for are worth reporting; the built-in
        # default not applying to a pre-ingested file is unremarkable.
        ingest_filters = cfg.get("_ingest_filters_explicit", [])
        if ingest_filters and preingested:
            print(f"WARNING: {', '.join(ingest_filters)} had no effect on sample(s) "
                  f"{', '.join(preingested)}: they provide an already-ingested transcript, which is "
                  f"used as-is. Apply the same beforehand to that file, or supply the raw input "
                  f"instead so it goes through ingest.", file=sys.stderr)

        # Rewritten only when its content changes, so its timestamp is meaningful to make.
        in_list = os.path.join(sge_root, "in_list.tsv")
        in_list_text = "".join(f"{s['id']}\t{transcript[s['id']]}\n" for s in grp)
        old_text = None
        if os.path.exists(in_list):
            with open(in_list) as f:
                old_text = f.read()
        if old_text != in_list_text:
            with open(in_list, "w") as f:
                f.write(in_list_text)

        # --- ficture: one target, each analysis run sequentially (params merge) ---
        fic_flag = os.path.join(mkdir, "ficture.done")
        if on("ficture"):
            cmds = [cmd_ficture_analysis(a, in_list, fic_dir, cfg) for a in cfg["ficture"]]
            mm.add_target(fic_flag, list(sge_flags), cmds + [f"touch {fic_flag}"])

        # A joint run (>1 sample sharing out_dir) packages every sample with a
        # single run_cartload2_multi call, laid out as <multi_id>-<sample_id>/ plus
        # a multi-catalog.yaml. A single sample uses run_cartload2 directly.
        multi = len(grp) > 1
        multi_id = os.path.basename(os.path.normpath(out_dir))

        # Companion alias files supplied on ficture entries (e.g. a curated label set
        # shipped with a projection model): each is deployed beside its factor as
        # <oid>-alias.tsv and recorded under the catalog's `alias` key. oid is the
        # hyphenated model id, matching the factor ids in the deployed catalog(s).
        alias_specs = [(str(a["id"]).replace("_", "-"), a["alias"])
                       for a in cfg["ficture"] if a.get("alias")]

        # --- cell analyses (platform default; run those whose roles are present) ---
        cells_flag = os.path.join(mkdir, "cells.done")
        # Cell analyses decode against a trained model, so they cannot run without one.
        active_cells = [] if cfg.get("_no_ficture") else \
            plan_cell_analyses(grp, sge_root, cfg, fic_dir, default_model_id, multi, report=on("cells"))
        if active_cells and on("cells"):
            cmds = [c["cmd"] for c in active_cells]
            # Files converted from a `metadata` table are inputs of the cells stage: they
            # are rewritten only when their content changes, so an edited table reruns it.
            cells_deps = [fic_flag] + [d for c in active_cells for d in c["deps"]]
            mm.add_target(cells_flag, cells_deps, cmds + [f"touch {cells_flag}"])

        # --- cell fit (opt-in, --cell-fit) ---
        # The same command as the cells stage with --cell-fit added: on analyses that the
        # stage has finished, whenever that was, its own Makefile builds only the fit.
        # Kept out of the stage so that the fit can neither fail it nor re-run it.
        # Packaging reads the fit (the per-cluster weights of the cell-point layer, the
        # fitted cluster of both cell layers), so it is built first.
        # (not cells.cellfit.done: that flag was written by an earlier form of this option,
        # whose fit kept the two best clusters only and came after packaging)
        cellfit_flag = os.path.join(mkdir, "cellfit.done")
        build_cell_fit = bool(args.cell_fit and active_cells and on("cells"))
        if build_cell_fit:
            mm.add_target(cellfit_flag, [cells_flag],
                          [f"{c['cmd']} --cell-fit" for c in active_cells] + [f"touch {cellfit_flag}"])
        # Packaging uses the fit when this run builds it, or when an earlier run did and
        # the cells stage is not selected now (--only cartload --cell-fit after
        # --only ficture-cells --cell-fit); the flag is then a plain file to depend on.
        with_cell_fit = build_cell_fit
        if args.cell_fit and not build_cell_fit:
            if not active_cells:
                if on("cells") or on("cartload"):
                    print(f"WARNING: --cell-fit has no effect for {os.path.basename(os.path.normpath(out_dir))}: "
                          f"it has no cell analysis to fit.", file=sys.stderr)
            elif on("cartload") and os.path.exists(cellfit_flag):
                with_cell_fit = True
                cfg.setdefault("_file_prereqs", set()).add(cellfit_flag)
            else:
                print(f"WARNING: --cell-fit has no effect in this run: the stage that builds the fit "
                      f"(ficture-cells) is not selected"
                      + (f" and no fit has been built yet ({cellfit_flag} is missing); the cell layers "
                         f"are packaged without it" if on("cartload") else "")
                      + ". Select that stage as well, or leave out --only/--skip.", file=sys.stderr)

        def cart_fit_targets(cart_flag, deps, cmds, fit_cmd):
            """The packaging target `cart_flag` when the cell fit is on.

            Packaging waits for the fit, but as an order-only prerequisite: adding the fit
            to a run that is already packaged must not make the packaging flag stale,
            which would re-run every step after it (images, annotation). What the fit
            changes in the package gets a flag of its own, <cart_flag>.cellfit.done, with
            `fit_cmd` as its recipe: the packaging command in a form that rebuilds the
            cell-point and cell-boundary PMTiles that read the fit and leaves everything
            else, the catalogs included, as it is. It runs only when the fit is newer than
            the packaging, i.e. not in the run that packaged with the fit already there
            (make remakes a target that did not exist when it started, whatever a recipe
            touched meanwhile, so the test is in the recipe). Returns that flag; the steps
            that write to the package after packaging must wait for it (order-only)."""
            fit_flag = cart_flag[:-len(".done")] + ".cellfit.done"
            mm.add_target(cart_flag, deps + ["|", cellfit_flag], cmds + [f"touch {cart_flag}"])
            mm.add_target(fit_flag, [cellfit_flag, cart_flag],
                          [f"if [ {cellfit_flag} -nt {cart_flag} ]; then {fit_cmd}; fi",
                           f"touch {fit_flag}"])
            return fit_flag

        cart_fit_flags = {}   # sample id -> flag of the packaged cell fit
        cart_prereq = cells_flag if (active_cells and on("cells")) else fic_flag
        # Likewise for the labels of those clusters, which are deployed while packaging.
        meta_alias_deps = [c["alias"] for c in active_cells if c["deps"]]
        cfg.setdefault("_file_prereqs", set()).update(
            [d for c in active_cells for d in c["deps"]] + meta_alias_deps)
        multi_cart_flag = os.path.join(mkdir, "cartload.done")
        if multi and on("cartload"):
            cmds = [f"mkdir -p {cart_root}",
                    cmd_cartload_multi(fic_dir, cart_root, multi_id, cfg, cell_fit=with_cell_fit)]
            # Record each alias in the shared multi-catalog and in every per-sample
            # catalog (run_cartload2_multi has written all of them by this point).
            for oid, alias_path in alias_specs:
                cmds += cmd_record_alias(cart_root, os.path.join(cart_root, "multi-catalog.yaml"), oid, alias_path)
                for s in grp:
                    sample_cart = os.path.join(cart_root, f"{multi_id}-{s['id']}")
                    cmds += cmd_record_alias(sample_cart, os.path.join(sample_cart, "catalog.yaml"), oid, alias_path)
            # Display names for cell analyses that declare one, in the shared multi-catalog
            # (whose factor keys are hyphenated) and in each contributing sample's catalog
            # (whose factor ids are the analysis id verbatim). run_cartload2_multi has
            # written all of them by this point.
            for cid, cname in cell_display_names(active_cells):
                cmds.append(cmd_record_catalog_name(
                    os.path.join(cart_root, "multi-catalog.yaml"), cid.replace("_", "-"), cname))
                for c in active_cells:
                    if c["id"] != cid:
                        continue
                    for sid in c["sids"]:
                        sample_cart = os.path.join(cart_root, f"{multi_id}-{sid}")
                        cmds.append(cmd_record_catalog_name(
                            os.path.join(sample_cart, "catalog.yaml"), cid, cname))
            # Cell-analysis aliases, keyed the same way as the display names above.
            for cid, alias_path, sids in cell_aliases(active_cells):
                cmds += cmd_record_alias(cart_root, os.path.join(cart_root, "multi-catalog.yaml"),
                                         cid.replace("_", "-"), alias_path)
                for sid in sids:
                    sample_cart = os.path.join(cart_root, f"{multi_id}-{sid}")
                    cmds += cmd_record_alias(sample_cart, os.path.join(sample_cart, "catalog.yaml"),
                                             cid, alias_path)
            if with_cell_fit:
                fit_flag = cart_fit_targets(multi_cart_flag, [cart_prereq] + meta_alias_deps, cmds,
                                            cmds[1] + " --cell-fit-only")
                cart_fit_flags = {s["id"]: fit_flag for s in grp}
            else:
                mm.add_target(multi_cart_flag, [cart_prereq] + meta_alias_deps,
                              cmds + [f"touch {multi_cart_flag}"])

        # --- cartload + images (per sample); collect each sample's post-images flag ---
        sample_ctx = []   # (sample, cart_dir, base_prereq)
        for s in grp:
            fic_sample_dir = os.path.join(fic_dir, "samples", s["id"])
            if multi:
                cart_dir = os.path.join(cart_root, f"{multi_id}-{s['id']}")
                cart_flag = multi_cart_flag
            else:
                # Compose the sample directory name and catalog id/title as
                # <out_dir>-<sample>, matching the <multi_id>-<sample_id> layout and ids
                # used in multi-sample runs, so a single-sample output carries the
                # collection context rather than just the bare sample name (e.g.
                # my-collection-rep1). When the out_dir basename already equals the
                # sample id — an --out-root run, or an --out-dir whose basename happens
                # to be the id — keep the bare id to avoid a redundant "rep1-rep1".
                catalog_id = s["id"] if multi_id == s["id"] else f"{multi_id}-{s['id']}"
                cart_dir = os.path.join(cart_root, catalog_id)
                cart_flag = os.path.join(mkdir, f"cartload.{s['id']}.done")
                cell_params = [os.path.join(fic_sample_dir, f"ficture.{c['id']}.params.json")
                               for c in active_cells if s["id"] in c["sids"]]
                if on("cartload"):
                    cmds = [f"mkdir -p {cart_dir}",
                            cmd_cartload(fic_sample_dir, cart_dir, catalog_id, cfg, cell_params, cell_fit=with_cell_fit)]
                    for oid, alias_path in alias_specs:
                        cmds += cmd_record_alias(cart_dir, os.path.join(cart_dir, "catalog.yaml"), oid, alias_path)
                    for cid, cname in cell_display_names(active_cells):
                        if s["id"] in next(c["sids"] for c in active_cells if c["id"] == cid):
                            cmds.append(cmd_record_catalog_name(
                                os.path.join(cart_dir, "catalog.yaml"), cid, cname))
                    for cid, alias_path, sids in cell_aliases(active_cells):
                        if s["id"] in sids:
                            cmds += cmd_record_alias(cart_dir, os.path.join(cart_dir, "catalog.yaml"),
                                                     cid, alias_path)
                    if with_cell_fit:
                        # (run_cartload2 rebuilds its catalog only when the molecule or
                        # factor layers change, which the fit does not touch)
                        cart_fit_flags[s["id"]] = cart_fit_targets(cart_flag, [cart_prereq] + meta_alias_deps, cmds, cmds[1])
                    else:
                        mm.add_target(cart_flag, [cart_prereq] + meta_alias_deps,
                                      cmds + [f"touch {cart_flag}"])

            img_prereq = cart_flag if on("cartload") else cart_prereq
            img_flag = os.path.join(mkdir, f"images.{s['id']}.done")
            img_cmds = plan_images(cfg, s, cart_dir, multi, transcript.get(s["id"]))
            # Images and annotation write to the catalogs: they wait for the packaging of
            # the cell fit, without becoming stale when the fit is added later.
            after_fit = ["|", cart_fit_flags[s["id"]]] if s["id"] in cart_fit_flags else []
            if img_cmds and on("images"):
                mm.add_target(img_flag, [img_prereq] + after_fit, img_cmds + [f"touch {img_flag}"])
            base_prereq = img_flag if (img_cmds and on("images")) else img_prereq
            sample_ctx.append((s, cart_dir, base_prereq))

        # --- annotate (opt-in) ---
        # A joint run annotates the shared factors once at the cartl/ root
        # (--multi-sample) and reuses them into every sample; a single run
        # annotates its one directory. `anno_prereq[sid]` is what upload waits on.
        anno_prereq = {}
        if args.anno and on("anno"):
            # --redo-anno: a prerequisite that is never created, so make always re-runs
            # the annotation (and, through anno.done, the upload) but nothing upstream.
            redo = []
            if args.redo_anno:
                redo = [os.path.join(mkdir, "anno.redo")]
                mm.add_target(redo[0], [], [])
            if multi:
                anno_flag = os.path.join(mkdir, "anno.done")
                sheet = anno_tissue_sheet(mkdir, grp, args) if args.anno_deep else None
                mm.add_target(anno_flag, [bp for (_, _, bp) in sample_ctx] + redo
                              + (["|"] + sorted(set(cart_fit_flags.values())) if cart_fit_flags else []),
                              [cmd_anno(cart_root, args, multi=True, tissue_sheet=sheet), f"touch {anno_flag}"])
                anno_prereq = {s["id"]: anno_flag for (s, _, _) in sample_ctx}
            else:
                for (s, cart_dir, bp) in sample_ctx:
                    anno_flag = os.path.join(mkdir, f"anno.{s['id']}.done")
                    mm.add_target(anno_flag, [bp] + redo + (["|", cart_fit_flags[s["id"]]] if s["id"] in cart_fit_flags else []), [cmd_anno(cart_dir, args, tissue=s.get("tissue") if args.anno_deep else None),
                                                    f"touch {anno_flag}"])
                    anno_prereq[s["id"]] = anno_flag

        # --- S3 upload (opt-in); upload waits on annotation when both run ---
        if args.s3_upload and on("upload"):
            upload_flags = []
            for (s, cart_dir, bp) in sample_ctx:
                up_flag = os.path.join(mkdir, f"upload.{s['id']}.done")
                # (and on the packaged cell fit, whose PMTiles it uploads)
                mm.add_target(up_flag, [anno_prereq.get(s["id"], bp)] + ([cart_fit_flags[s["id"]]] if s["id"] in cart_fit_flags else []),
                              [cmd_upload(cart_dir, args, args.batch), f"touch {up_flag}"])
                upload_flags.append(up_flag)
            # joint run: also upload multi-catalog.yaml + shared files to the parent dir
            if multi:
                mc_flag = os.path.join(mkdir, "upload.multi-catalog.done")
                mm.add_target(mc_flag, upload_flags,
                              [cmd_upload_multi_catalog(cart_root, args, args.batch), f"touch {mc_flag}"])


def _role_list_line(sid, role, val):
    """One --list-* line: a 4-column bcd/ftr/mtx triple for an explicit mex dict,
    else the usual `id<TAB>path`."""
    if role == "mex" and isinstance(val, dict):
        return f"{sid}\t{val['bcd']}\t{val['ftr']}\t{val['mtx']}\n"
    return f"{sid}\t{val}\n"


def _check_list_ids(path, role, ca_id, grp_sids, all_sids):
    """Sanity-check a user-supplied --list-* file against the run's sample ids.

    The first column is the join key that ties each listed file to a sample's ingested
    transcript, FICTURE subdir and packaged output, so an id matching nothing in this
    analysis's group is a hard error (a typo, or a list written for a different sample
    set). Everything else is only reported: incomplete coverage is legitimate (a run may
    carry labels for some samples only), and an id outside the group but inside the run is
    normal for an --out-root run, where one list can serve every per-sample group."""
    ids = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line:
                ids.append(line.split("\t")[0])
    if not ids:
        sys.exit(f"ERROR: empty list file: {path} (cell analysis '{ca_id}', lists.{role})")
    grp, seen = set(grp_sids), set(ids)
    if not (seen & grp):
        sys.exit(f"ERROR: none of the sample ids in {path} (cell analysis '{ca_id}', "
                 f"lists.{role}) match the samples it applies to. Listed: "
                 f"{', '.join(sorted(seen))}. Expected one or more of: {', '.join(sorted(grp))}.")
    unknown = sorted(seen - set(all_sids))
    if unknown:
        print(f"WARNING: {path} (cell analysis '{ca_id}', lists.{role}) lists sample id(s) "
              f"not in this run, which will be ignored: {', '.join(unknown)}", file=sys.stderr)
    missing = sorted(grp - seen)
    if missing:
        print(f"WARNING: {path} (cell analysis '{ca_id}', lists.{role}) has no entry for "
              f"sample(s): {', '.join(missing)}", file=sys.stderr)


def _contributes(ca, s):
    """True when sample `s` supplies what the role-driven cell analysis `ca` needs: all of
    `uses` and, if set, one of `any_uses` (see _resolve_cell_inputs)."""
    explicit = explicit_lists(ca)

    def has(r):
        if r in explicit:
            return True
        return bool(s.get("has_tx_cell_id")) if r == "tx_cell_id" else bool(s["roles"].get(r))
    any_uses = ca.get("any_uses", [])
    return all(has(r) for r in ca.get("uses", [])) and (not any_uses or any(has(r) for r in any_uses))


# role -> the single-sample flag that names its file
ROLE_CLI_FLAG = {"xy": "--in-cell-xy", "boundaries": "--in-cell-boundary", "cellxgene": "--in-cellxgene"}


def _role_words(role, cfg):
    """A role as the user supplies it on this platform: the file it is auto-detected from,
    the sheet column / config key, and the single-sample flag."""
    ing = cfg.get("ingest", {})
    method = ing.get("method", "sge_convert")
    specs = cfg.get("roles", {})
    if role == "tx_cell_id":
        return "a cell-id column in the raw transcript (named with --colname-transcript-cell)"

    def ways(r):
        spec, out = specs.get(r, {}), []
        if spec.get("file"):
            out.append(f"{spec['file']} under in_dir")
        if spec.get("suffix"):
            out.append(f"<in_prefix>{spec['suffix']}")
        if r in ing.get("produces", {}):
            out.append("written by this platform's ingest from in_dir")
        out.append(f"a '{r}' column/key" + (f" or {ROLE_CLI_FLAG[r]}" if r in ROLE_CLI_FLAG else ""))
        return out
    how = ways(role)
    if role == "cell_tsv" and method == "stereoseq":
        how.insert(0, f"converted from <in_prefix>{specs.get('cellbin_gef', {}).get('suffix', '.cellbin.gef')}")
    if role == "mex" and method == "sge_convert":
        how.append("or converted from a cell-by-gene CSV: " + ", ".join(ways("cellxgene")))
    return f"{role} ({', '.join(how)})"


def _cell_input_need(ca, cfg=None):
    """The per-cell input a role-driven cell analysis needs: role names alone, or with
    `cfg` each role as the user supplies it (see _role_words)."""
    def words(roles):
        return ", ".join(roles) if cfg is None else "; ".join(_role_words(r, cfg) for r in roles)
    need = [f"all of {words(ca['uses'])}"] if ca.get("uses") else []
    if ca.get("any_uses"):
        need.append(f"one of {words(ca['any_uses'])}")
    return ("; and " if cfg else "; ").join(need) or "none declared"


def _transcript_columns(path):
    """(fields of the first line, whether it is a header) of an ingested transcript TSV, or
    None when it cannot be read. A first line whose X is a number is data, not a header."""
    try:
        with (gzip.open if str(path).endswith(".gz") else open)(path, "rt", encoding="utf-8-sig") as f:
            line = f.readline().rstrip("\r\n")
    except (OSError, UnicodeDecodeError, EOFError):
        return None
    if not line.strip():
        return None
    fields = [c.strip() for c in line.lstrip("#").split("\t")]
    try:
        float(fields[0])
        return fields, False
    except ValueError:
        return fields, True


def check_generic_cell_column(grp, cfg):
    """--colname-cell on the generic platform only switches the cell analysis on: the cell id
    is then read from the 5th column of each transcript, whatever --colname-cell says. Stop
    when a transcript has no such column or carries the named column elsewhere, and say so
    when the 5th column goes by another name."""
    col, ing = cfg["colname_cell"], cfg.get("ingest", {})
    for s in grp:
        tx = s["roles"].get("transcript")
        if not tx:
            # ingested here: sge_convert writes a 5th column only for a declared cell-id column
            if not ing.get("csv_colname_cell") and not ing.get("csv_colnames_others"):
                say_for(cfg, f"WARNING: --colname-cell {col} turns on the cell analysis, which reads "
                             f"the cell id from the 5th column of the ingested transcript, but ingest "
                             f"carries no cell-id column there unless --colname-transcript-cell names "
                             f"it in the raw transcript; none is named for sample(s) ", s["id"], ".")
            continue
        cols = _transcript_columns(tx)
        if cols is None:
            continue
        fields, header = cols
        if len(fields) < 5:
            sys.exit(f"ERROR: --colname-cell {col} turns on the cell analysis, which reads the cell "
                     f"id from the 5th column of the transcript (X, Y, gene, count, cell_id), but "
                     f"the transcript of sample {s['id']} has only {len(fields)} column(s)"
                     + (f" ({', '.join(fields)})" if header else "") + f": {tx}. Supply a transcript "
                     f"with the cell-id column, or drop --colname-cell to run without cell analysis.")
        if header and fields[4] != col:
            if col in fields:
                sys.exit(f"ERROR: --colname-cell {col}: the transcript of sample {s['id']} has that "
                         f"column in position {fields.index(col) + 1}, but the cell analysis reads "
                         f"the cell id from the 5th column, which is '{fields[4]}' ({tx}). Reorder "
                         f"the columns to X, Y, gene, count, {col}.")
            say_for(cfg, f"WARNING: --colname-cell {col}: no column of that name in the transcript; "
                         f"the cell id is read from the 5th column, which is named '{fields[4]}', "
                         f"for sample(s) ", s["id"], f". Pass --colname-cell {fields[4]} if that is the "
                    f"cell-id column.")


def _resolve_cell_inputs(ca, grp, cfg):
    """Decide whether a cell analysis runs for this group and which file roles feed
    it. Returns (contributing_samples, required_list_roles) or (None, None) if it
    should not run.

    A `generic_cell` analysis is selected explicitly (generic platform):
      (a) --colname-cell given      -> cell_id-based (cell_id read positionally from
                                        the tiled transcript; no file role required),
      (b) mex present in every sample -> mex-based clustering,
      (c) neither                   -> skipped.
    Otherwise the analysis is role-driven: a sample contributes when it provides all of
    `uses` and (if `any_uses` is set) at least one of `any_uses` — so an analysis can
    accept alternative cell-count sources (e.g. MERSCOPE: boundaries OR a cellxgene MEX).
    `require_all` demands every sample in the group contribute. The pseudo-role
    ``tx_cell_id`` matches a sample whose transcript already carries a cell_id column
    (has_tx_cell_id); it feeds no --list file (cell_id is read positionally from the
    tiled transcript, like the generic platform's --colname-cell path).

    A role named in the analysis's `lists` override counts as present for every sample:
    the list was supplied directly, so no sample has to carry that role on disk for the
    analysis to run (see explicit_lists).
    """
    explicit = explicit_lists(ca)
    if ca.get("generic_cell"):
        mex_ok = all(s["roles"].get("mex") for s in grp)
        cellid_ok = bool(cfg.get("colname_cell"))
        if mex_ok and cellid_ok:
            sys.exit("ERROR: ambiguous cell analysis for the generic platform: both "
                     "--colname-cell and mex inputs are present. Provide only one.")
        if mex_ok:
            required = ["mex"]
        elif cellid_ok:
            required = []          # cell_id comes from the tiled transcript, no list file
        else:
            return None, None
        contributing = list(grp)   # applies to every sample in the group
        candidate_roles = required + list(ca.get("optional_uses", []))
    else:
        uses = list(ca.get("uses", []))
        any_uses = list(ca.get("any_uses", []))
        contributing = [s for s in grp if _contributes(ca, s)]
        if not contributing:
            return None, None
        # Analyses that decode all samples jointly need every sample to contribute.
        if ca.get("require_all") and len(contributing) < len(grp):
            return None, None
        candidate_roles = uses + any_uses + list(ca.get("optional_uses", []))

    # A role feeds a --list file when at least one contributing sample supplies it; the
    # list then contains only those samples. run_ficture2_multi_cells resolves each
    # sample's cell-count source per-sample (MEX vs tiled transcript) and tolerates
    # partial xy/boundaries/cluster coverage, so a mixed joint run (some samples with
    # boundaries, some with a cellxgene MEX) is packaged from one call.
    # An explicitly named list is always passed, including for a role the analysis does
    # not declare in uses/any_uses/optional_uses (e.g. adding cluster labels to an
    # analysis that would otherwise cluster on demand).
    list_roles = []
    for r in list(explicit) + candidate_roles:
        if r not in ROLE_LIST_FLAG or r in list_roles:
            continue
        if r in explicit or any(s["roles"].get(r) for s in contributing):
            list_roles.append(r)
    return contributing, list_roles


def write_cell_alias(src, dst, one_based, ca_id):
    """Normalize a cell analysis's companion cluster-label file into the packaged alias
    layout (`index<TAB>alias`, 0-based index, sorted) and write it to `dst`.

    The source is two columns, cluster id then label, with an optional header (a first
    line whose id is not an integer). It is split on tabs if the first line has one, else
    commas, else the first run of whitespace, so a label may itself contain spaces. Ids
    follow the analysis's own cluster files: supplied cluster labels are 1-based unless
    the analysis passes --zero-based-clust-id, and run_ficture2_multi_cells shifts them
    to 0-based, so a 1-based alias is shifted the same way here to stay in step. Leiden
    clusters computed on demand are already 0-based and taken as-is."""
    with open(src) as f:
        lines = [ln.rstrip("\r\n") for ln in f if ln.strip()]
    if not lines:
        sys.exit(f"ERROR: empty alias file: {src} (cell analysis '{ca_id}')")
    delim = "\t" if "\t" in lines[0] else ("," if "," in lines[0] else None)
    base = 1 if one_based else 0
    index2label = {}
    for n, line in enumerate(lines):
        toks = line.split(delim, 1)
        cid = toks[0].strip().strip('"')
        label = toks[1].strip().strip('"') if len(toks) > 1 else ""
        if n == 0 and not cid.lstrip("-").isdigit():
            continue   # header
        if not cid.lstrip("-").isdigit() or not label:
            sys.exit(f"ERROR: alias file {src} (cell analysis '{ca_id}'): expected "
                     f"'<cluster id> <label>', got: {line!r}")
        idx = int(cid) - base
        if idx < 0:
            sys.exit(f"ERROR: alias file {src} (cell analysis '{ca_id}'): cluster id {cid} "
                     f"is below {base}; this analysis's cluster ids are "
                     f"{'1' if one_based else '0'}-based.")
        if idx in index2label:
            sys.exit(f"ERROR: alias file {src} (cell analysis '{ca_id}'): cluster id {cid} "
                     f"is listed more than once.")
        index2label[idx] = label
    with open(dst, "w") as f:
        f.write("index\talias\n")
        f.writelines(f"{i}\t{index2label[i]}\n" for i in sorted(index2label))
    return dst


def _table_header(path, what):
    """(delimiter, column names) of a TSV/CSV table, optionally gzipped: tab-delimited if
    the header line contains a tab, else comma-delimited."""
    opener = gzip.open if path.endswith(".gz") else open
    try:
        with opener(path, "rt", encoding="utf-8-sig", newline="") as f:
            line = f.readline()
    except (OSError, UnicodeDecodeError) as e:
        sys.exit(f"ERROR: cannot read {path} ({what}): {e}")
    if not line.strip():
        sys.exit(f"ERROR: empty file: {path} ({what})")
    delim = "\t" if "\t" in line else ","
    return delim, [c.strip() for c in next(csv.reader([line.rstrip("\r\n")], delimiter=delim))]


def cell_metadata_spec(ca, cfg=None):
    """Validate the `metadata` / `umap` keys of a cell analysis and resolve them into how
    its tables are read; None for an analysis without `metadata`.

    `metadata` is a per-cell table (TSV or CSV, optionally .gz) whose cluster column gives
    each cell's label; `metadata_colnames` renames its sample / cell / cluster / umap_x /
    umap_y columns (CELL_METADATA_COLNAMES are the defaults, a partial map overrides only
    the keys it names). The UMAP embedding comes from a separate `umap` table when one is
    given (`umap_colnames`: sample / cell / x / y), else from the metadata table when it
    has both UMAP columns, else none is supplied and the UMAP is computed as usual. A
    sample column may be absent from either table (allowed for a single-sample decode;
    checked at conversion) unless its name was given explicitly.

    Paths are made absolute in place. Returns {path, delim, sample, cell, cluster, umap},
    where `sample` is a column name or None and `umap` is None or {path, delim, sample,
    cell, x, y}. With `cfg` (at planning), an embedding the table has but that is not used
    is reported."""
    cid = ca.get("id", "?")
    present = [k for k in CELL_METADATA_KEYS if ca.get(k) is not None]
    if not present:
        return None
    if ca.get("metadata") is not None and (not isinstance(ca["metadata"], str) or not ca["metadata"].strip()):
        sys.exit(f"ERROR: 'metadata' in cell analysis '{cid}' must be a non-empty file path.")
    if not ca.get("metadata"):
        sys.exit(f"ERROR: cell analysis '{cid}' sets {', '.join(present)} without 'metadata', "
                 f"the per-cell table they belong to.")
    if ca.get("umap_colnames") is not None and not ca.get("umap"):
        sys.exit(f"ERROR: cell analysis '{cid}' sets 'umap_colnames' without a separate 'umap' "
                 f"file. UMAP columns of the metadata table are named in 'metadata_colnames' "
                 f"(umap_x, umap_y).")
    own_lists = ca.get("lists")
    conflicts = [name for name, hit in (
        ("alias", bool(ca.get("alias"))),
        ("lists.clusters", isinstance(own_lists, dict) and "clusters" in own_lists),
        ("multi_import", bool(ca.get("multi_import")))) if hit]
    if conflicts:
        sys.exit(f"ERROR: cell analysis '{cid}' combines 'metadata' with {', '.join(conflicts)}. "
                 f"The metadata table already supplies this analysis's clusters and their "
                 f"labels, and is decoded jointly; put it on a separate cell_analyses entry.")

    def colnames(key, defaults):
        given = ca.get(key) or {}
        if not isinstance(given, dict):
            sys.exit(f"ERROR: '{key}' in cell analysis '{cid}' must be a map of "
                     f"{' / '.join(defaults)} -> column name (got {type(given).__name__}).")
        bad = sorted(k for k in given if k not in defaults)
        if bad:
            sys.exit(f"ERROR: unrecognized key(s) in '{key}' of cell analysis '{cid}': "
                     f"{', '.join(bad)}. Recognized keys: {', '.join(defaults)}.")
        bad = sorted(k for k, v in given.items() if not isinstance(v, str) or not v)
        if bad:
            sys.exit(f"ERROR: '{key}' in cell analysis '{cid}': the column name for "
                     f"{', '.join(bad)} must be a non-empty string.")
        return {**defaults, **given}, set(given)

    def table(key):
        if not isinstance(ca[key], str):
            sys.exit(f"ERROR: '{key}' in cell analysis '{cid}' must be a file path.")
        full = os.path.abspath(os.path.expanduser(ca[key]))
        if not os.path.isfile(full):
            sys.exit(f"ERROR: file not found: {ca[key]} (cell analysis '{cid}', {key})")
        ca[key] = full
        return (full,) + _table_header(full, f"cell analysis '{cid}', {key}")

    def require(path, key, names, hdrs, wanted):
        missing = [f"{k} '{names[k]}'" for k in wanted if names[k] not in hdrs]
        if missing:
            sys.exit(f"ERROR: {path} (cell analysis '{cid}', {key}) has no column for "
                     f"{', '.join(missing)}. Its columns are: {', '.join(hdrs)}. Name the "
                     f"right ones in '{key}_colnames'.")

    path, delim, hdrs = table("metadata")
    names, explicit = colnames("metadata_colnames", CELL_METADATA_COLNAMES)
    # Naming either UMAP column says the table carries the embedding, so both must exist.
    umap_named = bool(explicit & {"umap_x", "umap_y"})
    require(path, "metadata", names, hdrs,
            ["cell", "cluster"] + (["sample"] if "sample" in explicit else [])
            + (["umap_x", "umap_y"] if umap_named else []))
    spec = {"path": path, "delim": delim, "cell": names["cell"], "cluster": names["cluster"],
            "sample": names["sample"] if names["sample"] in hdrs else None, "umap": None}
    if ca.get("umap"):
        named = sorted(explicit & {"umap_x", "umap_y"})
        if named:
            sys.exit(f"ERROR: cell analysis '{cid}' names UMAP columns of the metadata table "
                     f"(metadata_colnames: {', '.join(named)}) and also a separate 'umap' file; "
                     f"it is ambiguous which embedding to use. Keep one.")
        upath, udelim, uhdrs = table("umap")
        unames, uexplicit = colnames("umap_colnames", CELL_UMAP_COLNAMES)
        require(upath, "umap", unames, uhdrs,
                ["cell", "x", "y"] + (["sample"] if "sample" in uexplicit else []))
        spec["umap"] = {"path": upath, "delim": udelim, "cell": unames["cell"],
                        "x": unames["x"], "y": unames["y"],
                        "sample": unames["sample"] if unames["sample"] in uhdrs else None}
        if cfg is not None and names["umap_x"] in hdrs and names["umap_y"] in hdrs:
            say_once(cfg, f"NOTE: cell analysis '{cid}': the metadata table has UMAP columns too "
                          f"({names['umap_x']}, {names['umap_y']}); the separate 'umap' file {upath} "
                          f"is the one used.")
    elif names["umap_x"] in hdrs and names["umap_y"] in hdrs:
        spec["umap"] = {"path": path, "delim": delim, "cell": names["cell"],
                        "x": names["umap_x"], "y": names["umap_y"], "sample": spec["sample"]}
    elif cfg is not None and any("umap" in h.lower() for h in hdrs):
        say_once(cfg, f"WARNING: {path} (cell analysis '{cid}', metadata) has column(s) "
                      f"{', '.join(h for h in hdrs if 'umap' in h.lower())} but not both "
                      f"'{names['umap_x']}' and '{names['umap_y']}', so its embedding is not used and "
                      f"the UMAP is computed from the decode. Name its columns in "
                      f"'metadata_colnames' (umap_x, umap_y) to use it.")
    return spec


def _write_if_changed(path, text):
    """Write `text` to `path` (gzip-compressed for a .gz path) unless it already holds
    exactly that, so the file's timestamp is meaningful to make. Returns `path`."""
    opener = gzip.open if path.endswith(".gz") else open
    if os.path.exists(path):
        try:
            with opener(path, "rt", encoding="utf-8", newline="") as f:
                if f.read() == text:
                    return path
        except (OSError, EOFError, UnicodeDecodeError):
            pass   # unreadable (e.g. a truncated earlier write): rewrite
    with opener(path, "wt", encoding="utf-8", newline="") as f:
        f.write(text)
    return path


def _read_cell_table(path, delim, columns, grp_sids, cfg, what):
    """Read the named columns of a per-cell table as stripped strings, renamed to the
    keys of `columns` (key -> column name), restricted to the rows of this group's
    samples. `columns['sample_id']` is None for a table without a sample column, which
    can only describe a single sample."""
    import pandas as pd
    cols = {k: c for k, c in columns.items() if c is not None}
    if len(set(cols.values())) < len(cols):
        sys.exit(f"ERROR: {path} ({what}): one column is named for more than one of "
                 f"{', '.join(cols)}.")
    wanted = set(cols.values())
    try:
        # column names are matched stripped, as _table_header reports them
        df = pd.read_csv(path, sep=delim, dtype=str, keep_default_na=False, na_filter=False,
                         usecols=lambda c: c.strip() in wanted, encoding="utf-8-sig")
        df = df.rename(columns=str.strip).rename(columns={c: k for k, c in cols.items()})[list(cols)]
    except Exception as e:   # malformed rows, undecodable bytes, a truncated gzip
        sys.exit(f"ERROR: cannot read {path} ({what}): {e}")
    for k in cols:
        df[k] = df[k].str.strip()
    if "sample_id" not in cols:
        if len(grp_sids) != 1:
            sys.exit(f"ERROR: {path} ({what}) has no sample column, which is only possible "
                     f"when it describes a single sample; this decode has {len(grp_sids)} "
                     f"({', '.join(grp_sids)}). Its columns are: "
                     f"{', '.join(_table_header(path, what)[1])}. Add the column, or name it in "
                     f"the matching *_colnames map.")
        df.insert(0, "sample_id", grp_sids[0])
        return df
    # Sample ids outside the run are reported once per table, not once per --out-root group.
    unknown = sorted(set(df["sample_id"].unique()) - set(cfg.get("_all_sids", grp_sids)))
    warned = cfg.setdefault("_cell_table_warned", set())
    if unknown and path not in warned:
        warned.add(path)
        print(f"WARNING: {path} ({what}) has rows for sample id(s) not in this run, which are "
              f"ignored: {', '.join(u or repr(u) for u in unknown)}", file=sys.stderr)
    return df[df["sample_id"].isin(grp_sids)]


def convert_cell_metadata(cid, spec, grp_sids, cfg, sge_root, report_sids=None):
    """Convert cell analysis `cid`'s `metadata` table (`spec`, from cell_metadata_spec) into the files
    the cells stage consumes for one out_dir group, all under `sge_root`:

      * clusters.<id>.<sample>.tsv.gz  `cell_id<TAB>topK` per sample, integer 0-based ids;
      * in_clusters.<id>.tsv           the --list-cluster file naming them;
      * alias.<id>.tsv                 `index<TAB>alias`, the label of each id;
      * umap.<id>.tsv.gz               sample_id, cell_id, UMAP1, UMAP2 (if a UMAP is supplied).

    Ids are numbered by abundance over this group's rows, most cells = 0, ties by label,
    so they are contiguous within the fic dir that decodes them: the pixel decode numbers
    its factors by column position in the shared pseudobulk, which only matches the ids
    when none is skipped. An --out-root run therefore numbers each sample on its own.

    A cell whose label is empty, NA or NaN has no label and is left out; so is a UMAP
    row without a labelled cell. Each file is rewritten only when its content changes.
    Returns {alias, umap (path or None), deps (every file written but the alias)}."""
    path, umap = spec["path"], spec["umap"]
    what = f"cell analysis '{cid}', metadata"
    in_table = umap is not None and umap["path"] == path   # embedding in the same table
    df = _read_cell_table(path, spec["delim"], {
        "sample_id": spec["sample"], "cell_id": spec["cell"], "label": spec["cluster"],
        **({"x": umap["x"], "y": umap["y"]} if in_table else {})}, grp_sids, cfg, what)

    unlabelled = df["label"].str.lower().isin(CELL_METADATA_NO_VALUE)
    for sid, n in df[unlabelled].groupby("sample_id").size().items():
        if report_sids is not None and sid not in report_sids:
            continue   # a sample this analysis does not cover: its labels are not used at all
        total = int((df["sample_id"] == sid).sum())
        # Routine for a table that keeps QC-failed cells; more than half suggests a wrong column.
        say_for(cfg, f"{'WARNING' if 2 * n > total else 'NOTE'}: {path} ({what}): rows without a "
                     f"cluster label (empty, NA or NaN) are left out of this analysis: ",
                f"{sid}: {n} of {total} rows", ".")
    lab = df[~unlabelled]
    for col, kind in (("label", "cluster label"), ("cell_id", "cell id")):
        bad = lab[lab[col].str.contains(r"[\t\r\n]", regex=True) | (lab[col] == "")]
        if len(bad):
            r = bad.iloc[0]
            sys.exit(f"ERROR: {path} ({what}): {kind} {r[col]!r} (sample {r['sample_id']}, "
                     f"cell {r['cell_id']!r}) is empty or contains a tab or line break.")
    lab = lab.drop_duplicates(["sample_id", "cell_id", "label"])
    dup = lab[lab.duplicated(["sample_id", "cell_id"], keep=False)]
    if len(dup):
        r = dup.iloc[0]
        labels = dup[(dup["sample_id"] == r["sample_id"]) & (dup["cell_id"] == r["cell_id"])]["label"]
        sys.exit(f"ERROR: {path} ({what}): cell {r['cell_id']!r} of sample {r['sample_id']} is "
                 f"listed with conflicting cluster labels ({', '.join(map(repr, labels))}); "
                 f"{dup.drop_duplicates(['sample_id', 'cell_id']).shape[0]} cell(s) are affected.")
    labelled = set(lab["sample_id"].unique())
    missing = [sid for sid in grp_sids if sid not in labelled]
    if len(missing) == len(grp_sids):
        sys.exit(f"ERROR: {path} ({what}) has no labelled cell for sample(s) "
                 f"{', '.join(missing)}. The analysis needs labels for at least one sample "
                 f"decoded together: sample ids must equal the run's ({', '.join(grp_sids)}), "
                 f"and an empty, NA or NaN label does not count.")
    for sid in missing:
        if report_sids is not None and sid not in report_sids:
            continue
        # The clusters come from the labelled samples; this one is decoded with them and
        # its cells are kept, without a cluster (see run_ficture2_multi_cells).
        say_for(cfg, f"WARNING: {path} ({what}) has no labelled cell for sample(s) ", sid,
                f" (sample ids must equal the run's, and an empty, NA or NaN label does not "
                f"count). The clusters are those of the other {len(grp_sids) - len(missing)} "
                f"sample(s): these samples get the pixel-level map, and their cells are kept "
                f"without a cluster and without a UMAP of their own. With --cell-fit each "
                f"such cell still gets its best-fitting cluster (maxK, maxP).")
    counts = lab["label"].value_counts()
    order = sorted(counts.index, key=lambda label: (-counts[label], label))
    if len(order) > CELL_METADATA_MAX_CLUSTERS:
        sys.exit(f"ERROR: {path} ({what}) has {len(order)} distinct cluster labels for "
                 f"sample(s) {', '.join(grp_sids)}; at most {CELL_METADATA_MAX_CLUSTERS} can be "
                 f"given a colour.")
    lab = lab.assign(topK=lab["label"].map({label: i for i, label in enumerate(order)}))

    list_lines, deps = [], []
    for sid in grp_sids:
        sub = lab.loc[lab["sample_id"] == sid, ["cell_id", "topK"]]
        f = _write_if_changed(os.path.join(sge_root, f"clusters.{cid}.{sid}.tsv.gz"),
                              sub.to_csv(sep="\t", index=False, lineterminator="\n"))
        list_lines.append(f"{sid}\t{f}\n")
        deps.append(f)
    deps.append(_write_if_changed(os.path.join(sge_root, f"in_clusters.{cid}.tsv"), "".join(list_lines)))
    alias = _write_if_changed(os.path.join(sge_root, f"alias.{cid}.tsv"),
                              "index\talias\n" + "".join(f"{i}\t{label}\n" for i, label in enumerate(order)))

    umap_path = None
    if umap is not None:
        uwhat = what if in_table else f"cell analysis '{cid}', umap"
        udf = df[["sample_id", "cell_id", "x", "y"]] if in_table else _read_cell_table(
            umap["path"], umap["delim"],
            {"sample_id": umap["sample"], "cell_id": umap["cell"], "x": umap["x"], "y": umap["y"]},
            grp_sids, cfg, uwhat)
        umap_path = _write_if_changed(os.path.join(sge_root, f"umap.{cid}.tsv.gz"),
                                      _canonical_umap(udf, lab, None if in_table else df,
                                                      [sid for sid in grp_sids if sid in labelled],
                                                      umap["path"], uwhat, cfg))
        deps.append(umap_path)
    return {"alias": alias, "umap": umap_path, "deps": deps}


def _canonical_umap(udf, lab, cells, grp_sids, path, what, cfg):
    """The supplied embedding (sample_id, cell_id, x, y as strings) restricted to the
    labelled cells of `lab`, as the text of the joint table run_ficture2_multi_cells
    --umap-tsv reads. A cell with empty/NA coordinates has no UMAP point. `cells` is the
    metadata table when the embedding is a separate file (else None): a UMAP row for a
    cell that table does not have at all is reported, as is a labelled cell left without
    a UMAP point; a row for a cell that is merely unlabelled is not."""
    import numpy as np
    import pandas as pd
    if cells is not None:
        stray = udf.merge(cells[["sample_id", "cell_id"]].drop_duplicates(), how="left",
                          on=["sample_id", "cell_id"], indicator=True)
        stray = stray[stray["_merge"] == "left_only"]
        for sid, sub in stray.groupby("sample_id"):
            say_for(cfg, f"WARNING: {path} ({what}): rows for cells that the metadata table does not "
                         f"have are ignored (check that both write cell ids the same way): ",
                    f"{sid}: {len(sub)} rows (e.g. cell {sub['cell_id'].iloc[0]!r})", ".")
    no_value = udf["x"].str.lower().isin(CELL_METADATA_NO_VALUE) | udf["y"].str.lower().isin(CELL_METADATA_NO_VALUE)
    udf = udf[~no_value].merge(lab[["sample_id", "cell_id"]], on=["sample_id", "cell_id"])
    xy = udf[["x", "y"]].apply(pd.to_numeric, errors="coerce")
    bad = ~np.isfinite(xy.to_numpy(dtype=float)).all(axis=1)
    if bad.any():
        r = udf[bad].iloc[0]
        sys.exit(f"ERROR: {path} ({what}): non-numeric UMAP coordinates ({r['x']!r}, {r['y']!r}) "
                 f"for cell {r['cell_id']!r} of sample {r['sample_id']}.")
    udf = udf.assign(UMAP1=xy["x"], UMAP2=xy["y"]).drop(columns=["x", "y"]).drop_duplicates()
    dup = udf[udf.duplicated(["sample_id", "cell_id"], keep=False)]
    if len(dup):
        r = dup.iloc[0]
        sys.exit(f"ERROR: {path} ({what}): cell {r['cell_id']!r} of sample {r['sample_id']} has "
                 f"more than one UMAP position.")
    # Each sample's UMAP is its own rows of this table, and packaging cannot tile none.
    have = set(udf["sample_id"].unique())
    missing = [sid for sid in grp_sids if sid not in have]
    if missing and len(missing) == len(grp_sids):
        sys.exit(f"ERROR: {path} ({what}) has no UMAP coordinates for any labelled cell (sample(s) "
                 f"{', '.join(missing)}); check that its sample and cell ids match the metadata "
                 f"table's. To have the UMAP computed instead, do not supply one: leave out "
                 f"'umap', and name no UMAP columns that exist in the metadata table.")
    for sid in missing:
        say_for(cfg, f"WARNING: {path} ({what}) has no UMAP coordinates for any labelled cell of "
                     f"sample(s) ", sid,
                f" (check that its sample and cell ids match the metadata table's): they get no "
                f"UMAP of their own for this analysis, only the shared one.")
    n_lab, n_umap = lab.groupby("sample_id").size(), udf.groupby("sample_id").size()
    for sid in grp_sids:
        if sid not in missing and n_umap[sid] < n_lab[sid]:
            say_for(cfg, f"WARNING: {path} ({what}): labelled cells without a UMAP position (no row, "
                         f"or empty/NA coordinates) are absent from the UMAP layer: ",
                    f"{sid}: {n_lab[sid] - n_umap[sid]} of {n_lab[sid]} cells", ".")
    max_x, max_y = udf["UMAP1"].abs().max(), udf["UMAP2"].abs().max()
    if max_x > UMAP_MAX_ABS_X or max_y > UMAP_MAX_ABS_Y:
        scale = min(UMAP_MAX_ABS_X / max_x if max_x > 0 else math.inf,
                    UMAP_MAX_ABS_Y / max_y if max_y > 0 else math.inf)
        print(f"WARNING: {path} ({what}): UMAP coordinates reach |x| = {max_x:g}, |y| = {max_y:g}, "
              f"beyond what the UMAP tiles can hold (|x| <= {UMAP_MAX_ABS_X:g}, |y| <= "
              f"{UMAP_MAX_ABS_Y:g}); the whole embedding is scaled by {scale:.6g}.", file=sys.stderr)
        udf = udf.assign(UMAP1=udf["UMAP1"] * scale, UMAP2=udf["UMAP2"] * scale)
    return udf.to_csv(sep="\t", index=False, lineterminator="\n", float_format="%.8g")


def samples_for_analysis(ca, grp):
    """The group's samples as cell analysis `ca` sees them. `role_from` maps a role to a
    named reformat-ingest output (an ingest.produces key outside ROLE_KEYS, e.g. Atera's
    clusters_azimuth_fine), so one platform can feed the same role to several analyses from
    different files. A sample without that output lacks the role for this analysis."""
    role_from = ca.get("role_from")
    if not role_from:
        return grp
    view = []
    for s in grp:
        roles = dict(s["roles"])
        for role, key in role_from.items():
            path = s.get("produced", {}).get(key)
            if path:
                roles[role] = path
            else:
                roles.pop(role, None)
        view.append({**s, "roles": roles})
    return view


def _raw_transcript_path(s, cfg):
    """The raw transcript text file sge_convert will ingest for sample `s` (an explicit
    raw_transcript, else the first profile autodetect candidate present in in_dir), or
    None when there is none or it is not a readable CSV/TSV."""
    path = s.get("raw_transcript")
    if not path and s.get("in_dir"):
        path = next((p for p in (os.path.join(s["in_dir"], c["file"])
                                 for c in cfg.get("ingest", {}).get("autodetect", []))
                     if os.path.exists(p)), None)
    if path and os.path.isfile(path) and re.search(r"\.(csv|tsv|txt)(\.gz)?$", path):
        return path
    return None


def autodetect_transcript_cell_column(samples, cfg):
    """Turn on cell analysis from the raw transcript's own cell-id column when the profile
    names one to look for (ingest.csv_colname_cell_auto, e.g. MERFISH `cell_id`), none was
    declared, and no sample brings another per-cell source (boundaries, a MEX or a
    cell-by-gene matrix): then the column is the only thing that assigns molecules to
    cells. Every sample must carry it, since ingest is configured once for the run."""
    ing = cfg.get("ingest", {})
    col = ing.get("csv_colname_cell_auto")
    if not col or ing.get("csv_colname_cell") or not samples:
        return
    def has_col(s):
        path = _raw_transcript_path(s, cfg)
        return bool(path) and col in _table_header(path, "raw transcript")[1]

    other = [s["id"] for s in samples if any(s["roles"].get(r) for r in ("boundaries", "mex", "cellxgene"))]
    if other or any(s["roles"].get("transcript") for s in samples):
        unused = [s["id"] for s in samples if not s["roles"].get("transcript") and has_col(s)]
        if other and unused:
            alone = [sid for sid in unused if sid not in other]
            print(f"NOTE: the raw transcript of sample(s) {', '.join(unused)} has a '{col}' column, "
                  f"which is not used: sample(s) {', '.join(other)} give cell boundaries or a "
                  f"cell-by-gene matrix, and their cells are taken from those."
                  + (f" Sample(s) {', '.join(alone)} give neither, so nothing assigns their "
                     f"molecules to cells." if alone else "")
                  + f" Pass --colname-transcript-cell {col} to assign molecules to cells from the "
                  f"column instead, in every sample.", file=sys.stderr)
        return
    have = [has_col(s) for s in samples]
    if all(have):
        ing["csv_colname_cell"] = col
        for s in samples:
            s["has_tx_cell_id"] = True
        print(f"NOTE: the raw transcripts carry a '{col}' column and no cell boundaries or "
              f"cell-by-gene matrix were given: "
              + ("carrying it into the ingested transcript as its cell-id column; no cell "
                 "analysis runs from it under --no-ficture " if cfg.get("_no_ficture") else
                 "assigning molecules to cells from it ")
              + f"(as --colname-transcript-cell {col}; --colname-transcript-cell none turns "
              f"this off).", file=sys.stderr)
    elif any(have):
        missing = ", ".join(s["id"] for s, h in zip(samples, have) if not h)
        print(f"WARNING: only some raw transcripts carry a '{col}' column (not: {missing}); "
              f"it is not used for cell analysis.", file=sys.stderr)


def _tx_cell_col_hint(ca, lacking, cfg, run_wide=False):
    """The usual cause of a sample without per-cell input: its raw transcript carries a
    per-molecule cell-id column that was not declared, so nothing says which molecule
    belongs to which cell. Returns the sentence that says so ("" when it does not apply),
    only where declaring the column would help: an sge_convert ingest, an analysis that
    takes it. `run_wide` adds that the flag applies to every sample of the run."""
    ing = cfg.get("ingest", {})
    if (ing.get("csv_colname_cell") or ing.get("method", "sge_convert") != "sge_convert"
            or "tx_cell_id" not in ca.get("uses", []) + ca.get("any_uses", [])):
        return ""
    for s in lacking:
        raw = None if s["roles"].get("transcript") else _raw_transcript_path(s, cfg)
        if not raw:
            continue
        cols = [c for c in _table_header(raw, "raw transcript")[1]
                if c.strip().lower() in ("cell_id", "cell", "cellid")]
        if not cols:
            continue
        if cfg.get("_tx_cell_none"):
            return (f" The raw transcript has a '{cols[0]}' column, which --colname-transcript-cell "
                    f"none told the run not to use: drop that flag, or pass "
                    f"--colname-transcript-cell {cols[0]}, to assign molecules to cells from it.")
        return (f" The raw transcript has a '{cols[0]}' column: add --colname-transcript-cell "
                f"{cols[0]} to assign molecules to cells from it"
                + (" (in every sample of the run, in place of the cell boundaries)." if run_wide else "."))
    return ""


def _no_cell_input_reason(ca, grp, cfg):
    """Why cell analysis `ca` has no input for the samples of `grp` (as the analysis sees
    them, see samples_for_analysis), with the likely fix: (ids of the samples at fault, the
    rest of a sentence that starts "sample(s) <ids>")."""
    ing = cfg.get("ingest", {})
    if ca.get("generic_cell"):
        lacking = list(grp)
        why = (" are not set up for it: this platform's cell analysis runs only when --colname-cell "
               "names the cell-id column of the transcript (its 5th column), or when every sample "
               "has a 'mex' directory, and neither is the case.")
        with_mex = [s["id"] for s in grp if s["roles"].get("mex")]
        if with_mex:
            why += f" (Only sample(s) {', '.join(with_mex)} have a 'mex'.)"
        if "mex" in explicit_lists(ca):
            why += (" (The MEX list given with --list-mex / lists.mex does not count: this "
                    "analysis reads each sample's own 'mex'.)")
        if ing.get("csv_colname_cell"):
            why += (f" --colname-transcript-cell {ing['csv_colname_cell']} only names the column a "
                    f"raw transcript's ingest carries through; it does not turn the cell analysis "
                    f"on: add --colname-cell {ing['csv_colname_cell']} for that.")
        else:
            # a transcript that does carry a 5th column: most likely the cell id, undeclared
            for s in grp:
                cols = _transcript_columns(s["roles"]["transcript"]) if s["roles"].get("transcript") else None
                if cols and cols[1] and len(cols[0]) >= 5:
                    why += (f" The transcript of sample {s['id']} has a 5th column, '{cols[0][4]}': "
                            f"add --colname-cell {cols[0][4]} to run the cell analysis from it.")
                    break
    else:
        lacking = [s for s in grp if not _contributes(ca, s)]
        why = f" do not supply the per-cell input it needs: {_cell_input_need(ca, cfg)}."
        have = [s["id"] for s in grp if s not in lacking]
        if have:
            why += (f" It decodes all samples together (require_all), so it does not run for "
                    f"sample(s) {', '.join(have)} alone.")
        why += _tx_cell_col_hint(ca, lacking, cfg)
    return [s["id"] for s in lacking], why


def plan_cell_analyses(grp, sge_root, cfg, fic_dir, default_model_id, multi, report=True):
    """Write per-cell-analysis role lists; return the analyses that have inputs, each
    tagged with the sample ids that contribute (`sids`).

    An analysis with a ``multi_import`` command is a per-sample import for joint
    runs (e.g. Xenium Ranger clusters, which are sample-specific and cannot be
    jointly decoded) — it is skipped here for multi and handled in the image stage. A
    `lists` override does not change that routing: such an analysis is per-sample by
    nature, so a joint list belongs on one of the jointly decoded analyses instead.

    `report` is off when the cells stage is not part of this run (--only/--skip): what is
    skipped or only partly covered is then not this run's business. Errors still stop it.
    """
    active, skipped = [], []
    user = cfg.get("_user_cell_analyses", {})   # the analyses --config names (see build_config)
    models = [m["model_id"] for m in resolved_models(cfg["ficture"])[0]]
    for ca in cfg.get("cell_analyses", []):
        if multi and ca.get("multi_import"):
            own = [k for k in ("name", "alias", "lists", "extra_flags", "model_id") if k in user.get(ca["id"], {})]
            if own and report:
                say_once(cfg, f"WARNING: cell analysis '{ca['id']}' is imported per sample in a joint "
                              f"run (multi_import: {ca['multi_import']}), and that import does not read "
                              f"its {', '.join(own)} from --config. Put them on a jointly decoded "
                              f"analysis instead.")
            continue
        if "model_id" in ca and ca["model_id"] not in models:
            sys.exit(f"ERROR: cell analysis '{ca['id']}': model_id '{ca['model_id']}' is not a model "
                     f"of this run (models: {', '.join(models) or 'none'}).")
        meta = None
        meta_spec = cell_metadata_spec(ca, cfg)
        if meta_spec:
            # The clusters list converted from the table is this analysis's explicit
            # list: it satisfies a `clusters` requirement and replaces any other source.
            ca = {**ca, "lists": {**explicit_lists(ca),
                                  "clusters": os.path.join(sge_root, f"in_clusters.{ca['id']}.tsv")}}
        view = samples_for_analysis(ca, grp)
        contributing, list_roles = _resolve_cell_inputs(ca, view, cfg)
        if contributing is None:
            lacking, why = _no_cell_input_reason(ca, view, cfg)
            if meta_spec:
                # Asked for by name in the config: never drop it without a word.
                sys.exit(f"ERROR: cell analysis '{ca['id']}' (metadata) cannot run: sample(s) "
                         f"{', '.join(lacking)}{why}")
            skipped.append((ca, lacking, why))
            continue
        if ca.get("generic_cell") and "mex" not in list_roles:
            check_generic_cell_column(grp, cfg)
        if len(contributing) < len(grp) and report:
            left_out = [s for s in view if s not in contributing]
            # (queued per cause, so analyses sharing their inputs are named on one line)
            say_for(cfg, f"WARNING: sample(s) {', '.join(s['id'] for s in left_out)} get no cell layer "
                         f"from cell analysis ",
                    f"'{ca['id']}'" + (" (their labels in its metadata table are not used)" if meta_spec else ""),
                    f", which cover(s) sample(s) {', '.join(s['id'] for s in contributing)} only: they do "
                    f"not supply the per-cell input needed: {_cell_input_need(ca, cfg)}."
                    + _tx_cell_col_hint(ca, left_out, cfg, run_wide=True))
        if meta_spec:
            # Every sample of the group, not only the contributing ones:
            # run_ficture2_multi_cells decodes all samples of the fic dir. Rows without a
            # label are reported for the contributing samples only: the others' are unused.
            meta = convert_cell_metadata(ca["id"], meta_spec, [s["id"] for s in grp], cfg, sge_root,
                                         report_sids=[s["id"] for s in contributing])
        bnd = cfg.get("roles", {}).get("boundaries", {})
        explicit = explicit_lists(ca)
        list_files = {}
        for role in list_roles:
            # A list named in `lists` is passed through verbatim — the sample ids in it
            # are the join key for every later stage, so they are checked against the
            # run's own ids rather than trusted blindly.
            if role in explicit:
                list_files[role] = explicit[role]
                _check_list_ids(explicit[role], role, ca["id"],
                                [s["id"] for s in contributing], cfg.get("_all_sids", []))
                continue
            # Only the contributing samples that actually supply this role (a mixed run
            # lists, e.g., boundaries for some samples and mex for others).
            samples_with = [s for s in contributing if s["roles"].get(role)]
            path = os.path.join(sge_root, f"in_{role}.{ca['id']}.tsv")
            with open(path, "w") as f:
                for s in samples_with:
                    # For geojson boundaries, append the sample's scale JSON as a third
                    # column so the decode can rescale polygon coords into microns when
                    # deriving centroids (units_json is relative to the sample's in_dir).
                    if role == "boundaries" and bnd.get("units_json") and s.get("in_dir"):
                        scale_json = _abs_in_dir(bnd["units_json"], s["in_dir"])
                        f.write(f"{s['id']}\t{s['roles'][role]}\t{scale_json}\n")
                    else:
                        f.write(_role_list_line(s["id"], role, s["roles"][role]))
            list_files[role] = path
        model_id = ca.get("model_id", default_model_id)
        model_path = os.path.join(fic_dir, f"{model_id}.model.tsv")
        fit_width = next((m["width"] for m in resolved_models(cfg["ficture"])[0]
                          if m["model_id"] == model_id), None)
        alias = None
        if meta:
            alias = meta["alias"]
        elif ca.get("alias"):
            # 1-based exactly when the analysis decodes supplied cluster labels (a `lists`
            # override or the samples' clusters role) without --zero-based-clust-id.
            one_based = ("clusters" in list_files
                         and "--zero-based-clust-id" not in (ca.get("extra_flags") or []))
            alias = write_cell_alias(ca["alias"], os.path.join(sge_root, f"alias.{ca['id']}.tsv"),
                                     one_based, ca["id"])
        elif ca.get("alias_from"):
            # Labels written by the reformat ingest, already in the packaged layout (0-based
            # index<TAB>alias) and only present once ingest has run, so they are deployed
            # as-is rather than validated here. Each sample numbers its own labels, so they
            # name a single-sample decode only.
            paths = [s.get("produced", {}).get(ca["alias_from"]) for s in contributing]
            if len(paths) == 1 and paths[0]:
                alias = paths[0]
            else:
                print(f"NOTE: cell analysis '{ca['id']}': not attaching the '{ca['alias_from']}' "
                      f"labels, which are per sample, to a decode of {len(paths)} samples.",
                      file=sys.stderr)
        active.append({"id": ca["id"], "sids": [s["id"] for s in contributing],
                       "name": ca.get("name"), "alias": alias,
                       "deps": meta["deps"] if meta else [],
                       "cmd": cmd_cells(ca, list_files, fic_dir, model_path, cfg, fit_width, meta)})
    # Every analysis that does not run is reported: one named in --config as a WARNING; a
    # platform-profile analysis whose optional input is simply absent while another analysis
    # runs (e.g. Xenium's `xeniumranger` on a bundle without Ranger clusters) as a NOTE, since
    # this run did not ask for it. A run left without any cell-level analysis is rarely
    # intended, so there the profile's own count too and it is a WARNING.
    if not report or not skipped:
        return active
    if not active:
        # One line for the whole cause: the first skipped analysis (the platform's main one)
        # with its reason in full, the rest with the roles they need.
        ca0, lacking, why = skipped[0]
        if len(skipped) > 1:
            also = {}
            for ca, _, _ in skipped[1:]:
                also.setdefault(_cell_input_need(ca), []).append(f"'{ca['id']}'")
            why += " Also skipped: " + "; ".join(
                f"cell analysis {', '.join(ids)}" + ("" if need == "none declared" else f" (needs {need})")
                for need, ids in also.items()) + "."
        if cfg.get("out_root") and len(cfg.get("_all_sids", [])) > 1:
            # Each --out-root sample is a run of its own: say whose output this is about, as
            # another sample of the same command may well get its cell analysis.
            head, tail = ("WARNING: no cell-level analysis is planned for sample(s) ",
                          f", each of which is analysed on its own under --out-root (cell analysis "
                          f"'{ca0['id']}' skipped): they{why}")
        else:
            head, tail = (f"WARNING: no cell-level analysis is planned (cell analysis '{ca0['id']}' "
                          f"skipped): sample(s) ", why)
        for sid in lacking:
            say_for(cfg, head, sid, tail)
        return active
    others = ", ".join(c["id"] for c in active)
    for ca, lacking, why in skipped:
        if ca["id"] in user:
            for sid in lacking:
                say_for(cfg, f"WARNING: cell analysis '{ca['id']}' (from --config) is not run: sample(s) ",
                        sid, f"{why} The other cell analyses ({others}) still run.")
        elif not (multi and ca.get("multi_import")):
            # A platform-profile analysis with an absent optional input: say so once, as a
            # note (e.g. a Xenium bundle whose Ranger analysis is still archived).
            by_id = {s["id"]: s for s in grp}
            for sid in lacking:
                in_dir = by_id.get(sid, {}).get("in_dir")
                hint = ""
                if (in_dir and os.path.exists(os.path.join(in_dir, "analysis.tar.gz"))
                        and not os.path.isdir(os.path.join(in_dir, "analysis"))):
                    hint = (" Its in_dir has analysis.tar.gz but no analysis/ folder: extract it there "
                            "(tar -xzf analysis.tar.gz) to include the Xenium Ranger clusters.")
                say_for(cfg, f"NOTE: the platform's cell analysis '{ca['id']}' is not run: sample(s) ",
                        sid, f"{why} The other cell analyses ({others}) still run.{hint}")
    return active


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def parse_arguments(_args):
    p = argparse.ArgumentParser(
        prog=f"cartloader {os.path.splitext(os.path.basename(__file__))[0]}",
        description="End-to-end multi-platform pipeline (ingest -> FICTURE -> cells -> "
                    "cartload -> images -> publish) assembled as a single resumable Makefile.")
    r = p.add_argument_group("Run Options")
    r.add_argument("--dry-run", action="store_true", help="Write the Makefile and print commands without executing")
    r.add_argument("--restart", action="store_true", help="Ignore existing outputs and rebuild (make -B)")
    r.add_argument("-j", "--n-jobs", type=int, default=None, help="Parallel jobs (default: 1)")
    r.add_argument("--threads", type=int, default=None, help="Threads per job (default: 4)")
    r.add_argument("--max-ram-gb", type=float, default=None,
                   help="Best-effort RAM target (decimal GB) for each punkst pixel-decode job (passed to "
                        "run_ficture2_multi and run_ficture2_multi_cells; default: their own, 64; 0 disables) "
                        "and, when given, each punkst tile-op job of packaging (run_cartload2 / "
                        "run_cartload2_multi; default: no target). Not a hard limit; with -j N up to N "
                        "such jobs may run at once")
    r.add_argument("--makefn", type=str, default="run_together.mk", help="Master Makefile name")
    r.add_argument("--only", type=str, help="Comma-separated stages to run exclusively (" + ",".join(STAGES) + "). "
                   "The earlier names ficture and cells are still accepted for ficture-hex and ficture-cells")
    r.add_argument("--skip", type=str, help="Comma-separated stages to skip (same names as --only)")
    r.add_argument("--skip-image-errors", action="store_true",
                   help="Tolerate an unreadable/corrupt OME-TIFF in the images stage: the image is "
                        "warned-and-skipped (and omitted from the catalog) instead of failing the run. "
                        "Re-run with this flag to regenerate the Makefile and resume past a corrupt image.")
    r.add_argument("--allow-unknown-config-keys", action="store_true",
                   help="Do not fail on unrecognized keys in --config (they are ignored). By default an "
                        "unknown key aborts the run, since a misplaced key (e.g. a top-level 'csv_colnames' "
                        "that belongs under 'ingest') is silently dropped otherwise. Checks top-level keys, "
                        "sample entries, the closed-schema blocks (ingest, cartload, resources, "
                        "image_defaults), and sample roles the platform cannot consume.")

    io = p.add_argument_group("Input/Output")
    io.add_argument("--platform", type=str, help="Platform preset, e.g. 10x_xenium, 10x_atera, 10x_visium_hd, cosmx_smi, merfish, generic")
    io.add_argument("--in-dir", type=str, help="Input directory for a single sample (roles auto-detected inside it)")
    io.add_argument("--in-prefix", type=str,
                    help="Input path prefix for a single sample, for platforms whose files are named by "
                         "suffix rather than laid out in a directory (Stereo-seq). E.g. --in-prefix "
                         "/data/C04687E314 picks up C04687E314.tissue.gef, C04687E314.cellbin.gef and "
                         "C04687E314_{HE,ssDNA,DAPI}_regist.tif. Missing files are skipped; --image and "
                         "the role flags override any of them. The sample id defaults to the basename.")
    io.add_argument("--in-transcript", type=str, help="Single sample: a pre-converted (already ingested) transcript TSV in the "
                                                      "transcripts.unsorted.tsv.gz layout (X, Y, gene, count[, cell_id]). It skips ingest entirely "
                                                      "(the `transcript` role) on every platform — use it to re-run analysis on a filtered/edited "
                                                      "transcript without re-ingesting. For a RAW platform CSV that still needs sge_convert, use "
                                                      "--raw-transcript instead.")
    io.add_argument("--raw-transcript", type=str, help="Single sample: a raw transcript CSV to ingest through sge_convert. Use instead of --in-dir "
                                                      "when the raw file is arbitrarily named / not in a standard directory. Pair with the "
                                                      "--colname-transcript-* flags if its columns are non-standard. Not applicable to "
                                                      "--platform stereoseq (which ingests binary GEFs via SAW, not a raw CSV).")
    io.add_argument("--in-cell-xy", type=str, help="Single sample: cell metadata (centroids) file for the xy role (optional)")
    io.add_argument("--in-cell-boundary", type=str, help="Single sample: cell boundary polygon file for the boundaries role (optional)")
    io.add_argument("--in-cellxgene", type=str, help="Single sample: cell-by-gene matrix CSV (e.g. MERSCOPE cell_by_gene.csv). "
                                                     "Converted to a MEX directory that drives cell clustering, so cell-based "
                                                     "analysis works without cell boundaries (optional).")
    io.add_argument("--geojson", type=str, help="Single sample: GeoJSON (Polygon/MultiPolygon) in the ingested transcript's um "
                                                "coordinates. Only transcripts inside the polygon(s) are kept (spatula "
                                                "filter-tsv --polygon), as the last ingest step. For a sample sheet, use a "
                                                "'geojson' column instead ('', '-', '.' or 'NA' = no filtering for that sample).")
    io.add_argument("--samples", type=str, help="TSV sample sheet (wide table of input roles) for a joint multi-sample run")
    io.add_argument("--images", type=str, help="TSV of per-image specs, one row per image (columns: sample, type, id, "
                                              "source/src, color, and the platform transform column e.g. merfish_csv). "
                                              "Images attach to samples by the `sample` column ('*'/blank = all samples).")
    io.add_argument("--image", action="append", metavar="type=..,source=..,..",
                    help="Single-sample image as comma-separated key=value pairs (keys: type, source/src, id, color, "
                         "transform (or the platform column e.g. merfish_csv), shrink_factor, high_memory, and the "
                         "orientation keys swapxy / rotate / flip_vertical / flip_horizontal — swapxy=true transposes "
                         "the image, for histology stored with its axes swapped relative to the transcript "
                         "coordinates). kind=prebuilt copies a ready .pmtiles (flip_y=true mirrors it about "
                         "y = 0 first, for one tiled as a north-up GeoTIFF). "
                         "Same fields as a --images TSV row; repeat --image per image. "
                         "Seq-Scope: type=sbcd,source=<DATAID>.sge_match_sbcd.png adds the spatial-barcode image.")
    io.add_argument("--out-dir", type=str, help="Output directory (single sample / shared joint model)")
    io.add_argument("--out-root", type=str, help="Output root; each sample gets its own dir and an independent model")
    io.add_argument("--id", type=str, help=f"Sample id for a single-sample run (default: {DEFAULT_SAMPLE_ID}). The packaged directory and catalog id become <out-dir basename>-<id>, so the descriptive name lives in --out-dir. With --out-root instead, each sample is named after its input directory/prefix.")
    io.add_argument("--config", type=str, help="JSON config that augments the profile/CLI (full spec for complex runs)")
    io.add_argument("--platform-json", type=str, help="External JSON profile that overrides the built-in platform profile")
    io.add_argument("--saw", type=str, help="Path to the SAW binary (required for --platform stereoseq: the "
                                            ".gef inputs are binary and only SAW can expand them into text GEMs)")

    l = p.add_argument_group(
        "Ready-made cell input lists (override what run_together derives from the samples)")
    l.add_argument("--list-cluster", type=str, default=None,
                   help="TSV of externally assigned cell clusters, '[SAMPLE_ID] [CLUSTER_FILE]' per "
                        "line, passed to run_ficture2_multi_cells as --list-cluster. Without it the "
                        "cells stage computes Leiden clusters on demand. Each cluster file is 2 "
                        "columns (cell_id, cluster id; 1-based unless the analysis passes "
                        "--zero-based-clust-id via extra_flags).")
    l.add_argument("--list-xy", type=str, default=None,
                   help="TSV of cell metadata (centroid) files, '[SAMPLE_ID] [XY_FILE]' per line, "
                        "replacing the per-sample xy role files")
    l.add_argument("--list-boundaries", type=str, default=None,
                   help="TSV of cell boundary files, '[SAMPLE_ID] [BOUNDARY_FILE]' per line, "
                        "replacing the per-sample boundaries role files")
    l.add_argument("--list-mex", type=str, default=None,
                   help="TSV of cell-feature MEX dirs, '[SAMPLE_ID] [MEX_DIR]' (or a 4-column "
                        "bcd/ftr/mtx triple) per line, replacing the per-sample mex role files")
    l.add_argument("--list-cell-tsv", type=str, default=None,
                   help="TSV of standalone cell-level TSVs, '[SAMPLE_ID] [CELL_TSV]' per line, "
                        "replacing the per-sample cell_tsv role files")

    c = p.add_argument_group("Single-sample input column overrides (else profile / platform defaults)")
    c.add_argument("--colname-transcript-x", type=str, default=None, help="X column name in --raw-transcript")
    c.add_argument("--colname-transcript-y", type=str, default=None, help="Y column name in --raw-transcript")
    c.add_argument("--colname-transcript-feature", type=str, default=None, help="Gene/feature column name in --raw-transcript")
    c.add_argument("--colname-transcript-count", type=str, default=None, help="Count column name in --raw-transcript (default: none, count of 1 per row)")
    c.add_argument("--colname-transcript-cell", type=str, default=None,
                   help="Cell-id column name already present in the raw transcript CSV. Picked up automatically on "
                        "MERFISH when every raw transcript has a cell_id column and no boundaries or cell-by-gene "
                        "matrix are given ('none' turns that off). Carries the column "
                        "through ingest to transcript column 5 and runs cell analysis from it, skipping "
                        "spatula tsv-add-cell-id. A cellxgene MEX, if present, still drives clustering.")
    c.add_argument("--colname-xy-cell", type=str, default=None, help="Cell-id column name in --in-cell-xy (use '' for an unnamed pandas-index first column)")
    c.add_argument("--colname-xy-x", type=str, default=None, help="X (centroid) column name in --in-cell-xy")
    c.add_argument("--colname-xy-y", type=str, default=None, help="Y (centroid) column name in --in-cell-xy")
    c.add_argument("--colname-boundary-cell", type=str, default=None, help="Cell-id column name in --in-cell-boundary")
    c.add_argument("--colname-boundary-x", type=str, default=None, help="Vertex X column name in --in-cell-boundary")
    c.add_argument("--colname-boundary-y", type=str, default=None, help="Vertex Y column name in --in-cell-boundary")

    f = p.add_argument_group("FICTURE mode (choose one; default de-novo from the profile)")
    f.add_argument("--width", type=str, help="De-novo: hexagon width(s) in um (comma-separated)")
    f.add_argument("--n-factor", type=str, help="De-novo: factor count(s) (comma-separated)")
    f.add_argument("--cooc-init", nargs="?", const="all", default=None, metavar="MODEL_ID[,MODEL_ID...]",
                   help="De-novo: start the LDA training from a model built from the co-occurrence of nearby "
                        "molecules (punkst cooc-init) instead of a random one. Alone, it applies to every "
                        "model trained; with a comma-separated list of model ids (e.g. t12_f24,t12_f48), to "
                        "those only. Config equivalent: \"cooc_init\" in ficture_defaults or in a ficture "
                        "entry (true, false, or a list of model ids); an entry's own value wins.")
    f.add_argument("--project-models", type=str, help="Projection-only: existing FICTURE dir(s) (comma-separated), "
                                                      "each the fic/ directory of an earlier run_together output (or that "
                                                      "output directory). Reads its ficture.multi.params.json (else "
                                                      "ficture.params.json) and reuses every model listed. No LDA training.")
    f.add_argument("--no-ficture", action="store_true",
                   help="No factor analysis at all: run only FICTURE's tiling step and package the tiled "
                        "transcripts (points + raster + images, no factor layers). Cell analyses are skipped too.")
    f.add_argument("--segment-10x", action="store_true",
                   help="Also export the hexagon files as 10x MEX directories, one per sample and width "
                        "(<fic_dir>/samples/<id>/<id>.hex_<width>.mex/ with barcodes/features/matrix; "
                        "barcodes are hexagon centers 'x:y'). Uses the very same hexagons as the factor "
                        "analysis (after --min-ct-per-unit-hexagon). Works in every mode, including "
                        "--no-ficture. Config equivalent: \"segment_10x\": true.")
    f.add_argument("--segment-width-10x", type=str, default=None,
                   help="Hexagon width(s) in um to export with --segment-10x, comma-separated (default: "
                        "each analysis' own --width). Extra widths get their hexagon files built too. "
                        "Config equivalent: \"segment_10x\": {\"widths\": \"12,24\"}.")
    f.add_argument("--tile-size", type=int, default=None,
                   help="FICTURE tiling: tile size in um for punkst multisample-prepare. punkst requires "
                        "at least 20x the hexagon side length (width/sqrt(3)) of the widest hexagon; an "
                        "explicit value below that is rejected up front. Default: 500, raised "
                        "automatically for wide hexagons (e.g. 600 for --width 48, 1200 for --width 100). "
                        "Run-wide. Config equivalent: top-level \"tile_size\".")
    f.add_argument("--tile-buffer", type=int, default=None,
                   help="FICTURE tiling: per-tile, per-thread line buffer for punkst multisample-prepare "
                        "(default: run_ficture2_multi's 1000). Not spatial; rarely needs changing. "
                        "Config equivalent: top-level \"tile_buffer\".")

    d = p.add_argument_group("Common decode overrides (else profile / built-in defaults)")
    d.add_argument("--exclude-feature-regex", type=str, default=None,
                   help=f"Regex of features to exclude from the factor analyses (default: "
                        f"'{DEFAULT_EXCLUDE_REGEX}' — predicted, mitochondrial and ribosomal genes, "
                        f"which stay in the data but out of the models). Ingest and packaging are "
                        f"unaffected. Pass '' to disable.")
    d.add_argument("--include-feature-list", type=str, default=None,
                   help="File listing the feature names (one per line) the factor analyses are restricted "
                        "to — pixel FICTURE (LDA training and pixel decoding) and the cell-based analysis. "
                        "Ingest, the tiled transcripts, the feature list and the packaged tiles keep every "
                        "gene. Combines with --exclude-feature-regex.")
    d.add_argument("--exclude-feature-list", type=str, default=None,
                   help="File listing the feature names (one per line) to drop from the factor analyses. "
                        "Same scope as --include-feature-list.")
    g = p.add_argument_group("Ingest feature filters (drop features from the data itself)")
    g.add_argument("--ingest-include-feature-regex", type=str, default=None,
                   help="Regex of features to keep when the transcript TSV is written. Unlike the "
                        "options above, these act on the very first step, so a dropped feature is "
                        "absent from the transcript TSV, the feature list, the packaged tiles and "
                        "every analysis. Independent of the factor-analysis filters. Ignored (with a "
                        "warning) for samples that supply an already-ingested transcript.")
    g.add_argument("--ingest-exclude-feature-regex", type=str, default=None,
                   help=f"Regex of features to drop when the transcript TSV is written (default: "
                        f"'{DEFAULT_INGEST_EXCLUDE_REGEX}' — negative controls, blanks and unassigned/"
                        f"deprecated codewords, which are technical artifacts rather than genes). "
                        f"Replaces sge_convert's per-platform default. Pass '' to disable.")
    g.add_argument("--ingest-include-feature-list", type=str, default=None,
                   help="File listing the feature names (one per line) to keep when the transcript TSV "
                        "is written. Same scope as --ingest-include-feature-regex.")
    g.add_argument("--ingest-exclude-feature-list", type=str, default=None,
                   help="File listing the feature names (one per line) to drop when the transcript TSV "
                        "is written. Same scope as --ingest-exclude-feature-regex.")

    j = p.add_argument_group("Ingest coordinate options (change the transcript coordinates themselves)")
    j.add_argument("--jitter-xy", type=float, default=None,
                   help="Add uniform random jitter of +/- this many microns to each transcript's X and Y "
                        "(independently) as the transcript TSV is written; 0 disables it (the default). "
                        "Use it on coarse-resolution platforms whose molecules all sit on the same lattice "
                        "points -- e.g. 10x Visium HD 2um bins, where every transcript in a bin otherwise "
                        "shares one coordinate -- so hexagon/pixel-level analysis and rendering see a "
                        "distribution instead of a grid. Pick roughly half the bin pitch (0.8 for 2um bins). "
                        "Like the ingest feature filters this rewrites the data itself, so every later stage "
                        "sees the jittered coordinates. Supported on every platform whose ingest runs "
                        "sge_convert (all but cosmx_smi and 10x_atera); ignored (with a warning) for samples that supply an "
                        "already-ingested transcript. Equivalent config key: {\"ingest\": {\"jitter_xy\": 0.8}}.")
    j.add_argument("--units-per-um", type=float, default=None,
                   help="How many coordinate units of the raw input make one micron, i.e. the "
                        "factor sge_convert divides the input X/Y by (1 = the input is already "
                        "in microns, 1000 = nanometers, 2 = Stereo-seq's 500nm bins). Only needed "
                        "when a dataset departs from its platform's convention -- notably Illumina "
                        "StrataMap, whose older barcodes encode nanometers ('SBC:433503:2393851', "
                        "--units-per-um 1000) and whose current ones encode microns "
                        "('SBC:686.951:4668.15', --units-per-um 1); left unset, ingest detects "
                        "which of the two a barcode file uses. Applies to every platform whose "
                        "ingest runs sge_convert (all but cosmx_smi and 10x_atera); ignored (with a warning) for "
                        "samples that supply an already-ingested transcript. Equivalent config key: "
                        "{\"ingest\": {\"units_per_um\": 1}}.")

    d.add_argument("--min-ct-per-unit-hexagon", type=int, default=None,
                   help=f"Minimum count per hexagon for FICTURE (default: {DEFAULT_MIN_CT_PER_UNIT_HEXAGON})")
    d.add_argument("--min-ct-per-unit-train", type=int, default=None,
                   help="Minimum count per hexagon during LDA training, counted over the features the "
                        "analysis uses (default: FICTURE2's own). Worth lowering when a feature list "
                        "restricts the analysis to a small panel, since --min-ct-per-unit-hexagon is "
                        "applied earlier, over all genes.")
    d.add_argument("--min-ct-per-feature-prepare", type=int, default=None,
                   help="Minimum count a feature must have in EVERY sample to enter the joint model of a "
                        "multi-sample run, and hence pixel decoding and the cell analyses that project it "
                        "(default: run_ficture2_multi's own, 1, so a feature missing from any sample is "
                        "left out; 0 keeps every feature seen in any sample). The tiled transcripts and "
                        "packaged feature lists keep every feature. Run-wide; changing it on an existing "
                        "output rebuilds the hexagons and everything after them. Not applied to "
                        "--project-models. Config equivalent: top-level \"min_ct_per_feature_prepare\".")
    d.add_argument("--min-ct-per-feature-hexagon", type=int, default=None,
                   help="Minimum total count (over all samples) for a feature to be used when training "
                        "a model on the hexagons, and hence in pixel decoding and the cell analyses "
                        "that project that model (default: run_ficture2_multi's own, 20). Not applied "
                        "to --project-models.")
    d.add_argument("--min-ct-per-unit-cell", type=int, default=None,
                   help="Minimum count per cell in the cell-based analysis, counted over the features it "
                        "uses (default: run_ficture2_multi_cells' own). Same rationale as "
                        "--min-ct-per-unit-train.")
    d.add_argument("--min-ct-per-feature-cell-sample", type=int, default=None,
                   help="Minimum count per feature in the cell-based analysis (default: "
                        "run_ficture2_multi_cells' own, 0 = no filter; the projected model already "
                        "defines the features used)")
    d.add_argument("--always-single-molecule", action="store_true",
                   help="Force single-molecule ON for both pixel FICTURE and cell decode")
    d.add_argument("--never-single-molecule", action="store_true",
                   help="Force single-molecule OFF for both pixel FICTURE and cell decode "
                        "(default: ON for pixel FICTURE, OFF for cell decode)")
    d.add_argument("--colname-cell", type=str, default=None,
                   help="Name of the cell-id column in the transcript TSV (generic platform). "
                        "Providing it turns on cell_id-based cell clustering; the column must be "
                        "the 5th TSV column (X, Y, gene, count, cell_id). Mutually exclusive with "
                        "mex inputs. Omit it (and provide no mex inputs) to skip cell analysis.")

    k = p.add_argument_group("Packaging overrides (else profile / run_cartload2 defaults)")
    k.add_argument("--bin-count", type=int, default=None,
                   help="Number of bins the genes are split into for the point PMTiles layers "
                        "(default: 500, set by every built-in profile)")

    k.add_argument("--max-point-tile-bytes", type=int, default=None,
                   help="Maximum size in bytes of each tile of the molecule (point) PMTiles "
                        "(cartload.max_point_tile_bytes; default: run_cartload2's own, 3000000). "
                        "Passed to run_tsv2pmtiles as --max-tile-bytes with the pmpoint and "
                        "tippecanoe backends, and to punkst with --pmtiles-ficture2. A tile over "
                        "the limit has points dropped, so a higher value keeps more molecules "
                        "visible when zoomed out, in larger tiles (pmpoint and ficture2 thin only "
                        "the zoomed-out levels and keep every molecule at full zoom; tippecanoe "
                        "applies the limit at every zoom level). Molecule layers only. On an "
                        "already packaged output a new value takes effect only with "
                        "--restart --only cartload, followed by a normal re-run")
    k.add_argument("--max-point-feature-counts", type=int, default=None,
                   help="Maximum number of points in each tile of the molecule (point) PMTiles "
                        "(cartload.max_point_feature_counts; default: run_cartload2's own, 300000). "
                        "Passed to run_tsv2pmtiles as --max-feature-counts; same scope as "
                        "--max-point-tile-bytes")
    k.add_argument("--point-max-zoom", type=int, default=None,
                   help="Maximum zoom level of the molecule (point) PMTiles, the level that "
                        "holds every molecule (cartload.point_max_zoom; default: run_cartload2's "
                        "own, 18). Only with --pmtiles-ficture2. Each level above 18 divides the "
                        "molecules per full-zoom tile by about 4, for datasets too dense to "
                        "render at zoom 18; the levels below it, zoom 18 included, are then "
                        "thinned to the per-tile limits. On an already packaged output a new "
                        "value takes effect only with --restart --only cartload, followed by a "
                        "normal re-run")
    k.add_argument("--tile-format", type=str.upper, choices=list(TILE_FORMATS), default=None,
                   help="Tile format of the molecule (point) PMTiles (cartload.tile_format; "
                        "default: MVT). MLT needs the pmpoint or ficture2 backend")
    k.add_argument("--pmtiles-pmpoint", action="store_true",
                   help="Build the molecule (point) PMTiles with pmpoint (cartload.pmtiles = "
                        "\"pmpoint\"; the default)")
    k.add_argument("--pmtiles-tippecanoe", action="store_true",
                   help="Build the molecule (point) PMTiles with tippecanoe (cartload.pmtiles = "
                        "\"tippecanoe\")")
    k.add_argument("--bin-pmtiles-from-joined", action="store_true",
                   help="Legacy: build the gene-bin molecule PMTiles from the factor-joined "
                        "molecules, so they also carry the factor columns "
                        "(cartload.bin_pmtiles_from_joined; default: from the tiled "
                        "transcripts, carrying only their columns, e.g. cell_id)")
    k.add_argument("--pmtiles-ficture2", action="store_true",
                   help="Build the molecule (point), hexagon and cell-boundary PMTiles with "
                        "punkst (FICTURE2) instead of pmpoint/tippecanoe (cartload.pmtiles = "
                        "\"ficture2\")")

    r.add_argument("--skip-umap-png", action="store_true",
                   help="Draw and package no UMAP figure: neither <model>.umap.png nor the "
                        "per-factor grid <model>.umap.single.prob.png of the pixel factor "
                        "models, nor <id>.umap.png of the cell analyses, shared or per sample. "
                        "The UMAP tables and the interactive UMAP layers (-umap.pmtiles) are "
                        "still built, and the catalogs list no UMAP figure. The grid is slow "
                        "and large with many factors and many hexagons. Steps that are already "
                        "finished are not redone: figures drawn and packaged by an earlier "
                        "run stay as they are")
    r.add_argument("--cell-fit", action="store_true",
                   help="Also fit every cell against the cluster pseudobulk of each cell analysis "
                        "(run_ficture2_multi_cells --cell-fit): new <id>.cellfit.* tables in the "
                        "FICTURE directory comparing assigned and fitted clusters, and, in the "
                        "packaged cell layers, the fitted cluster and its weight (maxK, maxP; "
                        "cell-point and cell-boundary PMTiles) and the weight of every cluster "
                        "(cell-point PMTiles). topK stays the assigned cluster. Runs after the "
                        "cells stage and before packaging; on a finished run, re-running the "
                        "same command with this flag builds the fit and rebuilds only those "
                        "PMTiles.")

    pub = p.add_argument_group("Publish (opt-in; enable with --anno and/or --s3-upload)")
    pub.add_argument("--anno", action="store_true", help="AI-annotate each sample (requires --tissue and --organism)")
    pub.add_argument("--anno-deep", action="store_true",
                     help="AI-annotate with annotate_factors_with_llm instead: all factors of a model in one deep-reasoning "
                          "LLM call, with alternative interpretations and an interactive HTML report (implies --anno; "
                          "requires --organism, and --tissue unless every sample has a `tissue` in the sample sheet/config)")
    pub.add_argument("--redo-anno", action="store_true",
                     help="Re-run the annotation of an existing output even though it is marked done, replacing the "
                          "AI annotations (alias_ai) made earlier, e.g. to switch between --anno and --anno-deep or "
                          "to another model. Needs --anno or --anno-deep. Manual `alias` labels are kept. With "
                          "--s3-upload the upload re-runs after it and sends only the files that changed (pass the "
                          "original --batch if the first upload was in an earlier month). Add --only anno,upload "
                          "to leave every earlier stage untouched")
    pub.add_argument("--s3-upload", action="store_true", help="Upload each sample to S3. Files "
                     "already on S3 with the same size and not older than the local copy are skipped (aws s3 sync)")
    # annotation (tissue/organism required; the rest default)
    pub.add_argument("--tissue", type=str, default=None, help="Tissue for --anno (required for --anno; for --anno-deep, "
                                                               "the fallback for samples without a `tissue` column/key)")
    pub.add_argument("--organism", type=str, default=None, help="Organism/species for --anno (required for --anno)")
    pub.add_argument("--anno-api-type", type=str, default=None,
                     help=f"AI annotation API type (default: {ANNO_API_TYPE[False]}; "
                          f"{ANNO_API_TYPE[True]} with --anno-deep)")
    pub.add_argument("--anno-model", type=str, default=None,
                     help="AI annotation model (default by --anno-api-type: "
                          + ", ".join(f"{m} for {a}" for a, m in ANNO_MODEL.items()) + ")")
    pub.add_argument("--anno-effort", type=str, default=None,
                     help="--anno-deep: reasoning effort (low, medium, high, xhigh, max; default: high)")
    pub.add_argument("--spatial", action="store_true",
                     help="--anno-deep: add where the factors lie to the evidence (the factors next to each one, and how "
                          "clustered it is)")
    pub.add_argument("--anno-threads", type=int, default=10, help="AI annotation threads (default: 10)")
    # S3 upload
    pub.add_argument("--collection", type=str, default=None, help="Collection name (default: the parent folder name of "
                     "--out-dir for a one-sample run, else the --out-dir/--out-root folder name)")
    pub.add_argument("--batch", type=str, default=None, help="Batch segment (default: current YYYY_MM)")
    pub.add_argument("--s3-prefix", type=str, default=DEFAULT_S3_PREFIX, help=f"S3 destination prefix (default: {DEFAULT_S3_PREFIX})")
    pub.add_argument("--aws-profile", type=str, default=DEFAULT_S3_PROFILE, help=f"AWS CLI profile (default: {DEFAULT_S3_PROFILE})")
    pub.add_argument("--aws", type=str, default="aws", help="Path to the aws CLI binary (default: aws)")
    pub.add_argument("--s3-jobs", type=int, default=None,
                     help="Deprecated and ignored: uploads now use `aws s3 sync`, which parallelizes on its own "
                          "(tune it with the aws CLI setting s3.max_concurrent_requests)")
    return p.parse_args(_args)


def run_together(_args):
    args = parse_arguments(_args)
    reset_messages()
    try:
        cfg = build_config(args)
        plan_and_run(args, cfg)
    finally:
        flush_messages()   # whatever is still queued, also ahead of an ERROR exit


def plan_and_run(args, cfg):
    # Publish is opt-in per action. Each action requires its mandatory inputs.
    if args.anno_deep:
        args.anno = True
        if not args.organism:
            sys.exit("ERROR: --anno-deep requires --organism (no default).")
        if not args.tissue:
            missing = [sample_label(raw, cfg) for raw in cfg["_raw_samples"] if not raw.get("tissue")]
            if missing:
                sys.exit("ERROR: --anno-deep needs a tissue for every sample: pass --tissue, or give each sample a "
                         "`tissue` (sample sheet column or JSON sample key). Missing for: " + ", ".join(missing))
    elif args.anno and not (args.tissue and args.organism):
        sys.exit("ERROR: --anno requires --tissue and --organism (no defaults).")
    if args.redo_anno and not (args.anno and stage_selected(args, "anno")):
        sys.exit("ERROR: --redo-anno re-runs the annotation, so it needs --anno or --anno-deep, and the "
                 "anno stage must not be excluded by --only/--skip.")
    # Options of an action that was not asked for. A value equal to its default cannot be
    # told from an unset flag, and is not reported.
    defaults = parse_arguments([])

    def given(*names):
        return [f"--{n.replace('_', '-')}" for n in names if getattr(args, n) != getattr(defaults, n)]
    unused = []
    if not args.anno:
        unused.append((given("tissue", "organism", "anno_api_type", "anno_model", "anno_effort", "spatial",
                             "anno_threads"), "--anno or --anno-deep"))
    elif not args.anno_deep:
        unused.append((given("anno_effort", "spatial"), "--anno-deep"))
    if not args.s3_upload:
        unused.append((given("collection", "batch", "s3_prefix", "aws"), "--s3-upload"))
    for flags, needs in unused:
        if flags:
            print(f"WARNING: {', '.join(flags)} {'has' if len(flags) == 1 else 'have'} no effect "
                  f"without {needs}.", file=sys.stderr)
    for stage, flag, on in (("anno", "--anno or --anno-deep", args.anno), ("upload", "--s3-upload", args.s3_upload)):
        if stage in (parse_stages(args.only, "--only") or set()) and not on:
            print(f"WARNING: --only names the '{stage}' stage, but {flag} is not given, so that "
                  f"stage does nothing.", file=sys.stderr)
    if args.s3_jobs is not None:
        print("WARNING: --s3-jobs is deprecated and ignored (uploads use `aws s3 sync`).", file=sys.stderr)
    # Collection defaults to the run id, matching the <multi_id>-<sample_id>
    # per-sample naming; override with --collection. This only affects the S3
    # destination (<s3_prefix>/batch=/<collection>/<dir>), not the local layout.
    #
    # For a single-sample --out-dir run the out-dir basename names the RUN, and the
    # per-sample dir is <out-dir basename>-<sample id>; using the out-dir basename as
    # the collection too would produce a redundant <name>/<name>-rep1, so its PARENT
    # dir is the collection. A joint --out-dir run (>1 sample) or an --out-root batch
    # keeps the out-dir/out-root basename as the collection.
    if args.s3_upload and not args.collection:
        single_outdir = bool(cfg.get("out_dir")) and len(cfg["_raw_samples"]) == 1
        if single_outdir:
            args.collection = os.path.basename(os.path.dirname(os.path.abspath(cfg["out_dir"])))
        else:
            args.collection = os.path.basename(os.path.normpath(cfg.get("out_dir") or cfg.get("out_root") or "."))
    if not args.batch:
        args.batch = datetime.date.today().strftime("%Y_%m")

    samples = [resolve_sample(raw, cfg) for raw in cfg["_raw_samples"]]
    sids = [s["id"] for s in samples]
    dup = sorted({sid for sid in sids if sids.count(sid) > 1})
    if dup:
        sys.exit(f"ERROR: sample id(s) {', '.join(dup)} are used by more than one sample; ids must "
                 f"be unique. An id that is not given is taken from the in_dir / in_prefix "
                 f"basename: give each sample an 'id'.")
    stray = sorted({str(t) for t in (row.get("sample") or row.get("sample_id") or "*" for row in cfg["_image_rows"])
                    if t != "*" and t not in sids})
    if stray:
        print(f"WARNING: --images/--image row(s) name sample(s) {', '.join(stray)}, which are not in "
              f"this run (samples: {', '.join(sids)}); those images are not imported."
              + (f" A single-sample --out-dir run names its sample '{DEFAULT_SAMPLE_ID}' unless --id "
                 f"is given." if sids == [DEFAULT_SAMPLE_ID] else ""), file=sys.stderr)
    if not args.anno:
        own = [f"{s['id']}={s['tissue']}" for s in samples if s.get("tissue")]
        if own:
            print(f"NOTE: the samples' own 'tissue' values ({', '.join(own)}) are read by --anno-deep "
                  f"only; this run does not annotate (no --anno / --anno-deep), so they are not used.",
                  file=sys.stderr)
    elif not args.anno_deep:
        own = [f"{s['id']}={s['tissue']}" for s in samples if s.get("tissue") and s["tissue"] != args.tissue]
        if own:
            print(f"WARNING: the samples' own 'tissue' values ({', '.join(own)}) are read by "
                  f"--anno-deep only; --anno annotates every sample as --tissue '{args.tissue}'.",
                  file=sys.stderr)
    autodetect_transcript_cell_column(samples, cfg)
    # Only a run that ingests reads the raw sources; a resume that skips ingest reuses the
    # transcripts already under <out_dir>/tsv, whose raw inputs may since have moved.
    if stage_selected(args, "ingest"):
        check_ingest_sources(samples, cfg["_raw_samples"], cfg)

    out_dirs = sorted({s["out_dir"] for s in samples})
    anchor = cfg.get("out_root") or out_dirs[0]
    os.makedirs(anchor, exist_ok=True)

    mm = minimake()
    add_targets(mm, samples, cfg, args)
    for role, flag in cfg["_colname_flags"].items():
        listed = any(role in explicit_lists(ca) for ca in cfg.get("cell_analyses", []))
        if any(s["roles"].get(role) for s in samples) or (role == "xy" and listed):
            continue   # --xy-colname-* apply to an xy list too (cmd_cells)
        print(f"WARNING: {flag} has no effect: no sample has a '{role}' file."
              + (" (They are not applied to the files of a boundaries list, --list-boundaries / "
                 "lists.boundaries: they name the columns read when molecules are assigned to "
                 "cells from a sample's own boundaries file.)" if listed else ""), file=sys.stderr)
    flush_messages(cfg)
    if not mm.targets:
        sys.exit("ERROR: no targets generated. Check --only/--skip and your configuration.")

    # Prune prereqs to emitted flags so excluded upstream stages don't break make. Input
    # files written at planning time (cfg["_file_prereqs"]) are not targets but exist.
    valid = set(mm.targets.keys()) | cfg.get("_file_prereqs", set())
    for tgt, (srcs, cmds) in mm.targets.items():
        # ("|" separates order-only prerequisites; see cart_fit_targets)
        mm.targets[tgt] = ([s for s in srcs if s in valid or s == "|"], cmds)

    resolved = {k: v for k, v in cfg.items() if not k.startswith("_")}
    # (without the planning-only keys of the image specs, e.g. `_given`)
    resolved["samples"] = [{**s, "images": [{k: v for k, v in im.items() if not k.startswith("_")}
                                            for im in s.get("images", [])]} for s in samples]
    with open(os.path.join(anchor, "run_together.resolved.json"), "w") as f:
        json.dump(resolved, f, indent=2, default=str)

    make_f = os.path.join(anchor, args.makefn)
    mm.write_makefile(make_f)
    print(f"Wrote master Makefile: {make_f}", flush=True)
    execute_makefile(make_f, dry_run=args.dry_run, restart=args.restart, n_jobs=args.n_jobs or 1)


if __name__ == "__main__":
    run_together(sys.argv[1:])

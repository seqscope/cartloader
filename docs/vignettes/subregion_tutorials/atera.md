# 10x Atera Tutorial

This tutorial runs the whole CartLoader pipeline on one **10x Atera** region with a single [`run_together`](../../reference/run_together.md) command. It assumes you have Atera data in its standard output format: the folder 10x delivers for one region, with `transcripts.zarr.zip`, `cells.zarr.zip`, `cell_feature_matrix.zarr.zip`, `experiment.spatial` and the `morphology_2d/` images.

!!! warning "Placeholder paths; not run on real data for this page"
    There is no public Atera example dataset bundled with this site. The paths on this page (`atera_kidney/`, `atera_region2/`) are placeholders for your own bundle, and the maintainers of this page have **not** run these commands end to end on real Atera data. Every command and config file below was checked with `--dry-run` on a mock folder laid out like a real bundle (empty files with the real names). The conversion step itself (`reformat_atera`) was run on 10x's tiny public Atera sample when the [10x Atera platform page](../../reference/platforms/atera.md) was written; the H&E image, joint runs and the Docker image have not been tested. See [Known Gaps](../../faq/known_gaps.md#platforms).

Each Atera page on this site covers a different step:

| Page | What it covers | Use it to |
|---|---|---|
| This tutorial | One Atera region from `--in-dir`, then the common variations | Learn the command, its options and what to check |
| [10x Atera platform page](../../reference/platforms/atera.md) | Every file, array and column the profile reads, and remedies for data that is not in the standard layout | Look up [which files are expected](../../reference/platforms/atera.md#expected-input) and what to do when yours differ |

Both use the 10x Atera profile, the built-in settings that `--platform 10x_atera` selects.

---

## What This Run Does

One `run_together` command runs these stages in order and skips, on a rerun, the ones that already finished. Each stage is explained in [How the Pipeline Works](../concepts.md#at-a-glance).

- **`ingest`**: runs `reformat_atera`, which reads the three `.zarr.zip` files in place and writes CartLoader's standard molecule table (X and Y in µm, gene, count), a cell table, a cell outline table and one cluster file per cluster set in the bundle. It drops molecules with a quality score below 20 and control probes. See [Ingest](../concepts.md#ingest).
- **`ficture-hex`**: finds spatial factors with FICTURE. It trains one model per hexagon width and factor count (with the defaults `t12_f12`, `t12_f24` and `t12_f48`), decodes every molecule with each model, and draws a UMAP. See [LDA training](../concepts.md#lda-training) and [Pixel decode](../concepts.md#pixel-decode).
- **`ficture-cells`**: five cell analyses (`cartloader`, `graphclust`, `azimuth-broad`, `azimuth-coarse`, `azimuth-fine`) against the model with the most factors. See [Cell analyses](../concepts.md#cell-analyses).
- **`cartload`**: packages the molecules, factors and cells as PMTiles files with a `catalog.yaml`, the form CartoScope reads, and gives the Azimuth layers their display names and cell-type labels. See [Packaging](../concepts.md#packaging).
- **`images`**: converts the four `morphology_2d` channels and, when present, the H&E image. See [Images](../concepts.md#images).
- **`upload`**: only when you ask for it with `--s3-upload` (see [Publishing](#publishing) below).

{%
  include-markdown "../../../includes/includemd_vigenettes_run_together_defaults.md"
%}

---

## Inputs

### Install the Atera Extra

`reformat_atera` reads the `.zarr.zip` files with the optional `zarr` package, version 3 or newer, which needs **Python 3.11 or newer**. It is not installed with CartLoader by default. Install CartLoader first (see [Installation](../../installation.md)), then, in the same Python environment:

```bash
pip install 'zarr>=3'            # or, in a CartLoader checkout: pip install -e '.[atera]'
```

`[atera]` is the optional extra defined in CartLoader's `pyproject.toml`; it contains only `zarr>=3`. Without it, the ingest stage stops with `ERROR: reformat_atera reads the Atera *.zarr.zip files with zarr>=3, which is not installed`. Planning, `--dry-run` included, prints `WARNING: the 10x_atera ingest needs zarr>=3 (Python >= 3.11), which is not installed here; install it with pip install 'cartloader[atera]' before running.` beforehand.

### The Standard Bundle

Put the region's folder in a work directory; every command on this page runs from it. If the bundle came as one download archive, unpack the archive, but **leave the `*.zarr.zip` files zipped**: `reformat_atera` reads them in place.

```
atera_kidney/                                    # --in-dir points here (placeholder name)
├── transcripts.zarr.zip                         # molecules (required)
├── cells.zarr.zip                               # cell centroids and outlines (required)
├── cell_feature_matrix.zarr.zip                 # gene names, clusters, cell types (required)
├── experiment.spatial                           # morphology pixel size, read for the H&E
├── morphology_2d/
│   ├── ch0000_<stain>.ome.tif                   # image layer: dapi
│   ├── ch0001_<stain>.ome.tif                   # image layer: boundary
│   ├── ch0002_<stain>.ome.tif                   # image layer: rna
│   └── ch0003_<stain>.ome.tif                   # image layer: protein
├── <name>_he_image.ome.tif                      # image layer: hne (optional)
├── <name>_he_imagealignment.csv                 # H&E alignment (optional; needed for the H&E)
└── ...                                          # everything else is ignored
```

The stain part of each `morphology_2d` file name comes from the bundle (for example `ch0000_dapi.ome.tif`, the name listed in the `experiment.spatial` of a real 10x kidney bundle; the names of the other three channels are not verified against real data); the profile only uses the `ch0000` … `ch0003` prefixes. The full tree, with every ignored file, is on the platform page under [Standard layout](../../reference/platforms/atera.md#standard-layout).

### What CartLoader Reads

| File | What is read | Becomes |
|---|---|---|
| `transcripts.zarr.zip` | per molecule: x, y, z (µm), the gene (from the store's gene order), the calibrated quality score, the cell id, and whether it overlaps the nucleus | the molecule table `<id>.transcripts.tsv.gz` with columns `X`, `Y`, `gene`, `count` (always 1), `cell_id`, `Z`, `overlaps_nucleus` |
| `cells.zarr.zip` | cell ids; `cell_centroid_x`, `cell_centroid_y`, `cell_area`, `nucleus_area`; the cell outlines (nucleus outlines are ignored) | `<id>.cells.csv.gz` (`cell_id`, `x_centroid`, `y_centroid`, `transcript_counts`, `cell_area`, `nucleus_area`) and `<id>.cell_boundaries.csv.gz` (`cell_id`, `vertex_x`, `vertex_y`) |
| `cell_feature_matrix.zarr.zip` | cell order, molecules per cell, gene names, and every clustering and cell-annotation level the bundle declares | `<id>.clusters.<set>.csv` (`Barcode`, `Cluster`) and `<id>.clusters.<set>.alias.tsv` (`index`, `alias`, the label of each cluster) per set |
| `morphology_2d/ch000N_*.ome.tif` | one channel per file, placed with the pixel size in its OME-XML | image layers `dapi`, `boundary`, `rna`, `protein` |
| `*_he_image.ome.tif`, `*_he_imagealignment.csv`, `experiment.spatial` | the H&E, its 3 × 3 alignment onto the morphology image, and `pixel_size` of the morphology image | image layer `hne` |

The first clustering in the bundle (graph-based Leiden) is written as the set `graphclust`; the annotation levels keep their own names (`azimuth_broad`, `azimuth_coarse`, `azimuth_fine`, `azimuth_full_hierarchy`). The arrays inside each store, the error messages for a missing or mismatched file, and example rows of every output are on the platform page under [File contents](../../reference/platforms/atera.md#file-contents).

!!! question "How to define the scaling factor for Atera"
    `run_together` needs every molecule table in µm. Atera writes its coordinates in µm (`transcripts.zarr.zip` declares `"spatial_units": "micron"`), and `reformat_atera` keeps them in µm, rounded to 2 decimals. So there is nothing to set: `--units-per-um` is refused on this platform (`ERROR: --units-per-um is not supported on platform '10x_atera' ...`), as are `--jitter-xy`, `--raw-transcript` and the `--colname-transcript-*` options, because the Atera ingest does not go through `sge_convert`.

---

## Configuration

The standard bundle needs **no config file**: `--platform 10x_atera` loads the built-in profile, `assets/run_together_profiles/10x_atera.json`. It is shown here in full so you can see where each default comes from. You only write a `--config` file to change part of it (see [Variations](#variations)).

```json
{
  "platform": "10x_atera",
  "ingest": {
    "method": "reformat_atera",
    "in_dir_flag": "--in-dir",
    "produces": {
      "transcript": ".transcripts.tsv.gz",
      "xy": ".cells.csv.gz",
      "boundaries": ".cell_boundaries.csv.gz",
      "clusters": ".clusters.graphclust.csv",
      "clusters_azimuth_broad": ".clusters.azimuth_broad.csv",
      "alias_azimuth_broad": ".clusters.azimuth_broad.alias.tsv",
      "clusters_azimuth_coarse": ".clusters.azimuth_coarse.csv",
      "alias_azimuth_coarse": ".clusters.azimuth_coarse.alias.tsv",
      "clusters_azimuth_fine": ".clusters.azimuth_fine.csv",
      "alias_azimuth_fine": ".clusters.azimuth_fine.alias.tsv",
      "clusters_azimuth_full_hierarchy": ".clusters.azimuth_full_hierarchy.csv",
      "alias_azimuth_full_hierarchy": ".clusters.azimuth_full_hierarchy.alias.tsv"
    }
  },
  "roles": {
    "xy": { "colname_x": "x_centroid", "colname_y": "y_centroid" }
  },
  "ficture": [
    { "id": "denovo", "mode": "train", "width": "12", "n_factor": "12,24,48" }
  ],
  "cell_analyses": [
    { "id": "cartloader", "uses": ["boundaries", "xy"] },
    { "id": "graphclust", "uses": ["clusters", "boundaries", "xy"], "multi_import": "import_xenium_cell" },
    { "id": "azimuth-broad", "name": "Azimuth broad", "uses": ["clusters", "boundaries", "xy"],
      "role_from": { "clusters": "clusters_azimuth_broad" }, "alias_from": "alias_azimuth_broad",
      "multi_import": "import_xenium_cell" },
    { "id": "azimuth-coarse", "name": "Azimuth coarse", "uses": ["clusters", "boundaries", "xy"],
      "role_from": { "clusters": "clusters_azimuth_coarse" }, "alias_from": "alias_azimuth_coarse",
      "multi_import": "import_xenium_cell" },
    { "id": "azimuth-fine", "name": "Azimuth fine", "uses": ["clusters", "boundaries", "xy"],
      "role_from": { "clusters": "clusters_azimuth_fine" }, "alias_from": "alias_azimuth_fine",
      "multi_import": "import_xenium_cell" }
  ],
  "cartload": { "pmtiles": "pmpoint", "bin_count": 500 },
  "images": [
    { "id": "dapi",     "match": "morphology_2d/ch0000_*.ome.tif", "kind": "single", "color": "0F73E6", "convert": "ome2png" },
    { "id": "boundary", "match": "morphology_2d/ch0001_*.ome.tif", "kind": "single", "color": "F300A5", "convert": "ome2png" },
    { "id": "rna",      "match": "morphology_2d/ch0002_*.ome.tif", "kind": "single", "color": "A4A400", "convert": "ome2png" },
    { "id": "protein",  "match": "morphology_2d/ch0003_*.ome.tif", "kind": "single", "color": "008A00", "convert": "ome2png" },
    { "id": "hne", "match": "*_he_image.ome.tif", "kind": "xenium_hne", "alignment": "*_he_imagealignment.csv",
      "morphology_px_json": "experiment.spatial", "morphology_px_key": "pixel_size" }
  ]
}
```

What each key does:

| Key | Value | What it does, and why on Atera |
|---|---|---|
| `platform` | `10x_atera` | The profile name. |
| `ingest.method` | `reformat_atera` | Runs `cartloader reformat_atera` at ingest instead of `sge_convert`. Atera stores molecules, cells and the cell-feature matrix only as `.zarr.zip` files, which `sge_convert` cannot read. |
| `ingest.in_dir_flag` | `--in-dir` | Passes the whole `--in-dir` folder to `reformat_atera`, which opens the three fixed file names inside it. That is why no input file is named one by one. |
| `ingest.produces` | suffixes | The files `reformat_atera` writes to `tsv/<id>/<id><suffix>`. The keys `transcript`, `xy`, `boundaries` and `clusters` fill those inputs (roles) of the sample; the other keys are named outputs that the Azimuth cell analyses draw on. |
| `roles.xy.colname_x`, `colname_y` | `x_centroid`, `y_centroid` | The centroid columns of `<id>.cells.csv.gz`, passed to the cell analyses as `--xy-colname-x` / `--xy-colname-y`. |
| `ficture` | one entry, `denovo` | Trains models with 12 µm hexagons and 12, 24 and 48 factors, the same defaults as on every platform. `--width` and `--n-factor` replace them. |
| `cell_analyses[cartloader]` | uses `boundaries`, `xy` | Clusters the cells with the Leiden method from the molecules in each cell. |
| `cell_analyses[graphclust]` | uses `clusters`, `boundaries`, `xy` | Uses the bundle's first clustering instead of computing one. |
| `cell_analyses[azimuth-*]` | `role_from`, `alias_from`, `name` | One analysis per Azimuth level: `role_from` takes the clusters from that level's file, `alias_from` adds its cell-type labels, and `name` is the display name in the viewer. `azimuth_full_hierarchy` is written at ingest but no analysis uses it. |
| `multi_import` | `import_xenium_cell` | In a joint run of several regions, imports these four cluster sets per sample with `cartloader import_xenium_cell` in the `images` stage instead of decoding them jointly (see [Several regions](#several-regions-in-one-joint-run)). |
| `cartload.pmtiles`, `bin_count` | `pmpoint`, `500` | Packaging options `--pmtiles-pmpoint --bin-count 500`, the same on every platform. |
| `images[dapi … protein]` | `match`, `kind: single`, `color`, `convert: ome2png` | One single-channel layer per `morphology_2d` file, colored with `color` and converted from OME-TIFF. A missing file is skipped. |
| `images[hne]` | `kind: xenium_hne`, `alignment`, `morphology_px_json`, `morphology_px_key` | The H&E, placed with the 10x alignment CSV and the morphology pixel size read from `pixel_size` in `experiment.spatial`, as for a post-Xenium H&E. |

Not set by this profile, so the global defaults apply: the minimum count per hexagon (50), the ingest filter and the model filter (see the defaults box above), sample id `rep1`.

---

## Command

=== "Locally"

    ```bash
    cd /path/to/work/directory        # the folder that holds atera_kidney/
    cartloader run_together \
      --platform 10x_atera \
      --in-dir ./atera_kidney \
      --out-dir ./out/atera_kidney \
      --id atera_kidney \
      --threads 8 -j 8
    ```

=== "Docker"

    !!! warning "Not expected to work as the image is built today"
        The repository `Dockerfile` builds the image on Ubuntu 22.04 with that release's system Python (3.10) and installs CartLoader with the `[ai]` extra only. It does not install `zarr`, and `zarr>=3` needs Python 3.11. Unless the published image differs, the ingest stage stops with the `zarr` error above. This has not been tested; run Atera locally until it is.

    ```bash
    work_dir=/path/to/work/directory  # the folder that holds atera_kidney/
    docker run --rm -v ${work_dir}:/data hyunminkang/cartloader:latest \
      run_together \
      --platform 10x_atera \
      --in-dir /data/atera_kidney \
      --out-dir /data/out/atera_kidney \
      --id atera_kidney \
      --threads 8 -j 8
    ```

This trains three models, `t12_f12`, `t12_f24` and `t12_f48`, and runs the five cell analyses against `t12_f48`.

| Option | Meaning, and why it has this value on Atera |
|---|---|
| `--platform 10x_atera` | Use the [10x Atera profile](#configuration): `reformat_atera` at ingest, five cell analyses, the four morphology channels and the H&E. |
| `--in-dir` | The Atera folder of one region. All file names inside it are fixed; there is no option to name them one by one. |
| `--out-dir` | Output directory. Everything the run writes goes under it. |
| `--id` | Sample ID (no spaces). It names `tsv/<id>/` and, with the last part of `--out-dir`, the packaged directory: `cartl/<out-dir name>-<id>/`, shortened to `cartl/<id>/` when the two are the same (as here). Default: `rep1`. |
| `--threads` | Threads per job. `reformat_atera` also uses it as its number of worker processes, each converting up to 2,000,000 molecules at a time. Default: `4`. |
| `-j` | Number of jobs run at the same time. Default: `1`. Up to `-j` × `--threads` CPU cores are used. |
| `--dry-run` | (optional) Write the Makefile and print every command without running it. |

Options **not** given, and why:

- `--width` and `--n-factor`: the profile defaults (12 µm; 12, 24, 48 factors) are a sensible start; see [Choosing `--width` and `--n-factor`](../concepts.md#choosing-width-and-n-factor).
- `--units-per-um`, `--jitter-xy`, `--raw-transcript`, `--colname-transcript-*`: refused on this platform (see the scaling box under [Inputs](#inputs)).
- `--image`: the images are found inside `--in-dir`; use `--image` only for files elsewhere (see [Variations](#images)).

---

## Check Your Run

Before the first real run, confirm the three stores are there and are zip files. The dry run does **not** open them, so it succeeds on a folder without them:

```bash
ls -l atera_kidney/*.zarr.zip                 # transcripts, cells and cell_feature_matrix must be listed
unzip -l atera_kidney/cells.zarr.zip | head -5
```

Then add `--dry-run` to the command. On the mock bundle it printed (paths shortened):

```text
cartloader reformat_atera --in-dir ./atera_kidney --out ./out/atera_kidney/tsv/atera_kidney/atera_kidney --threads 8 --exclude-feature-regex "^(Unassigned|Neg|BLANK|Blank|Intergenic|Deprecated|System|NCS-|NCP-)"
cartloader run_ficture2_multi ... --width 12 ... --n-factor 12,24,48 --min-ct-per-unit-hexagon 50 --single-molecule ...
cartloader run_ficture2_multi_cells --all --out-prefix cartloader ... --pretrained-model ./out/atera_kidney/fic/t12_f48.model.tsv ... --xy-colname-x x_centroid --xy-colname-y y_centroid ...
cartloader run_ficture2_multi_cells --all --out-prefix graphclust ... --list-cluster ...
cartloader run_ficture2_multi_cells --all --out-prefix azimuth-broad ...
cartloader run_ficture2_multi_cells --all --out-prefix azimuth-coarse ...
cartloader run_ficture2_multi_cells --all --out-prefix azimuth-fine ...
cartloader run_cartload2 ... --pmtiles-pmpoint --bin-count 500
cartloader import_image ... --in-img ./atera_kidney/morphology_2d/ch0000_<stain>.ome.tif ... --img-id dapi ...
cartloader image_xenium_hne2pmtiles --tif ./atera_kidney/<name>_he_image.ome.tif --csv ./atera_kidney/<name>_he_imagealignment.csv ... --morphology-px-size "$(jq -r '.pixel_size' ./atera_kidney/experiment.spatial)"
```

plus one `import_image` line for each of the other three channels. Check that there is one `import_image` line per channel you expect and an `image_xenium_hne2pmtiles` line if you have an H&E. If the H&E is there but its alignment CSV is not, planning prints `WARNING: sample <id>: H&E image 'hne' (...) is not imported: no alignment CSV matching '*_he_imagealignment.csv' in its in_dir.` The H&E step also calls `jq`, which must be installed (see [Installation](../../installation.md)).

{%
  include-markdown "../../../includes/includemd_vigenettes_check_run.md"
%}

For this run, the Atera-specific checks are:

- **No `xy.png`.** Unlike Xenium, the Atera ingest does not draw `tsv/<id>/xy.png`. Use the pixel decode image `out/atera_kidney/fic/samples/atera_kidney/atera_kidney.t12_f48_pixel.png` to see the tissue instead.
- **The ingest messages.** `reformat_atera` prints `Wrote <n> transcripts to ... (<n> dropped by Q-score < 20, <n> by feature filtering)` and one `<set>: <n> clusters, <n> cells -> ...` line per cluster set. A line `WARNING: obs has no '<set>' column; skipping` means that set is missing from the bundle.
- **The converted files.** `out/atera_kidney/tsv/atera_kidney/` holds `atera_kidney.transcripts.tsv.gz`, `atera_kidney.cells.csv.gz`, `atera_kidney.cell_boundaries.csv.gz`, and a `.csv` plus `.alias.tsv` for `graphclust` and each Azimuth level. Look at the first rows with `zcat ... | head`.
- **The cell layers.** `ls out/atera_kidney/fic/` shows results for all five analyses (`cartloader.*`, `graphclust.*`, `azimuth-broad.*`, ...).

To check the conversion before spending time on the models, run the same command with `--only ingest` first, then again without it; finished stages are skipped. If a stage failed, see [Troubleshooting](#troubleshooting) below and the general [Troubleshooting](../../faq/troubleshooting.md) page. To resume after fixing the cause, run the same command again (see [Resume or Restart](../../faq/restart_or_resume.md)).

---

## Outputs

Everything is written under `--out-dir`: `tsv/` (the converted molecules, cells and clusters), `fic/` (the factor results and cell analyses), `mk/` (the done flags) and `cartl/` (the packaged directory). [Understanding Your Results](../results.md#where-everything-is) shows the full layout.

The packaged directory is `cartl/atera_kidney/` because the last part of `--out-dir` and `--id` are the same. It holds these layers:

| Layer | Main files in `cartl/atera_kidney/` | Present when |
|---|---|---|
| Molecules, by gene | `genes_all.pmtiles`, `genes_bin*.pmtiles` (one per gene bin) | always |
| Molecule overview (dark and light basemaps) | `sge-mono-dark.pmtiles`, `sge-mono-light.pmtiles` | always |
| Factor model, per model (`t12-f12`, `t12-f24`, `t12-f48`) | `<model>.pmtiles` (hexagons), `<model>-pixel-pixel-raster.pmtiles` (pixel decode), `<model>-umap.pmtiles`, and tables of factor genes and colors | always |
| `cartloader` cells | `cartloader-cells.pmtiles` (centroids), `cartloader-boundaries.pmtiles`, `cartloader-pixel-raster.pmtiles`, `cartloader-umap.pmtiles` | always |
| `graphclust` cells | the same set, named `graphclust-*` | the bundle has a clustering |
| Azimuth cells (`azimuth-broad`, `azimuth-coarse`, `azimuth-fine`) | the same set per level, plus `azimuth-<level>-alias.tsv` with the cell-type labels; shown as "Azimuth broad", "Azimuth coarse", "Azimuth fine" | the bundle has that annotation level |
| Morphology images | `dapi.pmtiles`, `boundary.pmtiles`, `rna.pmtiles`, `protein.pmtiles` | the `morphology_2d/ch000N_*.ome.tif` file exists |
| H&E | `hne.pmtiles` | the H&E and its alignment CSV exist |

[Understanding Your Results](../results.md) explains what each file is and which to open first.

---

## Viewing

No reference result for Atera is published on this site. To look at your result interactively, upload `cartl/atera_kidney/` and open it in CartoScope; [Share and Publish](../publish.md#open-your-data-in-cartoscope) explains how, and what is known about opening your own data there. The files under [Check Your Run](#check-your-run) open without CartoScope.

## Publishing

{%
  include-markdown "../../../includes/includemd_vigenettes_publish.md"
%}

---

## Variations

Each config file below is written in the work directory and added to the command of [Command](#command) with `--config <file>`. Each was checked with `--dry-run`.

### Cells: A Bundle Without Azimuth Annotations

The profile always plans the three Azimuth analyses. If your bundle has no Azimuth levels (the ingest prints `WARNING: obs has no 'azimuth_broad' column; skipping`), their cell analyses fail when they run. Keep only the analyses your bundle supports by replacing the list:

```bash
cat > atera_no_azimuth.json <<'EOF'
{
  "cell_analyses": {
    "replace": [
      { "id": "cartloader", "uses": ["boundaries", "xy"] },
      { "id": "graphclust", "uses": ["clusters", "boundaries", "xy"], "multi_import": "import_xenium_cell" }
    ]
  }
}
EOF
```

- `cell_analyses.replace` discards the profile's five entries and uses only the ones listed.
- Each entry is copied from the profile unchanged, so `cartloader` and `graphclust` behave as before.

With `--config atera_no_azimuth.json` the dry run plans only the `cartloader` and `graphclust` cell analyses.

### Ingest: A Stricter Quality Cutoff

`reformat_atera` drops molecules whose calibrated quality score is below 20, as for Xenium. Options for `reformat_atera` go through `ingest.extra_flags`:

```bash
cat > atera_q30.json <<'EOF'
{ "ingest": { "extra_flags": ["--min-phred-score 30"] } }
EOF
```

`ingest.extra_flags` is appended to the `reformat_atera` command as written; the dry run then ends that line with `--min-phred-score 30`. Control probes are removed by the ingest filter in the same step; change it with `--ingest-exclude-feature-regex` on the command line (it replaces the `--exclude-feature-regex` value of the `reformat_atera` line).

### Images

**Keep only DAPI and the H&E.** Replace the image list with the two entries copied from the profile:

```bash
cat > atera_dapi_hne.json <<'EOF'
{
  "images": {
    "replace": [
      { "id": "dapi", "match": "morphology_2d/ch0000_*.ome.tif", "kind": "single", "color": "0F73E6", "convert": "ome2png" },
      { "id": "hne", "match": "*_he_image.ome.tif", "kind": "xenium_hne", "alignment": "*_he_imagealignment.csv",
        "morphology_px_json": "experiment.spatial", "morphology_px_key": "pixel_size" }
    ]
  }
}
EOF
```

With `--config atera_dapi_hne.json` the dry run plans one `import_image` line (`--img-id dapi`) and the `image_xenium_hne2pmtiles` line. The rules of the `images` block are in [Background Images](../images.md#route-4-the-images-block-of-a-config-file).

**An image outside the bundle.** `--image type=dapi,source=/path/to/other_dapi.ome.tif` replaces the profile's `dapi` entry (same id) with that file; repeat `--image` per image. See [Background Images](../images.md#route-1-image-on-the-command-line).

**No images.** Add `--skip images`; the dry run then plans no `import_image` or `image_xenium_hne2pmtiles` line.

### Several Regions in One Joint Run

To train one model on several regions, so that a factor means the same thing in each, list the regions in a sample sheet and give `--samples` in place of `--in-dir` and `--id`. The sheet is tab-separated:

```bash
printf 'id\tin_dir\natera_kidney\t./atera_kidney\natera_region2\t./atera_region2\n' > atera_samples.tsv

cartloader run_together \
  --platform 10x_atera \
  --samples atera_samples.tsv \
  --out-dir ./out/atera_joint \
  --threads 8 -j 8
```

| Column | Meaning |
|---|---|
| `id` | Sample name, used in file and directory names. |
| `in_dir` | That region's Atera folder, laid out as above. A relative path is taken from the directory you run the command in. |

The dry run plans one `reformat_atera` per region, one joint `run_ficture2_multi`, one joint `cartloader` cell analysis, `run_cartload2_multi`, and per region the images and four `cartloader import_xenium_cell` lines (for `graphclust` and the three Azimuth levels). Each region is packaged in `cartl/atera_joint-<id>/`, and the last done flag is `mk/cartload.done`. In the dry run of a joint run no command records the display names ("Azimuth broad", ...) or the cell-type label files of the Azimuth layers, so in a joint run these layers are expected to show cluster numbers only (inferred from the dry run; not run). More on sheets: [Multiple Samples](../pipelines/run_together_multi.md).

---

## Troubleshooting

| Symptom | Cause and fix |
|---|---|
| `ERROR: reformat_atera reads the Atera *.zarr.zip files with zarr>=3, which is not installed` | Install the extra in the environment that runs `cartloader` (see [Install the Atera extra](#install-the-atera-extra)). This includes the Docker image, which lacks it. |
| `ERROR: file not found: <in-dir>/cells.zarr.zip` (or `transcripts`, `cell_feature_matrix`) | A store is missing or renamed, or the stores were unzipped into folders. Rebuild the standard folder: [Recreate the standard layout with links](../../reference/platforms/atera.md#a-recreate-the-standard-layout-with-links). |
| `ERROR: transcripts.zarr.zip gene_names differ from cell_feature_matrix features.` or `ERROR: cell_feature_matrix obs rows are not in cells.zarr.zip cell order; ...` | The three stores do not come from the same bundle, or the layout is one `reformat_atera` does not support yet. Check that all three come from the same region's folder. |
| `ERROR: --units-per-um is not supported on platform '10x_atera' ...` (also `--jitter-xy`, `--raw-transcript`) | Drop the option: Atera coordinates are already in µm and the ingest reads only the bundle. |
| An Azimuth cell analysis fails | The bundle has no such annotation level. Use the [config without Azimuth](#cells-a-bundle-without-azimuth-annotations). |
| No `hne` layer | The H&E file or its alignment CSV is missing, or does not end in `_he_image.ome.tif` / `_he_imagealignment.csv` at the top of `--in-dir`. Read the planning `WARNING`. |
| A `morphology_2d` layer is missing | The file is missing or not named `ch000N_*.ome.tif`; missing images are skipped without a message. Link it under that name, or add it with `--image`. |
| An image will not convert | See [A corrupt or unreadable image](../../faq/troubleshooting.md#corrupt-image); `--skip-image-errors` finishes the run without a single-channel image that cannot be read. |

Other remedies for bundles that are not in the standard layout are on the platform page under [If your data is not in the standard layout](../../reference/platforms/atera.md#if-your-data-is-not-in-the-standard-layout).

---

## Next Steps

- Every file and array the profile reads: [10x Atera platform page](../../reference/platforms/atera.md).
- Change the models, the gene filters or the cell analyses: [Customizing a Run](../customize.md).
- More on images: [Background Images](../images.md).
- Analyze several regions together: [Multiple Samples](../pipelines/run_together_multi.md).
- How these defaults are set: every key of the 10x Atera profile, what it does and why, and the same run written as a generic config, in [How Each Platform Is Configured](../../reference/platform_profiles.md#10x_atera).

# Multi-Sample Cell Analysis (`run_ficture2_multi_cells`)

## Overview

`run_ficture2_multi_cells` runs a cell-level analysis on top of a [`run_ficture2_multi`](./run_ficture2_multi.md) output directory. It builds per-cell count matrices from cell-assigned transcripts or cell-by-gene MEX files, factorizes the cells with LDA (de novo, or by projecting an existing model), clusters them with Leiden, computes UMAP (and optionally t-SNE) manifolds, cluster pseudobulk, differential expression and a factor-by-cluster heatmap, and pixel-decodes each sample with the cluster pseudobulk as the model. Every step runs both jointly across samples and per sample, and the results are recorded in manifests that [`run_cartload2`](./run_cartload2.md) and [`run_cartload2_multi`](./run_cartload2_multi.md) package as cell layers.

!!! tip "Usually run for you"
    [`run_together`](./run_together.md) calls `run_ficture2_multi_cells` for each cell analysis (with `--all`, `--out-prefix <analysis id>`, `--pretrained-model` set to the pixel FICTURE model, and generated `--list-*` files; see [`cell_analyses`](./run_together_inputs.md#cell_analyses)). Use this page to run it directly in step-by-step or custom workflows.

---
## Requirements

- A `run_ficture2_multi` output directory (`--in-dir`, default `--out-dir`) with `samples/<sample>/<sample>.tiled.tsv` and `.tiled.index` for every sample (a `--prepare-only` run is enough).
- A cell-count source for each sample, chosen per sample in this order:
    1. `--mex-list`: a cell-by-gene MEX (`spatula mex2sptsv`);
    2. `--tsv-list`: an external pixel TSV with a header naming `X`, `Y`, `gene`, `count`, `cell_id` (e.g. a Stereo-seq cell-bin file);
    3. otherwise the sample's tiled transcript, whose cell-ID column is `--colidx-cell-id` (default: column 5, as written by `sge_convert --csv-colnames-others cell_id` or `reformat_cosmx`).
- `punkst` (`--ficture2`, default `<cartloader_dir>/submodules/punkst`, with `ext/py/factor_report.py`), `spatula` (default `<cartloader_dir>/submodules/spatula/bin/spatula`), `Rscript` (`--R`), `python3`, `gzip`, and `sort`.
- `cartloader` on the `PATH` (the Makefile calls `cartloader lda_leiden_cluster_fast` and `cartloader lda_tsne`).

---
## Actions

!!! warning "Action Specifications"
    No action runs by default. `--all` enables `--sptsv`, `--lda`, `--leiden`, `--umap`, `--pseudobulk`, `--heatmap`, and `--decode`; `--tsne` must be added explicitly.

- **`--sptsv`**: Builds each sample's cell-by-feature matrix (SPTSV) from its cell-count source, applying the [feature filters](#feature-filters), `--min-ct-per-feature-cell-sample` and (for transcript sources) `--min-ct-per-unit-cell`; then merges the samples into `<out-prefix>.sptsv` and randomizes the order.
- **`--lda`**: Trains an LDA model with `--n-factor` factors on the merged matrix, or projects `--pretrained-model` (plain or `.gz`) onto it; then projects the model onto each sample.
- **`--leiden`**: Leiden clustering of the joint LDA results (`--leiden-resolution`), split per sample; with `--list-cluster`, existing cluster labels are imported instead. Also draws each sample's clusters in space when cell coordinates are available (see [Cell coordinates](#cell-coordinates)).
- **`--umap`** / **`--tsne`**: Shared and per-sample manifolds of the LDA results, colored by cluster. With `--umap-tsv`, the UMAP is taken from that file instead of being computed (see [Supplied clusters and UMAP](#supplied-clusters-and-umap)).
- **`--pseudobulk`**: Cluster-by-feature pseudobulk matrices (`spatula sptsv2model`), shared and per sample, with a cluster color map.
- **`--heatmap`**: Differential expression of the LDA model and of the cluster pseudobulk, a cluster factor report, and a factor-by-cluster heatmap, shared and per sample. The cluster DE and factor-info files recorded in the manifests are written by this step.
- **`--decode`**: Pixel-level decoding of each sample's tiled transcripts using the shared cluster pseudobulk as the model, with a PNG image.

Step dependencies: `--leiden` needs the LDA; `--umap`/`--tsne` need the LDA and clusters; `--pseudobulk` needs the SPTSV and clusters; `--heatmap` needs the LDA, clusters and pseudobulk; `--decode` needs the pseudobulk. Steps completed in an earlier invocation are recognized by their `.done` files. A run without `--sptsv` must pass `--sptsv-prefix`. With `--drop-unclustered-cells`, the clusters step also depends on the `--list-cluster` file and the cluster files it names, and with `--umap-tsv` the UMAP steps depend on that file, so a newer input reruns those steps and everything built on them.

!!! warning "Run the steps together"
    The manifests are rewritten on every invocation and list only the outputs of the steps enabled in that invocation. Use `--all` (plus `--tsne` if wanted), or repeat the earlier step flags when adding a step; completed steps are skipped.

---
## Example Usage

Project an existing pixel model onto cells whose IDs are in the tiled transcripts, with cell coordinates and boundaries from list files (what `run_together` does):

```bash
cartloader run_ficture2_multi_cells \
    --all \
    --out-dir /path/to/out/ficture_multi \
    --out-prefix cells \
    --pretrained-model /path/to/out/ficture_multi/t12_f24.model.tsv \
    --list-xy /path/to/list_xy.tsv \
    --list-boundaries /path/to/list_boundaries.tsv \
    --threads 8 \
    --n-jobs 4
```

Train a de-novo cell model from cell-by-gene MEX files:

```bash
cartloader run_ficture2_multi_cells \
    --all \
    --out-dir /path/to/out/ficture_multi \
    --out-prefix mexcells \
    --n-factor 24 \
    --mex-list /path/to/list_mex.tsv
```

---
## Input lists

All list files are tab-delimited, one sample per line.

| Flag | Line format | Notes |
|------|-------------|-------|
| `--list-samples` | `SAMPLE_ID ...` | Only the first column is used; each sample needs `<in-dir>/samples/<SAMPLE_ID>/`. Default: every directory under `<in-dir>/samples/`. |
| `--mex-list` | `SAMPLE_ID MEX_DIR`, or `SAMPLE_ID BCD FTR MTX` | With a directory, file names come from `--mex-bcd`/`--mex-ftr`/`--mex-mtx`. |
| `--tsv-list` | `SAMPLE_ID PIXEL_TSV` | The TSV has a header with `X`, `Y`, `gene`, `count`, `cell_id`. A sample in both `--mex-list` and `--tsv-list` uses the MEX. |
| `--list-cluster` | `SAMPLE_ID CLUSTER_FILE` | Each cluster file has two columns, cell ID and cluster ID (tab, comma or space; the first line is skipped as a header unless its cluster ID is a number). IDs are 1-based unless `--zero-based-clust-id`. Samples not listed get a placeholder file (an error with `--drop-unclustered-cells`). |
| `--list-xy` | `SAMPLE_ID XY_FILE` | Cell coordinates in µm; columns named by `--xy-colname-cell-id`/`-x`/`-y` (tab, comma or space). |
| `--list-boundaries` | `SAMPLE_ID BOUNDARIES_FILE [SCALE_JSON]` | Cell boundary polygons. Recorded in the manifest for packaging, or, with `--boundaries-format geojson`, used to derive cell centroids. |

### Cell coordinates

The per-sample cluster scatter (`.leiden.xy.*`, the source of the cell-point layer) uses, in order: the sample's `--list-xy` file; centroids derived from its `--list-boundaries` GeoJSON when `--boundaries-format geojson` is set (coordinates divided by the `--boundaries-units-key` value of the optional `SCALE_JSON`, cell IDs formatted with `--boundaries-cell-id-format`); or the cell metadata written by `pixel2sptsv` for transcript-based samples. A MEX sample with none of these has no coordinates, and its scatter is skipped.

### Supplied clusters and UMAP

Two flags let externally assigned labels define the analysis, as `run_together` does for a [`metadata` table](./run_together_inputs.md#cell-labels-from-a-metadata-table-metadata):

- **`--drop-unclustered-cells`** (requires `--list-cluster`) treats the cluster files as the complete cell set of the analysis. A cell that is not in its sample's cluster file is left out of the cell scatter (`.leiden.xy.*`, the cell-point layer) and of the UMAP tables (`.umap.leiden.tsv.gz`), instead of being kept with cluster `NA`. Each sample's manifest gets `"drop_unclustered_cells": true`, which makes `run_cartload2` leave those cells out of the cell-boundary layer too. A sample with no line in `--list-cluster` is an error instead of getting a placeholder `NA` cluster. Cluster ids are numbered over all samples and a sample need not contain every cluster, so each sample's `.cmap.tsv` covers every cluster of the shared pseudobulk (a cluster keeps its colour in every sample), and each sample's factor report reads the colours of its own clusters from `.leiden.pseudobulk.factor.cmap.tsv`. The pseudobulk, DE and heatmap already skip cells without a cluster; the pixel-level decode still assigns every pixel to a cluster.
- **`--umap-tsv FILE`** supplies the UMAP embedding: a tab-delimited file, optionally gzipped, whose header has `sample_id`, `cell_id`, `UMAP1` and `UMAP2` (checked when the Makefile is written). `create_umap.r` is then not run, for any number of samples. The rows whose cell has a cluster in `<p>.leiden.tsv.gz` form the shared `<p>.umap.leiden.tsv.gz`, and each sample's `.umap.leiden.tsv.gz` holds the rows with exactly that `sample_id` whose cell has a cluster in the sample's `.leiden.tsv.gz`; the PNGs are drawn from those tables, and `.umap.tsv.gz` is not written. File names and manifest keys are the same as for a computed UMAP. Coordinates are used as given, and `run_cartload2` tiles them unscaled, so keep |x| ≤ 170 and |y| ≤ 80 (`run_together` rescales a supplied embedding for you).

```bash
cartloader run_ficture2_multi_cells \
    --all \
    --out-dir /path/to/out/ficture_multi \
    --out-prefix published \
    --pretrained-model /path/to/out/ficture_multi/t12_f24.model.tsv \
    --list-cluster /path/to/in_clusters.published.tsv \
    --zero-based-clust-id \
    --drop-unclustered-cells \
    --umap-tsv /path/to/umap.published.tsv.gz
```

---
## Feature filters

`--include-feature-list`, `--exclude-feature-list`, `--include-feature-regex`, and `--exclude-feature-regex` are applied when the per-cell matrices are built (`--sptsv`), so a dropped feature is absent from the whole cell analysis — LDA, clusters, pseudobulk, DE, and decode. The tiled transcripts are not changed.

- Regexes use **substring** semantics (`spatula`, `std::regex_search`).
- `spatula` takes at most one include-type and one exclude-type filter, so a list and a regex of the same polarity are first folded into one list with [`feature_select`](./feature_customization.md#resolving-filters-into-one-list-feature_select): an include pair becomes `<out-dir>/<out-prefix>.include_features.tsv` (the list filtered by the regex); an exclude pair becomes `<out-dir>/<out-prefix>.exclude_features.tsv` (the list plus the features matching the regex in `<in-dir>/multi.union_features.tsv`). These files are written when the Makefile is generated.
- A run that reuses `--sptsv-prefix` inherits the filters of the run that built it.

`run_together` passes only its **ingest** filters here; the FICTURE analysis restriction reaches the cell LDA through the projected pixel model instead, so the cell pseudobulk and DE keep every gene (see [Feature filtering: two independent layers](./run_together_inputs.md#feature-filtering-two-independent-layers)).

---
## Parameters

### Action Flags
- `--all`, `--sptsv`, `--lda`, `--leiden`, `--umap`, `--tsne`, `--pseudobulk`, `--heatmap`, `--decode`: See [Actions](#actions).

### Input/Output
- `--out-dir` (str, required): Output directory.
- `--in-dir` (str): The `run_ficture2_multi` output directory (default: `--out-dir`).
- `--out-prefix` (str): Prefix of all outputs and the cell analysis ID (default: `cells`).
- `--list-samples`, `--mex-list`, `--tsv-list`, `--list-cluster`, `--list-xy`, `--list-boundaries` (str): See [Input lists](#input-lists).
- `--mex-bcd`, `--mex-ftr`, `--mex-mtx` (str): MEX file names inside a `--mex-list` directory (defaults: `barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz`).
- `--sptsv-prefix` (str): Prefix of an existing merged SPTSV, required when `--sptsv` is not set and not allowed with it. Normally `<out-dir>/<out-prefix>.sptsv` from an earlier `--sptsv` run (the per-sample matrices and `--pseudobulk` always read from there).
- `--out-json` (str): Accepted but currently unused; the manifests are written as described in [Output](#output).

### Key Parameters
- `--n-factor` (int): Number of LDA factors; required with `--lda` unless `--pretrained-model` is given.
- `--pretrained-model` (str): Model TSV (plain or `.gz`) to project instead of training.
- `--leiden-resolution` (float): Leiden resolution (default: 1.0).
- `--cmap-file` (str): Color map TSV (default: `<cartloader_dir>/assets/default_color_map.tsv`).
- `--decode-fit-width` (int): Hexagon width (µm) for decoding (default: 18). `run_together` sets it to the hexagon width of the model the cell analysis projects (e.g. `12` for `t12_f48`).
- `--anchor-resolution` (int): Anchor resolution; the decode uses `fit_width / anchor_resolution` sliding moves, rounded down, as in `run_ficture2_multi` (default: 6).

??? note "Auxiliary Parameters"

    **Cell matrix**:

    - `--colidx-x`, `--colidx-y`, `--colidx-feature`, `--colidx-count`, `--colidx-cell-id` (int, 1-based): Columns of the tiled transcript (defaults: 1, 2, 3, 4, 5).
    - `--ignore-ids` (str): Comma-separated cell IDs treated as unassigned (default: `UNASSIGNED,NA,0,-1`).
    - `--min-ct-per-feature-cell-sample` (int): Minimum count a feature must have **within a sample** to be kept in that sample's cell matrix (default: 0, no filter). Samples are merged over the union of their kept features, so a feature dropped in one sample is still present if another sample keeps it. Also the minimum count for a feature to enter the pseudobulk.
    - `--min-ct-per-unit-cell` (int): Minimum count per cell (transcript sources only; default: 50).

    **Clusters and coordinates**:

    - `--zero-based-clust-id` (flag): Cluster IDs in `--list-cluster` files are already 0-based.
    - `--drop-unclustered-cells` (flag): Requires `--list-cluster`. Leave cells without a cluster out of the cell scatter, the UMAP tables and (through the manifest) the packaged cell boundaries; see [Supplied clusters and UMAP](#supplied-clusters-and-umap).
    - `--umap-tsv` (str): A joint UMAP embedding (`sample_id`, `cell_id`, `UMAP1`, `UMAP2`; tab-delimited, optionally gzipped) to use instead of computing one; see [Supplied clusters and UMAP](#supplied-clusters-and-umap).
    - `--xy-colname-cell-id`, `--xy-colname-x`, `--xy-colname-y` (str): Columns of the `--list-xy` files (defaults: `cell_id`, `X`, `Y`).
    - `--boundaries-format` (str): `geojson` to derive centroids from `--list-boundaries` files (default: none, boundaries are pass-through).
    - `--boundaries-cell-id-format` (str): Python format string applied to each GeoJSON cell ID so it matches the clustering barcodes (default: `cellid_{:09d}-1`, the Visium HD convention; `{}` keeps the raw ID).
    - `--boundaries-cell-id-prop` (str): GeoJSON property holding the cell ID (default: `cell_id`).
    - `--boundaries-units-key` (str): Key in the `SCALE_JSON` giving microns per pixel (default: `microns_per_pixel`).

    **LDA, DE and decoding**:

    - `--seed` (int): Random seed (default: 1).
    - `--train-epoch` (int): Accepted but currently has no effect (the LDA always runs 2 epochs).
    - `--de-min-ct-per-feature` (int): Minimum count per feature for DE (default: 20).
    - `--de-max-pval` (float): P-value cutoff for DE (default: 1e-3).
    - `--de-min-fold` (float): Fold-change cutoff for DE (default: 1.5).
    - `--decode-pixel-res` (float): Pixel resolution (µm) of the decode (default: 0.5).
    - `--single-molecule` (flag): Decode each molecule instead of pixels.
    - `--decode-scale` (int): Scale from coordinates to pixels of the decode PNG (default: 1).

    **Feature filters**: `--include-feature-list`, `--exclude-feature-list`, `--include-feature-regex`, `--exclude-feature-regex` (see [Feature filters](#feature-filters)).

    **Environment**:

    - `--ficture2` (str): Path to the `punkst` repository (default: `<cartloader_dir>/submodules/punkst`).
    - `--spatula` (str): Path to `spatula` (default: `<cartloader_dir>/submodules/spatula/bin/spatula`).
    - `--R` (str): Command that runs the R scripts (default: `Rscript`).
    - `--python` (str): Python 3 for `punkst`'s factor report (default: `python3`).
    - `--gzip` (str), `--sort` (str): Paths to `gzip` and `sort` (defaults: `gzip`, `sort`).

    **Run**:

    - `--dry-run` (flag): Write the Makefile and print the commands only.
    - `--restart` (flag): Ignore existing outputs and rerun all steps.
    - `--threads` (int): Max threads per job (default: 8).
    - `--tmp-dir` (str): Temporary directory (default: `<out-dir>/tmp`). punkst `pixel-decode` uses `<tmp-dir>/<sample>.<out-prefix>.pixel` as its `--temp-dir`, and `sort` gets `<tmp-dir>` as `-T` (unless `--sort` already sets `-T`).
    - `--n-jobs` (int): Parallel Makefile jobs (default: 2).
    - `--makefn` (str): Makefile name under `--out-dir` (default: `run_ficture2_multi_cells.<out-prefix>.mk`).

---
## Output

With `<p>` = `--out-prefix`. Shared outputs under `--out-dir`:

- `<p>.sptsv.tsv`, `.json`, `.feature.counts.tsv`, `.randomized.tsv`, `.list.tsv`: Merged cell matrix.
- `<p>.lda.model.tsv`, `<p>.lda.results.tsv`: The cell LDA model and the cells' factor posteriors.
- `<p>.leiden.tsv.gz`: Cluster of every cell (`sample_id`, `cell_id`, `topK`).
- `<p>.umap.tsv.gz`, `<p>.umap.png`, `<p>.umap.leiden.tsv.gz` (and `<p>.tsne.*` with `--tsne`): Shared manifolds (no `<p>.umap.tsv.gz` with `--umap-tsv`).
- `<p>.leiden.pseudobulk.tsv`, `.cmap.tsv`, `.de.tsv`, `.factor.info.tsv`, `.factor.info.html`: Cluster pseudobulk, colors, DE and report.
- `<p>.lda.model.de.tsv`, `<p>.heatmap.pdf`, `<p>.heatmap.normfrac.tsv`: Model DE and the factor-by-cluster heatmap.
- `ficture.multi.<p>.params.json`: Shared manifest — the per-sample manifests (relative paths) and the shared model, cluster pseudobulk/DE/info, heatmap and manifolds of the steps that ran.
- `.done` flags for each step.

Per sample, in `samples/<sample>/` with prefix `<sample>.<p>`:

- `.sptsv.tsv`, `.sptsv.json`, `.sptsv.feature.counts.tsv`: The sample's cell matrix (plus `.sptsv.cell.metadata.tsv` or `.sptsv.cell.xy.tsv` with cell coordinates).
- `.lda.results.tsv`: The sample's factor posteriors.
- `.leiden.tsv.gz`: Cluster of every cell; `.leiden.xy.tsv.gz` and `.leiden.xy.png` when coordinates are available.
- `.umap.*` (and `.tsne.*`): Per-sample manifolds.
- `.leiden.pseudobulk.tsv`, `.cmap.tsv`, `.de.tsv`, `.factor.info.tsv`: Per-sample cluster pseudobulk, colors, DE and report (with `--drop-unclustered-cells`, also `.factor.cmap.tsv`, the colors of the sample's own clusters used by the report).
- `.heatmap.pdf`, `.heatmap.normfrac.tsv`: Per-sample heatmap.
- `.pixel.bin` (with its index) and `.pixel.png`: Pixel-level decode.
- `ficture.<p>.params.json`: Per-sample manifest, a `cell_params` object passed to `run_cartload2 --in-cell-params` (auto-detected by `run_cartload2_multi`). Its keys follow the steps that ran: `model_path`/`fit_path` (`--lda`), `sptsv_prefix` (`--sptsv`), `cluster_path` and `cell_xy_path` (`--leiden`), `cmap`/`cluster_pseudobulk`/`cluster_de`/`cluster_info` and their `shared_*` versions (`--pseudobulk`), `cluster_model_heatmap_*` (`--heatmap`), `pixel_bin_prefix`/`pixel_png_path`/`pixel_res`/`decode_scale` (`--decode`), `manifolds`, `analysis_type` (multi-sample runs), `cell_boundaries_path` (pass-through boundaries), and `drop_unclustered_cells` (`--leiden` with `--drop-unclustered-cells`; `run_cartload2` then leaves cells without a cluster out of the boundary layer).

Both manifests are written when the Makefile is generated.

??? note "Temporary files"
    `lda4hex` uses `<out-dir>/<p>.lda_lda4hex` and `samples/<sample>/<sample>.<p>.lda_lda4hex`; `pixel-decode` uses `<tmp-dir>/<sample>.<p>.pixel` (`<tmp-dir>` is `--tmp-dir`, default `<out-dir>/tmp`). The R scripts use the system temporary directory.

# Multi-Sample Cell Analysis (`run_ficture2_multi_cells`)

## Overview

`run_ficture2_multi_cells` is the stage that analyses **cells** rather than hexagons. It needs to know which molecules belong to which cell, either from a cell ID on each molecule (assigned from the platform's cell boundaries) or from a cell-by-gene matrix. It then:

1. builds a count matrix with one row per cell (the **SPTSV**, a sparse cell-by-gene table);
2. places every cell on the factors of an LDA model (in `run_together`, always by projecting the pixel FICTURE model);
3. groups the cells into **clusters** with Leiden clustering, or imports clusters you supply (for example the 10x Xenium Ranger clusters);
4. computes UMAP (and optionally t-SNE) embeddings, a **pseudobulk** per cluster (the summed counts of its cells), differential expression and a factor-by-cluster heat map;
5. pixel-decodes each sample with the cluster pseudobulk as the model, so every molecule also gets a cluster.

Every step runs both jointly across samples and per sample, and the results are recorded in manifests that [`run_cartload2`](./run_cartload2.md) and [`run_cartload2_multi`](./run_cartload2_multi.md) package as cell layers (cell points, cell boundaries, a cluster raster, a UMAP).

!!! tip "Run by `run_together`"
    [`run_together`](./run_together.md) runs `run_ficture2_multi_cells` in its `ficture-cells` stage, once for each cell analysis of the platform profile whose inputs are present, with `--all`, `--out-prefix <analysis id>`, `--pretrained-model` set to the pixel FICTURE model, and generated `--list-*` files (see [`run_together` inputs](./run_together_inputs.md), `cell_analyses`). See [How `run_together` runs this stage](#how-run_together-runs-this-stage) for what you can change.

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
## How `run_together` runs this stage

### Which cell analyses run

Each platform profile lists its cell analyses; `run_together` runs those whose input roles every sample (or the samples in the analysis) provides, and skips the rest with a note.

| Platform (`--platform`) | Cell analyses (`--out-prefix`) | What drives them |
|---|---|---|
| `10x_xenium` | `cartloader`; `xeniumranger` | `cartloader`: molecules assigned to the 10x cell boundaries, clustered with Leiden. `xeniumranger`: the 10x graph-based clusters (`clusters.csv`). In a joint run, `xeniumranger` is imported per sample with [`import_xenium_cell`](./import_cell.md) instead of running here. |
| `10x_atera` | `cartloader`; `graphclust`, `azimuth-broad` and other label sets | As for Xenium; the label sets are imported per sample in joint runs. |
| `10x_visium_hd` | `cartloader` | The Space Ranger cell-by-gene MEX of the segmented cells (cell centroids from the boundary polygons). |
| `cosmx_smi` | `cartloader` | Molecules assigned to the CosMx cell polygons. |
| `merfish` | `cartloader` | Cell boundaries, a cell-by-gene matrix, or a `cell_id` column on the transcripts. |
| `illumina` | `cartloader` | Cell boundaries. |
| `stereoseq` | `cartloader` | The cell-bin GEF, converted to a cell TSV. |
| `generic` | `cartloader` | Only with `--colname-cell` (a cell-ID column in the transcript) or a `mex` input per sample. |
| `seqscope` | none | – |

With `--no-ficture`, no cell analysis runs (there is no model to project).

### What `run_together` passes

| Stage option | Value in a `run_together` run | How to change it from `run_together` |
|---|---|---|
| `--all` | always | fixed; `--tsne` can be added with `extra_flags` |
| `--out-dir` | `<out-dir>/fic` | fixed |
| `--out-prefix` | the analysis id (`cartloader`, `xeniumranger`, ...) | `id` of a `cell_analyses` entry in `--config` |
| `--pretrained-model` | `<out-dir>/fic/<model_id>.model.tsv`, the pixel FICTURE model with the most factors (e.g. `t12_f48`) | `model_id` of the `cell_analyses` entry |
| `--decode-fit-width` | the hexagon width of that model (e.g. `12`) | follows the model |
| `--list-xy`, `--list-boundaries`, `--list-cluster`, `--mex-list`, `--tsv-list` | generated from the samples' input roles as `<out-dir>/tsv/in_<role>.<analysis id>.tsv` (e.g. `in_xy.cartloader.tsv`) | `--list-cluster`, `--list-xy`, `--list-boundaries`, `--list-mex`, `--list-cell-tsv` flags; config `cell_lists` (all analyses) or `lists` (one analysis) |
| `--xy-colname-x`, `--xy-colname-y`, `--xy-colname-cell-id` | the profile's column names for the cell table (Xenium: `x_centroid`, `y_centroid`) | `--colname-xy-x`, `--colname-xy-y`, `--colname-xy-cell`; config `roles.xy` |
| `--boundaries-format` and related | set by profiles whose boundaries need centroids derived (Visium HD) | config `roles.boundaries` (`format`, `cell_id_format`, `cell_id_prop`, `units_key`) |
| `--single-molecule` | off | `--always-single-molecule` turns it on |
| `--min-ct-per-unit-cell` | stage default (50) | `--min-ct-per-unit-cell`; config `min_ct_per_unit_cell` in `cell_defaults` or a `cell_analyses` entry |
| `--min-ct-per-feature-cell-sample` | stage default (0) | `--min-ct-per-feature-cell-sample`; config `min_ct_per_feature_cell_sample` |
| feature filters | the **ingest** filters of the run (see [Feature filters](#feature-filters)) | `--ingest-exclude-feature-regex` and the other `--ingest-*` flags |
| `--zero-based-clust-id`, `--drop-unclustered-cells`, `--umap-tsv` | set when clusters come from a `metadata` table | config `metadata` on a `cell_analyses` entry |
| `--cell-fit` | off | `run_together --cell-fit` (runs the fit as an extra step after this stage) |
| `--threads`, `--n-jobs` | `run_together` `--threads` and `-j` | `--threads`, `-j`; config `resources` |
| `--max-ram-gb` | passed only when set | `--max-ram-gb`; config `resources.max_ram_gb` |
| `--gzip` | `pigz` | fixed |
| any other option | stage default | `extra_flags` of the `cell_analyses` entry: a list of raw options appended to this stage's command |

Unlike the pixel FICTURE stage, this stage has an escape hatch: every option that `run_together` does not set, such as `--leiden-resolution`, `--seed`, `--tsne`, `--anchor-resolution`, `--decode-pixel-res` or the `--de-*` cutoffs, can be given in `extra_flags`. Options given there come last on the command line and win over the ones `run_together` sets.

### Example: finer clusters and a t-SNE on a Xenium run

```bash
cartloader run_together \
    --platform 10x_xenium \
    --in-dir /path/to/xenium_output \
    --out-dir /path/to/out/my_xenium \
    --min-ct-per-unit-cell 20 \
    --config cells.json
```

with `cells.json`:

```json
{
  "cell_analyses": [
    { "id": "cartloader", "extra_flags": ["--leiden-resolution 2.0", "--tsne"] }
  ]
}
```

| Setting | What it does |
|---|---|
| `--min-ct-per-unit-cell 20` | Keeps cells with at least 20 molecules (the stage default is 50); useful on small panels. Applies to every cell analysis. |
| `"id": "cartloader"` | Changes only the `cartloader` analysis; `xeniumranger` keeps its defaults. Entries are merged with the profile's by `id`. |
| `"--leiden-resolution", "2.0"` | Leiden resolution 2.0 instead of 1.0, which gives more, smaller clusters. |
| `"--tsne"` | Also computes t-SNE embeddings (written to the FICTURE directory; nothing downstream reads them). |

---
## Actions

!!! warning "Action Specifications"
    No action runs by default. `--all` enables `--sptsv`, `--lda`, `--leiden`, `--umap`, `--pseudobulk`, `--heatmap`, and `--decode`; `--tsne` and `--cell-fit` must be added explicitly.

- **`--sptsv`**: Builds each sample's cell-by-feature matrix (SPTSV) from its cell-count source, applying the [feature filters](#feature-filters), `--min-ct-per-feature-cell-sample` and (for transcript sources) `--min-ct-per-unit-cell`; then merges the samples into `<out-prefix>.sptsv` and randomizes the order.
- **`--lda`**: Trains an LDA model with `--n-factor` factors on the merged matrix, or projects `--pretrained-model` (plain or `.gz`) onto it; then projects the model onto each sample.
- **`--leiden`**: Leiden clustering of the joint LDA results (`--leiden-resolution`), split per sample; with `--list-cluster`, existing cluster labels are imported instead. Also draws each sample's clusters in space when cell coordinates are available (see [Cell coordinates](#cell-coordinates)).
- **`--umap`** / **`--tsne`**: Shared and per-sample manifolds of the LDA results, colored by cluster. With `--umap-tsv`, the UMAP is taken from that file instead of being computed (see [Supplied clusters and UMAP](#supplied-clusters-and-umap)).
- **`--pseudobulk`**: Cluster-by-feature pseudobulk matrices (`spatula sptsv2model`), shared and per sample, with a cluster color map.
- **`--heatmap`**: Differential expression of the LDA model and of the cluster pseudobulk, a cluster factor report, and a factor-by-cluster heatmap, shared and per sample. The cluster DE and factor-info files recorded in the manifests are written by this step.
- **`--decode`**: Pixel-level decoding of each sample's tiled transcripts using the shared cluster pseudobulk as the model, with a PNG image.
- **`--cell-fit`** (opt-in, not part of `--all`): Fits the cells of the cell matrix against the shared cluster pseudobulk and writes each cell's fitted cluster next to its assigned one, with an agreement table, and the per-sample tables from which packaging adds the fitted cluster and the per-cluster weights to the cell layers (see [Cell fit](#cell-fit)).

Step dependencies: `--leiden` needs the LDA; `--umap`/`--tsne` need the LDA and clusters; `--pseudobulk` needs the SPTSV and clusters; `--heatmap` needs the LDA, clusters and pseudobulk; `--decode` needs the pseudobulk; `--cell-fit` needs the SPTSV and the pseudobulk. Steps completed in an earlier invocation are recognized by their `.done` files. A run without `--sptsv` must pass `--sptsv-prefix`. With `--drop-unclustered-cells`, the clusters step also depends on the `--list-cluster` file and the cluster files it names, and with `--umap-tsv` the UMAP steps depend on that file, so a newer input reruns those steps and everything built on them.

!!! warning "Run the steps together"
    The manifests are rewritten on every invocation and list only the outputs of the steps enabled in that invocation. Use `--all` (plus `--tsne` if wanted), or repeat the earlier step flags when adding a step; completed steps are skipped. The one exception is `--cell-fit` given as the only action, which adds its keys to the existing manifests and leaves the rest of them as they are. `run_together` always passes `--all`, so this concerns only the options you add with `extra_flags`.

---
## Input lists

All list files are tab-delimited, one sample per line. `run_together` writes them for you under `<out-dir>/tsv/`; the `run_together` flags `--list-cluster`, `--list-xy`, `--list-boundaries`, `--list-mex` and `--list-cell-tsv` take files in the same format and replace the generated ones.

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

Two flags let externally assigned labels define the analysis, as `run_together` does for a `metadata` table on a cell analysis (see [`run_together` inputs](./run_together_inputs.md)):

- **`--drop-unclustered-cells`** (requires `--list-cluster`) treats the cluster files as the complete cell set of the analysis. A cell that is not in its sample's cluster file is left out of the cell scatter (`.leiden.xy.*`, the cell-point layer) and of the UMAP tables (`.umap.leiden.tsv.gz`), instead of being kept with cluster `NA`. Each sample's manifest gets `"drop_unclustered_cells": true`, which makes `run_cartload2` leave those cells out of the cell-boundary layer too. A sample with no line in `--list-cluster` is an error instead of getting a placeholder `NA` cluster. A sample whose cluster file has **no row** is allowed as long as another sample has clusters (see below). Cluster ids are numbered over all samples and a sample need not contain every cluster, so each sample's `.cmap.tsv` covers every cluster of the shared pseudobulk (a cluster keeps its colour in every sample), and each sample's factor report reads the colours of its own clusters from `.leiden.pseudobulk.factor.cmap.tsv`. The pseudobulk, DE and heatmap already skip cells without a cluster; the pixel-level decode still assigns every pixel to a cluster.
- **`--umap-tsv FILE`** supplies the UMAP embedding: a tab-delimited file, optionally gzipped, whose header has `sample_id`, `cell_id`, `UMAP1` and `UMAP2` (checked when the Makefile is written). `create_umap.r` is then not run, for any number of samples. The rows whose cell has a cluster in `<p>.leiden.tsv.gz` form the shared `<p>.umap.leiden.tsv.gz`, and each sample's `.umap.leiden.tsv.gz` holds the rows with exactly that `sample_id` whose cell has a cluster in the sample's `.leiden.tsv.gz`; the PNGs are drawn from those tables, and `.umap.tsv.gz` is not written. File names and manifest keys are the same as for a computed UMAP. Coordinates are used as given, and `run_cartload2` tiles them unscaled, so keep |x| ≤ 170 and |y| ≤ 80 (`run_together` rescales a supplied embedding for you).

---
## Cell fit

The LDA step places cells on the LDA factors, and the clusters are assigned by Leiden or supplied with `--list-cluster`; neither says how well a cell's own counts match the expression profile of its cluster. `--cell-fit` projects every cell onto the shared cluster pseudobulk (`punkst lda4hex --projection-only`, with `<p>.leiden.pseudobulk.tsv` as the model), which gives each cell a mixture over the clusters. The fitted cluster `topK` is the one with the largest weight `topP`; it is written beside the assigned cluster, so the two can be compared without pixel-level data.

- The fit reads the cell matrix, so it also covers cells **without a cluster**, such as the cells that `--drop-unclustered-cells` leaves out of the other cell layers. Their `cluster` is `NA`, and they still get a fitted `topK`.
- **A sample without any label is covered.** With `--drop-unclustered-cells` (which `run_together` uses for `metadata` labels), a sample whose cluster file has no row keeps **all** its cells, with cluster `NA`, in the cell scatter and (no `drop_unclustered_cells` in its manifest) the cell-boundary layer, and the fit gives each of them a fitted `topK`. It has no clusters of its own, so its per-sample pseudobulk, DE table, cluster report and heatmap are copies of the shared ones, and with `--umap-tsv` it has no per-sample UMAP (its manifest lists the shared one only). At least one sample must have a clustered cell. Without `--drop-unclustered-cells`, a sample missing from `--list-cluster` gets a placeholder cluster `NA`; that `NA` column of the pseudobulk is left out of the model of the fit (`<p>.cellfit.model.tsv`), so `NA` always means "no cluster".
- Two kinds of cells are not in the tables, and the step's log reports how many: cells of the cluster table that are not in the cell matrix (for example below `--min-ct-per-unit-cell`), and cells of the matrix with no count on any gene of the pseudobulk, which `lda4hex` leaves out.
- `cluster`, `topK` and `top2K` use the same ids: those of `<p>.leiden.tsv.gz` and of the pseudobulk header (for `--list-cluster` files these are 0-based: 1-based ids are shifted down by one unless `--zero-based-clust-id` is set).
- Every sample is fitted against the shared pseudobulk; a sample's file is its rows of the joint table.
- The step adds files, and keys to the manifests; no other output of this command changes and no other step of it depends on the fit. Its targets come last, so a failure in it leaves the other steps built. Packaging reads the manifest keys only when asked to (`run_cartload2 --cell-fit`, see [In the packaged cell layers](#in-the-packaged-cell-layers)), so a fit that failed or was only planned does not affect packaging without that option; run the fit before packaging with it.
- With one or two clusters the fit still runs (`top2K` is `NA` with one), but it says little.

To add the fit to an analysis that is already built, repeat the command that built it with `--cell-fit` added (for example `--all --cell-fit` with the same options): the finished steps are skipped and only the fit is built. `--cell-fit` alone, with `--sptsv-prefix <out-dir>/<p>.sptsv`, `--out-dir` and `--out-prefix`, does the same when the original options are not at hand. Then run the packaging command again with `--cell-fit` (`run_cartload2 --cell-fit`, or `run_cartload2_multi --cell-fit-only` to leave `multi-catalog.yaml` untouched): it rebuilds the cell-point and cell-boundary PMTiles of the analysis and nothing else (`run_together --cell-fit` does both).

!!! warning "Reading `topP`"
    `topP` is the share of the cell's counts attributed to its best cluster **among the clusters offered**, not a probability that the label is right: labels unrelated to expression, or a cell type missing from the labels, can still give `topP` near 1, so read it together with `residual` relative to `total_count` (higher means a worse fit) and with the agreement table. It is unreliable for cells with few counts (with a few tens of counts, `topP` is often 1 for a wrong cluster), and a `topP` well below 1 means either a real mixture (segmentation spill-over, doublets) or two similar clusters that the cell cannot tell apart.

Further points when reading the agreement table (`<p>.cellfit.agreement.tsv`):

- Disagreement mostly reflects cluster similarity: over-split or closely related clusters trade cells with each other, so look at *which* cluster the cells move to (`top_other_topK`, or the full `<p>.cellfit.confusion.tsv`) before reading it as label error.
- Each labelled cell contributes to its own cluster's pseudobulk, so agreement in clusters of fewer than about 50 cells is optimistic.
- The projection is not exactly reproducible, even with the same `--seed` and one thread: a rerun changes `topK` for about 1% of the cells in our tests, the ambiguous ones (`topP` mostly between 0.5 and 0.85), so the counts in the agreement table move by a few cells.
- The values depend on the `lda4hex` settings, so do not compare `topP` thresholds across versions.

### In the packaged cell layers

With the fit in the manifest, `run_cartload2 --cell-fit` adds it to the two cell layers of the analysis (without the option the layers are built as if there were no fit). Nothing existing changes meaning, and the cells in each layer are the same as without the fit.

| Property | Layer | Meaning |
|---|---|---|
| `topK` | cell points, cell boundaries | The **assigned** cluster (Leiden or `--list-cluster`), exactly as without `--cell-fit`. |
| `maxK` | cell points, cell boundaries | The **fitted** cluster: the cluster with the largest weight for this cell, in the id space of `topK`. Equal to `topK` of the cellfit table. |
| `maxP` | cell points, cell boundaries | The weight of `maxK` (`topP` of the cellfit table), a number with the 5 significant digits of the fit table (a 32-bit float in boundaries built with `--pmtiles-ficture2`; in boundaries built with tippecanoe a weight of exactly 1 is the integer 1, as tippecanoe stores whole numbers). |
| `<cluster id>` (`0`, `1`, ...) | cell points only | The cell's weight on that cluster, one property per cluster, stored as in the hexagon layers: named by the cluster id, and left out of the feature when below `run_cartload2 --hex-thres-prob` (default `0.0001`) instead of being written as 0. |

- A cell that is in a layer but was not fitted (not in the cell matrix, or no count on a gene of the pseudobulk) has no `maxK`, no `maxP` and no weights. The properties are absent from the feature, not empty strings.
- `maxP` and the per-cluster weights are **mixture shares**, not confidences: see the warning above. `topK` and `maxK` differing is a prompt to look at the cell, not a verdict on the label.
- The weights have the 5 significant digits of `lda4hex` (`9.9997e-01`) and are stored unrounded.
- The tile metadata (`vector_layers` fields) lists only the weight properties that occur in that sample's tiles, so a cluster on which no cell has a weight above the threshold is missing there. Take the cluster list from the catalog's factor files (`-rgb.tsv`, `-info.tsv`); the catalog itself does not announce the fit, and `maxK` among the fields is what marks a layer as carrying one.
- The weights of a cell sum to 1 over all clusters; the stored ones sum to slightly less because of the threshold.
- A cluster id that is also a column name of the cell-point table (`cell_id`, `X`, `Y`, `lon`, `lat`, `genes`, `counts`, `topK`, `maxK`, `maxP`) could not be stored as a weight property; the step stops with an error naming it. Leiden and `--list-cluster` ids are integers, so this does not arise with them.
- The fit is not exactly reproducible (see above), so fitting again changes `maxK` for about 1% of the cells and the weights of the ambiguous ones. All layers and tables of one fit agree with each other.
- Sizes: `<p>.cellfit.results.tsv` holds one weight per cell and cluster, uncompressed, about 11 bytes each (about 2.2 GB for a million cells and 200 clusters); the per-sample `.cellfit.xy.tsv.gz` together are roughly a third of that. The cell-point PMTiles grow only by the weights above the threshold, typically a few per cell.

---
## Feature filters

`--include-feature-list`, `--exclude-feature-list`, `--include-feature-regex`, and `--exclude-feature-regex` are applied when the per-cell matrices are built (`--sptsv`), so a dropped feature is absent from the whole cell analysis — LDA, clusters, pseudobulk, DE, and decode. The tiled transcripts are not changed.

- Regexes use **substring** semantics (`spatula`, `std::regex_search`).
- `spatula` takes at most one include-type and one exclude-type filter, so a list and a regex of the same polarity are first folded into one list with [`feature_select`](./feature_customization.md): an include pair becomes `<out-dir>/<out-prefix>.include_features.tsv` (the list filtered by the regex); an exclude pair becomes `<out-dir>/<out-prefix>.exclude_features.tsv` (the list plus the features matching the regex in `<in-dir>/multi.union_features.tsv`). These files are written when the Makefile is generated.
- A run that reuses `--sptsv-prefix` inherits the filters of the run that built it.

`run_together` passes only its **ingest** filters here (`--ingest-include-feature-regex`, `--ingest-exclude-feature-regex`, `--ingest-include-feature-list`, `--ingest-exclude-feature-list`, or the matching config keys); the FICTURE analysis restriction (`--exclude-feature-regex` and the feature lists) reaches the cell LDA through the projected pixel model instead, so the cell pseudobulk and DE keep every gene. See [Feature customization](./feature_customization.md) and [`run_together` inputs](./run_together_inputs.md) for the two filter layers.

---
## Parameters

The "From `run_together`" column says how each option is set in a `run_together` run: a `run_together` **flag** or **config key**, **fixed** (always the value shown), or **`extra_flags`** (not set by `run_together`; you can add it with the `extra_flags` list of the `cell_analyses` entry, otherwise the stage default applies).

### Action Flags

| Option | Meaning | From `run_together` |
|---|---|---|
| `--all` | `--sptsv`, `--lda`, `--leiden`, `--umap`, `--pseudobulk`, `--heatmap`, `--decode` | fixed |
| `--sptsv`, `--lda`, `--leiden`, `--umap`, `--pseudobulk`, `--heatmap`, `--decode` | Single steps, see [Actions](#actions) | covered by `--all` |
| `--tsne` | Also compute t-SNE manifolds | `extra_flags` |
| `--skip-umap-png` | Build the UMAP tables (`.umap.leiden.tsv.gz`) but draw no `.umap.png`, shared or per sample; the manifests then name no UMAP figure | `--skip-umap-png` |
| `--cell-fit` | Fit each cell against the cluster pseudobulk, see [Cell fit](#cell-fit) | `--cell-fit` |

### Input/Output

| Option | Meaning | Stage default | From `run_together` |
|---|---|---|---|
| `--out-dir` (required) | Output directory | – | fixed: `<out-dir>/fic` |
| `--in-dir` | The `run_ficture2_multi` output directory | `--out-dir` | not passed |
| `--out-prefix` | Prefix of all outputs and the cell analysis ID | `cells` | fixed: the `id` of the cell analysis |
| `--list-samples` | Samples to include, see [Input lists](#input-lists) | every `samples/` directory | not passed |
| `--mex-list`, `--tsv-list`, `--list-cluster`, `--list-xy`, `--list-boundaries` | See [Input lists](#input-lists) | – | generated as `<out-dir>/tsv/in_<role>.<id>.tsv`; replace with `--list-mex`, `--list-cell-tsv`, `--list-cluster`, `--list-xy`, `--list-boundaries`, or config `cell_lists` / `lists` |
| `--mex-bcd`, `--mex-ftr`, `--mex-mtx` | MEX file names inside a `--mex-list` directory | `barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz` | `extra_flags` |
| `--sptsv-prefix` | Prefix of an existing merged SPTSV, required when `--sptsv` is not set and not allowed with it. Normally `<out-dir>/<out-prefix>.sptsv` from an earlier `--sptsv` run (the per-sample matrices and `--pseudobulk` always read from there) | – | not passed |
| `--out-json` | Accepted but currently unused; the manifests are written as described in [Output](#output) | – | not passed |

### Key Parameters

| Option | Meaning | Stage default | From `run_together` |
|---|---|---|---|
| `--n-factor` | Number of LDA factors; required with `--lda` unless `--pretrained-model` is given | – | not passed (`run_together` always projects) |
| `--pretrained-model` | Model TSV (plain or `.gz`) to project instead of training | – | fixed: the pixel model chosen by `model_id` (default: the one with the most factors) |
| `--leiden-resolution` | Leiden resolution; higher gives more clusters | 1.0 | `extra_flags` |
| `--cmap-file` | Color map TSV | `<cartloader_dir>/assets/default_color_map.tsv` | `extra_flags` |
| `--decode-fit-width` | Hexagon width (µm) for decoding | 18 | fixed: the width of the projected model (e.g. `12` for `t12_f48`) |
| `--anchor-resolution` | Anchor resolution; the decode uses `fit_width / anchor_resolution` sliding moves, rounded down, as in `run_ficture2_multi` | 6 | `extra_flags` |

### Cell matrix

| Option | Meaning | Stage default | From `run_together` |
|---|---|---|---|
| `--colidx-x`, `--colidx-y`, `--colidx-feature`, `--colidx-count`, `--colidx-cell-id` | 1-based columns of the tiled transcript | 1, 2, 3, 4, 5 | not passed (the ingested transcript uses these columns) |
| `--ignore-ids` | Comma-separated cell IDs treated as unassigned | `UNASSIGNED,NA,0,-1` | `extra_flags` |
| `--min-ct-per-feature-cell-sample` | Minimum count a feature must have **within a sample** to be kept in that sample's cell matrix. Samples are merged over the union of their kept features, so a feature dropped in one sample is still present if another sample keeps it. Also the minimum count for a feature to enter the pseudobulk | 0 (no filter) | `--min-ct-per-feature-cell-sample`; config `min_ct_per_feature_cell_sample` |
| `--min-ct-per-unit-cell` | Minimum count per cell (transcript sources only) | 50 | `--min-ct-per-unit-cell`; config `min_ct_per_unit_cell` |

### Clusters and coordinates

| Option | Meaning | Stage default | From `run_together` |
|---|---|---|---|
| `--zero-based-clust-id` | Cluster IDs in `--list-cluster` files are already 0-based | off | set for `metadata` tables; otherwise `extra_flags` |
| `--drop-unclustered-cells` | Requires `--list-cluster`. Leave cells without a cluster out of the cell scatter, the UMAP tables and (through the manifest) the packaged cell boundaries; see [Supplied clusters and UMAP](#supplied-clusters-and-umap) | off | set for `metadata` tables |
| `--umap-tsv` | A joint UMAP embedding (`sample_id`, `cell_id`, `UMAP1`, `UMAP2`; tab-delimited, optionally gzipped) to use instead of computing one | – | set when a `metadata` table supplies a UMAP |
| `--xy-colname-cell-id`, `--xy-colname-x`, `--xy-colname-y` | Columns of the `--list-xy` files | `cell_id`, `X`, `Y` | profile values; `--colname-xy-cell`, `--colname-xy-x`, `--colname-xy-y`; config `roles.xy` |
| `--boundaries-format` | `geojson` to derive centroids from `--list-boundaries` files | none (pass-through) | config `roles.boundaries.format` (Visium HD profile: `geojson`) |
| `--boundaries-cell-id-format` | Python format string applied to each GeoJSON cell ID so it matches the clustering barcodes (`{}` keeps the raw ID) | `cellid_{:09d}-1` (the Visium HD convention) | config `roles.boundaries.cell_id_format` |
| `--boundaries-cell-id-prop` | GeoJSON property holding the cell ID | `cell_id` | config `roles.boundaries.cell_id_prop` |
| `--boundaries-units-key` | Key in the `SCALE_JSON` giving microns per pixel | `microns_per_pixel` | config `roles.boundaries.units_key` |

### LDA, DE and decoding

| Option | Meaning | Stage default | From `run_together` |
|---|---|---|---|
| `--seed` | Random seed | 1 | `extra_flags` |
| `--train-epoch` | Training epochs of the LDA when no `--pretrained-model` is given | 2 | not passed (`run_together` always gives `--pretrained-model`) |
| `--de-min-ct-per-feature` | Minimum count per feature for DE | 20 | `extra_flags` |
| `--de-max-pval` | P-value cutoff for DE | 1e-3 | `extra_flags` |
| `--de-min-fold` | Fold-change cutoff for DE | 1.5 | `extra_flags` |
| `--decode-pixel-res` | Pixel resolution (µm) of the decode | 0.5 | `extra_flags` |
| `--single-molecule` | Decode each molecule instead of pixels | off | `--always-single-molecule` |
| `--decode-scale` | Scale from coordinates to pixels of the decode PNG | 1 | `extra_flags` |
| `--include-feature-list`, `--exclude-feature-list`, `--include-feature-regex`, `--exclude-feature-regex` | See [Feature filters](#feature-filters) | none | the `--ingest-*` filters of `run_together` |

### Environment and run

| Option | Meaning | Stage default | From `run_together` |
|---|---|---|---|
| `--ficture2` | Path to the `punkst` repository | `<cartloader_dir>/submodules/punkst` | not passed |
| `--spatula` | Path to `spatula` | `<cartloader_dir>/submodules/spatula/bin/spatula` | not passed |
| `--R` | Command that runs the R scripts | `Rscript` | not passed |
| `--python` | Python 3 for `punkst`'s factor report | `python3` | not passed |
| `--gzip`, `--sort` | Paths to `gzip` and `sort` | `gzip`, `sort` | `--gzip` fixed to `pigz`; `--sort` not passed |
| `--dry-run` | Write the Makefile and print the commands only | off | not passed |
| `--restart` | Ignore existing outputs and rerun all steps | off | not passed |
| `--threads` | Max threads per job | 8 | `--threads`; config `resources.threads` |
| `--n-jobs` | Parallel Makefile jobs | 2 | `-j`; config `resources.n_jobs` |
| `--max-ram-gb` | Best-effort RAM target (decimal GB) for each `punkst pixel-decode` job; `0` disables | 64 | `--max-ram-gb`; config `resources.max_ram_gb` |
| `--tmp-dir` | Temporary directory. punkst `pixel-decode` uses `<tmp-dir>/<sample>.<out-prefix>.pixel` as its `--temp-dir`, and `sort` gets `<tmp-dir>` as `-T` (unless `--sort` already sets `-T`) | `<out-dir>/tmp` | not passed (`<out-dir>/fic/tmp`) |
| `--makefn` | Makefile name under `--out-dir` | `run_ficture2_multi_cells.<out-prefix>.mk` | not passed |

---
## Output

With `<p>` = `--out-prefix` (the analysis id, such as `cartloader` or `xeniumranger`, in a `run_together` run). Shared outputs under `--out-dir` (`<out-dir>/fic/`):

- `<p>.sptsv.tsv`, `.json`, `.feature.counts.tsv`, `.randomized.tsv`, `.list.tsv`: Merged cell matrix.
- `<p>.lda.model.tsv`, `<p>.lda.results.tsv`: The cell LDA model and the cells' factor posteriors.
- `<p>.leiden.tsv.gz`: Cluster of every cell (`sample_id`, `cell_id`, `topK`).
- `<p>.umap.tsv.gz`, `<p>.umap.png`, `<p>.umap.leiden.tsv.gz` (and `<p>.tsne.*` with `--tsne`): Shared manifolds (no `<p>.umap.tsv.gz` with `--umap-tsv`).
- `<p>.leiden.pseudobulk.tsv`, `<p>.leiden.pseudobulk.cmap.tsv`, `<p>.leiden.pseudobulk.de.tsv`, `<p>.leiden.pseudobulk.factor.info.tsv` and `.html`: Cluster pseudobulk, colors, DE and report.
- `<p>.lda.model.de.tsv`, `<p>.heatmap.pdf`, `<p>.heatmap.normfrac.tsv`, `<p>.heatmap.counts.tsv`: Model DE and the factor-by-cluster heatmap with its two tables.
- `<p>.cellfit.tsv.gz` (`--cell-fit`): One row per fitted cell (every cell of the merged cell matrix with a count on a gene of the pseudobulk): `sample_id`, `cell_id`, `cluster` (the assigned cluster of `<p>.leiden.tsv.gz`, `NA` for a cell without one), `topK` and `topP` (the fitted cluster and its weight), `top2K` and `top2P` (the runner-up), `total_count` (the cell's counts over the features of the pseudobulk) and `residual` (the fit residual from `lda4hex`). See [Cell fit](#cell-fit).
- `<p>.cellfit.agreement.tsv`: One row per assigned cluster, in pseudobulk order, then `NA`: `cluster`, `n_cells`, `n_agree` and `frac_agree` (cells whose `topK` equals the assigned cluster; `frac_agree` is `NA` on the `NA` row), `median_topP`, and `top_other_topK` with `n_top_other` (the most common fitted cluster other than the assigned one, and its cell count).
- `<p>.cellfit.confusion.tsv`: Cell counts, assigned cluster (rows, `NA` last) by fitted cluster (columns).
- `<p>.cellfit.model.tsv`: The model of the fit: `<p>.leiden.pseudobulk.tsv` without a column named `NA`, if it has one.
- `<p>.cellfit.results.tsv`, `.unit_stats.tsv`, `.pseudobulk.tsv`, `.feature_residuals.tsv`: The raw `lda4hex` output behind the table above. `.results.tsv` has one weight column per cluster, named by the 0-based column position in the model, not by the cluster id; it is uncompressed and the largest file of the step (see [In the packaged cell layers](#in-the-packaged-cell-layers)).
- `ficture.multi.<p>.params.json`: Shared manifest — the per-sample manifests (relative paths) and the shared model, cluster pseudobulk/DE/info, heatmap and manifolds of the steps that ran, and with `--cell-fit` the cell fit (`shared_cell_fit_path`, `cell_fit_agreement_path`).
- `.done` flags for each step.

Per sample, in `samples/<sample>/` with prefix `<sample>.<p>`:

- `.sptsv.tsv`, `.sptsv.json`, `.sptsv.feature.counts.tsv`: The sample's cell matrix (plus `.sptsv.cell.metadata.tsv` or `.sptsv.cell.xy.tsv` with cell coordinates).
- `.lda.results.tsv`: The sample's factor posteriors.
- `.leiden.tsv.gz`: Cluster of every cell; `.leiden.xy.tsv.gz` and `.leiden.xy.png` when coordinates are available.
- `.umap.*` (and `.tsne.*`): Per-sample manifolds.
- `.leiden.pseudobulk.tsv`, `.leiden.pseudobulk.cmap.tsv`, `.leiden.pseudobulk.de.tsv`, `.leiden.pseudobulk.factor.info.tsv`: Per-sample cluster pseudobulk, colors, DE and report (with `--drop-unclustered-cells`, also `.leiden.pseudobulk.factor.cmap.tsv`, the colors of the sample's own clusters used by the report).
- `.heatmap.pdf`, `.heatmap.normfrac.tsv`, `.heatmap.counts.tsv`: Per-sample heatmap.
- `.pixel.bin` (with its index) and `.pixel.png`: Pixel-level decode.
- `.cellfit.tsv.gz` (`--cell-fit`): The sample's rows of `<p>.cellfit.tsv.gz`, without `sample_id`. Packaging takes `maxK`/`maxP` of the cell-boundary layer from its `topK`/`topP`.
- `.cellfit.xy.tsv.gz` (`--cell-fit`, for samples that have `.leiden.xy.tsv.gz`): The cell-point table with the fit attached: the rows and columns of `.leiden.xy.tsv.gz` (`topK` is the assigned cluster), then `maxK`, `maxP` and one weight column per cluster, named by cluster id, unthresholded. Empty for a cell without a fit. Packaging builds the cell-point PMTiles from it.
- `ficture.<p>.params.json`: Per-sample manifest, a `cell_params` object passed to `run_cartload2 --in-cell-params` (auto-detected by `run_cartload2_multi`). Its keys follow the steps that ran: `model_path`/`fit_path` (`--lda`), `sptsv_prefix` (`--sptsv`), `cluster_path` and `cell_xy_path` (`--leiden`), `cmap`/`cluster_pseudobulk`/`cluster_de`/`cluster_info` and their `shared_*` versions (`--pseudobulk`), `cluster_model_heatmap_*` (`--heatmap`), `pixel_bin_prefix`/`pixel_png_path`/`pixel_res`/`decode_scale` (`--decode`), `cell_fit_path`/`cell_fit_xy_path`/`shared_cell_fit_path`/`cell_fit_agreement_path` (`--cell-fit`; `run_cartload2 --cell-fit` reads the first two, see [In the packaged cell layers](#in-the-packaged-cell-layers)), `manifolds`, `analysis_type` (multi-sample runs), `cell_boundaries_path` (pass-through boundaries), and `drop_unclustered_cells` (`--leiden` with `--drop-unclustered-cells`; `run_cartload2` then leaves cells without a cluster out of the boundary layer).

Both manifests are written when the Makefile is generated.

??? note "Other files you may see (not read by packaging)"
    - `<p>.lda.feature_residuals.tsv`, `<p>.lda.pseudobulk.tsv`, `<p>.lda.unit_stats.tsv` and their per-sample versions: extra outputs of `punkst lda4hex` (per-gene fit diagnostics, a factor pseudobulk, and per-cell total count, residual and entropy).
    - `samples/<sample>/<sample>.<p>.pixel.pseudobulk.tsv`, `.pixel.confusion.tsv`, `.pixel.denoised_pseudobulk.tsv`: extra outputs of `punkst pixel-decode`.
    - `*.begin` files: markers written when a step starts.

### File formats

The examples are excerpts from a **small synthetic test run** made with `run_together` on mock Xenium data (one 600 µm × 600 µm sample, 454 genes named `Gene1`…, 1,600 cells, pixel model `t12_f6`, analysis `cartloader`). They show the layout of each file, not real biology.

* `<p>.sptsv.tsv` (and the per-sample `.sptsv.tsv`): The cell matrix, one cell per line, in the same sparse layout as the FICTURE [hexagon files](./run_ficture2_multi.md#file-formats): a random key, the sample ID and the cell ID, then the number of distinct genes and the total count, then `index count` pairs (0-based indices into the dictionary of the matching `.sptsv.json`). The per-sample files have no sample ID column and their own dictionary.
    ```text
    062453dc	rep1	c00x02-1	132	303	209 1	366 3	417 4	333 4	...
    ```
* `<p>.sptsv.json`: Metadata of the cell matrix: the gene dictionary, `header_info` (`random_key`, `sample_id`, `cell_id`), `n_units` (number of cells, here 1600), `n_features`, `offset_data`.
* `<p>.sptsv.feature.counts.tsv`: Total count of each gene over the cells.
    ```text
    Feature	0
    Gene100	1072
    Gene101	1054
    ```
* `<p>.lda.results.tsv`: The factor mixture of each cell (columns `0` … `K-1` are the factors of the projected pixel model). The per-sample file has `#random_key` and `cell_id` only.
    ```text
    #random_key	sample_id	cell_id	0	1	2	3	4	5
    001b2976	rep1	c03x22-1	5.1782e-06	9.7272e-01	7.9754e-06	2.7252e-02	6.6810e-06	6.0334e-06
    ```
* `<p>.leiden.tsv.gz`: The cluster of each cell. `topK` is the cluster ID, 0-based, the same IDs as the pseudobulk columns. The per-sample `.leiden.tsv.gz` has `cell_id` and `topK` only.
    ```text
    sample_id	cell_id	topK
    rep1	c03x22-1	6
    rep1	c20x01-1	0
    ```
* `samples/<sample>/<sample>.<p>.leiden.xy.tsv.gz`: The cell-point table: each cell's position (µm) and cluster. Packaging turns it into `<p>-cells.pmtiles`.
    ```text
    cell_id	X	Y	topK
    c00x00-1	7.5	7.5	6
    c00x01-1	7.5	22.5	3
    ```
* `samples/<sample>/<sample>.<p>.sptsv.cell.metadata.tsv`: Position, number of genes and total count of each cell, as computed from its molecules (transcript sources).
    ```text
    cell_id	X	Y	genes	counts
    c00x02-1	7.291	37.635	132	303
    ```
* `<p>.umap.tsv.gz` and `<p>.umap.leiden.tsv.gz`: UMAP coordinates of each cell; the `.leiden` version adds the cluster (`topK`) and is the one recorded in the manifests and packaged. Per-sample files drop `sample_id`.
    ```text
    random_key	sample_id	cell_id	UMAP1	UMAP2	topK
    001b2976	rep1	c03x22-1	1.96941216571489	5.73602669748478	6
    ```
* `<p>.leiden.pseudobulk.tsv`: The cluster pseudobulk: summed counts of each gene (rows) in each cluster (columns). It is also the model of the cluster pixel decode.
    ```text
    Feature	0	1	2	3	4	5	6	7	8
    Gene100	77.000	665.000	40.000	39.000	37.000	25.000	23.000	24.000	142.000
    ```
* `<p>.leiden.pseudobulk.cmap.tsv`: Cluster colours, in the layout of the FICTURE colour map (`R`, `G`, `B`, `Color_hex`, `Name`).
* `<p>.leiden.pseudobulk.de.tsv` and `<p>.lda.model.de.tsv`: Differential expression per cluster and per factor, in the layout of the FICTURE `bulk_chisq.tsv` (`gene`, `factor`, `Chi2`, `pval`, `FoldChange`, `gene_total`, `log10pval`; here `factor` is the cluster ID in the cluster file).
    ```text
    gene	factor	Chi2	pval	FoldChange	gene_total	log10pval
    Gene246	0	2160.00	0.00e+00	12.73	1097.0	470.80
    ```
* `<p>.leiden.pseudobulk.factor.info.tsv` (and `.html`): One line per cluster, in the layout of the FICTURE factor report (`Factor`, `RGB`, `Weight`, `PostUMI`, `TopGene_pval`, `TopGene_fc`, `TopGene_weight`).
* `<p>.heatmap.counts.tsv` and `<p>.heatmap.normfrac.tsv`: The tables behind `<p>.heatmap.pdf`. Rows are clusters and columns are factors of the projected model, each labelled with its ID and top five marker genes. `counts` is the sum of the factor mixtures of the cells in each cluster; `normfrac` divides each row by its total, so each row sums to 1 and shows which factors make up the cluster.
    ```text
    cluster	00_Gene98_Gene167_Gene171_Gene182_Gene159	01_Gene30_Gene42_Gene63_Gene50_Gene57	...
    00_Gene246_Gene291_Gene237_Gene308_Gene261	0.00335853022864261	0.00590164170747766	...
    ```
* `samples/<sample>/<sample>.<p>.pixel.bin`, `.pixel.index`, `.pixel.png`: Binary per-pixel cluster decode, its index, and an image coloured by cluster. Packaging turns the PNG into `<p>-pixel-raster.pmtiles` and joins the decode into the molecule layers as the `<p>_K1`, `<p>_P1`, ... columns.

??? note "Temporary files"
    `lda4hex` uses `<out-dir>/<p>.lda_lda4hex`, `<out-dir>/<p>.cellfit_lda4hex` and `samples/<sample>/<sample>.<p>.lda_lda4hex`; `pixel-decode` uses `<tmp-dir>/<sample>.<p>.pixel` (`<tmp-dir>` is `--tmp-dir`, default `<out-dir>/tmp`). The R scripts use the system temporary directory.

!!! info "Related guides"
    - What a cell analysis is: [How the Pipeline Works](../vignettes/concepts.md).
    - The cell layers each platform gets: [Understanding Your Results](../vignettes/results.md).
    - Changing the Leiden resolution, the model, or turning an analysis off: [Customizing a Run](../vignettes/customize.md).
    - Missing cell layers: [Troubleshooting](../faq/troubleshooting.md).

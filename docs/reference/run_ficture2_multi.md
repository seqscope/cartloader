# Multi-Sample Spatial Factor Inference Analysis with FICTURE

## Overview

`run_ficture2_multi` is the stage that finds **spatial factors** in your data with [FICTURE](https://www.nature.com/articles/s41592-024-02415-2) (Si et al., *Nature Methods*, 2024), as implemented in `punkst`. A factor is a set of genes that tend to be expressed together in the same place, such as the expression program of one cell type or one tissue layer. FICTURE learns the factors without cell segmentation, then assigns them back to the tissue at sub-micron resolution.

The stage works in four main steps:

1. It cuts each sample's molecules into square **tiles** so that later steps can read one region at a time.
2. It groups the molecules into **hexagons** of a fixed width (for example 12 µm) and counts the genes in each hexagon.
3. It trains a **Latent Dirichlet Allocation (LDA)** model on the hexagon counts. The model describes each factor as a weight per gene, and each hexagon as a mixture of factors.
4. It runs a **pixel decode**: it goes back to the molecules and gives every molecule (or every 0.5 µm pixel) its most likely factors, which is what you see as the fine-grained factor map.

It also projects each model onto every sample, draws UMAPs of the hexagons, and writes the manifests that the packaging stage reads. Every step runs jointly across samples, so all samples share the same factors; it works the same way with a single sample.

!!! tip "Run by `run_together`"
    [`run_together`](./run_together.md) runs `run_ficture2_multi` in its `ficture-hex` stage, once for every FICTURE analysis (de novo, projection, or tiling only for `--no-ficture`), always with the output directory `<out-dir>/fic/`. You control it with `run_together` flags and `--config` keys, listed in [Options and how `run_together` sets them](#options-and-how-run_together-sets-them). Some options of this stage are **not settable from `run_together`**; the table says which.

!!! question
    - [What is `FICTURE` and `punkst`?](../faq/ficture.md)
    - [Why use Multi‑Sample FICTURE Analysis?](../faq/why_multi-sample.md)
    - [How can I speed up runs safely?](../faq/speed_up_runs.md)
    - [How do I resume a run, or rerun everything from scratch?](../faq/restart_or_resume.md)

---
## Requirements

- `--in-list`: a headerless, tab-delimited file with one line per sample: `<sample_id>` and the path to its transcript‑indexed SGE TSV (no blank or comment lines). Each transcript TSV has one header line; by default its first four columns are X, Y, feature, count (the [unified SGE format](./sge_convert.md#unified-sge-matrix)). `run_together` writes this file for you as `<out-dir>/tsv/in_list.tsv`, pointing at each sample's `<out-dir>/tsv/<sample>/transcripts.unsorted.tsv.gz`.
- `punkst`: `--ficture2` must point to a repository containing `bin/punkst` and `ext/py/factor_report.py` (default: the submodule `<cartloader_dir>/submodules/punkst`).
- `spatula` (default: `<cartloader_dir>/submodules/spatula/bin/spatula`), `gzip`, `sort`, and `python3`.
- R (`Rscript` on the `PATH`) for the UMAPs, unless `--skip-umap` or `--prepare-only`. With `--skip-umap-png` R still computes the UMAP coordinates but draws no figure.
- `cartloader` on the `PATH` (the Makefile calls `cartloader feature_select` and `cartloader write_json_for_ficture2_multi`).

The Docker image `hyunminkang/cartloader` contains all of these.

---
## How `run_together` runs this stage

`run_together` decides how to call this stage from the FICTURE mode of the run:

| `run_together` mode | How you choose it | What this stage does |
|---|---|---|
| De novo (the default) | Nothing, or `--width` / `--n-factor`, or `ficture` entries in `--config` | Trains one model per (width, factor count) pair. Every platform profile uses width `12` and factor counts `12,24,48`, so a default run trains `t12_f12`, `t12_f24` and `t12_f48`. |
| Projection | `--project-models <dir>`, or `ficture` entries with `"mode": "project"` | Called once per model, with `--pretrained-model` and `--model-id`: no training, the existing model is projected and decoded. |
| No factor analysis | `--no-ficture` | Called with `--prepare-only`: tiles and hexagons only, so that the molecules can still be packaged. |

### Example: changing the FICTURE settings of a Xenium run

```bash
cartloader run_together \
    --platform 10x_xenium \
    --in-dir /path/to/xenium_output \
    --out-dir /path/to/out/my_xenium \
    --width 18 \
    --n-factor 24,48 \
    --min-ct-per-unit-hexagon 30 \
    --threads 8 \
    -j 4
```

| Flag | What it does |
|---|---|
| `--platform 10x_xenium` | Uses the Xenium profile (input file names, ingest settings, cell analyses). |
| `--in-dir` | The Xenium Ranger output directory of one sample. |
| `--out-dir` | Where everything is written; this stage writes to `<out-dir>/fic/`. |
| `--width 18` | Hexagons 18 µm wide (flat side to flat side) for training and decoding, instead of the profile's 12. |
| `--n-factor 24,48` | Trains two models, `t18_f24` and `t18_f48`. |
| `--min-ct-per-unit-hexagon 30` | Keeps hexagons with at least 30 molecules (default 50); useful for sparse panels. |
| `--threads 8` | Threads per job. |
| `-j 4` | Up to 4 jobs at once. |

The same settings in a `--config` file:

```json
{
  "ficture": [ { "id": "denovo", "mode": "train", "width": "18", "n_factor": "24,48" } ],
  "ficture_defaults": { "min_ct_per_unit_hexagon": 30 },
  "resources": { "threads": 8, "n_jobs": 4 }
}
```

### The command `run_together` writes

You do not run this stage yourself. `run_together` writes its command into `<out-dir>/run_together.mk`, and `--dry-run` prints it. For a default single-sample Xenium run with `--out-dir out` it looks like this (shown so you can see which options `run_together` passes):

```bash
cartloader run_ficture2_multi --in-list out/tsv/in_list.tsv --out-dir out/fic \
    --width 12 --threads 4 --n-jobs 1 --gzip pigz --n-factor 12,24,48 \
    --min-ct-per-unit-hexagon 50 --single-molecule --tile-size 500 \
    --exclude-feature-regex "^(Gm[0-9]|MT-|mt-|Rps|Rpl)"
```

On Visium HD, the profile adds `--decode-scale 2`.

---
## Actions

All actions run by default (UMAPs can be skipped with `--skip-umap`, which `run_together` never does).

### Tiling

The tiling step reads each sample's transcript TSV and reorganizes the molecules into non‑overlapping square tiles (`--tile-size` µm on a side), written as a plain TSV grouped by tile, with a binary index of where each tile starts in the file. The index lets every later step read one tile at a time instead of the whole sample. The step also writes each sample's feature list (gene and total count) and coordinate range, and the shared feature lists of the run (`punkst multisample-prepare`).

### Hexagons

Aggregates the tiled molecules into non‑overlapping hexagons, one set per `--width`, and counts the genes in each hexagon. The width is measured flat side to flat side. Hexagons with fewer than `--min-ct-per-unit-hexagon` molecules (all genes counted) are dropped. Each sample gets its own hexagon file, and the run also gets a **joint** hexagon file that pools all samples; the joint file is what the model is trained on.

### Feature selection

With a [feature filter](#feature-filters) or a positive `--min-ct-per-feature-hexagon` (that is, by default when training), the filters and the total-count threshold are resolved into one list of genes, `multi.selected_features.tsv`. Only these genes are used to train and project the model; the tiled molecules and the packaged gene list keep every gene.

### LDA training

Trains a Latent Dirichlet Allocation model on the joint hexagons for each (`--width`, `--n-factor`) pair. The model is named `t{width}_f{n_factor}` (for example `t12_f24`: 12 µm hexagons, 24 factors). It then writes the factor colour map, a differential-expression table (which genes are enriched in each factor) and a factor report. With `--pretrained-model`, an existing model is projected onto the joint hexagons instead (or used as the starting point of training with `--retrain`).

#### Starting from molecule co-occurrence (`--cooc-init`) { #cooc-init }

LDA training starts from a random model by default. With `--cooc-init`, it starts instead from a model built by `punkst cooc-init`, which looks at which genes occur next to each other in the tiled molecules, before any hexagon is made. `punkst` describes the method as experimental: it does not always do better than a random start.

- **Which models**: `--cooc-init` alone applies to every model trained; `--cooc-init t12_f24,t12_f48` to those only.
- **How molecules are paired**: by default through a graph of neighboring molecules, which suits single-molecule platforms (Xenium, CosMx, MERSCOPE). On platforms that capture many molecules at each spot, use `--cooc-graph pixel --cooc-pixel-size <µm>`; the Visium HD profile of `run_together` sets this with 2 µm.
- **Genes**: only the genes the model is trained on, i.e. the [selected features](#feature-filters) that are in the joint hexagon file.
- **Several samples**: molecules are paired within a sample, never across samples, and all samples together give one starting model, in which each sample weighs as much as it has molecules. `punkst cooc-init` reads a single input, so the tiled molecules of all samples are first copied into one temporary file under `--tmp-dir`; each model being built needs free disk space for one such copy. With a single sample, nothing is copied.
- **punkst version**: `punkst` must have the `cooc-init` command; the stage stops at once if it does not.
- **Counts**: the transcripts must have no rows with count 0, which stop `cooc-init` (`Expected a positive integer molecule count`). `sge_convert` drops such rows; only transcripts prepared elsewhere can have them.

Switching `--cooc-init` on or off for an existing model trains that model again and redoes this stage's outputs made from it (projections, UMAPs, pixel decodes). Cell analyses that use the model are not redone by themselves: rerun them with `run_together --restart --only ficture-cells`.

### Projection

Projects each model onto every sample's own hexagons, giving each hexagon of each sample its factor mixture. These per-sample results become the hexagon layer of the packaged output.

### UMAP

Builds UMAP embeddings of the hexagon factor mixtures, one shared across samples and one per sample, and draws them:

- `<model_id>.umap.png`: every hexagon placed by its UMAP coordinates and coloured by its top factor.
- `<model_id>.umap.single.prob.png`: a gallery with one panel per factor; in each panel, the hexagons whose top factor is that factor are coloured by their probability for it. These plots help you judge whether a factor is distinct or blends into others.

### Pixel decode

Applies each trained model back to the tiled molecules to infer the top factors and their posterior probabilities at each position. FICTURE places overlapping hexagons of the training width on a grid of anchor points spaced `width / --anchor-res` apart, and combines the hexagons around each position.

- With `--single-molecule` (which `run_together` turns on by default for this stage), every molecule gets its own factors.
- Without it, positions are pixels on a grid of `--decode-pixel-res` µm (default 0.5 µm).

The decode writes binary per-pixel results, a pseudobulk gene-by-factor matrix, a differential-expression table, a factor report, and a PNG image of the factor map. The decode is named `<model_id>_pixel` (for example `t12_f24_pixel`); packaged, it is the factor raster layer and the factor columns of every molecule.

### Manifests

Writes `samples/<sample>/ficture.params.json` for each sample and the shared `ficture.multi.params.json`. The packaging stage ([`run_cartload2`](./run_cartload2.md) or [`run_cartload2_multi`](./run_cartload2_multi.md)) reads them to find every file.

### Hexagon MEX export (optional, `--segment-10x`)

`--segment-10x` exports every per-sample hexagon file as a **10x MEX** directory, `samples/<sample>/<sample>.hex_<width>.mex/` (`barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz`), via `spatula sptsv2mex`, for tools designed for 10x data.

- **Same hexagons as the analysis.** The MEX is built from the very same `samples/<sample>/<sample>.hex_<width>.txt`/`.json` that the factor analysis uses. The hexagons are neither re-generated nor re-filtered, so the MEX contains exactly the hexagons that survive `--min-ct-per-unit-hexagon`.
- **Contents.** Barcodes are the hexagon centers as `x:y` (µm); features carry the gene name as both id and name, typed `Gene Expression`.
- **Which widths.** By default every `--width` is exported; `--segment-width-10x` picks the widths instead (a width not in `--width` is simply added to the hexagon step, so its hexagon files get built too).
- **Without factors.** The export depends only on the hexagon step, so it also works with `--prepare-only`: the way to get hexagon MEX files without any factor analysis.
- **Where it is recorded.** Each exported directory is recorded under `mex` (keyed by width) in the per-sample `ficture.params.json` and in `ficture.multi.params.json` (keyed by sample, then width).
- **In `run_together`:** `--segment-10x` and `--segment-width-10x`, or `"segment_10x": true` / `{"widths": "12,24"}` in the config.

### Tiling only (`--prepare-only`)

`--prepare-only` stops after the hexagons. In `run_together` this is `--no-ficture` (see [`run_together` inputs](./run_together_inputs.md)).

- It writes each sample's `ficture.params.json` with only `in_sge` (tiled prefix, feature list, coordinate range) and an empty `train_params`.
- No model is trained, projected, or decoded, no UMAP is built, and feature filters are ignored; `--n-factor` is not required.
- This is what lets a dataset be **packaged without any factor analysis**: `run_cartload2` reads the tiled TSV as its molecule source, so it produces transcripts + raster + images and a catalog with no factor layers.
- Re-running without `--prepare-only` in the same `--out-dir` adds models later and re-uses the existing tiles/hexagons.

### Reruns and done flags

Re-invoking the command with unchanged inputs leaves the tiles, hexagons, and every model downstream of them alone:

- Tiling is tracked by `multi.tiles.done`, which depends on `multi.tiles.params.json` (sample IDs and transcript paths, column indices, tile size/buffer) and on the transcript files, so a re-ingested sample is re-tiled.
- Each hexagon width is tracked by `multi.hex_<width>.done`, which depends on `multi.hex_<width>.params.json` (ordered sample list, width, `--min-ct-per-feature-prepare`, `--min-ct-per-unit-hexagon`).
- A model that uses [`--cooc-init`](#cooc-init) also depends on `<model_id>.cooc.params.json` (factor count, seed, graph, pixel size, feature file) and on `<model_id>.init.params.json` (`cooc` or `random`).
- Feature selection depends on `multi.selected_features.params.json` (the `feature_select` command) and on the list files.

A settings file is rewritten only when its content changes, so a changed setting, a changed sample list, or a new width reruns that step and everything built from it; a step whose outputs are missing reruns too. A changed sample list rebuilds every sample's tiles and hexagons. An output directory prepared by an older version (a single `multi.done` flag and no settings files) is adopted as up to date when its outputs exist and are not older than their inputs.

!!! note "Inside `run_together`"
    `run_together` does not call this stage again once `<out-dir>/mk/ficture.done` exists, because that flag does not record the settings. After changing `--width`, `--n-factor` or another FICTURE setting on a finished run, delete `<out-dir>/mk/ficture.done` (the later stages then rerun by themselves) or use `--restart`, then rerun; this stage then reuses the tiles and hexagons that are still valid, as described above. See [How do I resume a run, or rerun everything from scratch?](../faq/restart_or_resume.md).

---
## Feature filters

`--include-feature-list`, `--exclude-feature-list`, `--include-feature-regex`, `--exclude-feature-regex`, and the total-count threshold `--min-ct-per-feature-hexagon` restrict the features that **LDA training and projection** use:

- They are resolved by [`cartloader feature_select`](./feature_customization.md) (`--mode include`) against `multi.union_features.tsv` (every feature seen in any sample) into `multi.selected_features.tsv`, and the command is recorded in `multi.selected_features.params.json`.
- That list is passed as `lda4hex --features` to the joint training and to every per-sample projection; the pixel decode inherits the restriction through the model. Each sample's `ficture.params.json` records it as the FICTURE feature file.
- Tiling, the per-sample and shared feature lists, and the packaged genes keep **every** feature.
- Regexes use **substring** semantics (Python `re.search`); a list and a regex combine. Listed names absent from the data are ignored, and an empty selection is an error. Filters are ignored with `--prepare-only`.
- `--min-ct-per-unit-hexagon` counts all features, so when restricting to a small panel consider lowering `--min-ct-per-unit-train`, which counts only the selected features.

From `run_together`:

| Stage option | `run_together` flag | `--config` key | Default in `run_together` |
|---|---|---|---|
| `--exclude-feature-regex` | `--exclude-feature-regex` | `exclude_feature_regex` | predicted, mitochondrial and ribosomal genes (`Gm[0-9]`, `MT-`, `mt-`, `Rps`, `Rpl` at the start of the name); pass `''` to turn it off |
| `--include-feature-list` | `--include-feature-list` | `include_feature_list` | none |
| `--exclude-feature-list` | `--exclude-feature-list` | `exclude_feature_list` | none |
| `--include-feature-regex` | not settable from `run_together` | – | – |
| `--min-ct-per-feature-hexagon` | `--min-ct-per-feature-hexagon` | `min_ct_per_feature_hexagon` in `ficture_defaults` or a `ficture` entry | the stage default, 20 |

These are the **factor-analysis** filters. To remove a gene from the data altogether (also from the packaged molecules), use the ingest filters of `run_together` (`--ingest-exclude-feature-regex` and related flags), which act in [`sge_convert`](./sge_convert.md). See [Feature customization](./feature_customization.md) and [`run_together` inputs](./run_together_inputs.md) for how the two layers differ.

---
## Options and how `run_together` sets them

The "From `run_together`" column says how to control each option in a `run_together` run:

- a **flag** of `run_together`, and/or a **config key** in the JSON given with `--config`;
- **fixed**: `run_together` always passes the value shown, and you cannot change it;
- **not passed**: `run_together` leaves the option out, so the stage default applies, and it is **not settable from `run_together`**.

Config keys inside `ficture_defaults` apply to every FICTURE analysis; the same key inside one `ficture` entry applies to that analysis only.

### Input/Output

| Option | Meaning | Stage default | From `run_together` |
|---|---|---|---|
| `--in-list` (required) | Sample list (see [Requirements](#requirements)) | – | fixed: `<out-dir>/tsv/in_list.tsv` |
| `--out-dir` (required) | Output directory | – | fixed: `<out-dir>/fic` |
| `--out-json` | Accepted but currently unused; the manifests are always `samples/<sample>/ficture.params.json` and `ficture.multi.params.json` | – | not passed |

### Tiling / Hexagons

| Option | Meaning | Stage default | From `run_together` |
|---|---|---|---|
| `--width` (required) | Comma‑separated hexagon widths in µm, flat side to flat side (e.g. `12,18`) | – | `--width`; config `width` in a `ficture` entry (profile: `12`) |
| `--colidx-x`, `--colidx-y`, `--colidx-feature`, `--colidx-count` | 1-based X, Y, feature and count columns of the transcript TSV | 1, 2, 3, 4 | not passed (the ingested transcript always uses these columns) |
| `--tile-size` | Tile size in µm. Must be at least 20× the side length (width / √3) of the widest hexagon, including `--segment-width-10x` | 500, raised automatically for wide hexagons to that minimum rounded up to 100 (e.g. 600 for width 48) | `--tile-size`; config `tile_size`. Always passed: when unset, `run_together` chooses it from the widths by the same rule |
| `--tile-buffer` | Per-tile, per-thread line buffer (not a distance) | 1000 | `--tile-buffer`; config `tile_buffer` (passed only when set) |
| `--min-ct-per-feature-prepare` | Minimum count a feature must have **in every sample** to enter the joint hexagon file, and hence the models trained on it (`punkst multisample-prepare --min-total-count-per-sample`). `0` keeps every feature seen in any sample. With a positive value, the shared feature list `multi.features.tsv` is written by a looser rule (summed over all samples), so it can list features that the joint hexagon file leaves out | 1 | `--min-ct-per-feature-prepare`; config `min_ct_per_feature_prepare` (top level; not applied to projections) |
| `--min-ct-per-feature-hexagon` | Minimum total count, summed over all samples, for a feature to be used in training; applied through the [feature selection](#feature-filters), so hexagon files, tiled molecules and packaged genes keep every feature. Not applied with `--pretrained-model` | 20 | `--min-ct-per-feature-hexagon`; config `min_ct_per_feature_hexagon` (not passed for `--no-ficture`) |
| `--min-ct-per-unit-hexagon` | Minimum molecules per hexagon, over all features | 50 | `--min-ct-per-unit-hexagon`; config `min_ct_per_unit_hexagon`. Always passed (50; the CosMx profile uses 100) |
| `--prepare-only` | Tile and build hexagons only; write manifests with no models (`--n-factor` not required, UMAP off) | off | `--no-ficture` |
| `--segment-10x` | Also export each per-sample hexagon file as a 10x MEX directory. Works with `--prepare-only` | off | `--segment-10x`; config `"segment_10x": true` |
| `--segment-width-10x` | Comma‑separated widths (µm) to export with `--segment-10x`; extra widths are added to the hexagon step | the `--width` list | `--segment-width-10x`; config `"segment_10x": {"widths": "12,24"}` |

### Training / Projection

| Option | Meaning | Stage default | From `run_together` |
|---|---|---|---|
| `--n-factor` | Comma‑separated factor counts (e.g. `12,24`); every (width, factor count) pair is trained as model `t{width}_f{n_factor}`. Required unless `--pretrained-model` or `--prepare-only`; not allowed with `--pretrained-model` | – | `--n-factor`; config `n_factor` in a `ficture` entry (profile: `12,24,48`) |
| `--cooc-init` | Start training from molecule co-occurrence instead of a random model, for all models or for the comma-separated model ids given; see [above](#cooc-init). Not allowed with `--pretrained-model` or `--prepare-only` | off | `--cooc-init`; config `cooc_init` in `ficture_defaults` or a `ficture` entry |
| `--cooc-graph` | How `--cooc-init` pairs molecules: `delaunay`, `knn` or `pixel` | `punkst`'s default (`delaunay`) | config `cooc_graph` in `ficture_defaults` or a `ficture` entry (the Visium HD profile sets `pixel`); no flag |
| `--cooc-pixel-size` | Pixel side length in µm; required with `--cooc-graph pixel`, and only valid with it | – | config `cooc_pixel_size`, as above (the Visium HD profile sets `2`); no flag |
| `--pretrained-model` | A model TSV (feature by factor, header `Feature 0 1 ...`) to project instead of training; its factor count is read from the header | – | `--project-models <dir>` (one call per model found there), or a `ficture` entry with `"mode": "project"` and `model` |
| `--model-id` | Name of the model in place of `t{width}_f{n_factor}`; only valid for a single model | – | set for projections: the model's id (`id` of the `ficture` entry); config `model_id` in a training entry |
| `--retrain` | With `--pretrained-model`, use it as the prior and continue training instead of projecting only | off | not passed |
| `--min-ct-per-unit-train` | Minimum count per hexagon during training/projection, counted over the selected features | `punkst`'s default | `--min-ct-per-unit-train`; config `min_ct_per_unit_train` |
| `--minibatch-size` | Minibatch size | 500 | not passed |
| `--train-epoch` | Number of training epochs | 2 | not passed |
| `--seed` | Random seed | 1 | not passed |
| `--cmap-file` | Colour map TSV; its first `n_factor` colours are used | `<cartloader_dir>/assets/default_color_map.tsv` | not passed |
| `--skip-umap` | Skip the UMAPs | off | not passed (UMAPs are always built) |
| `--skip-umap-png` | Build the UMAP tables but draw no figure (`.umap.png`, `.umap.single.prob.png`); the manifests then name none | off | `run_together --skip-umap-png` |
| `--include-feature-list`, `--exclude-feature-list`, `--include-feature-regex`, `--exclude-feature-regex` | See [Feature filters](#feature-filters) | none | see the table under [Feature filters](#feature-filters) |

### Decoding / DE

| Option | Meaning | Stage default | From `run_together` |
|---|---|---|---|
| `--anchor-res` | Anchor resolution; the decode places hexagons at `width / anchor_res` steps | 6 | not passed |
| `--decode-pixel-res` | Pixel size (µm) of the decode when it is not single-molecule | 0.5 | not passed |
| `--single-molecule` | Decode each molecule instead of pixels at `--decode-pixel-res` | off | on by default; `--never-single-molecule` turns it off (`--always-single-molecule` also turns it on for the cell decode) |
| `--decode-scale` | Coordinate units per pixel of the decode PNG and of the factor raster (e.g. `2` draws one pixel per 2 µm) | 1 | config `decode_scale` in `ficture_defaults` or a `ficture` entry (the Visium HD profile sets `2`, the bin size); no flag |
| `--de-min-ct-per-feature` | Minimum count per feature for differential expression | 20 | not passed |
| `--de-max-pval` | P-value cutoff for differential expression | 1e-3 | not passed |
| `--de-min-fold` | Fold-change cutoff for differential expression | 1.5 | not passed |

### Run Options

| Option | Meaning | Stage default | From `run_together` |
|---|---|---|---|
| `--dry-run` | Write the Makefile and print the commands only | off | not passed (`run_together --dry-run` lists this command without running it) |
| `--restart` | Ignore existing outputs and rerun all steps | off | not passed |
| `--threads` | Max threads per job | 8 | `--threads`; config `resources.threads` (`run_together` default 4) |
| `--n-jobs` | Parallel Makefile jobs | 2 | `-j`/`--n-jobs`; config `resources.n_jobs` (`run_together` default 1) |
| `--max-ram-gb` | Best-effort RAM target (decimal GB) for each `punkst pixel-decode` and `cooc-init` job. Not a hard limit for `pixel-decode`; `cooc-init` stops with an error when its gene-pair matrix is estimated not to fit (up to about 4 GB for 18,000 genes and 16 GB for 36,000). `0` disables | 64 | `--max-ram-gb`; config `resources.max_ram_gb` (passed only when set) |
| `--tmp-dir` | Temporary directory. Passed to punkst `multisample-prepare`, `cooc-init` and `pixel-decode` as `--temp-dir`, and to `sort` as `-T` (unless `--sort` already sets `-T`) | `<out-dir>/tmp` | not passed, so it is `<out-dir>/fic/tmp` |
| `--makefn` | Makefile name under `--out-dir` | `run_ficture2_multi.mk` | not passed |

### Environment / Tools

| Option | Meaning | Stage default | From `run_together` |
|---|---|---|---|
| `--ficture2` | Path to the `punkst` repository | `<cartloader_dir>/submodules/punkst` | not passed |
| `--spatula` | Path to `spatula` | `<cartloader_dir>/submodules/spatula/bin/spatula` | not passed |
| `--gzip` | Path to `gzip`; `pigz` is faster | `gzip` | fixed: `pigz` |
| `--sort` | Path to `sort` | `sort` | not passed |
| `--python` | Python 3 used for `punkst`'s factor report | `python3` | not passed |
| `--R` | R binary checked unless UMAPs are skipped; the UMAP scripts run with `Rscript` from the `PATH` | `R` | not passed |

??? note "Temporary files"
    `multisample-prepare` uses `<tmp-dir>`; `lda4hex` uses `<out-dir>/<model_id>_lda4hex` (joint) and `samples/<sample>/<sample>.<model_id>_lda4hex` (projection); `pixel-decode` uses `<tmp-dir>/<sample>_<model_id>_pixel`; `cooc-init` uses `<tmp-dir>/<model_id>_cooc_<tag>`, where the tag identifies the output directory. `<tmp-dir>` is `--tmp-dir` (default `<out-dir>/tmp`; in a `run_together` run, `<out-dir>/fic/tmp`). The UMAP R scripts run with `TMPDIR` set to `<prefix>_create_umap`, `<prefix>_draw_umap` and `<prefix>_draw_umap_single`, where `<prefix>` is `<out-dir>/<model_id>` (shared) or `samples/<sample>/<sample>.<model_id>` (per sample). These directories are removed when their step finishes. If a run stops with a full disk, check the free space on the file system that holds the output directory.

---
## Output

Outputs are written under `--out-dir` (`<out-dir>/fic/` in a `run_together` run):

- Tiling and hexagons (joint):
    - `multi.union_features.tsv`: Every feature seen in any sample, with its total and per-sample counts.
    - `multi.features.tsv`: Shared feature list.
    - `multi.hex_<width>.txt` and `multi.hex_<width>.json`: Joint hexagons and metadata per width.
    - `multi.tiles.done`, `multi.tiles.params.json`, `multi.hex_<width>.done`, `multi.hex_<width>.params.json`: Done flags and their settings files (see [Reruns and done flags](#reruns-and-done-flags)).
    - `multi.selected_features.tsv` and `multi.selected_features.params.json`: With feature filters only.

- Per sample, in `samples/<sample>/`:
    - `<sample>.tiled.tsv`, `.tiled.index`, `.tiled.coord_range.tsv`, `.tiled.features.tsv`: Tiled transcripts (read by packaging).
    - `<sample>.hex_<width>.txt` and `.json`: The sample's hexagons.
    - `<sample>.hex_<width>.mex/`: 10x MEX export (`--segment-10x`).

- Joint LDA (per width × factor count), prefix `<model_id>` (default `t{width}_f{n_factor}`):
    - `.model.tsv`: Feature-by-factor weights.
    - `.results.tsv.gz`: Factor posteriors of the joint hexagons, with top factor columns.
    - `.cooc.model.tsv`, `.cooc.json`: The starting model and its run report (`--cooc-init` only).
    - `.cmap.tsv`: Factor colors.
    - `.bulk_chisq.tsv`: Per‑factor differential expression.
    - `.factor.info.tsv` and `.factor.info.html`: Factor summaries.
    - `.umap.tsv.gz`, `.umap.png`, `.umap.single.prob.png`: Shared UMAP coordinates, the UMAP coloured by top factor, and the one-panel-per-factor gallery (unless `--skip-umap`; see [UMAP](#umap)).

- Per-sample projection, prefix `samples/<sample>/<sample>.<model_id>`:
    - `.results.tsv.gz`: Factor posteriors of the sample's hexagons.
    - `.umap.tsv.gz`, `.umap.png`, `.umap.single.prob.png`: Per-sample UMAP and plots (unless `--skip-umap`).

- Per-sample decode, prefix `samples/<sample>/<sample>.<model_id>_pixel`:
    - `.bin` and `.index`: Binary pixel decode results and their index.
    - `.pseudobulk.tsv.gz`: Feature-by-factor posterior counts.
    - `.bulk_chisq.tsv`, `.factor.info.tsv`, `.factor.info.html`: Per‑decode DE and factor summaries.
    - `.png`: Image of the pixel-level factors.

- Done flags: `<model_id>.done`, `<model_id>_summary.done`, `<model_id>_each.done`, `<model_id>_pixel_each.done`, `multi_json_each.done`, and per-sample `.done` flags.

- Manifests:
    - `samples/<sample>/ficture.params.json`: Per-sample manifest of the tiled SGE, models, projections, UMAPs and decodes, read by `run_cartload2`. With `--segment-10x`, a `mex` object maps each exported width to its MEX directory.
    - `ficture.multi.params.json`: Shared manifest (see [Multi-sample manifest](#multi-sample-manifest)).

??? note "Other files you may see (not read by any later stage)"
    - `multi.persample_file_list.tsv`, `<sample>.features.tsv`: working lists of the tiling step.
    - `multi.hex_<width>.feature.stats.tsv`, `samples/<sample>/<sample>.hex_<width>.feature.stats.tsv`: per-gene hexagon statistics (total count, number of hexagons containing the gene, and related columns).
    - `samples/<sample>/<sample>.hex_<width>.count_hist.tsv`: histogram of molecules per hexagon (`count_min`, `count_max`, `n_units`).
    - `<model_id>.unsorted.feature_residuals.tsv` and `samples/<sample>/<sample>.<model_id>.unsorted.{feature_residuals,pseudobulk,unit_stats}.tsv`: extra outputs of `punkst lda4hex` (per-gene fit diagnostics, a pseudobulk, and per-hexagon total count, residual and entropy).
    - `samples/<sample>/<sample>.<model_id>_pixel.confusion.tsv` and `.denoised_pseudobulk.tsv`: extra outputs of `punkst pixel-decode`.

The formats of these files are described under [File formats](#file-formats).

### File formats

Values and gene names differ between datasets. Unless stated otherwise, the examples below are excerpts from a **small synthetic test run** made with `run_together` (one 600 µm × 600 µm sample, 454 genes named `Gene1`…, 500,000 molecules, width 12, 6 factors). They show the layout of each file, not what a real tissue looks like. The model and differential-expression examples with real gene names come from an **earlier full mouse-brain run, produced with earlier settings** (24 factors, of which only the first columns are shown).

!!! info "Real-scale numbers, for orientation"
    In that earlier full mouse-brain section, the coordinates spanned about 19,851 µm × 13,476 µm, the tiled file held 333,021,294 molecule records, and segmentation at width 18 gave 498,019 hexagons over 11,319 genes. These numbers are from an earlier run with earlier settings and only indicate the scale of a full section.

#### Tiled transcripts (`samples/<sample>/<sample>.tiled.*`)

* `<sample>.tiled.tsv`: The sample's transcripts regrouped by tile, one molecule per line, with the columns of the input transcript TSV and a `#`-prefixed header line. Extra columns kept at ingest (here the Xenium `cell_id`, `z_location`, `overlaps_nucleus` and `nucleus_distance`) are carried along.
    ```text
    #X	Y	Feature	count	cell_id	z_location	overlaps_nucleus	nucleus_distance
    11.96	32.69	Gene307	1	c00x02-1	5.00	0	1.00
    11.96	91.45	Gene43	1	UNASSIGNED	5.00	0	1.00
    ```
* `<sample>.tiled.index`: A binary index of the tiled TSV (tile size and the byte offsets of each tile), used for random access to the tiles. It is not a text file.
* `<sample>.tiled.coord_range.tsv`: The coordinate range, as key–value pairs.
    ```text
    xmin	0
    xmax	600
    ymin	0
    ymax	600
    ```
* `<sample>.tiled.features.tsv`: A headerless TSV listing each feature name and its total count in the sample. `<sample>.tiled.features.hdr.tsv` is the same list with a header line (the feature and count column names of the input).
    ```text
    Gene100	1205
    Gene101	1183
    ```

#### Hexagons (`<sample>.hex_<width>.txt` and `multi.hex_<width>.txt`)

* `<sample>.hex_<width>.txt`: A plain-text file of sparse feature counts, one hexagon per line, sorted by a random key.

    !!! info "File Format"
        This is not a regular table—the number of columns varies across lines depending on the number of features present in each hexagon.

    ```text
    000b6dd4	330.0000	488.4383	88	177	2 2	4 1	9 3	23 5	25 1	32 4	...
    ```

    * 1st column (str): Random identifier for the hexagon
    * 2nd and 3rd columns (float): Coordinates of the hexagon center
    * 4th and 5th columns (int): Number of unique features and total counts, repeated per modality (for K modalities)
    * 6th column onward (integer integer): Index–count pairs for non-zero features, using the 0-based indices of the feature dictionary

* `<sample>.hex_<width>.json`: The metadata for the hexagons.
    ```json
    {
        "coord_dim": 2,
        "count_hist_bin_size": 5,
        "dictionary": {
            "Gene100": 157,
            "Gene101": 274,
            ...
        },
        "header_info": ["random_key", "x", "y"],
        "hex_size": 6.92820323027551,
        "icol_x": 1,
        "icol_y": 2,
        "n_features": 454,
        "n_modalities": 1,
        "n_units": 2930,
        "offset_data": 3,
        "random_key": 0,
        "seed": 770705785
    }
    ```
    * `dictionary`: Feature name–index pairs
    * `header_info`: Names of the leading columns
    * `hex_size`: Hexagon side length (width / √3; 6.93 for width 12)
    * `icol_x` and `icol_y`: 0-based column indices of the X and Y coordinates
    * `n_features`: Number of features
    * `n_modalities`: Number of modalities
    * `n_units`: Number of hexagons
    * `offset_data`: Number of leading columns before the per-hexagon counts
    * `random_key`: 0-based column index of the random key

* `multi.hex_<width>.txt` and `multi.hex_<width>.json`: The joint hexagons have the same layout, except that the leading columns are the random key and the 0-based sample index instead of the coordinates (`"header_info": ["random_key", "sample"]`, `"offset_data": 2`); the JSON also lists the samples in `sample_list`.

#### LDA models (`<model_id>.*`)

* `<model_id>.model.tsv`: The learned feature-by-factor matrix (earlier mouse-brain run, first 8 of 24 factors).
    ```text
    Feature  0        1      2      3      4      5      6         7
    Neu4     481.168  0.042  0.042  0.042  0.042  0.042  1828.293  0.042
    ```
    * Rows (str): Features (e.g., gene names)
    * Columns (int): Factor IDs
    * Values (float): Weight of a feature in each factor
* `<model_id>.results.tsv.gz` (joint hexagons) and `samples/<sample>/<sample>.<model_id>.results.tsv.gz` (one sample's hexagons): The posterior factor distributions for each hexagon (small test run, 6 factors; the joint file first, then the per-sample file).
    ```text
    sample  0           1           2           3           4           5           topK  topP
    0       1.0431e-05  7.5413e-06  1.2516e-05  9.9995e-01  1.0900e-05  5.9407e-06  3     0.99995
    ```
    ```text
    x         y         0           1           2           3           4           5           topK  topP
    330.0000  488.4383  1.0431e-05  7.5412e-06  1.1777e-05  9.9995e-01  1.0900e-05  5.9407e-06  3     0.99995
    ```
    * `x` and `y` (float): Coordinates of the hexagon center. In the joint file these two columns are replaced by `sample`, the 0-based sample index.
    * Columns `0` to `{n_factor-1}` (float): Posterior probabilities for each factor `(P(factor | hexagon))`
    * `topK` (int): Index of the most probable factor
    * `topP` (float): Posterior probability of the top factor
* `<model_id>.bulk_chisq.tsv`: Per-factor differential expression (earlier mouse-brain run).
    ```text
    gene  factor  Chi2      pval      FoldChange  gene_total  log10pval
    App   0       864182.5  0.00e+00  4.41        1422353     187657.91
    ```
    * `gene` (str): Gene names.
    * `factor` (int): Factor IDs.
    * `Chi2` (float): Chi-squared test statistic comparing the expression in the target factor and the rest.
    * `pval` (float): P-value associated with the chi-squared test.
    * `FoldChange` (float): Ratio of gene expression inside versus outside the factor.
    * `gene_total` (float): Total count of the gene in the dataset.
    * `log10pval` (float): -log10(pval), useful for ranking significant genes.
* `<model_id>.factor.info.tsv` and `<model_id>.factor.info.html`: A TSV and HTML file providing the information for each factor per line (earlier mouse-brain run; gene lists shortened).
    ```text
    Factor  RGB          Weight   PostUMI   TopGene_pval                     TopGene_fc                        TopGene_weight
    0       255,101,101  0.11279  82949360  App, Snrpn, Calm3, Eef1a2, ...   Sgtb, Map3k9, Cmip, Vps51, ...    App, Calm3, Selenow, Camk2n1, ...
    ```
    * `Factor` (int): Factor IDs
    * `RGB` (str): Comma-separated RGB values
    * `Weight` (float): Proportion of the total factor signal explained by this factor
    * `PostUMI` (int): Sum of posterior UMI counts across all spatial locations for this factor
    * `TopGene_pval`, `TopGene_fc`, `TopGene_weight` (str): Top marker genes per factor ranked by significance (p-value), fold change, or weight
* `<model_id>.cmap.tsv`: The color map (the first `n_factor` rows of `--cmap-file`).
    ```text
    R    G    B    Color_hex  Name
    255  84   0    #ff5400    0
    0    255  84   #00ff54    1
    ```
    * `Name` (int): Factor IDs
    * `Color_hex` (str): Color HEX code
    * `R`, `G`, `B` (int): Red, Green, and Blue channel values (0–255)
* `<model_id>.umap.tsv.gz` (shared) and `samples/<sample>/<sample>.<model_id>.umap.tsv.gz` (per sample): UMAP coordinates of the hexagons (`UMAP1`, `UMAP2`) with their `topK` and `topP`; the leading columns are `sample` (shared) or `x`, `y` (per sample). Small test run, per sample:
    ```text
    x    y         topK  topP     UMAP1              UMAP2
    330  488.4383  3     0.99995  -0.509050827669202 -13.0537533497088
    ```
* `<model_id>.umap.png` and `<model_id>.umap.single.prob.png`: the UMAP coloured by top factor, and the gallery with one panel per factor (see [UMAP](#umap)).

#### Pixel decode (`samples/<sample>/<sample>.<model_id>_pixel.*`)

The decode ID is `{model_id}_pixel` (e.g., `t12_f24_pixel`).

* `.bin` and `.index`: Binary pixel decode results (top factors and their posterior probabilities per pixel, or per molecule with `--single-molecule`) and their index, read by `punkst draw-pixel-factors` and by packaging. They are not text files.
* `.pseudobulk.tsv.gz`: A feature-by-factor matrix of posterior counts, in the same layout as `<model_id>.model.tsv` (earlier mouse-brain run, first 8 of 24 factors).
    ```text
    Feature  0         1       2       3       4       5       6          7
    Neu4     648.5156  0.0000  0.9999  0.0000  0.0000  2.1425  1316.2651  0.0000
    ```
* `.bulk_chisq.tsv`, `.factor.info.tsv`, `.factor.info.html`: Same formats as the model's files above, computed from the decoded molecules instead of the hexagons.
* `.png`: An image of the pixel-level factors, each position coloured by its top factor with the colours of `.cmap.tsv`. Opening it is a quick way to check the run before packaging.

#### Per-sample manifest (`samples/<sample>/ficture.params.json`)

The manifest that [`run_cartload2`](./run_cartload2.md) reads. This one is from the small test run, with paths shortened to be relative to the `run_together` output directory (in a real run they are written as `run_together` passed them, usually absolute):

```json
{
    "in_sge": {
        "in_transcript": "tsv/rep1/transcripts.unsorted.tsv.gz",
        "in_tiled": "fic/samples/rep1/rep1.tiled",
        "in_feature": "fic/samples/rep1/rep1.tiled.features.hdr.tsv",
        "in_minmax": "fic/samples/rep1/rep1.tiled.coord_range.tsv"
    },
    "train_params": [
        {
            "model_type": "lda",
            "model_id": "t12_f6",
            "train_width": 12,
            "n_factor": 6,
            "cmap": "fic/t12_f6.cmap.tsv",
            "model_path": "fic/t12_f6.model.tsv",
            "shared_fit_path": "fic/t12_f6.results.tsv.gz",
            "fit_path": "fic/samples/rep1/rep1.t12_f6.results.tsv.gz",
            "de_path": "fic/t12_f6.bulk_chisq.tsv",
            "info_path": "fic/t12_f6.factor.info.tsv",
            "decode_params": [
                {
                    "decode_id": "t12_f6_pixel",
                    "fit_width": 12,
                    "anchor_res": 6,
                    "pixel_bin_prefix": "fic/samples/rep1/rep1.t12_f6_pixel",
                    "pixel_png_path": "fic/samples/rep1/rep1.t12_f6_pixel.png",
                    "pseudobulk_tsv_path": "fic/samples/rep1/rep1.t12_f6_pixel.pseudobulk.tsv.gz",
                    "de_tsv_path": "fic/samples/rep1/rep1.t12_f6_pixel.bulk_chisq.tsv",
                    "info_tsv_path": "fic/samples/rep1/rep1.t12_f6_pixel.factor.info.tsv",
                    "pixel_res": "0",
                    "decode_scale": "1"
                }
            ],
            "feature": "fic/multi.selected_features.tsv",
            "umap": {
                "shared": {
                    "tsv": "fic/t12_f6.umap.tsv.gz",
                    "png": "fic/t12_f6.umap.png",
                    "ind_png": "fic/t12_f6.umap.single.prob.png"
                },
                "sample": {
                    "tsv": "fic/samples/rep1/rep1.t12_f6.umap.tsv.gz",
                    "png": "fic/samples/rep1/rep1.t12_f6.umap.png",
                    "ind_png": "fic/samples/rep1/rep1.t12_f6.umap.single.prob.png"
                }
            }
        }
    ]
}
```

* `in_sge`: the transcript TSV, the tiled transcript prefix, the feature list with a header, and the coordinate range file.
* `train_params`: one entry per model. `shared_fit_path` is the joint hexagon posteriors and `fit_path` this sample's; `feature` is the feature file the model used (`multi.selected_features.tsv` with [feature filters](#feature-filters)); `decode_params` lists the decodes (`pixel_res` is `0` with `--single-molecule`, as here); `umap` holds the shared and per-sample UMAPs unless `--skip-umap`.
* `mex` (with `--segment-10x`): the exported MEX directory of each width.

---
## Multi-sample manifest

Alongside the per‑sample JSONs, `run_ficture2_multi` writes a top‑level **`ficture.multi.params.json`** that ties the run together. It (a) points to each per‑sample manifest by **relative path**, (b) records the **shared** components — the joint LDA models, shared UMAPs, and multi‑sample hexagon files — and (c) with `--segment-10x`, lists the per‑sample hexagon MEX directories under `mex` (sample → width → directory), so other tools (notably [`run_cartload2_multi`](./run_cartload2_multi.md)) can discover the samples and shared assets without re‑deriving paths. All paths are relative to `--out-dir`, so the directory is self‑contained. `run_together --project-models` also reads this file to find the models of an earlier run.

It is written when the Makefile is generated. Entries are merged by `model_id` into an existing manifest, so running once per model (e.g. several projections into the same `--out-dir`) accumulates all models; a `--prepare-only` run overwrites it.

```jsonc
{
  "analysis_type": "multi-sample",
  "n_samples": 2,
  "samples": {
    "s1": "samples/s1/ficture.params.json",
    "s2": "samples/s2/ficture.params.json"
  },
  "shared": {
    "multi_hexagon": { "features": "multi.features.tsv",
                       "hex":  { "12": "multi.hex_12.txt" },
                       "json": { "12": "multi.hex_12.json" } },
    "train_params": [
      { "model_type": "lda", "model_id": "t12_f24", "train_width": 12, "n_factor": 24,
        "cmap": "t12_f24.cmap.tsv", "model_path": "t12_f24.model.tsv",
        "fit_path": "t12_f24.results.tsv.gz",
        "de_path": "t12_f24.bulk_chisq.tsv", "info_path": "t12_f24.factor.info.tsv",
        "umap": { "tsv": "t12_f24.umap.tsv.gz", "png": "t12_f24.umap.png",
                  "ind_png": "t12_f24.umap.single.prob.png" } }
    ]
  },
  "mex": {                                  // only with --segment-10x
    "s1": { "12": "samples/s1/s1.hex_12.mex" },
    "s2": { "12": "samples/s2/s2.hex_12.mex" }
  }
}
```

### Cell analyses

[`run_ficture2_multi_cells`](./run_ficture2_multi_cells.md) (the cell/segmentation‑based analysis) runs on the tiles of a `run_ficture2_multi` output directory and writes the analogous **`ficture.multi.<prefix>.params.json`** for each output prefix (e.g. `ficture.multi.cartloader.params.json`). It points to each `samples/<sample>/ficture.<prefix>.params.json` and records the shared cell components — shared cluster pseudobulk/DE/info, shared heatmap, and shared UMAP/TSNE manifolds — for whichever steps ran.

!!! info "Related guides"
    - The stage explained for newcomers: [How the Pipeline Works](../vignettes/concepts.md).
    - Which output to open first and how to read a factor table: [Understanding Your Results](../vignettes/results.md).
    - Adding a model, changing widths or factor counts, projecting a reference model: [Customizing a Run](../vignettes/customize.md).
    - Out-of-memory or disk-full failures: [Troubleshooting](../faq/troubleshooting.md).

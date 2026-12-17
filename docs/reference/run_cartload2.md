# Spatial Asset Packaging

!!! tip "Run by `run_together`"
    [`run_together`](./run_together.md) calls `run_cartload2` (single sample) or [`run_cartload2_multi`](./run_cartload2_multi.md) (joint runs, which calls `run_cartload2` once per sample) in its `cartload` stage. The packaged files of a single-sample run go to `<out-dir>/cartl/<name>-<id>/`, where `<name>` is the last part of `--out-dir` and `<id>` is `--id` (default `rep1`). See [How `run_together` runs this stage](#how-run_together-runs-this-stage).

## Overview

`run_cartload2` packages SGE data and spatial factor output from [FICTURE analysis](./run_ficture2_multi.md) into standardized, spatially indexed, and storage‑efficient [PMTiles](https://github.com/protomaps/PMTiles), a web‑native tiling format, and writes a `catalog.yaml` describing every layer. These outputs are optimized for interactive web visualization (e.g., in CartoScope) and data sharing.

In plain terms, packaging turns the analysis results into **layers** that a web viewer can stream piece by piece:

- **molecule layers** (point PMTiles): every molecule, plus the same molecules split into gene bins, so that one gene can be read without reading every molecule;
- **SGE raster** (the overview image): an image of molecule density, light and dark versions;
- **hexagon factor layers**: the FICTURE hexagons with their factor probabilities;
- **factor raster layers**: the pixel-decode images;
- **cell layers** (cell points and cell boundaries) and **UMAP layers** from the cell analyses;
- a **`catalog.yaml`** that lists all of the above.

Images (DAPI, H&E and others) and the platform's own square-bin and cell layers are added to the same directory and catalog by later steps of the `images` stage ([`import_image`](./import_image.md), [`import_square`](./import_square.md), [`import_cell`](./import_cell.md)).

---
## Requirements

- A completed FICTURE run (`--fic-dir`): one sample directory (`samples/<id>/`) of [`run_ficture2_multi`](./run_ficture2_multi.md) with its `ficture.params.json`. Its `in_sge` block supplies the tiled transcript (`<in_tiled>.tsv` + `<in_tiled>.index`), feature, and minmax files.
- (Optional) Cell-analysis parameter JSONs from [`run_ficture2_multi_cells`](./run_ficture2_multi_cells.md) (`--in-cell-params`).
- Tools (defaults point to the bundled submodules):
    - always: `spatula`, `tippecanoe`, and punkst (`--ficture2`; `<ficture2>/bin/punkst` must exist even without FICTURE results);
    - unless `--skip-raster`: `pmtiles`;
    - with `--use-image-png2pmtiles`: `gdal_translate`, `gdaladdo`;
    - with `--pmtiles-pmpoint`: `pmpoint`. With `--pmtiles-ficture2`, the molecule, hexagon, and cell-boundary layers are built by punkst alone (no `pmpoint`; `spatula` only for the SGE basemap); `tippecanoe` is still used for the cell-centroid and UMAP layers.

---
## Actions

!!! warning "Action Specifications"
    All applicable steps run by default; which ones apply depends on the [inputs](#inputoutput-parameters) you provide.

### SGE Packaging
Rasterizes the tiled transcripts into light and dark mono PMTiles (`sge-mono-light.pmtiles`, `sge-mono-dark.pmtiles`), unless `--skip-raster`.

### FICTURE Integration (`--fic-dir`)
For each trained model in `ficture.params.json`:

- Converts the hexagon-level factor results (`<model_id>.results.tsv.gz`) into a vector PMTiles layer (`<model-id>.pmtiles`).
- Copies the model matrix, color table, DE, and factor info under renamed files (see [Output](#output)).
- Converts UMAP embeddings into PMTiles (unless `--skip-umap`).
- Converts each decoded pixel image into a raster PMTiles layer (`<decode-id>-pixel-raster.pmtiles`), unless `--skip-raster`.
- Annotates every molecule with the decoded factors of its pixel (`punkst tile-op`), then splits the joined molecules into gene-bin point PMTiles.

Without decoded factors (e.g., a `run_ficture2_multi --prepare-only` manifest), the tiled transcripts are converted to point PMTiles directly.

### Cell Analysis Integration (`--in-cell-params`)
For each cell analysis: builds cell-centroid and boundary PMTiles, copies its DE, info, pseudobulk, and heatmap files, converts its pixel image into a raster layer, and joins its decoded pixels into the molecule layers.

In both cell layers `topK` is the cluster **assigned** to the cell. With `--cell-fit`, for an analysis that was run with [`run_ficture2_multi_cells --cell-fit`](./run_ficture2_multi_cells.md#cell-fit) (manifest keys `cell_fit_xy_path` and `cell_fit_path`), the layers also carry the cell's fit against the cluster pseudobulk:

* `maxK`, `maxP` (cell centroids and boundaries): the **fitted** cluster, in the id space of `topK`, and its weight.
* one property per cluster, named by the cluster id (cell centroids only): the cell's weight on that cluster, stored like the per-factor probabilities of the hexagon layers and left out when below `--hex-thres-prob`.

A cell without a fit has none of these properties. `maxP` and the weights are mixture shares, not confidences; see [In the packaged cell layers](./run_ficture2_multi_cells.md#in-the-packaged-cell-layers). Without `--cell-fit` the manifest keys are ignored and the layers are built as before. With it, the fit files must exist before packaging (an analysis whose manifest names no fit is packaged without, with a warning); when they are added to a directory that is already packaged, running the same command with `--cell-fit` rebuilds `<cell-id>-cells.pmtiles` and `<cell-id>-boundaries.pmtiles` only, and `catalog.yaml` is left as it is. The tile metadata lists only the weight properties that occur in the sample, so take the set of clusters from the catalog's factor files, not from the tiles.

### Catalog and Metadata
Writes `ficture_assets.json` and `catalog.yaml`. An existing `catalog.yaml` in `--out-dir` is updated in place (assets added or replaced) rather than overwritten.

---
## How `run_together` runs this stage

### What `run_together` passes

| Stage option | Value in a `run_together` run | How to change it from `run_together` |
|---|---|---|
| `--fic-dir` | `<out-dir>/fic/samples/<sample>` | fixed |
| `--out-dir` | `<out-dir>/cartl/<name>-<id>`, or `<out-dir>/cartl/<id>` when `<name>` (the out-dir basename) is the id | follows `--out-dir` and `--id` |
| `--id` | `<name>-<id>`, e.g. `my_xenium-rep1` | `--out-dir` (its last part) and `--id` |
| `--in-cell-params` | the `ficture.<analysis>.params.json` of every cell analysis that ran | follows the cell analyses |
| `--bin-count` | `500` (every platform profile) | `--bin-count`; config `cartload.bin_count` |
| `--pmtiles-pmpoint` / `--pmtiles-tippecanoe` / `--pmtiles-ficture2` | `--pmtiles-pmpoint` | the same `run_together` flags; config `cartload.pmtiles` (`pmpoint`, `tippecanoe`, `ficture2`) |
| `--tile-format` | `MVT` (not passed) | `--tile-format`; config `cartload.tile_format` |
| `--bin-pmtiles-from-joined` | off | `--bin-pmtiles-from-joined`; config `cartload.bin_pmtiles_from_joined` |
| `--max-point-tile-bytes`, `--max-point-feature-counts` | stage defaults | the same `run_together` flags; config `cartload.max_point_tile_bytes`, `cartload.max_point_feature_counts` |
| `--point-max-zoom` | stage default (`18`) | `--point-max-zoom`; config `cartload.point_max_zoom` (ficture2 backend only) |
| `--sge-scale` | `1`; `2` on Visium HD (profile) | config `cartload.sge_scale` |
| `--cell-fit` | off | `run_together --cell-fit` |
| `--max-ram-gb` | passed only when set | `--max-ram-gb`; config `resources.max_ram_gb` |
| `--threads`, `--n-jobs` | `run_together` `--threads` and `-j` | `--threads`, `-j`; config `resources` |
| `--colname-count` | `count` | fixed |
| `--gzip` | `pigz` | fixed |
| `--title`, `--desc` | not passed: the catalog title is the dataset id | **not settable from `run_together`** |
| every other option | stage default | **not settable from `run_together`** (the `cartload` config block has no `extra_flags`) |

### Example: packaging settings in a Visium HD run

```bash
cartloader run_together \
    --platform 10x_visium_hd \
    --in-dir /path/to/spaceranger_output \
    --out-dir /path/to/out/brain_vhd \
    --id section1 \
    --bin-count 200 \
    --pmtiles-ficture2
```

| Flag | What it does |
|---|---|
| `--platform 10x_visium_hd` | Uses the Visium HD profile, which also sets `--sge-scale 2` (one raster pixel per 2 µm bin) for this stage. |
| `--in-dir` | The Space Ranger output directory of the sample. |
| `--out-dir`, `--id section1` | The package is written to `/path/to/out/brain_vhd/cartl/brain_vhd-section1/`, and its catalog id is `brain_vhd-section1`. |
| `--bin-count 200` | Splits the genes into 200 molecule files instead of 500. Fewer bins means fewer files (useful for archives with a file-count limit); more bins means smaller files for each gene lookup. |
| `--pmtiles-ficture2` | Builds the molecule, hexagon and cell-boundary layers with punkst instead of pmpoint and tippecanoe (see [Layers built with `--pmtiles-ficture2`](#layers-built-with-pmtiles-ficture2)). |

The command that `run_together` writes for a default single-sample Xenium run with `--out-dir out` (shown for reference; you do not run it yourself):

```bash
cartloader run_cartload2 --fic-dir out/fic/samples/rep1 --out-dir out/cartl/out-rep1 \
    --id out-rep1 --n-jobs 1 --threads 4 --colname-count count --gzip pigz \
    --in-cell-params out/fic/samples/rep1/ficture.cartloader.params.json \
                     out/fic/samples/rep1/ficture.xeniumranger.params.json \
    --pmtiles-pmpoint --bin-count 500
```

---
## Parameters

Below are the core parameters. See more details in the collapsible "Auxiliary Parameters" section. An option marked *(run_together: ...)* is set by `run_together` as described; every option without that mark is **not settable from `run_together`** and keeps the default shown.

### Input/Output Parameters
The SGE is read from `--fic-dir`.

* `--out-dir` (str, required): Output directory for PMTiles, assets JSON, and catalog YAML. *(run_together: `<out-dir>/cartl/<name>-<id>`, or `<out-dir>/cartl/<id>` when the out-dir basename `<name>` is the id)*
* `--fic-dir` (str, required): FICTURE sample directory (`fic/samples/<id>/` of `run_ficture2_multi`); must include the `--in-fic-params` JSON/YAML. *(run_together: `<out-dir>/fic/samples/<sample>`)*
* `--in-cell-params` (list of str): Cell-analysis parameter JSON/YAML files from `run_ficture2_multi_cells` (each must contain a `cell_params` block). *(run_together: one per cell analysis that ran)*

### Dataset ID and Descriptions

* `--id` (str, required): Dataset identifier (no whitespace; use `-`). *(run_together: `<name>-<id>`, from `--out-dir` and `--id`)*
* `--title` (str): Title for the catalog (default: `--id`). Not settable from `run_together`, so the title of a `run_together` catalog is its id.
* `--desc` (str): Short description for the catalog. Not settable from `run_together`.

??? note "Auxiliary Parameters"
    Recommend to use the default values; override only if needed.

    **Input/Output Names**:

    * `--in-fic-params` (str): FICTURE parameter JSON/YAML under `--fic-dir` (default: `ficture.params.json`).
    * `--out-fic-assets` (str): Output FICTURE assets JSON/YAML under `--out-dir` (default: `ficture_assets.json`).
    * `--out-catalog` (str): Output catalog YAML under `--out-dir` (default: `catalog.yaml`).
    * `--out-molecules-id` (str): Base name of the molecule PMTiles files (default: `genes`).
    * `--max-ram-gb` (float): Best-effort RAM target in decimal GB, passed as `--max-ram-gb` to every punkst `tile-op` command and, with `--pmtiles-ficture2`, to every point `build-pyramid` command. It is not a hard limit and applies per job; up to `--n-jobs` pyramid jobs run at once. Unset or `0` leaves them without a target. `build-pyramid` accepts the option from punkst commit `77c32db` (2026-12-01); with an older binary the pyramid step prints a warning and runs without the target. *(run_together: `--max-ram-gb`, config `resources.max_ram_gb`)*
    * `--tmp-dir` (str): Temporary directory (default: `<out-dir>/tmp`). It is also passed to punkst `tile-op` as `--temp-dir`. `tile-op` spills roughly as much as the PMTiles it writes, so this needs room on large inputs. In a `run_together` run this is `<out-dir>/cartl/<name>-<id>/tmp`.
    * `--keep-intermediate-files` (flag): Keep intermediate files.

    **Molecule (Point) PMTiles**:

    * `--colname-feature` (str): Feature column name (default: `gene`).
    * `--colname-count` (str): Count column name (default: `count`). *(run_together: fixed, `count`)*
    * `--rename-x` / `--rename-y` (str): Column renaming rules for tippecanoe (default: `x:lon` / `y:lat`).
    * `--bin-count` (int): Number of gene bins for the point PMTiles (default: `50`). *(run_together: `--bin-count`, config `cartload.bin_count`; every profile uses `500`)*
    * `--max-point-tile-bytes` (int): Maximum tile size in bytes for point layers (default: `3000000`). *(run_together: `--max-point-tile-bytes`, config `cartload.max_point_tile_bytes`)*
    * `--max-point-feature-counts` (int): Maximum features per tile for point layers (default: `300000`). *(run_together: `--max-point-feature-counts`, config `cartload.max_point_feature_counts`)*
    * `--bin-pmtiles-from-joined` (flag): Legacy. Build the gene-bin point layers from the factor-joined molecules, so they also carry every factor/probability column. By default `genes_bin*.pmtiles` are built from the tiled transcripts (`<sample>.tiled.tsv`) and carry only its columns: X, Y, feature, count, and any extra transcript columns kept by `sge_convert` (e.g., `cell_id`); the factor columns are in `genes_all.pmtiles`. No effect without decoded factors. Works with every backend. *(run_together: `--bin-pmtiles-from-joined`, config `cartload.bin_pmtiles_from_joined`)*
    * `--preserve-point-density-thres` (int): Tippecanoe point-density preservation threshold (default: `1024`).
    * `--replace-features` (str): Shared feature list (e.g., `multi.features.tsv`); a header-normalized copy (`multi.features.rehdr.tsv`) is used for gene-to-bin assignment so batches sharing the list bin genes identically.
    * `--in-bin-json` (str): Precomputed gene→bin assignment JSON (a `_bin_counts.json`); reused instead of deriving bins, with counts refreshed from this sample. Takes precedence over `--replace-features`. Supplied automatically by `run_cartload2_multi`.
    * `--pmtiles-pmpoint` (flag): Build point PMTiles with `pmpoint` instead of tippecanoe. *(run_together: the default; config `cartload.pmtiles` = `pmpoint`)*
    * `--pmtiles-tippecanoe` (flag): Build point PMTiles with tippecanoe (the default when neither `--pmtiles-pmpoint` nor `--pmtiles-ficture2` is given). *(run_together: `--pmtiles-tippecanoe`, config `cartload.pmtiles` = `tippecanoe`)*
    * `--tile-format` (str): Tile format of the molecule PMTiles, `MVT` or `MLT`, with `--pmtiles-pmpoint` or `--pmtiles-ficture2` (default: `MVT`). tippecanoe writes MVT only. `--tile-format-pmpoint` is a deprecated alias. *(run_together: `--tile-format`, config `cartload.tile_format`)*
    * `--pmpoint-compression-scale` (float): Extra pmpoint compression scale (default: `10.0`).
    * `--pmtiles-ficture2` (flag): Build the molecule layers with punkst alone (`tile-op` for the full-zoom archives, `build-pyramid` for the lower zooms) instead of `run_tsv2pmtiles`, and the hexagon and cell-boundary layers with `punkst poly2pmtiles` / `poly2pmtiles-generic` + `build-pyramid` instead of tippecanoe. Requires a positive `--bin-count`. Works without decoded factors too (e.g. a `--no-ficture` run; no `genes_all.pmtiles` then). With `--in-bin-json`, the shared gene→bin assignment is passed to punkst (`--gene-bin-info`). See [Layers built with `--pmtiles-ficture2`](#layers-built-with-pmtiles-ficture2) for how the output differs. *(run_together: `--pmtiles-ficture2`, config `cartload.pmtiles` = `ficture2`)*
    * `--point-min-zoom` / `--point-max-zoom` (int): Zoom range of the molecule layers with `--pmtiles-ficture2` (default: `10` / `18`). Every molecule is kept at the maximum zoom; the levels below it are thinned to the point tile limits. *(run_together: `--point-max-zoom`, config `cartload.point_max_zoom`)*
    * `--polygon-min-zoom` / `--polygon-max-zoom` (int): Zoom range of the hexagon and cell-boundary layers with `--pmtiles-ficture2` (default: `10` / `18`).

    **Polygon PMTiles (hexagons, cells, boundaries)**:

    * `--max-polygon-tile-bytes` (int): Maximum tile size in bytes (default: `50000000`).
    * `--max-polygon-feature-counts` (int): Maximum features per tile (default: `5000000`).
    * `--hex-thres-prob` (float): Minimum per-factor probability stored in hexagon PMTiles, and with `--cell-fit` minimum per-cluster weight stored in the cell-centroid PMTiles (default: `0.0001`).
    * `--cell-fit` (flag): Package the cell fit of the cell analyses that have one: `maxK`, `maxP` and per-cluster weights in the cell-centroid PMTiles, `maxK` and `maxP` in the boundary PMTiles (see [Cell Analysis Integration](#cell-analysis-integration-in-cell-params)). Off by default. *(run_together: `--cell-fit`)*

    **Raster PMTiles**:

    * `--skip-raster` (flag): Skip SGE and factor raster layers (no `pmtiles` binary required).
    * `--sge-scale` (int): Units per pixel for rasterized images (default: `1`). *(run_together: config `cartload.sge_scale`; the Visium HD profile sets `2`)*
    * `--raster-min-zoom` / `--raster-max-zoom` (int): Zoom range for decoded-factor raster layers (default: `6` / `18`).
    * `--use-image-png2pmtiles` (flag): Use the GDAL-based `image_png2pmtiles` path instead of `punkst image2pmtiles`.

    **UMAP**:

    * `--skip-umap` (flag): Skip UMAP PMTiles and copied UMAP files even if UMAP inputs exist.
    * `--skip-umap-png` (flag): Package the UMAP PMTiles and tables but no UMAP figure (`.umap.png`, `.umap.single.prob.png`); the catalog `umap` entries then have no `png` or `ind_png` key. A figure the analysis did not make (its own `--skip-umap-png`) is left out either way.
    * `--umap-colname-factor` (str): Dominant-factor column in the UMAP TSV (default: `topK`).
    * `--umap-colname-x` / `--umap-colname-y` (str): UMAP coordinate columns (default: `UMAP1` / `UMAP2`).
    * `--umap-min-zoom` / `--umap-max-zoom` (int): UMAP PMTiles zoom range (default: `0` / `18`).
    * `--reuse-shared-umap-dir` (str): Directory with prebuilt shared `<factor>-umap.pmtiles` to copy instead of re-running tippecanoe (set by `run_cartload2_multi`).

    **Environment Parameters** (defaults are submodule paths unless noted):

    * `--spatula` (str): `spatula` binary (default: `<cartloader_dir>/submodules/spatula/bin/spatula`).
    * `--tippecanoe` (str): `tippecanoe` binary (default: `<cartloader_dir>/submodules/tippecanoe/tippecanoe`).
    * `--pmtiles` (str): go-pmtiles binary (default: `<cartloader_dir>/submodules/pmtiles/pmtiles`).
    * `--ficture2` (str): punkst repository (default: `<cartloader_dir>/submodules/punkst`).
    * `--pmpoint` (str): `pmpoint` binary (default: `<cartloader_dir>/submodules/pmpoint/bin/pmpoint`).
    * `--gdal_translate` / `--gdaladdo` (str): GDAL binaries on `PATH` (default: `gdal_translate` / `gdaladdo`).
    * `--gzip` (str): gzip-compatible binary on `PATH`, e.g., `pigz` (default: `gzip`). *(run_together: fixed, `pigz`)*

    **Run Parameters**:

    * `--dry-run` (flag): Write the Makefile and print the commands without executing them.
    * `--restart` (flag): Ignore existing outputs and rerun all steps.
    * `--makefn` (str): Makefile name under `--out-dir` (default: `run_cartload2.mk`).
    * `--n-jobs` (int): Number of parallel jobs (default: `1`). *(run_together: `-j`, config `resources.n_jobs`)*
    * `--threads` (int): Max threads per job (default: `4`). *(run_together: `--threads`, config `resources.threads`)*
    * `--log` (flag): Write a log to `<out-dir>_cartload<log-suffix>` (next to `--out-dir`).
    * `--log-suffix` (str): Log filename suffix (default: `.log`).

---
## Output

All files are written under `--out-dir`. FICTURE ids are hyphenated in file names (e.g., model `t12_f24` → `t12-f24`, decode `t12_f24_pixel` → `t12-f24-pixel`).

### Rasterized Transcript-level SGE
* `sge-mono-dark.pmtiles`, `sge-mono-light.pmtiles`: Rasterized SGE for dark and light backgrounds.

### Spatial Factor Layers (per model)
* `<model-id>.pmtiles`: Hexagon-level factor probabilities (vector tiles).
* `<model-id>-model.tsv`, `<model-id>-rgb.tsv`, `<model-id>-bulk-de.tsv`, `<model-id>-info.tsv`: Copied model matrix, color table, DE, and factor info (`<model-id>-factor-map.tsv` when present).
* `<model-id>-umap.pmtiles`, `<model-id>-umap.tsv.gz`, `<model-id>.umap.png`, `<model-id>.umap.single.prob.png`: UMAP layer and copies (multi-sample models also get `<model-id>-shared-umap.*` and `<model-id>-shared.umap*.png`).

### Decoded Factor Layers (per decode)
* `<decode-id>-pixel-raster.pmtiles`: Rasterized pixel-level factor map.
* `<decode-id>-bulk-de.tsv`, `<decode-id>-pseudobulk.tsv.gz`, `<decode-id>-info.tsv`: Copied decode DE, pseudobulk, and factor info.

### Cell Analysis Layers (with `--in-cell-params`)
* `<cell-id>-cells.pmtiles`, `<cell-id>-boundaries.pmtiles`, `<cell-id>-pixel-raster.pmtiles`: Cell centroids, boundaries, and pixel raster. `topK` is the assigned cluster; with `--cell-fit`, `maxK`/`maxP` (both layers) and per-cluster weights (centroids) are added (see [Cell Analysis Integration](#cell-analysis-integration-in-cell-params)).
* `<cell-id>-rgb.tsv`, `<cell-id>-bulk-de.tsv`, `<cell-id>-info.tsv`, `<cell-id>-pseudobulk.tsv.gz`, `<cell-id>-heatmap.pdf`, `<cell-id>-heatmap.tsv` (plus `-shared-*` copies for multi-sample analyses) and UMAP files as above.

### Molecule PMTiles
* `transcripts_pixel_joined.tsv`: Molecules annotated with decoded factors (uncompressed; kept after the run).
* `genes_bin*.pmtiles`, `genes_all.pmtiles`: Gene-bin point layers and the all-gene layer (`genes_all.pmtiles` only when factors are joined). The gene-bin layers are built from the tiled transcripts and carry its columns (X, Y, feature, count, and extra transcript columns such as `cell_id`); the joined factor columns are stored in `genes_all.pmtiles` alone (see `--bin-pmtiles-from-joined`). Because the gene-bin layers do not depend on the join, they are built while the join runs.
* `genes_index.tsv`, `genes_pmtiles_index.tsv`, `genes_bin_counts.json`: Bin index, PMTiles index, and per-bin gene counts (prefix set by `--out-molecules-id`).
* `genes.bins_pmtiles_index.tsv`, `genes.bins.done`: PMTiles index and flag of the gene-bin layers alone, merged into `genes_pmtiles_index.tsv` once `genes_all.pmtiles` is built (pmpoint and tippecanoe, with decoded factors, without `--bin-pmtiles-from-joined`).

### Layers built with `--pmtiles-ficture2`

File names and the catalog are the same as with the other backends; the contents differ in these ways:

* **Molecules**: the layer is named after the file (`genes_all`, `genes_bin<N>`, not `..._molecules`) and the count attribute is `ct` (not `count`); the feature attribute is `gene`. Gene bins are assigned by punkst in `fixed` mode: exactly `--bin-count` bins of about equal molecule totals, the same assignment as the other backends. `genes_index.tsv` is not written.
* **Gene-bin layers** are produced by a `tile-op` pass over the tiled transcripts against a one-row dummy factor source (punkst writes point PMTiles only while annotating), which is how they carry the transcript columns but no factor columns; their metadata still declares unused `K1`/`P1` fields. `genes_all.pmtiles` comes from a second pass that annotates with the decoded factors; that pass also writes factor-annotated gene-bin archives (punkst would otherwise drop the molecules of genes outside the FICTURE model), which go to the temporary directory and are deleted.
* **Hexagons**: `hex_q` / `hex_r` (grid indices) replace the `lon` / `lat` centre attributes, and feature ids are 64-bit grid ids.
* **Cell boundaries**: a cell without a cluster has no `topK` (instead of the string `NA`). With `--cell-fit`, `maxK` is a string like `topK` in both backends and `maxP` a number (a 32-bit float here; with tippecanoe the value of the fit table, which has 5 significant digits, except that a weight of exactly 1 is stored as the integer 1).
* **Lower zoom levels** keep more features than tippecanoe or pmpoint (punkst only thins a tile that exceeds the tile limits), so files are somewhat larger; the full-zoom level holds every feature in all backends.

### Summary Files
* `ficture_assets.json`: FICTURE assets per trained model and cell analysis (the same entries as `assets.factors` of the catalog).
* `catalog.yaml`: Catalog of all layers for CartoScope (see [The catalog of one sample](#the-catalog-of-one-sample)).
* `run_cartload2.mk` and `*.done` done flags (e.g., `<model-id>.done`, `<decode-id>.done`, `ficture.done`, `sge-mono.done`).

### The catalog of one sample

`catalog.yaml` is the table of contents of the package: it names every layer and its files. All paths in it are file names relative to the directory that holds the catalog, so the directory can be moved or uploaded as a whole.

Below is the catalog of a **small synthetic test run** made with `run_together` on mock Xenium data (one sample, `--out-dir .../out`, default `--id rep1`, a single 6-factor model `t12_f6` and the two Xenium cell analyses). The long list of gene-bin files is shortened. A real run with the default settings has three models (`t12-f12`, `t12-f24`, `t12-f48`), each with its own entry under `factors`.

```yaml
id: out-rep1
title: out-rep1
assets:
  sge:
    all: genes_all.pmtiles
    bins:
    - genes_bin1.pmtiles
    - genes_bin2.pmtiles
    # ... one line per gene bin (up to --bin-count)
    counts: genes_bin_counts.json
  overview: sge-mono-dark.pmtiles
  factors:
  - id: t12-f6
    name: t12-f6
    model_id: t12-f6
    decode_id: t12-f6-pixel
    de: t12-f6-bulk-de.tsv
    info: t12-f6-info.tsv
    model: t12-f6-model.tsv
    post: t12-f6-pixel-pseudobulk.tsv.gz
    rgb: t12-f6-rgb.tsv
    pmtiles:
      hex: t12-f6.pmtiles
      raster: t12-f6-pixel-pixel-raster.pmtiles
    umap:
      tsv: t12-f6-umap.tsv.gz
      pmtiles: t12-f6-umap.pmtiles
      png: t12-f6.umap.png
      ind_png: t12-f6.umap.single.prob.png
  - id: cartloader
    name: cartloader
    model_id: cartloader
    decode_id: cartloader
    cells_id: cartloader
    de: cartloader-bulk-de.tsv
    info: cartloader-info.tsv
    post: cartloader-pseudobulk.tsv.gz
    rgb: cartloader-rgb.tsv
    heatmap_pdf: cartloader-heatmap.pdf
    heatmap_tsv: cartloader-heatmap.tsv
    pmtiles:
      cells: cartloader-cells.pmtiles
      boundaries: cartloader-boundaries.pmtiles
      raster: cartloader-pixel-raster.pmtiles
    umap:
      tsv: cartloader-umap.tsv.gz
      pmtiles: cartloader-umap.pmtiles
      png: cartloader.umap.png
  - id: xeniumranger
    # ... same keys as cartloader
  basemap:
    sge:
      default: dark
      dark: sge-mono-dark.pmtiles
      light: sge-mono-light.pmtiles
```

What each part means:

| Key | Meaning |
|---|---|
| `id` | The dataset id, from `--id` (in `run_together`: `<name>-<id>`, here `out-rep1`). |
| `title` | The display title, from `--title`; equal to the id in a `run_together` run, since `run_together` cannot set it. |
| `assets.sge.all` | The molecule layer with every gene (and, after a pixel decode, each molecule's factors). |
| `assets.sge.bins` | The gene-bin molecule layers, one file per bin; each gene is stored in exactly one bin. |
| `assets.sge.counts` | `genes_bin_counts.json`: each gene's molecule count and the bin it is stored in. |
| `assets.overview` | The overview image: the dark SGE raster. |
| `assets.factors` | One entry per FICTURE model and per cell analysis (and, on Visium HD, per imported square-bin and Space Ranger cell layer). |
| `id`, `name` (in a factor) | The layer's id and display name. FICTURE ids are hyphenated (`t12-f6` for model `t12_f6`). `name` can be changed by `run_together` for cell analyses that declare one; `alias` and `alias_ai` keys appear when factor labels are supplied or made by AI annotation. |
| `model_id`, `decode_id` | The model and the decode the layer comes from (`t12-f6-pixel` is the pixel decode of `t12-f6`). For a cell analysis both are the analysis id, and `cells_id` marks it as a cell layer. |
| `de`, `info`, `model`, `post`, `rgb` | Files with the differential expression, the factor report, the model weights, the decode pseudobulk and the colours (formats as in [`run_ficture2_multi`](./run_ficture2_multi.md#file-formats)). |
| `heatmap_pdf`, `heatmap_tsv` | The factor-by-cluster heat map of a cell analysis and its row-normalized table. |
| `pmtiles.hex` | The hexagon layer: one polygon per hexagon with its factor probabilities. |
| `pmtiles.raster` | The factor (or cluster) raster from the pixel decode. |
| `pmtiles.cells`, `pmtiles.boundaries` | Cell points and cell boundary polygons, each with the cell's cluster (`topK`). |
| `umap` | The UMAP as a table, a PMTiles layer and PNG plots (`ind_png` is the one-panel-per-factor gallery). |
| `basemap` | Background layers: the SGE raster in dark and light versions. Images added by the `images` stage appear here as one more line each, `<image id>: <image id>.pmtiles` (for example `dapi: dapi.pmtiles` for the Xenium DAPI image, or `hne: hne.pmtiles` for a Visium HD H&E image). |

A joint (multi-sample) run writes one such catalog per sample plus a `multi-catalog.yaml` that ties them together; see [`run_cartload2_multi`](./run_cartload2_multi.md).

!!! info "Related guides"
    - What packaging is: [How the Pipeline Works](../vignettes/concepts.md).
    - The packaged directory file by file: [Understanding Your Results](../vignettes/results.md).
    - Rebuilding the package or changing the gene-bin count: [Customizing a Run](../vignettes/customize.md).
    - Sharing the package: [Share and Publish](../vignettes/publish.md).
    - Adding image layers: [Background Images](../vignettes/images.md).

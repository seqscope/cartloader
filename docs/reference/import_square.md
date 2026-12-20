# Square Analysis Import

!!! tip "Run by `run_together`"
    [`run_together`](./run_together.md) calls `import_visiumhd_square` in its `images` stage for the Visium HD square-bin analyses (8 µm and 16 µm) found under each sample's Space Ranger output. See [How `run_together` runs this command](#how-run_together-runs-this-command).

## Overview

`import_visiumhd_square` packages one bin size of Space Ranger square-bin analysis outputs (positions, clusters, DE, and UMAP) into a square-polygon PMTiles layer and a square assets JSON, and can append the layer to an existing `catalog.yaml` (`--update-catalog`).

Visium HD measures expression in a grid of 2 µm squares. Space Ranger also sums them into larger squares (8 µm and 16 µm) and clusters those. This command adds such a clustered grid to the package as one layer, so that you can compare the Space Ranger clusters with the FICTURE factors and the cell layers.

---
## How `run_together` runs this command

With `--platform 10x_visium_hd`, the profile lists two square-bin layers. For each sample, `run_together` imports each one whose directory exists under `--in-dir`:

| Directory under `--in-dir` | Layer id | Command options |
|---|---|---|
| `binned_outputs/square_008um` | `spaceranger-sq008` | `--in-dir <in-dir>/binned_outputs/square_008um --outprefix <package dir>/spaceranger-sq008 --bin-size 8 --update-catalog` |
| `binned_outputs/square_016um` | `spaceranger-sq016` | `--in-dir <in-dir>/binned_outputs/square_016um --outprefix <package dir>/spaceranger-sq016 --bin-size 16 --update-catalog` |

`<package dir>` is the sample's directory under `<out-dir>/cartl/`. A missing directory is skipped with a note. Other bin sizes can be listed in the `squares` block of a `--config` file (entries with `subdir`, `bin_size` and `suffix`, the layer id); the list replaces the profile's.

Every other option keeps its default and is **not settable from `run_together`**. The files inside each directory must follow the standard Space Ranger layout listed under [Requirements](#requirements): if the directory exists but a required file is missing, the command stops with an error and the `images` stage fails.

---
## Requirements

- Space Ranger square-bin outputs for one bin size (8 or 16 µm are typical), all **required**:
    - Positions Parquet (`spatial/tissue_positions.parquet`)
    - Cluster CSV (`analysis/clustering/gene_expression_graphclust/clusters.csv`)
    - UMAP projection CSV (`analysis/umap/gene_expression_2_components/projection.csv`)
    - Bin-feature MEX (`filtered_feature_bc_matrix/`) to regenerate pseudobulk and DE (default), or the DE CSV (`analysis/diffexp/gene_expression_graphclust/differential_expression.csv`) with `--skip-mex-diffexp`
    - Scale factors JSON (`spatial/scalefactors_json.json`), unless you pass `--scale-json ""` and `--units-per-um`
- Tools (defaults point to the bundled submodules): `tippecanoe`, `spatula`, punkst (`--ficture2`, for the factor report of regenerated DE); `pigz` (or `parquet-tools` with `--use-parquet-tools`); `Rscript` on `PATH` for UMAP plots.

---
## Actions

Converts one bin size into PMTiles (each bin drawn as a `--bin-size` µm square centered on its position), regenerates the cluster pseudobulk and DE from the bin MEX (default), converts the UMAP projection, writes `<outprefix>_assets.json`, and, with `--update-catalog`, appends the layer to an existing `catalog.yaml`.

- `--skip-mex-diffexp`: read DE from the DE CSV instead of regenerating it.
- `--skip-mex-pseudobulk`: skip the pseudobulk; must be combined with `--skip-mex-diffexp` (then no MEX is needed).

---
## Example Usage

```bash
cartloader import_visiumhd_square \
  --in-dir /path/to/space_ranger_output/binned_outputs/square_008um \
  --bin-size 8 \
  --outprefix /path/to/out/spaceranger-sq008 \
  --threads 8
```

File locations default to the layout of one `square_<NNN>um` directory; override `--parquet`, `--csv-clust`, `--csv-diffexp`, `--csv-umap`, `--mex-dir`, or `--scale-json` as needed.

---
## Parameters

### Input/Output
- `--outprefix` (str, required): Output prefix for generated files.
- `--bin-size` (int, required): Bin size in µm (e.g., 8 or 16).
- `--id`, `--name` (str): Asset ID and display name (default: basename of `--outprefix`).

### Inputs (relative to `--in-dir`)
- `--in-dir` (str, required): Square-bin output directory (one `square_<NNN>um` directory).
- `--parquet` (str): Positions Parquet (default: `spatial/tissue_positions.parquet`).
- `--csv-clust` (str): Cluster CSV (default: `analysis/clustering/gene_expression_graphclust/clusters.csv`).
- `--csv-diffexp` (str): DE CSV, used with `--skip-mex-diffexp` (default: `analysis/diffexp/gene_expression_graphclust/differential_expression.csv`).
- `--csv-umap` (str): UMAP projection CSV (default: `analysis/umap/gene_expression_2_components/projection.csv`).
- `--mex-dir` (str): Bin-feature MEX directory (default: `filtered_feature_bc_matrix`); file names via `--mex-bcd`, `--mex-ftr`, `--mex-mtx` (default: `barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz`).
- `--scale-json` (str): Scale factors JSON (default: `spatial/scalefactors_json.json`). It must exist and overrides `--units-per-um`; pass `--scale-json ""` to use `--units-per-um`.
- `--units-per-um` (float): Coordinate units per µm, used only without a scale JSON (default: `1`).

### Catalog
- `--update-catalog` (flag): Append the square layer to `assets.factors` of an existing catalog (the catalog must already contain `assets.factors`; re-running appends a second entry).
- `--catalog-yaml` (str): Catalog to update (default: `catalog.yaml` in the directory of `--outprefix`).
- `--out-catalog-yaml` (str): Write the updated catalog here instead of overwriting `--catalog-yaml`.

??? note "Auxiliary Parameters"
    Recommend to use the default values; override only if needed.

    **PMTiles Conversion**:

    * `--min-zoom` / `--max-zoom` (int): Zoom range for the square layer (default: `10` / `18`).
    * `--umap-min-zoom` / `--umap-max-zoom` (int): Zoom range for UMAP (default: `0` / `18`).
    * `--max-tile-bytes` (int): Max bytes per tile (default: `5000000`).
    * `--max-feature-counts` (int): Max features per tile (default: `500000`).
    * `--preserve-point-density-thres` (int): Density preservation threshold (default: `1024`).

    **Column Names**:

    * `--pos-colname-barcode` / `--pos-colname-x` / `--pos-colname-y` (str): Positions Parquet columns (default: `barcode` / `pxl_col_in_fullres` / `pxl_row_in_fullres`).
    * `--clust-colname-barcode` / `--clust-colname-cluster` (str): Cluster CSV columns (default: `Barcode` / `Cluster`).
    * `--umap-colname-barcode` / `--umap-colname-x` / `--umap-colname-y` (str): UMAP CSV columns (default: `Barcode` / `UMAP-1` / `UMAP-2`).

    **Coloring and DE**:

    * `--tsv-cmap` (str): Cluster color table TSV (default: `<cartloader_dir>/assets/default_color_map.tsv`).
    * `--de-max-pval` (float): Max p-value (default: `0.01`).
    * `--de-min-fc` (float): Min fold change (default: `1.2`).
    * `--skip-mex-diffexp` / `--skip-mex-pseudobulk` (flag): See [Actions](#actions).

    **Run Parameters**:

    * `--threads` (int): Threads for tippecanoe (default: `4`).
    * `--tmp-dir` (str): Temporary directory (default: `tmp/` in the directory of `--outprefix`).
    * `--keep-intermediate-files` (flag): Keep intermediate files.
    * `--log` (flag) / `--log-suffix` (str): Write a log next to the outputs (default suffix: `.log`).

    **Environment Parameters**:

    * `--use-parquet-tools` (flag): Convert the Parquet with `parquet-tools csv` instead of `cartloader parquet_to_csv_rapid` (polars + pigz).
    * `--parquet-tools` (str): `parquet-tools` binary (default: `parquet-tools`).
    * `--pigz` (str) / `--pigz-threads` (int): pigz binary and threads (default: `pigz` / `4`).
    * `--tippecanoe` (str): Default `<cartloader_dir>/submodules/tippecanoe/tippecanoe`.
    * `--spatula` (str): Default `<cartloader_dir>/submodules/spatula/bin/spatula`.
    * `--ficture2` (str): punkst repository (default: `<cartloader_dir>/submodules/punkst`).
    * `--python`, `--gzip`, `--sort` (str): Binaries on `PATH` (default: `python3`, `gzip`, `sort`).
    * `--R` (str): Checked before UMAP plotting (default: `R`); the plots themselves call `Rscript`.

---
## Output

Written next to `--outprefix`:

- `<outprefix>.pmtiles`: Square bins with `barcode` and `topK` (cluster index, ranked by cluster size).
- `<outprefix>-rgb.tsv`: Cluster color table.
- `<outprefix>-bulk-de.tsv`: Cluster DE table.
- `<outprefix>-pseudobulk.tsv.gz` and `<outprefix>-info.tsv`: Cluster pseudobulk and factor info (when regenerated).
- `<outprefix>-umap.tsv.gz`, `<outprefix>-umap.pmtiles`, `<outprefix>.umap.png`, `<outprefix>.umap.single.binary.png`: UMAP outputs.
- `<outprefix>_assets.json`: Square asset entry. No packaging command reads it; `--update-catalog` adds the layer to the catalog.

Intermediate files (`.parquet.csv.gz`, `.geojson`, `-clust.tsv.gz`, `.sptsv.*`) are removed unless `--keep-intermediate-files`.

!!! info "Related guides"
    - A full Visium HD example: [Visium HD Full Run](../vignettes/pipelines/visiumhd.md).
    - The layers in a result: [Understanding Your Results](../vignettes/results.md).
    - A failed `images` stage: [Troubleshooting](../faq/troubleshooting.md).

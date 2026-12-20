# Platform: 10x Visium HD (`--platform 10x_visium_hd`)

Built-in profile for the output of 10x Space Ranger. Point `--in-dir` (or a sample's `in_dir`) at the Space Ranger **`outs/`** directory, the one that contains `binned_outputs/`.

For a worked example on public data, from download to result, see the [Visium HD Full Run](../../vignettes/pipelines/visiumhd.md) guide. This page is the specification: what is read, what is optional, and what each setting does.

Two terms used below: a **MEX** folder is a count matrix in 10x Matrix Market format, three gzipped files `barcodes.tsv.gz`, `features.tsv.gz` and `matrix.mtx.gz` ([File contents](#file-contents)); a **role** is the kind of input a file supplies, such as `mex` (the segmented cell matrix) or `boundaries` (the cell outlines), and is also the name of its sample-sheet column ([Specifying Inputs](../run_together_inputs.md)).

---
## Expected Input

### What run_together assumes

The profile assumes the data is in the standard output of **10x Space Ranger** for a Visium HD slide: the `outs/` directory with `binned_outputs/` (counts at 2, 8 and 16 µm) and, when Space Ranger was run with cell segmentation, `segmented_outputs/`. 10x public datasets ship these two folders as archives (`*_binned_outputs.tar.gz`, `*_segmented_outputs.tar.gz`). They must be **unpacked**: `run_together` does not open archives, and a folder that is still packed counts as absent. Point `--in-dir` at `outs/` (or the folder where you unpacked the archives). For several samples, use a sample sheet (`--samples`) with one `in_dir` per row. The H&E image is not found inside `outs/`; name it in the sample's `hne` field (see [H&E image](#he-image)).

### Standard layout

The paths `run_together` reads are marked; everything else is ignored.

```
outs/                                          # --in-dir
├── binned_outputs/
│   ├── square_002um/
│   │   ├── filtered_feature_bc_matrix/        # READ (ingest)
│   │   │   ├── barcodes.tsv.gz
│   │   │   ├── features.tsv.gz
│   │   │   └── matrix.mtx.gz
│   │   ├── spatial/
│   │   │   ├── tissue_positions.parquet       # READ (ingest)
│   │   │   ├── scalefactors_json.json         # READ (ingest, H&E, cell outlines, spaceranger cells)
│   │   │   ├── tissue_hires_image.png         # ignored
│   │   │   ├── tissue_lowres_image.png        # ignored
│   │   │   ├── cytassist_image.tiff           # ignored (do not use as the H&E)
│   │   │   └── ...                            # ignored
│   │   └── ...                                # ignored (raw matrices, .h5 files)
│   ├── square_008um/                          # READ if present (spaceranger-sq008 layer)
│   │   ├── filtered_feature_bc_matrix/        #   barcodes / features / matrix
│   │   ├── spatial/tissue_positions.parquet
│   │   ├── spatial/scalefactors_json.json
│   │   └── analysis/
│   │       ├── clustering/gene_expression_graphclust/clusters.csv
│   │       ├── umap/gene_expression_2_components/projection.csv
│   │       └── diffexp/, pca/                 # ignored
│   └── square_016um/                          # READ if present (spaceranger-sq016 layer), same layout as square_008um
├── segmented_outputs/                         # READ if present
│   ├── cell_segmentations.geojson             #   cell outlines
│   ├── nucleus_segmentations.geojson          #   ignored
│   ├── filtered_feature_cell_matrix/          #   cell-by-gene matrix (barcodes / features / matrix)
│   └── analysis/
│       ├── clustering/gene_expression_graphclust/clusters.csv
│       ├── umap/gene_expression_2_components/projection.csv
│       └── diffexp/, pca/                     # ignored
└── web_summary.html, metrics_summary.csv,     # ignored
    molecule_info.h5, *.cloupe, ...
<sample>_tissue_image.btf (or .tif)           # the H&E: anywhere, named in the sample's `hne` field
```

The names of the ignored top-level files are those served on the 10x dataset page (without their sample prefix); they are listed only for orientation. A missing ignored file changes nothing.

| Path (under `--in-dir`) | Status | Used for | If missing |
|---|---|---|---|
| `binned_outputs/square_002um/filtered_feature_bc_matrix/` | required | `ingest`: the counts of every 2 µm bin and gene; everything downstream | planning stops: `ERROR: 1 sample(s) have no transcript source: ... missing under <in_dir>: binned_outputs/square_002um/filtered_feature_bc_matrix/` |
| `binned_outputs/square_002um/spatial/tissue_positions.parquet` | required | `ingest`: X and Y of every bin | planning stops, same message naming this file |
| `binned_outputs/square_002um/spatial/scalefactors_json.json` | required | `ingest` (pixel to µm); scale of the `hne` image, of the cell outlines for the `cartloader` cell analysis, and of the `spaceranger` cell layer | planning stops, same message naming this file |
| the three files inside `filtered_feature_bc_matrix/` | required | `ingest` | only the folder is checked at planning; a missing or renamed file makes `ingest` fail when it runs |
| `binned_outputs/square_008um/`, `binned_outputs/square_016um/` | optional | `images` stage: the `spaceranger-sq008`, `spaceranger-sq016` square layers | layer left out, with `NOTE: no binned_outputs/square_008um under in_dir, so the 8 um square-bin layer (spaceranger-sq008) is not imported for sample(s) <id>.` |
| files inside an existing `square_0XXum/` (matrix, `spatial/tissue_positions.parquet`, `spatial/scalefactors_json.json`, `clusters.csv`, `projection.csv`) | required once the folder exists | the same square layer | layer left out at planning, with `NOTE: binned_outputs/square_008um is incomplete (missing <files>), so the 8 um square-bin layer (spaceranger-sq008) is not imported for sample(s) <id>.` The seven files checked are the three matrix files, the two `spatial/` files, `analysis/clustering/gene_expression_graphclust/clusters.csv` and `analysis/umap/gene_expression_2_components/projection.csv`. |
| `segmented_outputs/` | optional | `images` stage: the `spaceranger` cell layer | layer left out, with `NOTE: no segmented_outputs under in_dir, so the platform's own cell segmentation (spaceranger) is not imported for sample(s) <id>.` The `cartloader` cell analysis is skipped too, with the `WARNING` of the next row, because the cell matrix is inside this folder. |
| `segmented_outputs/filtered_feature_cell_matrix/` | optional (`mex` role) | `ficture-cells` stage: the `cartloader` cell analysis; also needed by the `spaceranger` import | analysis left out, with `WARNING: no cell-level analysis is planned (cell analysis 'cartloader' skipped): sample(s) <id> do not supply the per-cell input it needs: all of mex (...)`. If `segmented_outputs/` exists, the `spaceranger` import is still planned and fails when it runs. |
| `segmented_outputs/cell_segmentations.geojson` | optional (`boundaries` role) | `cartloader` cell analysis: cell positions (polygon centers); `spaceranger` layer: outlines | the `cartloader` analysis still runs, with no message, but has no cell positions, so it makes no cell-point layer. The `spaceranger` import fails when it runs. |
| `segmented_outputs/analysis/clustering/gene_expression_graphclust/clusters.csv`, `.../umap/gene_expression_2_components/projection.csv` | required once `segmented_outputs/` exists | `spaceranger` layer: cluster colors and UMAP | not checked at planning: the import fails when it runs |
| H&E image (sample's `hne` field) | optional | `images` stage: the `hne` layer | no `hne` layer. A path that does not exist stops planning when the `images` stage is selected: `ERROR: sample <id>: H&E image not found: <path> (the sample's 'hne' column/key).` |
| `differential_expression.csv`, PCA files, `nucleus_segmentations.geojson`, `raw_feature_bc_matrix/`, `.h5` files, low-res images | ignored | marker genes are recomputed from the count matrix | nothing |

Every "planning stops" and `NOTE`/`WARNING` row above was reproduced with `--dry-run` on a copy of the layout with that path removed. The square and cell imports run whenever their **folder** exists; they do not look inside it at planning time. Both imports also need R on the `PATH` for the UMAP plots ([Installation](../../installation.md#13-external-tools-and-utilities)).

### File contents

All coordinates in the Space Ranger files are **pixels of the full-resolution microscope image**. They are converted to µm with `microns_per_pixel` from `binned_outputs/square_002um/spatial/scalefactors_json.json`: µm = pixels × `microns_per_pixel`. `--units-per-um` (config key `ingest.units_per_um`) is accepted but **has no effect**: the value from the JSON replaces it.

The sample rows below come from a Visium HD mouse brain dataset (from the earlier version of these docs). Barcodes and numbers in your data will differ.

#### `filtered_feature_bc_matrix/` (2 µm bins; same format in `square_008um/`, `square_016um/`)

Three gzipped files in 10x Matrix Market (MEX) format, with no header line. "Filtered" means only bins under the tissue.

| File | Format | Columns read | Used for |
|---|---|---|---|
| `barcodes.tsv.gz` | one column, one bin barcode per line | 1: bin barcode, e.g. `s_002um_00639_00600-1` | joins counts to `tissue_positions.parquet` |
| `features.tsv.gz` | tab-separated, 3 columns | 1: feature ID; 2: gene symbol (becomes the gene name). Column 3 (feature type) is not read. | gene names |
| `matrix.mtx.gz` | Matrix Market coordinate format: header line(s), then `rows cols entries`, then one `feature_index barcode_index count` line per non-zero entry (1-based) | all | counts |

```text
# barcodes.tsv.gz
s_002um_00639_00600-1
s_002um_00923_01639-1

# features.tsv.gz
ENSMUSG00000051951	Xkr4	Gene Expression
ENSMUSG00000025902	Sox17	Gene Expression

# matrix.mtx.gz
%%MatrixMarket matrix coordinate integer general
%
19059 869411 11376563
3606 1 1
8957 1 1
```

Each non-zero bin-by-gene entry becomes one row of the molecule table, with its count, placed at the bin's position. All molecules of one bin share that position (see [Jitter for the bin grid](#jitter-for-the-bin-grid)).

Gene names are filtered by the default ingest regex `^(Unassigned|Neg|BLANK|Blank|Intergenic|Deprecated|System|NCS-|NCP-)` (`--ingest-exclude-feature-regex`), which does not match ordinary gene symbols. The factor analyses additionally leave out `^(Gm[0-9]|MT-|mt-|Rps|Rpl)` (`--exclude-feature-regex`); those genes stay in the data.

#### `spatial/tissue_positions.parquet`

Apache Parquet table with a header, one row per bin.

| Column | Meaning | Unit | Used for |
|---|---|---|---|
| `barcode` | bin barcode, as in `barcodes.tsv.gz` | | join key |
| `pxl_col_in_fullres` | column position in the full-resolution image | pixels | **X** |
| `pxl_row_in_fullres` | row position in the full-resolution image | pixels | **Y** |
| `in_tissue`, `array_row`, `array_col` | under-tissue flag, grid indices | | not read |

```text
barcode                 in_tissue   array_row   array_col   pxl_row_in_fullres  pxl_col_in_fullres
s_002um_00434_01637-1   1           434         1637        3396.371014         9125.919898
```

With the `microns_per_pixel` below, this bin lands at X = 9125.92 × 0.27382 ≈ 2498.9 µm, Y = 3396.37 × 0.27382 ≈ 930.0 µm (illustrative; the two files are not from the same run).

#### `spatial/scalefactors_json.json`

JSON object. Only `microns_per_pixel` is read; every other key is ignored. If the key is missing or zero, `ingest` stops with an error.

```json
{
    "spot_diameter_fullres": 7.303953797779634,
    "bin_size_um": 2.0,
    "microns_per_pixel": 0.2738242950835738,
    "regist_target_img_scalef": 0.2505533,
    "tissue_lowres_scalef": 0.02505533,
    "fiducial_diameter_fullres": 1205.1523766336395,
    "tissue_hires_scalef": 0.2505533
}
```

The 2 µm JSON is used for ingest, the H&E and both cell layers. The square imports read the JSON inside their own `square_0XXum/spatial/`.

#### `segmented_outputs/cell_segmentations.geojson`

Uncompressed GeoJSON `FeatureCollection`, one `Polygon` per cell, vertices in full-resolution pixels. It is opened as plain JSON: a `.geojson.gz` is not read.

| Field | Meaning | Unit | Used for |
|---|---|---|---|
| `geometry.coordinates` | outline vertices | pixels, × `microns_per_pixel` to µm | `spaceranger` outlines; polygon centers = cell positions for the `cartloader` analysis |
| `properties.cell_id` | whole number `N` | | formatted as `cellid_{:09d}-1` (cell `1` → `cellid_000000001-1`) to match the barcodes of the cell matrix |

```text
{"type": "FeatureCollection", "features": [
  {"type": "Feature",
   "geometry": {"type": "Polygon", "coordinates": [[[x1, y1], [x2, y2], ...]]},
   "properties": {"cell_id": 1}},
  ...
]}
```

Space Ranger writes no table of cell centers; the `cartloader` analysis derives them from these polygons. The `spaceranger` import requires `cell_id` to be a whole number.

#### `segmented_outputs/filtered_feature_cell_matrix/`

Same three MEX files as the bin matrix; each barcode is a cell, e.g. `cellid_000000001-1`.

#### `analysis/clustering/gene_expression_graphclust/clusters.csv` and `analysis/umap/gene_expression_2_components/projection.csv`

Comma-separated with a header; under `segmented_outputs/` (cells) and under each `square_0XXum/` (bins).

| File | Columns read | Used for |
|---|---|---|
| `clusters.csv` | `Barcode`, `Cluster` (cluster number) | colors of the `spaceranger` and square layers |
| `projection.csv` | `Barcode`, `UMAP-1`, `UMAP-2` | UMAP of the same layers |

```text
Barcode,Cluster
cellid_000000001-1,22
cellid_000000002-1,22
```

#### The H&E image file

The full-resolution microscope image given to Space Ranger, as `.tif`, `.tiff`, `.btf`, `.tf8` or `.png`. Its pixel grid is the one the bin positions refer to, so it is placed at `microns_per_pixel` µm per pixel with its upper-left corner at (0, 0). See [Which image is the H&E?](#which-image-is-the-he) and [Accepted file names](#accepted-file-names).

### If your data is not in the standard layout

Data from GEO, Zenodo or a collaborator often differs from `outs/`. Prefer the remedies in this order: (a) rebuild the standard layout with links, (b) point the profile at the files in a `--config`, (c) fall back to `--platform generic`.

| How the deposit differs | Remedy |
|---|---|
| Archives still packed (`*_binned_outputs.tar.gz`, `*_segmented_outputs.tar.gz`, a GEO `*_RAW.tar`) | `tar -xzf <file>.tar.gz` (or `tar -xf <file>.tar`), then check the tree. |
| Single files gzipped by the repository (`*.parquet.gz`, `*.json.gz`, `*.geojson.gz`) | `gunzip` them. The parquet, JSON and GeoJSON are read uncompressed. Keep the three MEX files gzipped (`.tsv.gz`, `.mtx.gz`) as Space Ranger writes them. |
| Files renamed with a sample prefix (`GSM0000001_barcodes.tsv.gz`) and/or flattened into one folder | (a) or (b) below. |
| Only the 2 µm files deposited | Works as is once laid out: the square and `spaceranger` layers are left out with a `NOTE`. |
| A `square_008um/` or `square_016um/` folder deposited only in part (for example the matrix without `analysis/`) | Its import is left out, with the `NOTE: binned_outputs/square_0XXum is incomplete (missing ...)` line naming the missing files; the run continues. Supply the files to get the layer. |
| `segmented_outputs` partly deposited (outlines and cell matrix, but no `analysis/`) | Keep the cell matrix and outlines for the `cartloader` analysis, and turn the `spaceranger` import off with `"cell_import": null` (it needs `clusters.csv` and `projection.csv`). |
| Outlines only, without the cell matrix | No cell layer can be made: the `cartloader` analysis needs the cell matrix, the `spaceranger` import needs everything. Leave `segmented_outputs/` out. |
| `tissue_positions.csv` instead of `.parquet` | Convert it (the columns must keep the names above): `python -c "import pandas as pd; pd.read_csv('tissue_positions.csv').to_parquet('tissue_positions.parquet', index=False)"`. pandas and pyarrow are in the `CartLoader` environment. |
| Position columns renamed | Add `"--pos-colname-barcode <col>"`, `"--pos-colname-x <col>"`, `"--pos-colname-y <col>"` to `ingest.extra_flags` (ingest only; the square imports keep the Space Ranger names). |
| `cell_id` in the GeoJSON is already a string such as `cellid_000000001-1` | Set `"roles": {"boundaries": {"cell_id_format": "{}"}}` so the id is kept as is, and turn the `spaceranger` import off (`"cell_import": null`); it requires whole numbers. |
| No `scalefactors_json.json` | `ingest` cannot run without it. If you know the µm per pixel of the full-resolution image (from the depositor), write `{"microns_per_pixel": <value>}` to that file; it is the only key read. |
| Only `filtered_feature_bc_matrix.h5`, an `.h5ad` or an R object | **Not supported**: `run_together` reads the 2 µm counts only as the three MEX files, and `CartLoader` has no reader or converter for these formats. No tested conversion is documented here ([Known Gaps](../../faq/known_gaps.md#platforms)). A conversion would have to write `barcodes.tsv.gz`, `features.tsv.gz` (gene symbol in column 2) and `matrix.mtx.gz` as described in [File contents](#file-contents), keeping Space Ranger's bin barcodes so they match `tissue_positions.parquet`. |
| Only a cell-by-gene or bin-by-gene matrix, no `tissue_positions` | **Cannot be used**: there are no positions. |
| A long table of positions, genes and counts, but no Space Ranger files | (c) below. |

#### (a) Recreate the standard layout with links

Example: a GEO folder `/data/GSE000000` holds, flattened and prefixed, `GSM0000001_barcodes.tsv.gz`, `GSM0000001_features.tsv.gz`, `GSM0000001_matrix.mtx.gz`, `GSM0000001_tissue_positions.parquet`, `GSM0000001_scalefactors_json.json`, `GSM0000001_cell_segmentations.geojson`, `GSM0000001_cell_barcodes.tsv.gz`, `GSM0000001_cell_features.tsv.gz`, `GSM0000001_cell_matrix.mtx.gz` and `GSM0000001_tissue_image.btf` (illustrative names).

```bash
cd /data/GSE000000
P=GSM0000001
D=$PWD
O=${P}_outs
B=$O/binned_outputs/square_002um
mkdir -p "$B/filtered_feature_bc_matrix" "$B/spatial" "$O/segmented_outputs/filtered_feature_cell_matrix"
for f in barcodes.tsv.gz features.tsv.gz matrix.mtx.gz; do
  ln -s "$D/${P}_$f"      "$B/filtered_feature_bc_matrix/$f"
  ln -s "$D/${P}_cell_$f" "$O/segmented_outputs/filtered_feature_cell_matrix/$f"
done
ln -s "$D/${P}_tissue_positions.parquet"   "$B/spatial/tissue_positions.parquet"
ln -s "$D/${P}_scalefactors_json.json"     "$B/spatial/scalefactors_json.json"
ln -s "$D/${P}_cell_segmentations.geojson" "$O/segmented_outputs/cell_segmentations.geojson"
printf 'id\tin_dir\thne\n%s\t%s\t%s\n' "$P" "$D/$O" "$D/${P}_tissue_image.btf" > sample.tsv
echo '{ "cell_import": null }' > no_spaceranger_cells.json    # no analysis/ folder in this deposit

cartloader run_together --platform 10x_visium_hd \
    --samples sample.tsv --config no_spaceranger_cells.json \
    --out-dir /data/out/GSM0000001 --dry-run
```

Use absolute link targets (`$D/...`) so the links work from any directory. If the deposit has the segmented `analysis/` files too, link them to their standard paths and drop the config. For several samples, repeat the block per prefix and add one sheet row per sample: this is the only way to handle per-sample prefixes, because the config paths of (b) are shared by all samples.

#### (b) Point the profile at the files

The same flat folder, used in place, with a `--config` file. Paths are relative to the sample's `in_dir`; the cell matrix is given as three files with the sample keys `mex_bcd`, `mex_ftr`, `mex_mtx` (in a sample sheet, columns of the same names). The H&E is given under its own `.btf` name.

```json
{
  "platform": "10x_visium_hd",
  "out_dir": "/data/out/GSM0000001",
  "ingest": {
    "inputs": {
      "--in-mex": ".",
      "--pos-parquet": "GSM0000001_tissue_positions.parquet",
      "--scale-json": "GSM0000001_scalefactors_json.json"
    },
    "extra_flags": [
      "--sge-visual", "--scale-xy 2.0",
      "--mex-bcd GSM0000001_barcodes.tsv.gz",
      "--mex-ftr GSM0000001_features.tsv.gz",
      "--mex-mtx GSM0000001_matrix.mtx.gz"
    ]
  },
  "roles": { "boundaries": { "units_json": "GSM0000001_scalefactors_json.json" } },
  "hne": { "um_per_pixel_json": "GSM0000001_scalefactors_json.json" },
  "squares": [],
  "cell_import": null,
  "samples": [
    {
      "id": "GSM0000001",
      "in_dir": "/data/GSE000000",
      "hne": "/data/GSE000000/GSM0000001_tissue_image.btf",
      "boundaries": "GSM0000001_cell_segmentations.geojson",
      "mex_bcd": "GSM0000001_cell_barcodes.tsv.gz",
      "mex_ftr": "GSM0000001_cell_features.tsv.gz",
      "mex_mtx": "GSM0000001_cell_matrix.mtx.gz"
    }
  ]
}
```

```bash
cartloader run_together --config flat.json --dry-run
```

| Key | What it relocates |
|---|---|
| `ingest.inputs` | The 2 µm matrix folder (`--in-mex`; `"."` = `in_dir` itself), the bin positions (`--pos-parquet`) and the scale factors (`--scale-json`). |
| `ingest.extra_flags` | Extra [`sge_convert`](../sge_convert.md) options. `--mex-bcd`, `--mex-ftr`, `--mex-mtx` rename the three matrix files inside `--in-mex`. A config list **replaces** the profile's list, so repeat `"--sge-visual", "--scale-xy 2.0"`. |
| `roles.boundaries.units_json` | The scale factors JSON used to convert the cell outlines to µm. |
| `hne.um_per_pixel_json` | The scale factors JSON used to place the H&E. |
| `squares`, `cell_import` | The square and `spaceranger` imports read fixed Space Ranger paths that cannot be relocated, so they are turned off here. |
| sample keys `mex` (a folder) or `mex_bcd`/`mex_ftr`/`mex_mtx`, `boundaries` | The segmented cell matrix and outlines for the `cartloader` analysis. |

The Space Ranger imports cannot be relocated: they read the fixed paths in the [Standard layout](#standard-layout), and the `spaceranger` import also reads `binned_outputs/square_002um/spatial/scalefactors_json.json`. To keep those layers, use (a). The [Visium HD starter tutorial](../../vignettes/subregion_tutorials/visiumhd.md) uses (b) for its unprefixed flat 2 µm files.

#### (c) Only a table of positions and counts

If no Space Ranger files survive, only a long table (one row per bin and gene, with X, Y, gene and count columns), run it as a generic table, giving the coordinate unit with `--units-per-um`:

```bash
cartloader run_together --platform generic \
    --raw-transcript bins_long.csv.gz \
    --colname-transcript-x x_um --colname-transcript-y y_um \
    --colname-transcript-feature gene --colname-transcript-count count \
    --units-per-um 1 --out-dir /data/out/sample1 --dry-run
```

The column names here are illustrative. You lose the square layers, both cell layers and the automatic H&E placement; an H&E can still be added as an ordinary image with its own scale (see [Background Images](../../vignettes/images.md)). See the [Generic Platform Tutorial](../../vignettes/subregion_tutorials/generic.md).

### Check before you run

Run the same command with `--dry-run` first. It writes the plan without running anything.

```bash
cartloader run_together --platform 10x_visium_hd --in-dir /data/visiumhd/sample/outs --out-dir OUT --dry-run
```

What to look for (lines from a dry-run on a test layout):

| Check | In the output |
|---|---|
| The three ingest inputs were found | the `sge_convert` line names them: `--scale-json <in_dir>/binned_outputs/square_002um/spatial/scalefactors_json.json --in-mex <in_dir>/binned_outputs/square_002um/filtered_feature_bc_matrix/ --pos-parquet <in_dir>/binned_outputs/square_002um/spatial/tissue_positions.parquet --sge-visual --scale-xy 2.0` |
| Square layers planned | `cartloader import_visiumhd_square --in-dir <in_dir>/binned_outputs/square_008um --outprefix OUT/cartl/OUT-rep1/spaceranger-sq008 --bin-size 8 --update-catalog` (and `square_016um`); otherwise the `NOTE: no binned_outputs/square_008um under in_dir ...` line, or, when the folder lacks some of its files, `NOTE: binned_outputs/square_008um is incomplete (missing ...), so the 8 um square-bin layer (spaceranger-sq008) is not imported for sample(s) ...` |
| `spaceranger` cells planned | `cartloader import_visiumhd_cell --in-dir <in_dir> --outprefix OUT/cartl/OUT-rep1/spaceranger --all --update-catalog`; otherwise `NOTE: no segmented_outputs under in_dir ...` |
| `cartloader` cell analysis planned | a `cartloader run_ficture2_multi_cells` line with `--mex-list ... --list-boundaries ... --boundaries-format geojson --boundaries-cell-id-format 'cellid_{:09d}-1'`; otherwise the `WARNING: no cell-level analysis is planned ...` line. Without `--list-boundaries` the cells get no positions. |
| H&E planned | `cartloader image_png2pmtiles --in-img <hne path> ... --georef-plain --um-per-pixel "$(jq -r '.microns_per_pixel' <in_dir>/binned_outputs/square_002um/spatial/scalefactors_json.json)"`. A `<hne path>` that does not exist stops planning with `ERROR: sample <id>: H&E image not found: <path> (the sample's 'hne' column/key).` |

`OUT/run_together.resolved.json` records what was detected per sample, for example:

```json
"samples": [ { "id": "rep1", "in_dir": ".../outs",
    "roles": { "boundaries": ".../outs/segmented_outputs/cell_segmentations.geojson",
               "mex": ".../outs/segmented_outputs/filtered_feature_cell_matrix" },
    "hne": null, ... } ]
```

`OUT/tsv/in_boundaries.cartloader.tsv` lists, per sample, the outlines and (third column) the scale factors JSON used to convert them.

After `ingest` (for example with `--only ingest`), open `OUT/tsv/<id>/xy.png` (every molecule position: the tissue should be recognizable and not mirrored relative to the H&E), and look at `OUT/tsv/<id>/coordinate_minmax.tsv` (the extent in µm: compare it with the physical size of your section) and the first lines of `transcripts.unsorted.tsv.gz`.

---
## Profile defaults

How these defaults are set: [How Each Platform Is Configured](../platform_profiles.md#10x_visium_hd) prints this profile in full, explains every key, compares it with the other platforms, and shows the same run written as a generic config.

| Stage | On this platform |
|---|---|
| `ingest` | `sge_convert` turns the 2 µm bins into the transcript table, in µm, and draws `xy.png`. |
| `ficture-hex` | `FICTURE` on hexagons of the 2 µm data, then the pixel decode in single-molecule mode. |
| `ficture-cells` | The `cartloader` cell analysis, when the segmented cell matrix is present. |
| `cartload` | Packaging into PMTiles and `catalog.yaml`. |
| `images` | The H&E (`hne`), the 8 µm and 16 µm square layers, and Space Ranger's own cell clusters (`spaceranger`). |

**Defaults**

| Setting | Default | Change it with |
|---|---|---|
| Hexagon width | `12` µm | `--width` |
| Number of factors | `12,24,48` (three models) | `--n-factor` |
| Pixel decode | single-molecule mode | `--never-single-molecule` |
| Molecule tiles | `pmpoint`, 500 gene bins | `--pmtiles-tippecanoe`, `--bin-count` |
| Coordinate jitter | off | `--jitter-xy` (see [below](#jitter-for-the-bin-grid)) |
| Raster resolution | 2 µm per pixel | config keys `ficture_defaults.decode_scale`, `cartload.sge_scale`, and `--scale-xy` in `ingest.extra_flags` |

The three raster settings only set the resolution of rendered images: the ingest preview (`xy.png`), the `FICTURE` pixel-decode images, and the packaged molecule-density raster. They do not change coordinates.

### Turning an import off

An incomplete `square_0XXum/` folder is left out by itself (see [Expected input](#expected-input)). To leave out an import whose folder is complete, or an incomplete `segmented_outputs/`, clear its profile block in a `--config` file:

```json
{ "squares": [], "cell_import": null }
```

`"squares": []` drops both square layers; `"cell_import": null` drops the `spaceranger` cell layer. To keep only one square layer, list the one you keep:

```json
{ "squares": [ { "subdir": "binned_outputs/square_008um", "bin_size": 8, "suffix": "spaceranger-sq008" } ] }
```

The `cartloader` cell analysis is separate: it is controlled by the `cell_analyses` settings described in [Specifying Inputs](../run_together_inputs.md).

---
## Cell layers

Two cell-level layers can come out of a Space Ranger run that includes segmentation:

| Layer | What it is | Runs when |
|-------|-----------|-----------|
| `spaceranger` | Space Ranger's own segmented cells and clusters: cell points, cell outlines and UMAP, imported by [`import_visiumhd_cell`](../import_cell.md) in the `images` stage | `segmented_outputs/` exists |
| `cartloader` | Cells clustered again by `CartLoader` from the segmented cell matrix and compared with the `FICTURE` model, by [`run_ficture2_multi_cells`](../run_ficture2_multi_cells.md) in the `ficture-cells` stage | the sample has the segmented cell matrix (`mex` role); on a joint run, **every** sample must have it |

The `cartloader` analysis uses the `FICTURE` model with the most factors (with the defaults, `t12_f48`). Its cell positions are the centers of the polygons in `cell_segmentations.geojson` (see [File contents](#segmented_outputscell_segmentationsgeojson)); the outlines themselves are drawn by the `spaceranger` layer, not by this analysis.

The square layers (`spaceranger-sq008`, `spaceranger-sq016`) show each 8 µm or 16 µm bin as a square colored by its Space Ranger cluster.

---
## H&E image

### How to name it

The H&E is not part of the bin layout, so it is not found automatically, and there is no command-line flag for it. Name it in the sample's `hne` field: the `hne` column of a sample sheet, or the `hne` key of a sample in a config file. For a single sample, use a one-row sample sheet (tab-separated):

```
id         in_dir                         hne
sample1    /data/visiumhd/sample/outs     /data/visiumhd/sample/sample_tissue_image.tif
```

```bash
cartloader run_together --platform 10x_visium_hd \
    --samples sample.tsv --out-dir OUT
```

Give the `hne` path as absolute: it is used exactly as written, not looked up inside `in_dir`. Relative `in_dir` values are resolved against the directory you run the command from, not the sheet's. Without an `id` column the lone sample is `rep1`, exactly as with `--in-dir`.

### Which image is the H&E?

Pass the **full-resolution microscope image** that was given to Space Ranger. In 10x public datasets it is the file ending in `_tissue_image.btf` (or `_tissue_image.tif`).

The reason is how the image is placed. The profile puts the image's upper-left corner at (0, 0) and makes every pixel `microns_per_pixel` µm wide, the value in the 2 µm `scalefactors_json.json`. Bin positions (`pxl_col_in_fullres`, `pxl_row_in_fullres`) are pixel positions in that same image, so image and molecules line up without any registration step.

Any other image is placed with the same pixel size and is therefore at the wrong scale. **No error is raised.** Do not pass:

- the CytAssist image (`_image.tif` in 10x downloads, `spatial/cytassist_image.tiff`);
- the downsized copies under `spatial/` (`tissue_hires_image.png`, `tissue_lowres_image.png`, `aligned_tissue_image.jpg`).

**Which tif do I have?** A deposit often has a file simply called "H&E image" or `<sample>.tif`. Because the bin positions are pixel positions in the full-resolution image, that image must be at least as wide as the largest `pxl_col_in_fullres` and at least as tall as the largest `pxl_row_in_fullres`, and of the same order of size. A downsized copy is several times smaller than those positions (the high-resolution copy by the factor `tissue_hires_scalef` of `scalefactors_json.json`, 0.25 in the example above). Compare the two (TIFF files only; `tifffile`, `pandas` and `pyarrow` are in the `CartLoader` environment):

```bash
python -c "
import sys, tifffile, pandas as pd
pos = pd.read_parquet(sys.argv[1], columns=['pxl_col_in_fullres', 'pxl_row_in_fullres'])
with tifffile.TiffFile(sys.argv[2]) as tif:
    h, w = tif.pages[0].shape[:2]
print('image width x height (px):    ', w, h)
print('largest bin column, row (px): ', round(pos.pxl_col_in_fullres.max()), round(pos.pxl_row_in_fullres.max()))
" binned_outputs/square_002um/spatial/tissue_positions.parquet sample_tissue_image.tif
```

If the largest bin column or row is larger than the image width or height, the image is not the full-resolution one: do not pass it as `hne`. The command was tested on small synthetic files (a 600 × 400 image with bins up to column 571 and row 380, and a 150 × 100 copy), not on a 10x download.

**Only a downsized image deposited.** If a deposit has only `tissue_hires_image.png` or `tissue_lowres_image.png` and no full-resolution image, the `hne` field cannot place it, and no recipe for adding it at the right scale has been tested ([Known Gaps](../../faq/known_gaps.md#images)). Run without an H&E, or ask the depositor for the full-resolution image.

### Accepted file names

The image must end in `.tif`, `.tiff`, `.btf`, `.tf8` or `.png`, so the 10x `.btf` file is given under its own name. Any other extension is rejected when the `images` stage runs (`unsupported extension '<ext>'`). A `.btf` was checked with a small BigTIFF test file, not with a full-size 10x image ([Known Gaps](../../faq/known_gaps.md#images)).

### How it is imported

The H&E is an `rgb` image imported as the `hne` layer with `--georef-plain`. The scale is read from the JSON with `jq` when the stage runs, so `jq` must be on the `PATH` ([Installation](../../installation.md#13-external-tools-and-utilities)); planning prints `WARNING: jq is not on PATH; ...` when it is not. Rotation and flip settings, and every other image field, are covered in [Background Images](../../vignettes/images.md) and [Image Modalities](../run_together_images.md).

!!! warning "`--image type=hne` does not use the scale factors"
    An H&E given through `--image` or `--images` is an ordinary `rgb` image: it does not read `scalefactors_json.json`, so it needs its own bounds (`georef_plain=true,um_per_pixel=<µm per pixel>`), or the image import stops with an error. Only the sample's `hne` field gets the profile's H&E handling.

---
## Jitter for the bin grid

Every molecule of a 2 µm bin carries the same coordinate, the bin center, so the molecules sit on a regular grid. `--jitter-xy 0.8` (config key `ingest.jitter_xy`) moves each molecule by a random amount of up to 0.8 µm in X and in Y, about half the bin pitch, so that hexagon binning, the pixel decode and the map tiles see an even spread instead of a grid.

- It is off by default.
- It rewrites the stored coordinates: every later stage reads the jittered positions.

```bash
cartloader run_together --platform 10x_visium_hd \
    --in-dir /data/visiumhd/sample/outs --out-dir OUT --jitter-xy 0.8
```

---
## Running it

```bash
cartloader run_together --platform 10x_visium_hd \
    --in-dir /data/visiumhd/sample/outs --out-dir OUT -j 8 --threads 8
```

Square (8 µm and 16 µm) and cell layers are added when their folders are present. This form has no H&E; to add one, use the one-row sample sheet of [How to name it](#how-to-name-it). The result is packaged in `cartl/<out-dir name>-<id>/`, shortened to `cartl/<id>/` when the last part of `--out-dir` is the id itself.

- **A complete run on public data, from download to result, with the H&E**: [Visium HD Full Run](../../vignettes/pipelines/visiumhd.md).
- **What the run produces**: [Understanding Your Results](../../vignettes/results.md). **Uploading it**: [Share and Publish](../../vignettes/publish.md).
- **Other changes, or the whole run as one JSON file** (each `samples` entry takes the sheet columns, including `hne`, as keys): [Customizing a Run](../../vignettes/customize.md) and [Specifying Inputs](../run_together_inputs.md).

### Several samples (sample sheet)

One joint model for all samples; add a per-sample `hne` column for the H&E layer:

```bash
cartloader run_together --platform 10x_visium_hd \
    --samples samples.tsv --out-dir OUT -j 8
```

```
id      in_dir                       hne
s1      /data/visiumhd/s1/outs       /data/visiumhd/s1/s1_tissue_image.tif
s2      /data/visiumhd/s2/outs       /data/visiumhd/s2/s2_tissue_image.tif
```

Every `in_dir` must have the standard layout (or the same relative paths given in a config, since config paths are shared by all samples). On a joint run the `cartloader` cell analysis runs only if every sample has the segmented cell matrix; otherwise it is skipped for all, with `WARNING: ... It decodes all samples together (require_all), so it does not run for sample(s) s1 alone.` The square and `spaceranger` layers are decided per sample. See [Multiple Samples](../../vignettes/pipelines/run_together_multi.md).

---

## See also

- Guide: [Visium HD Full Run](../../vignettes/pipelines/visiumhd.md) · Starter tutorial: [10x Visium HD](../../vignettes/subregion_tutorials/visiumhd.md)
- [Specifying Inputs](../run_together_inputs.md) · [Image Modalities](../run_together_images.md) · [Overview](../run_together.md)
- [Background Images](../../vignettes/images.md) · [Understanding Your Results](../../vignettes/results.md) · [Troubleshooting](../../faq/troubleshooting.md)

!!! info "Related guides"
    - What each stage does: [How the Pipeline Works](../../vignettes/concepts.md).
    - Sharing the result: [Share and Publish](../../vignettes/publish.md).
    - Changing defaults: [Customizing a Run](../../vignettes/customize.md).

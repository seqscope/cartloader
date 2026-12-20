A Visium HD slide captures RNA on a continuous grid of 2 × 2 µm squares, called **bins**. Space Ranger writes the counts at this resolution under `binned_outputs/square_002um/`, and this is the data `run_together` analyses. Five files from that folder are read:

| File | What it holds | How `run_together` uses it |
|---|---|---|
| `barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz` (from `filtered_feature_bc_matrix/`) | How many molecules of each gene were counted in each bin under the tissue, in 10x Matrix Market format. | The counts; column 2 of `features.tsv.gz` gives the gene names. |
| `tissue_positions.parquet` (from `spatial/`) | Where each bin is, in pixels of the full-resolution image. | `pxl_col_in_fullres` becomes X and `pxl_row_in_fullres` becomes Y. |
| `scalefactors_json.json` (from `spatial/`) | The size of one image pixel in µm (`microns_per_pixel`). | Converts pixels to µm. |

The [starter tutorial](../docs/vignettes/subregion_tutorials/visiumhd.md)'s example data is exactly these five files, for a small region of the mouse hippocampus from a 10x mouse brain release, side by side in one folder (`raw/`) instead of in Space Ranger's `binned_outputs/square_002um/` tree; a small config file tells the profile where they are. A full Space Ranger `outs/` directory needs no config.

The columns, units and sample rows of each file, and what to do when your files are laid out differently (renamed, flattened, deposited on GEO), are on the platform page: [10x Visium HD: Expected Input](../docs/reference/platforms/visium_hd.md#expected-input), in particular [File contents](../docs/reference/platforms/visium_hd.md#file-contents) and [If your data is not in the standard layout](../docs/reference/platforms/visium_hd.md#if-your-data-is-not-in-the-standard-layout).

# Platform: 10x Xenium (`--platform 10x_xenium`)

This page explains what `run_together` expects from a **10x Xenium** dataset, what it does with each file, what comes out, and how to handle data that does not arrive in the standard 10x layout (for example a GEO deposit).

A few terms used below:

- **Xenium output folder**: the directory 10x software writes for one tissue section (also called the `outs/` folder). It holds the transcripts, the cell segmentation, the 10x clustering and the morphology images.
- **Transcript**: one detected RNA molecule, with its gene and its x/y position in micrometers (µm).
- **Factor**: a spatial gene-expression pattern learned by FICTURE. See [How the Pipeline Works](../../vignettes/concepts.md).
- **Cell analysis**: a set of per-cell labels packaged as cell points and cell outlines (boundaries).
- **Role**: the kind of input a file supplies, such as `xy` (cell centroids, here `cells.csv.gz`), `boundaries` (cell outlines) or `clusters`. Each role is also the name of a sample-sheet column ([Specifying Inputs](../run_together_inputs.md)).

For a walk-through on a real dataset, see [Single Sample with run_together](../../vignettes/pipelines/run_together.md) (human lung cancer) or the small [Xenium starter tutorial](../../vignettes/subregion_tutorials/xenium.md). For the newer 10x Atera bundles, which hold only `.zarr.zip` files, use [`--platform 10x_atera`](atera.md) instead.

---

## Expected Input

### What run_together assumes

`run_together` assumes your data is the **standard output folder of the Xenium software**: the folder written by the Xenium Analyzer instrument (Xenium Onboard Analysis) or by Xenium Ranger, as 10x delivers it. 10x documents every file in [Xenium Onboard Analysis: Understanding Outputs](https://www.10xgenomics.com/support/software/xenium-onboard-analysis/latest/analysis/xoa-output-understanding-outputs). The folder must be **unpacked** (no `.zip` or `.tar.gz` left around the files `run_together` reads), and you point `run_together` at it with **`--in-dir`**. Every input is then found by its standard path inside that folder. Several sections at once go in a sample sheet (`--samples`) with one `in_dir` per section (see [Running it](#running-it)).

### Standard layout

The tree shows the files the Xenium profile (`assets/run_together_profiles/10x_xenium.json`) looks for, plus the common files it ignores. The listing follows the 10x human lung cancer dataset; outputs from other software versions have more or fewer files.

```
outs/                                           # --in-dir points here
├── transcripts.csv.gz                          # transcripts: read first when present
├── transcripts.parquet                         # transcripts: read when there is no transcripts.csv.gz
├── cells.csv.gz                                # cell centroids
├── cell_boundaries.csv.gz                      # cell outlines
├── analysis/                                   # often shipped as analysis.tar.gz: unpack it
│   ├── clustering/
│   │   └── gene_expression_graphclust/
│   │       └── clusters.csv                    # 10x graph-based clusters
│   ├── umap/
│   │   └── gene_expression_2_components/
│   │       └── projection.csv                  # 10x UMAP (joint runs only)
│   ├── diffexp/  pca/  ...                     # ignored
├── morphology_focus/
│   ├── morphology_focus_0000.ome.tif           # image: dapi
│   ├── morphology_focus_0001.ome.tif           # image: boundary
│   ├── morphology_focus_0002.ome.tif           # image: rna
│   └── morphology_focus_0003.ome.tif           # image: protein
├── morphology.ome.tif                          # image: dapi, only if no focus image exists
├── cell_feature_matrix/  cell_feature_matrix.h5   # ignored
├── nucleus_boundaries.csv.gz                   # ignored
├── experiment.xenium                           # ignored unless you add the H&E image
└── ...                                         # everything else is ignored
```

Paths are relative to `--in-dir`. "Planning" means the moment `run_together` builds its command list, before anything runs; the behaviors in the last column were checked with `--dry-run` on a copy of a Xenium folder with that file removed, except the UMAP row, which is taken from the importer's code.

| Path | Status | Used for | If it is missing |
|---|---|---|---|
| `transcripts.csv.gz`, else `transcripts.parquet`, else `transcripts/transcripts.parquet` (first found wins) | **required** | ingest (`sge_convert`): the molecule table behind every layer | Planning stops: `ERROR: 1 sample(s) have no transcript source: rep1: none of transcripts.csv.gz, transcripts.parquet, transcripts/transcripts.parquet found in <in-dir>` |
| `cells.csv.gz` | optional | ficture-cells: cell points of the `cartloader` and `xeniumranger` layers | Planning prints `WARNING: no cell-level analysis is planned ...`; the run has no cell layers |
| `cell_boundaries.csv.gz` | optional | ficture-cells and cartload: cell outlines of both cell layers | Same warning; no cell layers. Both cell files are needed for any cell layer |
| `analysis/clustering/gene_expression_graphclust/clusters.csv` | optional | ficture-cells: the `xeniumranger` layer (10x clusters) | Single sample: the `xeniumranger` layer is left out, with `NOTE: the platform's cell analysis 'xeniumranger' is not run: sample(s) <id> do not supply the per-cell input it needs: ...` (a packed `analysis.tar.gz` counts as missing; the note then ends with `Its in_dir has analysis.tar.gz but no analysis/ folder: extract it there (tar -xzf analysis.tar.gz) to include the Xenium Ranger clusters.`). Joint run: `NOTE: sample <id>: skipping the per-sample import 'xeniumranger' (import_xenium_cell); missing input role(s): clusters.` |
| `analysis/umap/gene_expression_2_components/projection.csv` | optional, joint runs only | the UMAP of a sample's `xeniumranger` layer | Not checked at planning; the import skips the UMAP with a warning when it runs. A single-sample run computes its own UMAP and never reads this file |
| `morphology_focus/morphology_focus_0000.ome.tif` … `_0003.ome.tif` | optional | images stage: layers `dapi`, `boundary`, `rna`, `protein` | Each missing file is skipped without a message; the others are still imported |
| `morphology_focus.ome.tif` | optional | `dapi` layer, when `morphology_focus_0000.ome.tif` is absent (older outputs) | Falls through to `morphology.ome.tif` |
| `morphology.ome.tif` | optional | `dapi` layer when no focus image exists; the middle z-plane is used | No `dapi` layer, no message |
| `analysis/diffexp/`, `analysis/pca/`, other `analysis/` folders | ignored | Differential expression is recomputed from the transcripts | |
| `cell_feature_matrix/`, `cell_feature_matrix.h5` | ignored | Cell-by-gene counts are rebuilt from the transcripts | |
| `nucleus_boundaries.csv.gz`, `morphology_mip.ome.tif` | ignored | Only cell outlines and the images above are imported | |
| `experiment.xenium` | ignored by default | Read only for the post-Xenium [H&E image](#he-image) | |
| `*.zarr.zip` (`transcripts.zarr.zip`, `cells.zarr.zip`, ...) | ignored | 10x Xenium Explorer files; the Xenium profile never reads them | |

### File contents

All Xenium coordinates (transcripts, cell centroids, outline vertices) are in **µm**, so the profile sets no unit conversion (`sge_convert` uses 1 unit per µm). `--units-per-um` rescales the **transcripts only**; cell centroids and outlines are always read as µm. If a deposit has transcript coordinates in pixels, see [How to define units per µm](../../faq/define_units_per_um.md) and convert the cell files yourself.

The sample rows below are from the 10x human lung cancer dataset unless marked otherwise.

#### Transcripts: `transcripts.csv.gz` or `transcripts.parquet`

Gzipped CSV (comma-separated, header row, quoted text) or Parquet with the same columns; one row per molecule. Many output folders hold both; then `transcripts.csv.gz` is the one read. A parquet file is converted to `transcripts.parquet.csv.gz` inside the ingest folder before it is read.

```text
"transcript_id","cell_id","overlaps_nucleus","feature_name","x_location","y_location","z_location","qv"
281827164036151,133793,1,"Sox10",2350.0232,4153.6846,16.592316,40.0
281827164036152,133793,1,"Sox10",2350.2585,4154.5225,17.237207,10.514394
281827164036164,151216,0,"Sox10",2350.5874,4277.699,14.285685,40.0
```

(These rows are from the starter tutorial's older file, which has no `nucleus_distance`; newer files add it.)

| Column | Meaning | Unit | Used for | Status |
|---|---|---|---|---|
| `x_location`, `y_location` | molecule position | µm | `X`, `Y` of the molecule table | required |
| `feature_name` | gene or control name | | `gene`; each row counts as 1 | required |
| `qv` | Phred-scaled quality value | | rows with `qv` below 20 are dropped at ingest | required |
| `cell_id` | cell the molecule was assigned to | | carried to column 5 of the molecule table; the cell analyses count molecules per cell from it | required by the default column list |
| `z_location` | depth | µm | carried into the molecule table | required by the default column list |
| `overlaps_nucleus` | 1 if inside the nucleus, else 0 | | carried into the molecule table | required by the default column list |
| `nucleus_distance` | distance to the nearest nucleus (newer outputs only) | µm | carried into the molecule table | required by the default column list; leave it out of the list for older files |

The last four columns are the profile's list of carried columns (`ingest.csv_colnames_others`). A file that lacks any listed column stops ingest with `AssertionError: Missing input column(s) (<name>) in the header of the input file`. For a file without `nucleus_distance` (older outputs), give a shorter list as in [Older outputs](#older-outputs-without-nucleus_distance). The dry run does not open the transcript file, so it cannot warn you about a missing column ([Check before you run](#check-before-you-run)). Other columns, such as `transcript_id`, are ignored.

Naming rules the code relies on:

- **Control features are removed at ingest.** Names matching `^(Unassigned|Neg|BLANK|Blank|Intergenic|Deprecated|System|NCS-|NCP-)` are dropped, which covers the 10x families `BLANK_*`, `NegControlProbe_*`, `NegControlCodeword_*`, `UnassignedCodeword_*` and `DeprecatedCodeword_*`. Change it with `--ingest-exclude-feature-regex`.
- **"No cell" ids.** The cell analyses ignore molecules whose `cell_id` is `UNASSIGNED`, `NA`, `0` or `-1`. A Xenium 1.0 output marks unassigned molecules with `-1` and uses integer cell ids; newer outputs use text ids such as `aaaagkdm-1`. Any other value is treated as a cell id.
- The `cell_id` values must be the same strings in the transcripts, `cells.csv.gz`, `cell_boundaries.csv.gz` and `clusters.csv`.

#### Cells: `cells.csv.gz`

Gzipped CSV, header row, one row per cell.

```text
"cell_id","x_centroid","y_centroid","transcript_counts","control_probe_counts","genomic_control_counts","control_codeword_counts","unassigned_codeword_counts","deprecated_codeword_counts","total_counts","cell_area","nucleus_area","nucleus_count","segmentation_method"
"aaaagkdm-1",170.85508728027344,2017.2412109375,1,0,0,0,0,0,1,46.285157930105925,NaN,0,"Segmented by boundary stain (ATP1A1+CD45+E-Cadherin)"
"aaaamcnn-1",141.60569763183594,2481.442138671875,341,0,0,0,0,1,342,111.5359415486455,50.484689332544804,1,"Segmented by boundary stain (ATP1A1+CD45+E-Cadherin)"
```

{%
  include-markdown "../../../includes/includemd_vigenettes_xenium_cells_columns.md"
%}

#### Cell boundaries: `cell_boundaries.csv.gz`

Gzipped CSV, header row, one row per polygon vertex, the vertices of a cell on consecutive rows.

```text
"cell_id","vertex_x","vertex_y","label_id"
"aaaagkdm-1",169.3625,2013.0126,1
"aaaagkdm-1",168.08751,2013.65,1
```

| Column | Meaning | Unit | Used for |
|---|---|---|---|
| `cell_id` | cell the vertex belongs to | | outline id |
| `vertex_x`, `vertex_y` | vertex position | µm | outline shape |

Packaging reads the **first three columns by position** (cell id, x, y), so they must come first and in this order; later columns such as `label_id` (absent in Xenium 1.0 outputs) are ignored. The per-sample import in joint runs reads them by name (`cell_id`, `vertex_x`, `vertex_y`).

#### Clusters: `analysis/clustering/gene_expression_graphclust/clusters.csv`

Plain CSV, header row, two columns.

```text
Barcode,Cluster
aaaagkdm-1,1
aaaamcnn-1,10
```

`Barcode` is the `cell_id`; `Cluster` is the 10x graph-based cluster number, **starting at 1** (a header line is recognized because its second field is not a number). The file must have exactly two columns. The other clusterings under `analysis/clustering/` (k-means) are ignored.

#### UMAP (joint runs only): `analysis/umap/gene_expression_2_components/projection.csv`

Plain CSV with columns `Barcode`, `UMAP-1`, `UMAP-2`. Illustrative row from a Xenium 1.0 output:

```text
Barcode,UMAP-1,UMAP-2
1,-0.4223076558737698,-8.467215893021457
```

#### Morphology image files (OME-TIFF)

OME-TIFF (tiled, pyramidal, 16-bit grayscale). Each file is placed on the µm grid using the pixel size stored in its OME-XML metadata (`PhysicalSizeX`/`PhysicalSizeY`), so keep the original files; a copy re-saved without OME metadata has not been tested. Which stain is behind each file is listed under [Morphology images](#morphology-images).

### If your data is not in the standard layout

Files from GEO, Zenodo or a collaborator often differ from the 10x folder. Typical differences, and what to do:

| What you received | Remedy |
|---|---|
| Files renamed with a sample prefix (`GSM1234567_transcripts.csv.gz`, ...) | (a) link them under their standard names, or (b) name each file with an option |
| Everything flattened into one folder (`clusters.csv` next to `cells.csv.gz`) | (a) recreate the sub-folders, or (b) give `clusters.csv` in a sample-sheet column or with `--list-cluster` |
| `analysis.tar.gz` (how 10x and GEO ship the `analysis/` folder) | unpack it into a folder of its own, then (a) link `clusters.csv` or (b) name it; see the example below |
| `outs.zip` or a `.tar` of the whole folder | unpack: `unzip outs.zip`, `tar -xf <file>.tar`, then use `--in-dir` on the unpacked folder |
| Uncompressed `transcripts.csv` / `cells.csv`, or another compression (`.bz2`, `.xz`) | `gzip transcripts.csv`; `bzip2 -dc transcripts.csv.bz2 \| gzip > transcripts.csv.gz` |
| `cells.parquet`, `cell_boundaries.parquet` instead of `.csv.gz` | (b) name them with `--in-cell-xy` / `--in-cell-boundary` or sheet columns; they are converted to `.csv.gz` automatically. In-dir auto-detection finds only the `.csv.gz` names |
| Only some files deposited | see [What you get from a partial deposit](#what-you-get-from-a-partial-deposit) |
| Renamed transcript columns (`x`, `y`, `gene`, ...) | rename the header, or `--colname-transcript-x/-y/-feature`; see [Renamed columns](#renamed-columns) |
| Transcript table without `qv`, `z_location`, `overlaps_nucleus` or `cell_id` | trim the profile's column list ([Older outputs](#older-outputs-without-nucleus_distance)), or (c) use `--platform generic` |
| Only a cell-by-gene matrix (`cell_feature_matrix.h5`, `matrix.mtx.gz`), no molecule positions | **cannot be used**: every `run_together` analysis starts from molecule coordinates |

The examples below use a GEO-style folder: every file carries the prefix `GSM1234567_`, and the `analysis/` folder is still packed in `analysis.tar.gz`, as GEO and 10x ship it (the file names are illustrative):

```
/data/GSE000000/
├── GSM1234567_transcripts.parquet
├── GSM1234567_cells.csv.gz
├── GSM1234567_cell_boundaries.csv.gz
├── GSM1234567_analysis.tar.gz              # holds analysis/clustering/gene_expression_graphclust/clusters.csv, ...
├── GSM1234567_morphology_focus_0000.ome.tif   # dapi
├── GSM1234567_morphology_focus_0001.ome.tif   # boundary stain
├── GSM1234567_morphology_focus_0002.ome.tif   # interior RNA stain
└── GSM1234567_morphology_focus_0003.ome.tif   # interior protein stain
```

First unpack the archive into a folder of its own, so that the `analysis/` folders of several samples in one GEO series do not land on top of each other. List the archive first: the 10x archive unpacks into a top-level `analysis/` folder, and the paths below assume that.

```bash
G=/data/GSE000000; P=GSM1234567
tar -tzf $G/${P}_analysis.tar.gz | head                     # expect analysis/... paths
mkdir -p $G/${P}_analysis
tar -xzf $G/${P}_analysis.tar.gz -C $G/${P}_analysis
# clusters file: $G/${P}_analysis/analysis/clustering/gene_expression_graphclust/clusters.csv
```

#### (a) Recreate the standard layout with links (preferred)

Make an empty folder, link each file under its standard name, and run as for a 10x folder. Links take no space and leave the download untouched; use `mv` instead of `ln -s` if you prefer to move the files.

```bash
G=/data/GSE000000; P=GSM1234567; X=/data/xenium_${P}
mkdir -p $X/analysis/clustering/gene_expression_graphclust $X/morphology_focus
ln -s $G/${P}_transcripts.parquet     $X/transcripts.parquet
ln -s $G/${P}_cells.csv.gz            $X/cells.csv.gz
ln -s $G/${P}_cell_boundaries.csv.gz  $X/cell_boundaries.csv.gz
ln -s $G/${P}_analysis/analysis/clustering/gene_expression_graphclust/clusters.csv \
      $X/analysis/clustering/gene_expression_graphclust/clusters.csv
for i in 0 1 2 3; do
  ln -s $G/${P}_morphology_focus_000$i.ome.tif $X/morphology_focus/morphology_focus_000$i.ome.tif
done

cartloader run_together --platform 10x_xenium --in-dir $X --out-dir /data/out/${P} --dry-run
```

Use absolute paths in `ln -s`. On a copy of the test folder rearranged this way, the dry run found every file and planned both cell layers (`--out-prefix cartloader`, `--out-prefix xeniumranger`) and the four images (`--img-id dapi`, `boundary`, `rna`, `protein`).

#### (b) Name each file with an option

Without moving anything, name the files directly:

| File | Single-sample option | Sample-sheet column |
|---|---|---|
| transcripts (raw, still to be ingested) | `--raw-transcript` | `raw_transcript` |
| cell centroids | `--in-cell-xy` | `xy` |
| cell outlines | `--in-cell-boundary` | `boundaries` |
| 10x clusters | `--list-cluster <list>`, where `<list>` is a two-column tab-separated file: sample id, path to `clusters.csv` | `clusters` |
| DAPI image | `--image type=dapi,source=<file>` | `dapi` |
| boundary, RNA and protein stains | `--image type=boundary,source=<file>`, `type=rna`, `type=protein` | no column: use `--image` (or an [`--images`](../run_together_images.md) sheet) |

`--raw-transcript` is for the raw Xenium file. The similar-looking `--in-transcript` (sheet column `transcript`) is for a table **already converted** by CartLoader and skips ingest; do not give it a raw Xenium file. A `.parquet` given in any of these is converted to `.csv.gz` (under `tsv/<id>/parquet2csv/`) before use, with a `NOTE:` at planning. The image types `boundary`, `rna` and `protein` give the layer ids and colors of the [Morphology images](#morphology-images) table.

**Paths in a sample sheet.** Give every path in a sheet as an **absolute** path. A relative `raw_transcript` is looked up only in the directory you run the command from, never in `in_dir`: with a relative `raw_transcript` and an `in_dir`, planning stops with `raw_transcript file not found: <name>`. Relative paths in the other columns (`xy`, `boundaries`, `clusters`, `dapi`) are looked up in the working directory first and then in the row's `in_dir`.

With a **one-row sample sheet** (tab-separated, header row), which is an ordinary single-sample run:

```bash
G=/data/GSE000000; P=GSM1234567
C=$G/${P}_analysis/analysis/clustering/gene_expression_graphclust/clusters.csv
printf 'id\traw_transcript\txy\tboundaries\tclusters\tdapi\n' > samples.tsv
printf 'rep1\t%s\t%s\t%s\t%s\t%s\n' \
    $G/${P}_transcripts.parquet $G/${P}_cells.csv.gz $G/${P}_cell_boundaries.csv.gz \
    $C $G/${P}_morphology_focus_0000.ome.tif >> samples.tsv

cartloader run_together --platform 10x_xenium --samples samples.tsv \
    --image type=boundary,source=$G/${P}_morphology_focus_0001.ome.tif \
    --image type=rna,source=$G/${P}_morphology_focus_0002.ome.tif \
    --image type=protein,source=$G/${P}_morphology_focus_0003.ome.tif \
    --out-dir /data/out/${P} --dry-run
```

On the rearranged test copy this dry run printed `NOTE: sample rep1: 'raw_transcript' is a parquet file (...); it will be converted to .../tsv/rep1/parquet2csv/GSM1234567_transcripts.csv.gz ...` and planned `sge_convert ... --in-csv .../parquet2csv/GSM1234567_transcripts.csv.gz`, both cell layers (`--out-prefix cartloader`, `--out-prefix xeniumranger`) and the four images. Several sections are the same sheet with one row per section; an `--image` without a `sample` field then applies to every sample, so use an [`--images`](../run_together_images.md) sheet with a `sample` column instead.

Without a sheet, the single-sample flags do the same; the clusters file goes in through `--list-cluster`:

```bash
printf 'rep1\t%s\n' $C > clusters.list
cartloader run_together --platform 10x_xenium --out-dir /data/out/${P} \
    --raw-transcript $G/${P}_transcripts.parquet \
    --in-cell-xy $G/${P}_cells.csv.gz --in-cell-boundary $G/${P}_cell_boundaries.csv.gz \
    --list-cluster clusters.list \
    --image type=dapi,source=$G/${P}_morphology_focus_0000.ome.tif --dry-run
```

The sample id in the list must be the run's sample id (`rep1` unless you pass `--id`). Leave out `--list-cluster` and the run is planned without the `xeniumranger` layer, with `NOTE: the platform's cell analysis 'xeniumranger' is not run: ...`. The flags can also be combined with `--in-dir`; a flag wins over the auto-detected file. For example, if you unpack `analysis.tar.gz` directly in the flat GEO folder (`tar -xzf $G/${P}_analysis.tar.gz -C $G`), then `--in-dir $G` with `--raw-transcript`, `--in-cell-xy` and `--in-cell-boundary` finds `analysis/.../clusters.csv` by itself and plans both cell layers; the prefixed images are not found that way and still need `--image`. Do this only for one sample per folder, because a second archive unpacked there overwrites the first.

#### Renamed columns

The simplest fix is to give the header its Xenium names, for example:

```bash
gzip -cd GSM1234567_tx.csv.gz | sed '1s/.*/"transcript_id","cell_id","overlaps_nucleus","feature_name","x_location","y_location","z_location","qv"/' | gzip > transcripts.csv.gz
```

Check that the new header has as many names as the file has columns and in the same order. Alternatively, `--colname-transcript-x`, `--colname-transcript-y` and `--colname-transcript-feature` (with `--raw-transcript`) rename the coordinate and gene columns; the dry run then shows `--csv-colname-x x --csv-colname-y y --csv-colname-feature-name gene` on the `sge_convert` line. The `qv` and carried columns have no such flag.

#### (c) Only a molecule table survives: use `--platform generic`

When the deposit has a molecule table but not the columns or files the Xenium profile needs, run it through the [generic platform](../../vignettes/subregion_tutorials/generic.md). For a Xenium-style CSV that kept `cell_id`, `feature_name`, `x_location`, `y_location` and `qv`:

```bash
cat > generic_xenium.json <<'EOF'
{ "ingest": { "extra_flags": ["--csv-delim ,", "--csv-colname-phredscore qv", "--min-phred-score 20"] } }
EOF

cartloader run_together --platform generic --id rep1 \
    --raw-transcript /data/GSE000000/GSM1234567_transcripts.csv.gz \
    --colname-transcript-x x_location --colname-transcript-y y_location \
    --colname-transcript-feature feature_name \
    --colname-transcript-cell cell_id --colname-cell cell_id \
    --config generic_xenium.json --out-dir /data/out/GSM1234567 --dry-run
```

The dry run plans `sge_convert --platform generic ... --csv-colnames-others cell_id --csv-delim , --csv-colname-phredscore qv --min-phred-score 20` and one `cartloader` cell layer clustered from the molecules' `cell_id`. Leave out the two `cell` options if there is no `cell_id` column, and the `qv` flags if there is no `qv`. Compared with the Xenium profile you lose the `xeniumranger` layer, the morphology images (add them with `--image`) and, unless you add `--in-cell-boundary`, the cell outlines. The control-feature filter still applies.

#### What you get from a partial deposit

| Files you have | Layers produced |
|---|---|
| transcripts only | gene points and factors |
| + `cells.csv.gz` and `cell_boundaries.csv.gz` | + the `cartloader` cell layer |
| + `clusters.csv` | + the `xeniumranger` cell layer |
| + morphology OME-TIFFs | + one image layer per file |
| `cells.csv.gz` or `cell_boundaries.csv.gz` alone | no cell layer (both are needed) |

### Check before you run

Add `--dry-run` to your command. It prints every planned command and writes `run_together.resolved.json` in `--out-dir`, without running anything:

```bash
cartloader run_together --platform 10x_xenium \
    --in-dir /data/xenium_lung/outs --out-dir /data/out/xenium_lung \
    -j 8 --threads 8 --dry-run
```

For a complete folder, the output contains these lines (shortened with `...`). The lung `outs/` folder holds both transcript files, so `transcripts.csv.gz` is read; a folder with only the parquet shows `--in-parquet .../transcripts.parquet` instead:

```text
cartloader sge_convert --platform 10x_xenium ... --in-csv /data/xenium_lung/outs/transcripts.csv.gz --csv-colnames-others cell_id z_location overlaps_nucleus nucleus_distance --sge-visual
cartloader run_ficture2_multi_cells --all --out-prefix cartloader ... --list-boundaries ... --list-xy ...
cartloader run_ficture2_multi_cells --all --out-prefix xeniumranger ... --list-cluster ...
cartloader import_image ... --in-img /data/xenium_lung/outs/morphology_focus/morphology_focus_0000.ome.tif ... --img-id dapi ...
```

and `run_together.resolved.json` lists the files found for the sample under `samples[0].roles`:

```json
{
  "xy": "/data/xenium_lung/outs/cells.csv.gz",
  "boundaries": "/data/xenium_lung/outs/cell_boundaries.csv.gz",
  "clusters": "/data/xenium_lung/outs/analysis/clustering/gene_expression_graphclust/clusters.csv"
}
```

| Check | Where | What it means if absent |
|---|---|---|
| `--in-parquet` or `--in-csv` names your transcript file | `sge_convert` line | the wrong file was picked, or planning stopped with the transcript error |
| `--out-prefix cartloader` | `run_ficture2_multi_cells` line | `cells.csv.gz` or `cell_boundaries.csv.gz` was not found; a `WARNING: no cell-level analysis is planned` line is printed; it lists both inputs the layer needs, not which one is missing |
| `--out-prefix xeniumranger` | `run_ficture2_multi_cells` line | `clusters.csv` was not found; a single-sample run prints `NOTE: the platform's cell analysis 'xeniumranger' is not run: ...` |
| one `--img-id` per image | `import_image` lines | that image file was not found |
| `xy`, `boundaries`, `clusters` | `samples[0].roles` in `run_together.resolved.json` | that file was not detected |

**What the dry run cannot see.** Planning checks that files exist; it does not open the transcript file. A transcript table without one of the columns in [File contents](#transcripts-transcriptscsvgz-or-transcriptsparquet), typically `nucleus_distance` in an older output, passes the dry run and stops at ingest with `AssertionError: Missing input column(s) (nucleus_distance) ...`. Look at the header before the run (`gzip -cd transcripts.csv.gz | head -1`) and, if a column is missing, use the config in [Older outputs without `nucleus_distance`](#older-outputs-without-nucleus_distance). For a parquet file, read the header with `python -c "import sys, pyarrow.parquet as pq; print(pq.read_schema(sys.argv[1]).names)" transcripts.parquet`.

After the ingest stage has run, look first in `<out-dir>/tsv/<id>/`: `xy.png` (all molecules drawn; check the tissue shape), `coordinate_minmax.tsv` (the extent should be the section size in µm, not pixels), and `feature.clean.tsv.gz` (genes and their counts; no control names should remain). The molecule table itself is `transcripts.unsorted.tsv.gz`.

---

## Profile defaults

How these defaults are set: [How Each Platform Is Configured](../platform_profiles.md#10x_xenium) prints this profile in full, explains every key, compares it with the other platforms, and shows the same run written as a generic config.

What the Xenium profile does in each stage. The stage table for every platform, with each stage's command, output directory and done flag, is in [How the Pipeline Works](../../vignettes/concepts.md#at-a-glance). Each stage is skipped when its done flag exists, so a rerun continues where the last one stopped.

| Stage | What happens for Xenium | Controlled from run_together by |
|---|---|---|
| **ingest** (`sge_convert`) | Converts the transcripts into one tab-separated molecule table (`X`, `Y`, `gene`, `count`, then `cell_id`, `z_location`, `overlaps_nucleus`, `nucleus_distance`), dropping molecules with `qv` below 20 and control features, and draws `xy.png`. | `--ingest-exclude-feature-regex`, `--units-per-um`; config `ingest.csv_colnames_others`, `ingest.extra_flags` |
| **ficture-hex** (`run_ficture2_multi`) | Learns factors in hexagons of `--width` µm and decodes every molecule. Hexagons with fewer than 50 molecules are not used; genes matching `^(Gm[0-9]|MT-|mt-|Rps|Rpl)` stay in the data but are left out of the models. | `--width`, `--n-factor`, `--min-ct-per-unit-hexagon`, `--exclude-feature-regex`; config `ficture` |
| **ficture-cells** (`run_ficture2_multi_cells`) | Two cell analyses against the model with the most factors: `cartloader` (cells clustered from their molecules) and `xeniumranger` (the 10x clusters). Each gets cell points, outlines, a cluster heat map and a UMAP. | config `cell_analyses` |
| **cartload** (`run_cartload2`) | Packages molecules, factors and cell layers into PMTiles and writes `catalog.yaml`; gene points are split into 500 files. | `--pmtiles-pmpoint` (default), `--bin-count`; config `cartload` |
| **images** (`import_image`) | Converts each morphology image to a colored PMTiles layer. | `--image`, `--images`; config `images` |
| **upload** (opt-in) | Uploads the packaged folder to S3. | `--s3-upload`, `--collection`, `--s3-prefix` |

| Option | Default for Xenium | What it changes |
|---|---|---|
| `--width` | `12` | Hexagon width in µm used to train the factors. Comma-separated for several. |
| `--n-factor` | `12,24,48` | Number of factors. Comma-separated values train one model each. |
| `--id` | `rep1` | Sample id. |
| `--units-per-um` | not set (sge_convert uses 1) | Only for transcript tables that are not in µm (see [File contents](#file-contents)). |
| `--no-ficture` | off | Package transcripts and images only, with no factors and no cell layers (see [Running without factors](#running-without-factors)). |

For when to change `--width` or `--n-factor`, see [Choosing `--width` and `--n-factor`](../../vignettes/concepts.md#choosing-width-and-n-factor).

A run with the defaults lists these layers in `catalog.yaml`:

| Layer | Files (prefix) | From |
|---|---|---|
| Gene points | `genes_all.pmtiles`, `genes_bin*.pmtiles` | transcripts |
| Transcript overview | `sge-mono-dark.pmtiles`, `sge-mono-light.pmtiles` | transcripts |
| Factors | `t12-f12*`, `t12-f24*`, `t12-f48*` (one set per width and factor count) | FICTURE |
| `cartloader` cells | `cartloader-cells.pmtiles`, `cartloader-boundaries.pmtiles`, `cartloader-umap.pmtiles`, ... | cells, boundaries |
| `xeniumranger` cells | `xeniumranger-cells.pmtiles`, `xeniumranger-boundaries.pmtiles`, `xeniumranger-umap.pmtiles`, ... | cells, boundaries, `clusters.csv` |
| Images | `dapi.pmtiles`, `boundary.pmtiles`, `rna.pmtiles`, `protein.pmtiles` | morphology images |

What each file holds is on [Understanding Your Results](../../vignettes/results.md).

---

## Morphology images

Nuclei-only datasets have a DAPI image; datasets made with the multimodal cell segmentation kit have four stains. Each becomes a colored, transparent layer.

| File | Stain (lung example) | Layer id | Color |
|---|---|---|---|
| `morphology_focus/morphology_focus_0000.ome.tif` | DAPI (nuclei) | `dapi` | `0F73E6` (blue) |
| `morphology_focus/morphology_focus_0001.ome.tif` | Boundary stain: ATP1A1 / E-Cadherin / CD45 | `boundary` | `F300A5` (magenta) |
| `morphology_focus/morphology_focus_0002.ome.tif` | Interior RNA stain: 18S | `rna` | `A4A400` (olive) |
| `morphology_focus/morphology_focus_0003.ome.tif` | Interior protein stain: alphaSMA / Vimentin | `protein` | `008A00` (green) |
| `morphology_focus.ome.tif` | DAPI (older outputs, single focus file) | `dapi` | `0F73E6` |
| `morphology.ome.tif` | DAPI 3D z-stack; the middle plane is used | `dapi` | `0F73E6` |

Only one `dapi` layer is made, from the first of `morphology_focus_0000.ome.tif`, `morphology_focus.ome.tif`, `morphology.ome.tif` that exists. The stains behind files `0001` to `0003` depend on the panel and kit; check your run's documentation from 10x.

### Keeping only some channels

To import only the DAPI image, give a config that replaces the profile's image list:

```bash
cat > dapi_only.json <<'EOF'
{ "images": { "replace": [
  { "id": "dapi", "match": "morphology_focus/morphology_focus_0000.ome.tif",
    "kind": "single", "color": "0F73E6", "convert": "ome2png" }
] } }
EOF

cartloader run_together --platform 10x_xenium \
    --in-dir /data/xenium_lung/outs --out-dir /data/out/xenium_lung \
    --config dapi_only.json
```

`"replace"` throws away the profile's list and uses only the entries you give. `match` is the path under `--in-dir`, `color` is the hex color, and `"convert": "ome2png"` says the file is an OME-TIFF. To recolour or add images instead, see [Background Images](../../vignettes/images.md).

### H&E image

10x offers a post-Xenium H&E image for some datasets as two extra downloads: `<name>_he_image.ome.tif` and `<name>_he_imagealignment.csv` (the alignment of the H&E onto the Xenium morphology image). The Xenium profile does not look for them. Copy both into the Xenium folder and add them with a config entry of kind `xenium_hne`:

```json
{ "images": [
  { "id": "hne", "match": "*_he_image.ome.tif", "kind": "xenium_hne",
    "alignment": "*_he_imagealignment.csv",
    "morphology_px_json": "experiment.xenium", "morphology_px_key": "pixel_size" }
] }
```

`alignment` names the alignment CSV. `morphology_px_json` and `morphology_px_key` tell `run_together` where to read the pixel size of the morphology image the alignment refers to (`pixel_size` in `experiment.xenium`). Without the alignment CSV the H&E is not imported, with a `WARNING` at planning. This configuration has been checked with `--dry-run` only, not yet on a real Xenium H&E download. More on images: [Background Images](../../vignettes/images.md).

---

## Common situations

### Older outputs without `nucleus_distance`

The profile carries four extra transcript columns: `cell_id`, `z_location`, `overlaps_nucleus` and `nucleus_distance`. Transcript files from older Xenium versions (for example the Xenium 1.0 mouse brain outputs) have no `nucleus_distance`, and ingest stops with:

```
AssertionError: Missing input column(s) (nucleus_distance) in the header of the input file: [...]
```

Give a config that leaves the column out, and rerun:

```bash
cat > no_nucleus_distance.json <<'EOF'
{ "ingest": { "csv_colnames_others": ["cell_id", "z_location", "overlaps_nucleus"] } }
EOF

cartloader run_together --platform 10x_xenium \
    --in-dir /data/old_xenium/outs --out-dir /data/out/old_xenium \
    --config no_nucleus_distance.json
```

The same list can drop other missing columns (keep `cell_id` first if you want cell layers). The [Xenium starter tutorial](../../vignettes/subregion_tutorials/xenium.md) uses this config for the same reason.

### Changing the quality-score cutoff

Ingest keeps molecules with `qv` of 20 or more. `run_together` has no flag for this cutoff; pass it to the ingest step through `ingest.extra_flags`. This list replaces the profile's own `extra_flags`, so repeat `--sge-visual` to keep the `xy.png` picture:

```json
{ "ingest": { "extra_flags": ["--sge-visual", "--min-phred-score 30"] } }
```

### Running without factors

`--no-ficture` skips factor analysis. The run then packages the transcripts and the morphology images only. **All cell layers are dropped too**, because cell analyses are decoded against a factor model. `run_together` prints a warning if your config also asks for cell analyses, and stops with an error if you combine `--no-ficture` with `--n-factor`, `--project-models` or a `ficture` block in `--config`.

```bash
cartloader run_together --platform 10x_xenium \
    --in-dir /data/xenium_lung/outs --out-dir /data/out/xenium_lung_view \
    --no-ficture
```

---

## Running it

For a standard folder:

```bash
cartloader run_together --platform 10x_xenium \
    --in-dir /data/xenium_lung/outs --out-dir /data/out/xenium_lung -j 8 --threads 8
```

The result is packaged in `cartl/xenium_lung-rep1/` under `--out-dir`: the packaged directory is `cartl/<out-dir name>-<id>/`, shortened to `cartl/<id>/` when the last part of `--out-dir` is the id itself.

- **A walk-through of this command** on the 10x lung dataset, with the options explained: [Single Sample with run_together](../../vignettes/pipelines/run_together.md).
- **Several sections with one shared model**: a sample sheet with one `id` and `in_dir` per row (or the file columns of [(b)](#b-name-each-file-with-an-option)), and `--samples` in place of `--in-dir`; see [Multiple Samples with run_together](../../vignettes/pipelines/run_together_multi.md). Specific to Xenium: the `cartloader` cell analysis is decoded jointly, while the `xeniumranger` clusters are imported per section with `import_xenium_cell` and added to that section's catalog. This import also needs the `transcript_counts` column of `cells.csv.gz`, and it uses the 10x UMAP (`projection.csv`) when present.
- **Uploading the result** (`--s3-upload`, `--collection`, `--s3-prefix`): [Share and Publish](../../vignettes/publish.md#upload-to-aws-s3).
- **Projecting an existing model, adding images or analyses through `--config`**: [Customizing a Run](../../vignettes/customize.md) and [Background Images](../../vignettes/images.md).

---

## See also

- [Specifying Inputs](../run_together_inputs.md) · [Image Modalities](../run_together_images.md) · [run_together reference](../run_together.md)
- [10x Atera](atera.md) · [Generic platform](generic.md)
- [Troubleshooting](../../faq/troubleshooting.md)
- Starter tutorial: [10x Xenium](../../vignettes/subregion_tutorials/xenium.md) · full section: [Single Sample with run_together](../../vignettes/pipelines/run_together.md)

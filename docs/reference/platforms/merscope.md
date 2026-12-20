# Platform: MERSCOPE / MERFISH (`--platform merfish`)

This page explains what `run_together` does with **Vizgen MERSCOPE** data: which files it reads and in what format, how cells are found, how to rearrange data that does not arrive in the standard layout (for example from GEO), how to add the mosaic images, and what comes out.

!!! info "One platform, three names"
    **MERFISH** is the imaging technology, **MERSCOPE** is Vizgen's instrument, and both refer to the same data here. In CartLoader the `run_together` profile is called `merfish` (`--platform merfish`), and the column preset of the ingest step [`sge_convert`](../sge_convert.md) is called `vizgen_merscope` (the profile selects it for you).

A few terms used below:

- **Transcript**: one detected RNA molecule, with its gene and its x/y position in micrometers (µm).
- **Cell boundaries**: polygons outlining each segmented cell.
- **Cell-by-gene matrix**: a table with one row per cell and one column per gene, holding counts.
- **Mosaic image**: a stitched image of one stain (DAPI, PolyT, a cell boundary stain) at one focal plane (z-plane).
- **Factor**: a spatial gene-expression pattern learned by FICTURE. See [How the Pipeline Works](../../vignettes/concepts.md).

For a small worked example on a transcript table alone, see the [MERSCOPE starter tutorial](../../vignettes/subregion_tutorials/merscope.md). A five-section MERFISH example is in [Multiple Samples with run_together](../../vignettes/pipelines/run_together_multi.md).

---

## Expected Input

### What run_together assumes

`run_together` assumes that each sample is delivered as a **MERSCOPE output folder** with the standard file names: `detected_transcripts.csv` (the molecule table, gzip optional) and, for cells, `cell_metadata.csv`, `cell_boundaries.csv` and `cell_by_gene.csv` as plain CSV, plus an `images/` folder with the mosaic TIFFs and `micron_to_mosaic_pixel_transform.csv`. The folder must be unpacked and is given with **`--in-dir`** (or an `in_dir` column of a `--samples` sheet). Unlike most platforms, MERSCOPE files can also be named one by one with `--raw-transcript`, `--in-cell-xy`, `--in-cell-boundary` and `--in-cellxgene` (or the matching sheet columns), so they need not share a folder or keep their standard names. Only the transcript file is required.

Which MERSCOPE software versions write each of these files, and in particular whether they write a boundary CSV with one row per vertex (rather than only a parquet or per-FOV HDF5 files), has not been confirmed here.

### Standard layout

```text
MYSAMPLE/                                    <- --in-dir
├── detected_transcripts.csv                 read: transcripts (or .csv.gz; or transcripts.csv[.gz])
├── cell_metadata.csv                        read if present: cell centres
├── cell_boundaries.csv                      read if present: cell outlines, one row per vertex
├── cell_by_gene.csv                         read if present: cell-by-gene matrix
├── images/                                  not searched: name each file with --image / --images
│   ├── mosaic_DAPI_z3.tif                   one TIFF per stain and z-plane
│   └── micron_to_mosaic_pixel_transform.csv µm -> mosaic pixel transform, needed by every image
└── anything else                            ignored, including cell_boundaries.parquet and *.csv.gz cell files
```

Files are found by exact name directly inside `in_dir` (no globbing, no sub-folders).

| Path in `in_dir` | Status | Used for | If missing |
|---|---|---|---|
| `detected_transcripts.csv.gz`, `detected_transcripts.csv`, `transcripts.csv.gz`, `transcripts.csv` | required (the first one present, in this order, is used; the others are ignored silently) | ingest (`sge_convert`) → the transcript table behind every layer | Stops at planning: `ERROR: 1 sample(s) have no transcript source:` / `rep1: none of detected_transcripts.csv.gz, detected_transcripts.csv, transcripts.csv.gz, transcripts.csv found in <dir>` |
| `cell_boundaries.csv` | optional | ingest: assigns each molecule to the cell containing it (`spatula tsv-add-cell-id`); cell analysis; the cell outline layer | No outline layer. If no other cell source exists either, the planning output says `WARNING: no cell-level analysis is planned (cell analysis 'cartloader' skipped)` |
| `cell_by_gene.csv` | optional | ingest: converted to a matrix folder (`convert_cellxgene`) that drives cell clustering | Clustering uses the boundaries or a transcript cell-id column instead; the same warning if none exists |
| `cell_metadata.csv` | optional | cell centers for the cell point layer | No message. What changes depends on the other cell files; see [What you get from a partial deposit](#what-you-get-from-a-partial-deposit) |
| `cell_metadata.csv.gz`, `cell_boundaries.csv.gz`, `cell_by_gene.csv.gz`, `cell_boundaries.parquet` | not detected | — | **Skipped with no message.** Name them explicitly or rename them ([below](#if-your-data-is-not-in-the-standard-layout)) |
| `images/` | not detected | — | No image layer unless named with `--image` / `--images` ([Images](#images)) |

These rows were checked with `--dry-run` on a mock folder with each file removed, compressed or replaced.

### File contents

All tables are comma-separated text with a header line. A name ending in `.gz` is read as gzip; columns are found by header name.

**Transcripts** (`detected_transcripts.csv`), one row per molecule:

| Column | Meaning | Unit | Used for |
|---|---|---|---|
| `global_x`, `global_y` | position in the whole section; may be negative | µm | `X`, `Y`, used as given |
| `gene` | gene name, or `Blank-<n>` for blank codewords | — | `gene` (each row counts 1) |
| `cell_id` (only in some files) | the cell the molecule was assigned to; `-1` (Vizgen's mark for a molecule outside every cell), `0`, `NA` and `UNASSIGNED` mean "no cell" and are ignored by the cell analysis | — | used automatically when no sample gives boundaries or a matrix, or when named with `--colname-transcript-cell` ([Cell-level analysis](#cell-level-analysis-three-sources)) |

Ignored: the unnamed first column (row index), `barcode_id`, `global_z`, the per-FOV `x` and `y`, `fov`, and any other column.

```text
,barcode_id,global_x,global_y,global_z,x,y,fov,gene
0,22,56.930107,3851.851,5.0,147.80061,1711.9067,0,Adgre1
1,22,183.60107,3874.0085,5.0,1320.6799,1917.0692,0,Adgre1
2,22,59.750736,3666.5576,5.0,132.66754,1844.2372,1,Adgre1
```

(from the MERSCOPE starter data.)

**Cell centers** (`cell_metadata.csv`), one row per cell:

| Column | Meaning | Unit | Used for |
|---|---|---|---|
| first column, unnamed (empty header) | cell id | — | joins the center to the cell |
| `center_x`, `center_y` | cell center | µm | cell point position |

Other columns (`fov`, `volume`, ...) are ignored. The profile expects the first column to have an **empty** header, as in the starter data and the example below. Whether every MERSCOPE software version writes it that way has not been confirmed ([Known Gaps](../../faq/known_gaps.md#platforms)), so check with `head -1 cell_metadata.csv`: if the first column has a name, pass that name with `--colname-xy-cell <name>`. With a wrong name the cell stage stops when it runs with `Column names ... not found in existing metadata file`; the dry run does not open this file.

```text
,fov,volume,center_x,center_y
110883424764611924400221639916314253469,0,432.1,56.8,3852.0
```

(illustrative.)

**Cell boundaries** (`cell_boundaries.csv`), one row per outline vertex:

| Column | Meaning | Unit | Used for |
|---|---|---|---|
| `cell_id` | cell id | — | assigns molecules to cells; outline id |
| `vertex_x`, `vertex_y` | vertex position | µm | point-in-polygon test; outline layer |

The vertices of one cell must be on consecutive rows. The cell outline layer additionally requires `cell_id`, `vertex_x`, `vertex_y` to be the **first three columns, in that order**; `--colname-boundary-*` renames them for the molecule-to-cell assignment only.

```text
cell_id,vertex_x,vertex_y
110883424764611924400221639916314253469,52.1,3848.0
110883424764611924400221639916314253469,61.4,3848.3
110883424764611924400221639916314253469,60.9,3856.2
```

(illustrative.)

**Cell-by-gene matrix** (`cell_by_gene.csv`), one row per cell: first column the cell id (any header), every other column a gene with integer counts. Columns whose name starts with `Blank` are dropped; cells with no counts left are dropped. Values are split on commas without CSV quoting rules.

```text
cell,Gad1,Slc17a7,Blank-1
110883424764611924400221639916314253469,3,0,1
135188247894899244046039873973964001182,0,5,0
```

(illustrative.) Cells are matched across the cell files by id, so `cell_metadata.csv`, `cell_boundaries.csv` and `cell_by_gene.csv` should use the same ids.

**Transform** (`images/micron_to_mosaic_pixel_transform.csv`): see [Images](#images).

**Coordinates and units.** MERSCOPE coordinates are already in µm, and the profile leaves `--units-per-um` at its default of 1. The cell files are never rescaled, so do not pass `--units-per-um` when you also give cell files: it would move the molecules away from the outlines and centers.

**Naming rules the code relies on:**

- The default ingest filter `^(Unassigned|Neg|BLANK|Blank|Intergenic|Deprecated|System|NCS-|NCP-)` drops blank codewords (`Blank-1`, ...) from the transcripts. Change it with `--ingest-exclude-feature-regex`.
- `convert_cellxgene` drops matrix columns starting with `Blank` (case-sensitive).
- Molecules inside no cell polygon get the cell id `UNASSIGNED`.

### If your data is not in the standard layout

Files from GEO, Zenodo or a collaborator often differ from the standard folder. Try the remedies in this order: (a) rebuild the standard layout, (b) name the files, (c) fall back to the transcript table alone.

| How the deposit differs | Remedy |
|---|---|
| Files carry a GSM / sample prefix (`GSM0000009_brain_s1_detected_transcripts.csv.gz`) | Not detected by `--in-dir`. (a) link them to the standard names, or (b) name them with the file flags or sheet columns. |
| Several samples flattened into one folder | (b) a `--samples` sheet with one row per sample and its files in role columns (below), or (a) one folder per sample. |
| Still packed (`.tar.gz`, `.zip`) | Unpack first: `tar -xzf <file>.tar.gz` or `unzip <file>.zip`. |
| Cell files gzip-compressed (`cell_metadata.csv.gz`, ...) | Not detected by `--in-dir`, but readable when named: (b), or rename what `--in-dir` looks for with `{"roles": {"xy": {"file": "cell_metadata.csv.gz"}, "boundaries": {"file": "cell_boundaries.csv.gz"}, "cellxgene": {"file": "cell_by_gene.csv.gz"}}}` in a `--config` file (applies to every sample), or `gunzip` them. |
| Boundaries only as `cell_boundaries.parquet` | Name it explicitly (`--in-cell-boundary`, `boundaries` column, or `{"roles": {"boundaries": {"file": "cell_boundaries.parquet"}}}`). It is converted to CSV first; this works only if the parquet has `cell_id`, `vertex_x`, `vertex_y` as plain columns. A parquet that stores each outline as one geometry value fails at the cell-assignment step. Whether the parquet written by current MERSCOPE software has plain vertex columns has not been confirmed. Otherwise use the matrix as the cell source. |
| Boundaries only as per-FOV HDF5 files | Not read. Use `cell_by_gene.csv` (+ `cell_metadata.csv`) as the cell source. |
| Renamed transcript columns | `--colname-transcript-x`, `-y`, `-feature` (and `-count` if rows carry counts). |
| Renamed cell-file columns | `--colname-xy-cell/-x/-y`; `--colname-boundary-cell/-x/-y` (but see the first-three-columns rule above). |
| Only the cell-by-gene matrix and cell metadata, no molecule table | **Cannot be used**: `run_together` needs per-molecule positions. |

**(a) Rebuild the standard folder.** For a GEO sample deposited as `GSM0000009_brain_s1_detected_transcripts.csv.gz`, `GSM0000009_brain_s1_cell_metadata.csv.gz` and `GSM0000009_brain_s1_cell_by_gene.csv.gz`:

```bash
mkdir -p /data/merscope/brain_s1 && cd /data/merscope/brain_s1
ln -s /data/geo/GSM0000009_brain_s1_detected_transcripts.csv.gz detected_transcripts.csv.gz
gunzip -c /data/geo/GSM0000009_brain_s1_cell_metadata.csv.gz > cell_metadata.csv
gunzip -c /data/geo/GSM0000009_brain_s1_cell_by_gene.csv.gz  > cell_by_gene.csv

cartloader run_together --platform merfish --in-dir /data/merscope/brain_s1 --id brain_s1 \
    --out-dir /data/out/brain_s1 --dry-run
```

The transcript file can stay compressed (a link is enough); the cell files must be plain `.csv` for `--in-dir` to find them.

**(b) Name the files.** For one sample, leave everything where it is:

```bash
cartloader run_together --platform merfish --id brain_s1 --out-dir /data/out/brain_s1 \
    --raw-transcript   /data/geo/GSM0000009_brain_s1_detected_transcripts.csv.gz \
    --in-cell-xy       /data/geo/GSM0000009_brain_s1_cell_metadata.csv.gz \
    --in-cellxgene     /data/geo/GSM0000009_brain_s1_cell_by_gene.csv.gz \
    --in-cell-boundary /data/geo/GSM0000009_brain_s1_cell_boundaries.parquet \
    --dry-run
```

For several samples in one folder, a tab-separated sheet (`--samples merscope.tsv`) with one row each. The columns are named after the roles: `raw_transcript`, `xy` (cell centers), `boundaries`, `cellxgene` (matrix); `run_together` also accepts the aliases `cell_xy`, `cell_boundary` / `cell_boundaries` and `cell_by_gene` for the last three, and `tsv` for `transcript`, but these pages use the role names. Give absolute paths: a relative `raw_transcript` is looked up only in the working directory, and a relative path in another column in the working directory and then in the row's `in_dir`:

```text
id        raw_transcript                                            xy                                                    cellxgene                                            boundaries
brain_s1  /data/geo/GSM0000009_brain_s1_detected_transcripts.csv.gz  /data/geo/GSM0000009_brain_s1_cell_metadata.csv.gz  /data/geo/GSM0000009_brain_s1_cell_by_gene.csv.gz  /data/geo/GSM0000009_brain_s1_cell_boundaries.parquet
brain_s2  /data/geo/GSM0000010_brain_s2_detected_transcripts.csv.gz  /data/geo/GSM0000010_brain_s2_cell_metadata.csv.gz  /data/geo/GSM0000010_brain_s2_cell_by_gene.csv.gz  /data/geo/GSM0000010_brain_s2_cell_boundaries.parquet
```

All three were checked with `--dry-run` on rearranged copies of the mock data. The single-sample command printed, among others:

```text
NOTE: sample brain_s1: 'boundaries' is a parquet file (/data/geo/GSM0000009_brain_s1_cell_boundaries.parquet); it will be converted to /data/out/brain_s1/tsv/brain_s1/parquet2csv/GSM0000009_brain_s1_cell_boundaries.csv.gz with 'cartloader parquet_to_csv_rapid' before it is used.
cartloader sge_convert --platform vizgen_merscope ... --in-csv /data/geo/GSM0000009_brain_s1_detected_transcripts.csv.gz
spatula tsv-add-cell-id ... --boundaries-csv /data/out/brain_s1/tsv/brain_s1/parquet2csv/GSM0000009_brain_s1_cell_boundaries.csv.gz ...
cartloader convert_cellxgene --csv /data/geo/GSM0000009_brain_s1_cell_by_gene.csv.gz --out-dir /data/out/brain_s1/tsv/brain_s1/cellxgene_mex ...
```

(paths changed to the ones above; `...` marks omitted options.)

**(c) Transcript table only.** The `merfish` profile already runs on a transcript file alone (`--raw-transcript <file>`), so you do not need the [generic profile](../../vignettes/subregion_tutorials/generic.md) for MERSCOPE data. What is lost without cell files: the cell outline and cell point layers. If the table has a `cell_id` column, cells are still clustered from it ([below](#cell-level-analysis-three-sources)). Images can still be added if you have the mosaic TIFF and its transform CSV.

#### What you get from a partial deposit

The transcript file is always needed. The cell layers depend on which cell files you have and on whether the transcript table has a `cell_id` column (`gzip -cd detected_transcripts.csv.gz | head -1` shows it). "Any" means the row holds with or without that column.

| Transcript `cell_id` column | `cell_metadata.csv` | `cell_boundaries.csv` | `cell_by_gene.csv` | Cells clustered from | Cell points placed at | Cell outlines |
|---|---|---|---|---|---|---|
| no | any | no | no | **no cell layer**: `WARNING: no cell-level analysis is planned`; the metadata is not used | | |
| yes | no | no | no | the transcript `cell_id` | centers computed from the molecules of each cell | none |
| yes | yes | no | no | the transcript `cell_id` | `center_x`, `center_y` of the metadata | none |
| any | no | yes | no | the boundaries (molecules assigned by `tsv-add-cell-id`) | centers computed from the molecules | yes |
| any | yes | yes | no | the boundaries | the metadata centers | yes |
| any | no | no | yes | the matrix | **no cell points** (no message) | none |
| any | yes | no | yes | the matrix | the metadata centers | none |
| any | no | yes | yes | the matrix | **no cell points** (no message) | yes |
| any | yes | yes | yes | the matrix | the metadata centers | yes |

Every row was checked with `--dry-run`, from which cell inputs reach the `run_ficture2_multi_cells` line (`--list-boundaries`, `--mex-list`, `--list-xy`) and whether `tsv-add-cell-id` and `convert_cellxgene` are planned. With a transcript `cell_id` column and boundaries or a matrix, the planning output adds a `NOTE:` that the column is not used. The two "computed from the molecules" and the two "no cell points" rows follow from the code of `run_ficture2_multi_cells` (a matrix carries no positions), not from a full run.

### Check before you run

Add `--dry-run` to the command. It writes `run_together.mk` and `run_together.resolved.json` in `--out-dir` and prints every command without running any.

1. The `sge_convert` line must end in `--in-csv <your transcript file>`.
2. In `run_together.resolved.json`, each sample's `roles` lists every cell file that was found. For the standard folder:

    ```json
    "roles": {
     "xy": "/data/MYSAMPLE/cell_metadata.csv",
     "boundaries": "/data/MYSAMPLE/cell_boundaries.csv",
     "cellxgene": "/data/MYSAMPLE/cell_by_gene.csv",
     "mex": "/data/out/merscope/tsv/rep1/cellxgene_mex"
    }
    ```

    A cell file missing from `roles` was not detected (check the name and compression).
3. With boundaries there is a `spatula tsv-add-cell-id` line; with a matrix, a `convert_cellxgene` line.
4. Read the `NOTE:` and `WARNING:` lines at the top. `WARNING: no cell-level analysis is planned` means no cell source was found.

After the ingest stage has run, look first at `tsv/<id>/transcripts.unsorted.tsv.gz` (`X`, `Y` in µm, `gene`, `count`), then `tsv/<id>/transcripts.cell_id.tsv.gz` (with boundaries: the same plus `cell_id`; many `UNASSIGNED` values suggest the outlines and molecules do not overlap) and `tsv/<id>/cellxgene_mex/` (with a matrix).

---

## Profile defaults

How these defaults are set: [How Each Platform Is Configured](../platform_profiles.md#merfish) prints this profile in full, explains every key, compares it with the other platforms, and shows the same run written as a generic config.

What the MERSCOPE profile does in each stage. The stage table for every platform is in [How the Pipeline Works](../../vignettes/concepts.md#at-a-glance).

| Stage | What happens for MERSCOPE | Controlled from run_together by |
|---|---|---|
| **ingest** (`sge_convert`, preset `vizgen_merscope`) | Writes the transcript table from `global_x`, `global_y`, `gene` and applies the ingest feature filter. If boundaries are given, each transcript is then assigned to the cell polygon that contains it (`spatula tsv-add-cell-id`). If a cell-by-gene matrix is given, it is converted to a matrix folder (`convert_cellxgene`). A `.parquet` cell file is converted to CSV first. No `xy.png` picture is drawn. | `--colname-transcript-*`, `--ingest-*` filters; config `ingest` |
| **ficture-hex** (`run_ficture2_multi`) | Learns factors in hexagons of `--width` µm (hexagons with fewer than 50 transcripts are not used) and decodes them for every molecule. | `--width`, `--n-factor`, `--min-ct-per-unit-hexagon`; config `ficture` |
| **ficture-cells** (`run_ficture2_multi_cells`) | One cell analysis, `cartloader`, decoded against the model with the most factors, when any cell source is present. | config `cell_analyses` |
| **cartload** (`run_cartload2`) | Packages transcripts, factors and cell layers into PMTiles and writes `catalog.yaml` (gene points split into 500 files). | `--bin-count`; config `cartload` |
| **images** (`import_image`) | None by default; mosaic images are added explicitly (see [Images](#images)). | `--image`, `--images`; config `images` |
| **upload** (opt-in) | Uploads the packaged folder to S3. | `--s3-upload`, `--collection`, `--s3-prefix` |

Defaults: `--width 12`, `--n-factor 12,24,48`, sample id `rep1` (`--id`).

An already-ingested transcript table can be given instead with `--in-transcript` / `transcript` (skips ingest, including the cell-by-gene conversion and the molecule-to-cell assignment).

---

## Cell-level analysis: three sources

Cell analysis runs when **any** of these is present:

| Source | How it works | Given by |
|--------|--------------|---------------|
| **Cell boundaries** | After ingest, each transcript is assigned to the polygon that contains it (transcripts inside no cell become `UNASSIGNED`). Cells are clustered from those per-transcript counts. | `cell_boundaries.csv`, `--in-cell-boundary`, `boundaries` column |
| **Cell-by-gene matrix** | Converted to a matrix folder; cells are clustered directly from it. Works **without** boundaries. | `cell_by_gene.csv`, `--in-cellxgene`, `cellxgene` column |
| **Cell-id column in the transcript file** | Used directly, with no point-in-polygon assignment. | picked up automatically, or `--colname-transcript-cell <name>` |

The transcript's `cell_id` column is picked up automatically only when **no** sample gives boundaries or a matrix and **every** transcript file has the column; the planning output then says:

```
NOTE: the raw transcripts carry a 'cell_id' column and no cell boundaries or cell-by-gene matrix were given: assigning molecules to cells from it (as --colname-transcript-cell cell_id; --colname-transcript-cell none turns this off).
```

When boundaries or a matrix are given, the column is left unused and the planning output says so:

```
NOTE: the raw transcript of sample(s) MYSAMPLE has a 'cell_id' column, which is not used: sample(s) MYSAMPLE give cell boundaries or a cell-by-gene matrix, and their cells are taken from those. Pass --colname-transcript-cell cell_id to assign molecules to cells from the column instead, in every sample.
```

`cell_metadata.csv` (`--in-cell-xy`, `xy` column) adds the cell centers for the cell point layer.

### Source precedence

When more than one source is present, the **clustering** source order is:

**cell-by-gene matrix → transcript `cell_id` → boundary-derived**

- A cell-by-gene matrix, when present, always drives clustering (even alongside boundaries).
- Boundaries, when present, are **still used to draw cell outlines**, whichever source drives clustering.
- `--colname-transcript-cell` skips the point-in-polygon assignment but does **not** override a cell-by-gene matrix.

!!! tip "Nearest-cell fallback"
    Assign a transcript that falls outside every cell to the closest cell within a distance with
    `{ "ingest": { "assign_cell_id": { "expand_um": <µm> } } }` (boundary-based assignment only).

---

## Images

MERSCOPE mosaic images are not detected automatically: name each one explicitly. A MERSCOPE output usually keeps them in an `images/` folder with:

- one TIFF per stain and z-plane, named like `mosaic_DAPI_z3.tif` (stain `DAPI`, plane `3`);
- `micron_to_mosaic_pixel_transform.csv`, the transform from µm to mosaic pixels.

**Every image needs the transform CSV**, given in the `merfish_csv` field (or its synonym `transform`). Without it, the planning output warns that the image `will likely not line up with the transcripts`, and it is placed in its own pixel coordinates. A relative `source` or `merfish_csv` path is looked up in the working directory, then in the sample's `in_dir`.

??? note "What the transform CSV holds"
    The first two rows of an affine matrix, with one space or one comma between values (only these two rows are read):

    ```
    <pixels per µm in x>  0                      <x offset in pixels>
    0                     <pixels per µm in y>   <y offset in pixels>
    ```

    The two off-diagonal values must be `0`: a transform with rotation or shear is rejected.

**Which z-plane?** Each mosaic file is one focal plane, and `run_together` imports exactly the file you name; it does not combine planes. This page gives no advice on which plane to choose ([Known Gaps](../../faq/known_gaps.md#images)).

**Resolution.** The profile shrinks MERSCOPE mosaics 5-fold in each direction (`shrink_factor` 5.0) and imports them in high-memory mode, because full mosaics are very large. Set `shrink_factor` per image to change this, for example `shrink_factor=2` for a sharper (and larger) layer.

**Orientation.** Rotation and flip keys do not apply to single-stain images such as these mosaics; this is not settable from `run_together`.

Image sheet (`--images images.tsv`, tab-separated, with a header):

```
sample    type      source                                      merfish_csv                                                 color
MYSAMPLE  dapi      /data/MYSAMPLE/images/mosaic_DAPI_z3.tif    /data/MYSAMPLE/images/micron_to_mosaic_pixel_transform.csv  -
MYSAMPLE  polyt     /data/MYSAMPLE/images/mosaic_PolyT_z3.tif   /data/MYSAMPLE/images/micron_to_mosaic_pixel_transform.csv  FF8800
```

Or inline for a single sample:

```bash
cartloader run_together --platform merfish \
  --in-dir /data/MYSAMPLE --id MYSAMPLE --out-dir /data/out/merscope \
  --image type=dapi,source=images/mosaic_DAPI_z3.tif,merfish_csv=images/micron_to_mosaic_pixel_transform.csv \
  --image type=polyt,source=images/mosaic_PolyT_z3.tif,color=FF8800,transform=images/micron_to_mosaic_pixel_transform.csv
```

| Field | Meaning |
|---|---|
| `type` | Image type; sets the layer id and default color (`dapi`, `polyt`, `protein`, `cellbound1` … `cellbound3`, …). |
| `source` | The mosaic TIFF. |
| `merfish_csv` or `transform` | The `micron_to_mosaic_pixel_transform.csv` of the same sample. |
| `color` | Hex color; `-` keeps the type's default. |
| `shrink_factor` | Optional; overrides the profile's 5.0. |

See [Background Images](../../vignettes/images.md) and [Image Modalities](../run_together_images.md) for every field and type. These image examples were checked with `--dry-run`; no MERSCOPE run with boundaries and DAPI on a real export is documented yet.

---

## Running it

For a folder with the standard file names:

```bash
cartloader run_together --platform merfish --in-dir /data/MYSAMPLE --id MYSAMPLE \
    --out-dir /data/out/merscope -j 8 --threads 8
```

The result is packaged in `cartl/merscope-MYSAMPLE/` under `--out-dir`: the packaged directory is `cartl/<out-dir name>-<id>/`, shortened to `cartl/<id>/` when the last part of `--out-dir` is the id itself. Instead of `--in-dir`, name the files with `--raw-transcript`, `--in-cell-xy`, `--in-cell-boundary`, `--in-cellxgene` ([(b)](#if-your-data-is-not-in-the-standard-layout)).

- **What each option means, on a small dataset**: the [MERSCOPE starter tutorial](../../vignettes/subregion_tutorials/merscope.md).
- **Several samples with one shared model** (a five-section MERFISH example): [Multiple Samples with run_together](../../vignettes/pipelines/run_together_multi.md). The MERSCOPE-specific points are below.
- **What the run produces**: [Understanding Your Results](../../vignettes/results.md). **Uploading it**: [Share and Publish](../../vignettes/publish.md).
- **The whole run as one JSON file** (`--config run.json` with a `samples` list whose entries take the sheet columns as keys): [Specifying Inputs](../run_together_inputs.md); other changes: [Customizing a Run](../../vignettes/customize.md).

### Several samples (sample sheet)

For standard folders, one `in_dir` per row; a per-row role column overrides an auto-detected file. The sheet is a tab-separated file with a header row; the columns below are aligned with spaces only for display.

```
id      in_dir              raw_transcript           boundaries                   cellxgene
s1      /data/s1
s2      /data/s2                                     /data/s2/bounds.csv
s3                          /data/s3/tx.csv.gz                                    /data/s3/cell_by_gene.csv
```

```bash
cartloader run_together --platform merfish --samples samples.tsv --out-dir /data/out/merscope_joint -j 8
```

Every sample needs a transcript source: a sample with no `in_dir` (like `s3`) gives `raw_transcript` (or an already-ingested `transcript`) plus its role columns explicitly; otherwise the run stops before planning. Give the paths as absolute paths (a relative `raw_transcript` is looked up only in the working directory; other relative paths in the working directory, then in the row's `in_dir`).

The transcript `cell_id` column is used automatically only when **no** sample of the run gives boundaries or a matrix and **every** transcript has the column ([Cell-level analysis](#cell-level-analysis-three-sources)); a sheet in which only some samples qualify gets a `WARNING` and no cells from that column.

#### Mixed joint runs

A joint run may mix cell sources across samples, for example some samples with boundaries and some with only a `cell_by_gene.csv`. Each sample's source is chosen **per sample**, and all are decoded against the shared model and packaged from one call:

```
id      in_dir              boundaries             cellxgene
sA      /data/sA            /data/sA/bounds.csv
sB      /data/sB                                   /data/sB/cell_by_gene.csv
sC      /data/sC            /data/sC/bounds.csv    /data/sC/cell_by_gene.csv
```

Here `sA` clusters from boundaries, `sB` and `sC` from their matrix (with `sC`'s boundaries still drawing outlines), assuming the folders hold no other auto-detected files (a `cell_by_gene.csv` inside `sA`'s `in_dir` would be picked up too).

---

## See also

- [Specifying Inputs](../run_together_inputs.md) · [Image Modalities](../run_together_images.md) · [run_together reference](../run_together.md)
- [Understanding Your Results](../../vignettes/results.md) · [Troubleshooting](../../faq/troubleshooting.md)
- Starter tutorial: [MERSCOPE](../../vignettes/subregion_tutorials/merscope.md)

!!! info "Related guides"
    - Changing defaults such as widths, factor counts or cell analyses: [Customizing a Run](../../vignettes/customize.md).

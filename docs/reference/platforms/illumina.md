# Platform: Illumina StrataMap (`--platform illumina`)

Built-in profile for **Illumina StrataMap**. StrataMap is a sequencing-based spatial platform. Its count data is a **MEX matrix** (`barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz`) whose barcodes carry the spatial position, so no separate positions or scale-factor file is needed. Ingest runs [`sge_convert`](../sge_convert.md) with its `illumina` preset. There are no per-molecule records: each row of the ingested transcript is one barcode position, one gene and its count. Optional cell boundaries turn on a cell-level analysis.

---
## Expected Input

### What run_together assumes

The profile reads a **StrataMap MEX directory**: one unpacked folder holding `barcodes.tsv.gz`, `features.tsv.gz` and `matrix.mtx.gz` under exactly these names, with the coordinates written into each barcode (`SBC:<y>:<x>`). Unlike most profiles, it does **not** assume a vendor folder layout around the MEX: there is no `--in-dir` auto-detection on this platform. You name the MEX directory in the **`mex` column of a sample sheet** (`--samples`, also for a single sample) or the `mex` key of a sample in a `--config` file. Cell boundaries (`boundaries`) and centroids (`xy`) are named the same way. This page does not name the Illumina software that writes these files, because neither the code nor the earlier documentation does.

### Standard layout

A layout that works (only the three MEX files have fixed names; the folder and the cell files can have any name, because every path is given in the sheet):

```text
/data/stratamap/MYSAMPLE/
├── mex/                       <- the `mex` column
│   ├── barcodes.tsv.gz        required
│   ├── features.tsv.gz        required
│   └── matrix.mtx.gz          required
├── cell_boundaries.csv        optional: the `boundaries` column (enables cell analysis)
└── cells.csv                  optional: the `xy` column
```

Any other file in these folders is ignored. Images are never picked up automatically (see [Images](#images)).

| Path | Status | Used for | If it is missing |
|---|---|---|---|
| `mex` column (a directory) | required | ingest: the transcript, and from it every molecule, factor and image layer | **Error at planning**: `no 'mex' input: give it as a 'mex' (or 'mex_dir') column of a --samples sheet; this platform does not look for it inside in_dir`. A `mex` path that does not exist is also caught at planning: `mex input not found: <path>` |
| `<mex>/barcodes.tsv.gz` | required | ingest: X and Y of every barcode | Not checked at planning (a dry run passes). The ingest step stops with `AssertionError: Input file --mex_bcd does not exist: <mex>/barcodes.tsv.gz` |
| `<mex>/features.tsv.gz`, `<mex>/matrix.mtx.gz` | required | ingest: gene names and counts | Same as above (`--mex_ftr`, `--mex_mtx`) |
| `boundaries` column (CSV) | optional | ingest assigns each barcode to a cell (`spatula tsv-add-cell-id`); the `cartloader` cell analysis; the cell-boundary layer | Warning at planning: `no cell-level analysis is planned (cell analysis 'cartloader' skipped) ...`; the run is pixel-level. A path that does not exist is **not** caught at planning: the run fails when ingest reaches `tsv-add-cell-id` |
| `xy` column (CSV) | optional | the cell-point (centroid) positions of the `cartloader` cell analysis | Nothing is reported; the cell analysis still runs and takes cell positions from the cell-tagged transcript |
| `transcript` column | alternative | an already-ingested transcript (see [below](#if-your-data-is-not-in-the-standard-layout)); skips ingest | — |

The three missing-file rows were checked with `--dry-run` on mock data, and the `barcodes.tsv.gz` error with `cartloader sge_convert --platform illumina --dry-run` on an empty directory.

### File contents

**`barcodes.tsv.gz`**: gzip text, one barcode per line, no header. The barcode is split on `:`; field 2 is **Y** and field 3 is **X** (field 1, e.g. `SBC`, is not used).

```text
SBC:686.951:4668.15
SBC:690.2:4670.0
```

StrataMap has shipped two barcode conventions, and they differ by a factor of 1000:

| Barcode | Coordinate unit | `--units-per-um` |
|---|---|---|
| `SBC:433503:2393851` (older) | nanometers | `1000` |
| `SBC:686.951:4668.15` (current) | micrometers | `1` |

You do not need to set the unit. Ingest reads the barcode file and picks the value: a fractional coordinate means micrometers; otherwise coordinates of 100,000 or more mean nanometers. It prints the value it used, for example:

```text
Detected micron barcode coordinates in /data/stratamap/MYSAMPLE/mex/barcodes.tsv.gz: using --units-per-um 1
```

`--units-per-um` (config: `{"ingest": {"units_per_um": 1}}`) always wins over the detection; if it contradicts the file, the run warns and uses your value. When the file has no readable coordinate at all, ingest warns and assumes nanometers. A wrong unit rescales the whole sample by 1000, so compare the printed value with `gzip -cd barcodes.tsv.gz | head`.

**`features.tsv.gz`**: gzip TSV, no header, one gene per line in matrix row order. Column 1 is the feature ID and column 2 the gene name; any further column is ignored. The gene name (column 2) becomes the `gene` of the transcript, so it is what CartoScope shows and what the feature filters match. Illustrative rows:

```text
ENSG00000187634	SAMD11	Gene Expression
ENSG00000188976	NOC2L	Gene Expression
```

**`matrix.mtx.gz`**: gzip Matrix Market coordinate file (features × barcodes). The first value column after the row and column indices is the count. Illustrative:

```text
%%MatrixMarket matrix coordinate integer general
%
33538 1250000 4812734
1 17 1
```

**Cell boundaries** (`boundaries`): comma-separated, with a header row, optionally gzip-compressed (`.csv.gz`), or `.parquet` (converted to `.csv.gz` first). One row per polygon vertex; consecutive rows with the same cell ID form one polygon.

| Column (default name) | Meaning | Unit | Used for |
|---|---|---|---|
| `cell_id` | cell ID | — | assigning barcodes to cells; cell-boundary layer |
| `vertex_x` | vertex X | µm | same |
| `vertex_y` | vertex Y | µm | same |

```text
cell_id,vertex_x,vertex_y
cell_000001,4661.2,684.0
cell_000001,4663.9,684.4
cell_000001,4664.1,688.7
```

(illustrative). The polygons must be in **micrometers**, in the same frame as the barcode coordinates; they are never rescaled. Other column names can be given with `--colname-boundary-cell/-x/-y`, which reach `tsv-add-cell-id`; the cell-boundary layer is still built from the first three columns, so keep them in the order `cell_id`, `vertex_x`, `vertex_y`. GeoJSON boundaries are not read on this platform.

**Cell centroids** (`xy`): comma- or tab-separated with a header row, optionally gzip-compressed. Columns `cell_id`, `X`, `Y` (µm) by default; rename with `--colname-xy-cell/-x/-y`. Other columns are ignored.

```text
cell_id,X,Y
cell_000001,4662.8,686.1
```

(illustrative). How the IDs work:

- After ingest, each barcode inside a polygon gets that polygon's `cell_id`. Barcodes inside no polygon get `UNASSIGNED` and belong to no cell.
- The cell analysis also treats the IDs `NA`, `0` and `-1` as "no cell", so do not use them as real cell IDs.
- The cell IDs in `xy` must match those in `boundaries`.

**Gene names dropped at ingest**: names matching `^(Unassigned|Neg|BLANK|Blank|Intergenic|Deprecated|System|NCS-|NCP-)` are removed from the data (change with `--ingest-exclude-feature-regex`, `''` to keep everything).

### If your data is not in the standard layout

Data downloaded from GEO, Zenodo or a collaborator often differs from the layout above. In order of preference:

**(a) Recreate the layout with links.** Typical cases:

| How the deposit differs | Remedy |
|---|---|
| Files carry a sample prefix (`GSM0000001_S1_barcodes.tsv.gz`) | Link them under the standard names (below) |
| Several samples flattened into one folder | One `mex/` folder of links per sample |
| Still packed (`.tar.gz`, `.tar`) | `tar -xzf <file>.tar.gz -C <dir>` (or `tar -xf`), then check the names |
| Uncompressed (`barcodes.tsv`, `matrix.mtx`) | `gzip -c barcodes.tsv > mex/barcodes.tsv.gz` (likewise for the other two); whether ingest reads uncompressed files under their own names was not tested |
| Boundaries in a different column order or with other names | `--colname-boundary-cell/-x/-y`, or rewrite the CSV as `cell_id,vertex_x,vertex_y` (the cell-boundary layer needs that order) |
| Boundaries in pixels | Rescale to µm yourself; they are not rescaled |

For a GEO series that put every file of sample `S1` into one folder with a `GSM0000001_S1_` prefix:

```bash
G=/data/GSE000000            # the downloaded files
D=/data/stratamap/S1         # the layout to build
mkdir -p "$D/mex"
ln -s "$G/GSM0000001_S1_barcodes.tsv.gz" "$D/mex/barcodes.tsv.gz"
ln -s "$G/GSM0000001_S1_features.tsv.gz" "$D/mex/features.tsv.gz"
ln -s "$G/GSM0000001_S1_matrix.mtx.gz"   "$D/mex/matrix.mtx.gz"
ln -s "$G/GSM0000001_S1_cell_boundaries.csv" "$D/cell_boundaries.csv"
printf 'id\tmex\tboundaries\nS1\t%s\t%s\n' "$D/mex" "$D/cell_boundaries.csv" > samples.tsv
cartloader run_together --platform illumina --samples samples.tsv --out-dir OUT --dry-run
```

**(b) Point at the files where they are.** The MEX file names can be set for the ingest step with `ingest.extra_flags` in a `--config`. These flags apply to every sample of the run, so use this for one sample, or for samples whose files share names. `extra_flags` replaces the profile's list, so repeat `--sge-visual` (which draws `xy.png`):

```json
{
  "platform": "illumina", "out_dir": "OUT",
  "samples": [
    { "id": "S1", "mex": "/data/GSE000000",
      "boundaries": "/data/GSE000000/GSM0000001_S1_cell_boundaries.csv" }
  ],
  "ingest": { "extra_flags": ["--sge-visual",
                              "--mex-bcd GSM0000001_S1_barcodes.tsv.gz",
                              "--mex-ftr GSM0000001_S1_features.tsv.gz",
                              "--mex-mtx GSM0000001_S1_matrix.mtx.gz"] }
}
```

The same list takes `--bcd-delim`, `--icol-bcd-x`, `--icol-bcd-y` for a barcode written differently (defaults `:`, 3, 2), and `--icols-mtx` for another count column. Both (a) and (b) were checked with `--dry-run` on a rearranged copy of the mock data; the unit detection followed the renamed barcode file in both.

Use absolute paths in the sheet and config. A relative path is resolved against the directory you run from first, and only then against `in_dir`.

What does not work on this platform: `--in-dir` (error: `no 'mex' input: ... this platform does not look for it inside in_dir`); `--raw-transcript` (error: `illumina ingest needs the 'mex' role for --in-mex`); a `mex_bcd` / `mex_ftr` / `mex_mtx` triple (error: `illumina ingest expects a single path for the 'mex' role`).

**(c) Only a table survives.** A table with one row per position and gene (X, Y, gene, count) runs on the [generic profile](./generic.md) with `--raw-transcript`; see [the Generic tutorial](../../vignettes/subregion_tutorials/generic.md). A table already in CartLoader's transcript layout can also be given here as a `transcript` column, which skips ingest. What is lost on either route: the automatic unit detection (give `--units-per-um` yourself on the generic profile), and the assignment of positions to cells from `boundaries`. On the generic profile boundaries are drawn but assign nothing; with a `transcript` column here the assignment step is skipped (with a warning). A cell analysis then needs a cell ID already in the table's fifth column.

**Cannot be used:** a cell-by-gene matrix alone, or a MEX whose barcodes carry no coordinates and has no positions table. `run_together` needs a position for every count.

### Check before you run

```bash
cartloader run_together --platform illumina --samples samples.tsv --out-dir OUT --dry-run
```

In the printed commands, confirm:

- the ingest line names your MEX folder: `cartloader sge_convert --platform illumina ... --in-mex /data/stratamap/S1/mex --sge-visual`;
- with boundaries, the next line assigns cells: `spatula tsv-add-cell-id --tsv OUT/tsv/S1/transcripts.unsorted.tsv.gz ... --boundaries-csv /data/stratamap/S1/cell_boundaries.csv --csv-colname-cell-id cell_id --csv-colname-x vertex_x --csv-colname-y vertex_y`;
- a `cartloader run_ficture2_multi_cells ... --list-boundaries ...` line (it also has `--list-xy` when an `xy` file is given). If it is missing, look for the `no cell-level analysis is planned` warning.

`OUT/run_together.resolved.json` lists what each sample resolved to under `samples[].roles` (`mex`, `boundaries`, `xy`). The dry run does not open the MEX files or the boundary file, so a wrong name inside the folder shows up only when ingest runs. To check that step on its own, run with `--only ingest` and inspect:

- the line `Detected ... barcode coordinates in .../barcodes.tsv.gz: using --units-per-um ...` in the log;
- `OUT/tsv/<id>/xy.png`: one pixel per µm, so its size in pixels is the tissue size in µm;
- `OUT/tsv/<id>/coordinate_minmax.tsv` (the X/Y range in µm) and `feature.clean.tsv.gz` (genes and their total counts);
- with boundaries, the fifth column of `OUT/tsv/<id>/transcripts.cell_id.tsv.gz`: mostly `UNASSIGNED` means the polygons are not in the barcode frame or unit.

---
## Profile defaults

How these defaults are set: [How Each Platform Is Configured](../platform_profiles.md#illumina) prints this profile in full, explains every key, compares it with the other platforms, and shows the same run written as a generic config.

FICTURE `width=12`, `n_factor=12,24,48`, single-molecule mode; packaging with `--pmtiles-pmpoint --bin-count 500`; no images. The coordinate unit is detected from the barcodes unless `--units-per-um` (config `ingest.units_per_um`) is given (see [File contents](#file-contents)). The stage table for every platform is in [How the Pipeline Works](../../vignettes/concepts.md#at-a-glance).

---

## Cell-level analysis

Supplying `boundaries` turns on the `cartloader` cell analysis: ingest assigns each barcode to the polygon that contains it, the cells are decoded with `run_ficture2_multi_cells`, and the polygons are packaged as the cell-boundary layer. `xy` adds the cell centroids. Without `boundaries` the run is pixel-level (FICTURE, then packaging). In a joint run, samples with and without boundaries can be mixed; the cell analysis covers the samples that have them.

---

## Images

The profile finds no image. Add histology with an `hne` column in the sample sheet or with [`--image` / `--images`](../run_together_images.md). An `.ome.tif` is placed by the pixel size in its own metadata; any other image needs its µm-per-pixel stated. In a dry run an `hne` column naming an `.ome.tif` shows up as `cartloader image_png2pmtiles --in-img <file> --out-prefix OUT/cartl/<catalog id>/hne ... --georef-detect ome`; for any other file name the `--georef-detect ome` part is absent. Whether StrataMap delivers a registered H&E, and under what name, is not stated here ([Known Gaps](../../faq/known_gaps.md#platforms)).

---

## Running it

There is no single-sample flag for the MEX, so give a one-row sample sheet. The sheet is tab-separated with a header row; the columns below are aligned with spaces only for display.

```
id        mex                              boundaries
MYSAMPLE  /data/stratamap/MYSAMPLE/mex     /data/stratamap/MYSAMPLE/cell_boundaries.csv
```

```bash
cartloader run_together --platform illumina \
    --samples samples.tsv --out-dir OUT
```

The result is packaged in `cartl/<out-dir name>-<id>/` (here `OUT/cartl/OUT-MYSAMPLE/`), shortened to `cartl/<id>/` when the last part of `--out-dir` is the id itself.

- **What the run produces**: [Understanding Your Results](../../vignettes/results.md). **Uploading it**: [Share and Publish](../../vignettes/publish.md).
- **The whole run as one JSON file** (a `samples` list whose entries take the sheet columns as keys): [Specifying Inputs](../run_together_inputs.md); other changes: [Customizing a Run](../../vignettes/customize.md).

### Several samples (sample sheet)

One joint FICTURE model across the samples sharing `--out-dir` ([Multiple Samples with run_together](../../vignettes/pipelines/run_together_multi.md)). The columns are the role names `mex`, `boundaries` and `xy`; the aliases `mex_dir`, `cell_boundary` / `cell_boundaries` and `cell_xy` are accepted too.

```
id      mex                       boundaries                              xy
s1      /data/stratamap/s1/mex    /data/stratamap/s1/cell_boundaries.csv  /data/stratamap/s1/cells.csv
s2      /data/stratamap/s2/mex
```

```bash
cartloader run_together --platform illumina \
    --samples samples.tsv --out-dir OUT -j 8
```

A sample without a `boundaries` file, like `s2` here, gets no cell layer; the planning output says so (`WARNING: sample(s) s2 get no cell layer from cell analysis 'cartloader', which cover(s) sample(s) s1 only ...`), and the other samples keep theirs.

---

## See also

- [Specifying Inputs](../run_together_inputs.md) · [Image Modalities](../run_together_images.md) · [Overview](../run_together.md) · [Supported Platforms](../supported_platforms.md)
- [`sge_convert`](../sge_convert.md): barcode and MEX parsing details.
- Related sequencing-based platform: [Seq-Scope](./seqscope.md).

!!! info "Related guides"
    - What each stage does: [How the Pipeline Works](../../vignettes/concepts.md).
    - After the run: [Understanding Your Results](../../vignettes/results.md), [Share and Publish](../../vignettes/publish.md).
    - Changing defaults: [Customizing a Run](../../vignettes/customize.md).
    - A failed run: [Troubleshooting](../../faq/troubleshooting.md).

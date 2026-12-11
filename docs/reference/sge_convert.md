# Spatial Gene Expression Format Conversion

## Overview

SGE datasets vary widely in format and resolution across platforms. Since `FICTURE` requires SGE in a specific format, `CartLoader` provides the `sge_convert` module to standardize raw, platform-specific SGE into a FICTURE-compatible format (coordinates in µm).

!!! tip "Run by `run_together`"
    [`run_together`](./run_together.md) calls `sge_convert` in its `ingest` stage for every sample, with per-platform settings from the platform profile, and writes the result to `<out-dir>/tsv/<sample>/`. CosMx SMI and 10x Atera are ingested with their own reformat commands instead, and a sample given as an already-converted transcript (`--in-transcript`, or a `transcripts.tsv.gz` found by the `generic` platform) skips this stage. See [How `run_together` runs this stage](#how-run_together-runs-this-stage).

!!! question
    - [How do I define scaling (`--units-per-um`) for `sge_convert`?](../faq/define_units_per_um.md)

---
## Requirements

The input (raw, platform‑specific SGE) must provide at least:

* Spatial coordinates (X, Y)
* Feature names (such as gene symbols)
* Expression counts (optional for CSV/TSV input; each row counts as 1 when no count column is given)

!!! info "Platform Compatibility"

    | Source                                                                            | `--platform`      | Input flags                                                                 |
    |-----------------------------------------------------------------------------------|-------------------|-----------------------------------------------------------------------------|
    | [10x Visium HD](https://www.10xgenomics.com/platforms/visium)                     | `10x_visium_hd`   | `--in-mex` and `--pos-parquet` (required); `--scale-json` (recommended)     |
    | [Seq-Scope](https://www.nature.com/articles/s41596-024-01065-0)                   | `seqscope`        | `--in-mex`, **or** `--in-csv` (raw per-molecule TSV)                        |
    | Illumina StrataMap                                                                | `illumina`        | `--in-mex` (coordinates are embedded in the barcodes)                       |
    | [10x Xenium](https://www.10xgenomics.com/platforms/xenium)                        | `10x_xenium`      | `--in-csv` **or** `--in-parquet` (not both)                                 |
    | [Stereo-seq](https://www.bgi.com/global/service/spatial-transcriptome-stereo-seq) | `bgi_stereoseq`   | `--in-csv`                                                                  |
    | [CosMx SMI](https://nanostring.com/products/cosmx-spatial-molecular-imager)       | `cosmx_smi`       | `--in-csv`                                                                  |
    | [Vizgen MERSCOPE](https://vizgen.com/merscope-ultra/)                             | `vizgen_merscope` | `--in-csv`                                                                  |
    | [Pixel-seq](https://www.cell.com/cell/fulltext/S0092-8674(22)01367-8)             | `pixel_seq`       | `--in-csv`                                                                  |
    | Nova-ST                                                                           | `nova_st`         | `--in-csv`                                                                  |
    | Generic CSV/TSV input <sup>1</sup>                                                | `generic`         | `--in-csv`                                                                  |

    <sub><sup>1</sup>: For SGE from platforms not explicitly supported, or from custom/preprocessed sources. The default columns are `X`, `Y`, `gene` in a tab-delimited file; override them with the `--csv-*` options.

!!! info "Pre-installed tools"
    * `gzip` (or `pigz`).
    * `spatula`: required for every MEX conversion (`10x_visium_hd`, `illumina`, and `seqscope` with `--in-mex`) and for `--sge-visual`. Defaults to the repository submodule (`<cartloader_dir>/submodules/spatula/bin/spatula`).
    * Parquet input (`--in-parquet`, `--pos-parquet`): converted with `cartloader parquet_to_csv_rapid` (Python `polars` + `pigz`), or with `parquet-tools` when `--use-parquet-tools` is set.
    * `--filter-by-density`: the `ficture` Python package (installed with CartLoader), which provides `ficture filter_by_density`.
    * `--north-up`: `gdal_translate` and `gdalwarp`.

---

## Actions

!!! warning "Action Specifications"
    SGE conversion always runs. `--filter-by-density` and `--sge-visual` are optional add-ons.

### SGE Conversion (always runs)
Converts the input into a FICTURE-compatible transcript TSV, rescaling coordinates to µm (`--units-per-um`). The result is one line per molecule (or per bin, for binned platforms) with X, Y, gene and count, plus any extra columns kept with `--csv-colnames-others`. Feature filters (lists or regexes) and, for 10x Xenium, a Phred quality filter are applied during conversion.

### Density-based Filtering (`--filter-by-density`)
Identifies tissue regions from transcript density and spatial structure (`ficture filter_by_density`) and writes a filtered SGE alongside the unfiltered one. **Not reachable from `run_together`**: its later stages read the unfiltered SGE (see [How `run_together` runs this stage](#how-run_together-runs-this-stage)).

### SGE Visualization (`--sge-visual`)
Draws a monochrome image of the transcript positions with `spatula draw-xy`. Add `--north-up` to also write a georeferenced, north-up GeoTIFF (Y increases northward, X eastward). With `--filter-by-density`, both the unfiltered and the filtered SGE are drawn.

---
## How `run_together` runs this stage

### Platforms

| `run_together --platform` | `sge_convert --platform` | Inputs `run_together` passes | Notes |
|---|---|---|---|
| `10x_xenium` | `10x_xenium` | `--in-csv <in-dir>/transcripts.csv.gz` (else `transcripts.parquet`, as `--in-parquet`) | Keeps the extra columns `cell_id`, `z_location`, `overlaps_nucleus`, `nucleus_distance`; the Phred filter (`qv` ≥ 20) applies; `--sge-visual` |
| `10x_visium_hd` | `10x_visium_hd` | `--in-mex`, `--pos-parquet` and `--scale-json` from `<in-dir>/binned_outputs/square_002um/` | `--sge-visual --scale-xy 2.0` (the `xy.png` image at 2 µm per pixel) |
| `merfish` | `vizgen_merscope` | `--in-csv <in-dir>/detected_transcripts.csv.gz` (or `detected_transcripts.csv`, `transcripts.csv.gz`, `transcripts.csv`) | When no cell boundaries or cell-by-gene matrix are given and the transcripts have a `cell_id` column, it is kept (`--csv-colnames-others cell_id`) for the cell analysis |
| `seqscope` | `seqscope` | `--in-mex <in-dir>`, or `--in-csv` with `--raw-transcript` | `--units-per-um 1000 --icols-mtx 2 --sge-visual` |
| `illumina` | `illumina` | `--in-mex` from the sample's `mex` input | `--sge-visual`; units per µm detected from the barcodes |
| `stereoseq` | `bgi_stereoseq` | `--in-csv` with the bin-1 GEM that SAW expands from the `.tissue.gef` | `--csv-colname-feature-name geneName --csv-colname-count ExonCount --units-per-um 2 --csv-comment` |
| `generic` | `generic` | `--in-csv` with `--raw-transcript` | Column names from the `--colname-transcript-*` flags |
| `cosmx_smi`, `10x_atera` | – | – | Ingested by [`reformat_cosmx`](./reformat_cosmx.md) / `reformat_atera`, not by `sge_convert` |

`run_together` has no platform profile for Pixel-seq or Nova-ST. For those, use `--platform generic` with `--raw-transcript` and the `--colname-transcript-*` flags (and `--units-per-um` if the coordinates are not in µm).

### What `run_together` passes

| Stage option | Value in a `run_together` run | How to change it from `run_together` |
|---|---|---|
| `--platform` | from the profile (table above) | `--platform` of `run_together` |
| `--out-dir` | `<out-dir>/tsv/<sample>` | fixed |
| `--in-csv`, `--in-mex`, `--in-parquet`, `--pos-parquet`, `--scale-json` | found in `--in-dir` (table above) | `--raw-transcript`, or columns of the `--samples` sheet (see [`run_together` inputs](./run_together_inputs.md)) |
| `--csv-colname-x`, `--csv-colname-y`, `--csv-colname-feature-name`, `--csv-colname-count` | platform defaults (table below) | `--colname-transcript-x`, `-y`, `-feature`, `-count`; config `ingest.csv_colnames` |
| `--csv-colnames-others` | the profile's extra columns (Xenium: see above) | `--colname-transcript-cell` adds a cell-ID column; config `ingest.csv_colnames_others` |
| `--exclude-feature-regex` | always passed: the run's `--ingest-exclude-feature-regex`, which by default drops negative controls, blanks and unassigned or deprecated codewords (the exact pattern is in `run_together --help`). It replaces this stage's per-platform default | `--ingest-exclude-feature-regex` (`''` keeps every feature) |
| `--include-feature-regex`, `--include-feature-list`, `--exclude-feature-list` | not passed | `--ingest-include-feature-regex`, `--ingest-include-feature-list`, `--ingest-exclude-feature-list` |
| `--units-per-um` | the profile's value, else this stage's platform default | `--units-per-um`; config `ingest.units_per_um` |
| `--jitter-xy` | off | `--jitter-xy`; config `ingest.jitter_xy` |
| `--n-jobs` | `run_together` `-j` | `-j` |
| `--gzip`, `--pigz-threads` | `pigz`, `run_together` `--threads` | `--threads` (for `--pigz-threads`) |
| `--sge-visual`, `--scale-xy`, `--icols-mtx`, `--csv-comment` and other options | the profile's `ingest.extra_flags` (table above) | config `ingest.extra_flags` |
| `--filter-by-density` and its options | not used | **not reachable from `run_together`**, see below |

`ingest.extra_flags` in a `--config` file is a list of raw options appended to this stage's command. The list **replaces** the profile's list, so repeat the profile's flags you want to keep (for example `--sge-visual`). Do not change the output file or column names this way (`--out-transcript`, `--out-feature`, `--out-minmax`, `--colname-x` and the other output options): the later stages expect the defaults. Example, raising the Xenium quality cutoff to 30 and keeping the image:

```json
{ "ingest": { "extra_flags": ["--sge-visual", "--min-phred-score 30"] } }
```

!!! warning "Density-based filtering is not reachable from `run_together`"
    `run_together` never passes `--filter-by-density`. Even if you add it through `ingest.extra_flags`, the filtered files are written beside the unfiltered ones (with the `filtered.` prefix) and every later stage still reads the unfiltered `transcripts.unsorted.tsv.gz`. To keep only the molecules inside the tissue, or inside any region, give `run_together` a polygon instead: `--geojson region.geojson` (or a `geojson` column in the sample sheet). The polygon is in the µm coordinates of the converted transcripts, and the molecules inside it are written to `<out-dir>/tsv/<sample>/transcripts.roi.tsv.gz`, which the later stages then use.

### Example: a MERSCOPE run with renamed columns

```bash
cartloader run_together \
    --platform merfish \
    --raw-transcript /path/to/region_0/detected_transcripts.csv.gz \
    --colname-transcript-x global_x \
    --colname-transcript-y global_y \
    --colname-transcript-feature gene \
    --ingest-exclude-feature-regex '^(Blank-|NegCon)' \
    --out-dir /path/to/out/merscope_r0
```

| Flag | What it does |
|---|---|
| `--platform merfish` | Uses the MERSCOPE profile; this stage runs with `--platform vizgen_merscope`. |
| `--raw-transcript` | The transcript CSV, named explicitly instead of being found in `--in-dir`. |
| `--colname-transcript-x`, `-y`, `-feature` | Column names of X, Y and gene in that CSV (the values shown are the MERSCOPE defaults; change them if your file differs). |
| `--ingest-exclude-feature-regex` | Drops blank and negative-control codewords from the data itself. |
| `--out-dir` | This stage writes to `<out-dir>/tsv/rep1/`. |

### The command `run_together` writes

You do not run this stage yourself; `run_together --dry-run` prints the command. For a single-sample Visium HD run with `--out-dir out` it is (input paths shortened):

```bash
cartloader sge_convert --platform 10x_visium_hd --out-dir out/tsv/rep1 --n-jobs 1 \
    --pigz-threads 4 --gzip pigz \
    --exclude-feature-regex "^(Unassigned|Neg|BLANK|Blank|Intergenic|Deprecated|System|NCS-|NCP-)" \
    --scale-json <in-dir>/binned_outputs/square_002um/spatial/scalefactors_json.json \
    --in-mex <in-dir>/binned_outputs/square_002um/filtered_feature_bc_matrix/ \
    --pos-parquet <in-dir>/binned_outputs/square_002um/spatial/tissue_positions.parquet \
    --sge-visual --scale-xy 2.0
```

The `xy.png` written by `--sge-visual` is a quick check that ingest worked: it should show the outline of your tissue.

??? note "Stage command examples for each input type"
    These show the options of the stage for each input type. `run_together` builds the equivalent commands for you.

    **Seq-Scope (MEX)**
    ```bash
    cartloader sge_convert \
        --platform seqscope \
        --in-mex /path/to/input/mex/dir \
        --units-per-um 1000 \
        --icols-mtx 1 \
        --colname-count count \
        --out-dir /path/to/output/dir \
        --sge-visual \
        --north-up
    ```

    For the raw per-molecule Seq-Scope TSV, pass `--in-csv /path/to/raw.tsv.gz` instead of `--in-mex` (no `--units-per-um` needed: the TSV route defaults to `1000`).

    **10x Visium HD**
    ```bash
    cartloader sge_convert \
        --platform 10x_visium_hd \
        --in-mex /path/to/binned_outputs/square_002um/filtered_feature_bc_matrix \
        --pos-parquet /path/to/binned_outputs/square_002um/spatial/tissue_positions.parquet \
        --scale-json /path/to/binned_outputs/square_002um/spatial/scalefactors_json.json \
        --exclude-feature-regex '^(BLANK|NegCon|NegPrb)' \
        --out-dir /path/to/output/dir \
        --sge-visual
    ```

    **Illumina StrataMap**
    ```bash
    cartloader sge_convert \
        --platform illumina \
        --in-mex /path/to/input/mex/dir \
        --out-dir /path/to/output/dir
    ```

    The barcode delimiter (`:`), the coordinate fields (x = field 3, y = field 2) and `--units-per-um` (nanometer vs. micron barcodes) are set automatically.

    **TSV/CSV input** (every CSV/TSV platform). Below converts a Stereo-seq GEM file (500 nm bins, i.e. 2 units per µm; `--csv-comment` skips the `#` metadata lines at the top of the file):
    ```bash
    cartloader sge_convert \
        --platform bgi_stereoseq \
        --in-csv /path/to/input.gem.gz \
        --csv-comment \
        --units-per-um 2 \
        --out-dir /path/to/output/dir \
        --exclude-feature-regex '^(mt-|Gm[0-9])' \
        --sge-visual
    ```

!!! warning "Verify Your Input Structure"
    Always check the column names and delimiter of your input. If they differ from the platform defaults below, override them with the `--csv-*` options (and `--min-phred-score` for quality filtering).

!!! info "Platform-specific Default Settings (CSV/TSV input)"

    | Platform                     | `--csv-comment`<sup>1</sup> | `--csv-delim` | `--csv-colname-x` | `--csv-colname-y` | `--csv-colname-count` | `--csv-colname-feature-name` |
    |------------------------------|-----------------------------|---------------|-------------------|-------------------|-----------------------|------------------------------|
    | 10x Xenium<sup>2</sup>       | `False`                     | `,`           | `x_location`      | `y_location`      | -                     | `feature_name`               |
    | Stereo-seq                   | `False`                     | `\t`          | `x`               | `y`               | `ExonCount`           | `geneName`                   |
    | CosMx SMI<sup>3</sup>        | `False`                     | `,`           | `x_global_px`     | `y_global_px`     | -                     | `target`                     |
    | MERSCOPE                     | `False`                     | `,`           | `global_x`        | `global_y`        | -                     | `gene`                       |
    | Pixel-seq                    | `False`                     | `\t`          | `xcoord`          | `ycoord`          | -                     | `geneName`                   |
    | Nova-ST                      | `True`                      | `\t`          | `x`               | `y`               | `MIDCount`            | `geneID`                     |
    | Seq-Scope (`--in-csv`)<sup>4</sup> | `False`               | `\t`          | `X`               | `Y`               | `gn`                  | `gene`                       |
    | Generic                      | `False`                     | `\t`          | `X`               | `Y`               | -                     | `gene`                       |

    `-`: no count column; each row counts as 1. With a count column, rows whose count is 0 are dropped.

    <sub><sup>1</sup> `--csv-comment`: if `True`, lines starting with `#` are skipped. Without it, a `#`-prefixed header line (e.g. the Seq-Scope TSV's `#lane ...`) is read as the header with the `#` stripped.</sub>

    <sub><sup>2</sup> 10x Xenium also defaults to `--csv-colname-phredscore qv`, `--min-phred-score 20`, and `--exclude-feature-regex '^(BLANK|Blank-|Deprecated|Intergenic|NegCon|Unassigned)'`. In a `run_together` run the regex is replaced by the run's ingest exclude regex; the Phred filter stays.</sub>

    <sub><sup>3</sup> CosMx global coordinates are in pixels, so set `--units-per-um` to pixels per µm. `run_together` ingests CosMx with [`reformat_cosmx`](./reformat_cosmx.md) instead.</sub>

    <sub><sup>4</sup> The Seq-Scope TSV route also defaults to `--units-per-um 1000` and `--csv-colnames-positive lane tile X Y`.</sub>

---
## Parameters

Below are the core parameters. See more details in the collapsible sections below. An option marked *(run_together: ...)* is set by `run_together` as described. The other options are not set by `run_together`; you can add them with the `ingest.extra_flags` config list (see [How `run_together` runs this stage](#how-run_together-runs-this-stage)), except the density-filtering options, which have no effect on a `run_together` run.

### SGE Conversion Parameters

* `--platform` (str, required): Source platform. Options: `10x_visium_hd`, `seqscope`, `illumina`, `10x_xenium`, `bgi_stereoseq`, `cosmx_smi`, `vizgen_merscope`, `pixel_seq`, `nova_st`, `generic`. *(run_together: from `--platform`, see [Platforms](#platforms))*
* `--out-dir` (str, required): Output directory. *(run_together: `<out-dir>/tsv/<sample>`)*
* `--in-mex` (str): Input MEX directory (platforms: `10x_visium_hd`, `seqscope`, `illumina`; default: current working directory).
* `--in-csv` (str): Input CSV/TSV (CSV/TSV platforms; for `seqscope` it selects the raw per-molecule TSV route instead of `--in-mex`).
* `--in-parquet` (str): Input transcript parquet (platform: `10x_xenium` only). On any other platform `sge_convert` stops with `ERROR: --in-parquet is supported only for --platform 10x_xenium. Convert it first (cartloader parquet_to_csv_rapid --in-parquet X --out-csv-gz Y.csv.gz) and pass --in-csv Y.csv.gz --csv-delim ,`. *(run_together: a parquet `raw_transcript` on any platform is converted this way for you and passed as `--in-csv ... --csv-delim ,`)*
* `--pos-parquet` (str): Position parquet with spatial coordinates (platform: `10x_visium_hd`, required; typical: `tissue_positions.parquet`).
* `--scale-json` (str): Scale JSON; sets `--units-per-um` to `1 / microns_per_pixel` (platform: `10x_visium_hd`; typical: `scalefactors_json.json`).
* `--units-per-um` (float): Coordinate units per µm in the input (default: `1`). Platform defaults: `1000` for the Seq-Scope TSV route; for `illumina` it is **detected from the barcode file** (`1000` for nanometer barcodes such as `SBC:433503:2393851`, `1` for micron barcodes such as `SBC:686.951:4668.15`), and an explicit value overrides the detection (a contradicting value is reported as a warning). For `10x_visium_hd`, `--scale-json` takes precedence over this flag. *(run_together: `--units-per-um`, config `ingest.units_per_um`; passed only when the profile or you set it)*

### Feature Filtering Parameters

* `--include-feature-regex` (regex): Keep only features whose name matches. *(run_together: `--ingest-include-feature-regex`)*
* `--exclude-feature-regex` (regex): Drop features whose name matches (default for `10x_xenium`: `'^(BLANK|Blank-|Deprecated|Intergenic|NegCon|Unassigned)'`; none for other platforms). Pass `''` to disable the default. *(run_together: `--ingest-exclude-feature-regex`; always passed)*
* `--include-feature-list` (str): File listing the feature names to keep (one per line). *(run_together: `--ingest-include-feature-list`)*
* `--exclude-feature-list` (str): File listing the feature names to drop (one per line). *(run_together: `--ingest-exclude-feature-list`)*

Regexes use **substring (search)** semantics, so anchor them with `^`/`$` as needed. On the MEX platforms (`10x_visium_hd`, `illumina`, and `seqscope` with `--in-mex`), filtering runs inside `spatula convert-sge`, which accepts at most one include-type and one exclude-type filter: combining a list and a regex of the same polarity is an error there. Merge them into one list with [`cartloader feature_select`](./feature_customization.md). On the CSV/TSV platforms all four filters combine.

`run_together` checks this while planning. On a MEX platform, an `--ingest-exclude-feature-list` replaces the default exclude regex, with `NOTE: the default ingest exclude regex is not applied on <platform>: an --ingest-exclude-feature-list is given and this platform takes one exclude filter.` A list together with a regex you gave yourself stops the run: `ERROR: --ingest-exclude-feature-list and --ingest-exclude-feature-regex cannot be combined on platform '<platform>' (spatula convert-sge takes one exclude filter). Use one, or merge them into one list with 'cartloader feature_select'.` (the same for `include`).

??? note "Auxiliary SGE Conversion Parameters"

    Recommend to use the default values; override only if needed. See more details by running:
    ```bash
    cartloader sge_convert --help
    ```

    **Auxiliary Input MEX Parameters** (`10x_visium_hd`, `seqscope`, `illumina`):

    * `--mex-bcd`, `--mex-ftr`, `--mex-mtx` (str): File names of barcodes, features and matrix inside `--in-mex` (defaults: `barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz`).
    * `--icols-mtx` (int): 1-based index of the count column to use in the matrix file (default: 1).
    * `--icol-ftr-id`, `--icol-ftr-name` (int): 1-based columns of feature ID and name in the feature file (defaults: 1, 2).
    * `--icol-bcd-barcode` (int): 1-based column of the barcode in the barcode file (platform: `seqscope`; default: 1).
    * `--icol-bcd-x`, `--icol-bcd-y` (int): 1-based column (Seq-Scope) or barcode field (Illumina) holding X and Y (defaults: 6 and 7 for `seqscope`; 3 and 2 for `illumina`).
    * `--bcd-delim` (str): Delimiter splitting an Illumina barcode into fields (platform: `illumina`; default: `:`).
    * `--pos-colname-barcode`, `--pos-colname-x`, `--pos-colname-y` (str): Columns of `--pos-parquet` (platform: `10x_visium_hd`; defaults: `barcode`, `pxl_col_in_fullres`, `pxl_row_in_fullres`).
    * `--pos-delim` (str): Delimiter of the converted position file (platform: `10x_visium_hd`; default: `,`).
    * `--allow-duplicate-gene-names` (flag): Allow duplicate gene names (platform: `10x_visium_hd`).
    * `--keep-mismatches` (flag): Keep barcodes that did not match a spatial position (X = Y = 0); by default they are dropped by `cartloader sge_drop_mismatches` (platform: `seqscope` with `--in-mex`; for debugging).

    **Auxiliary Input CSV/TSV Parameters** (defaults per platform: see the table above):

    * `--csv-comment` (flag): Skip lines starting with `#`. If the columns you asked for are then not in the first remaining line, but are all in the last leading `#` line (a header written as `#geneID<TAB>x<TAB>y<TAB>MIDCount`), that line is used as the header and a `NOTE: --csv-comment skips '#' lines, so the column names are taken from the last leading '#' line: [...]` is printed.
    * `--csv-delim` (str): Delimiter of the input file.
    * `--csv-colname-x`, `--csv-colname-y` (str): Columns of X and Y coordinates. *(run_together: `--colname-transcript-x`, `--colname-transcript-y`)*
    * `--csv-colname-count` (str): Column of the expression count. Without it, each row counts as 1. *(run_together: `--colname-transcript-count`)*
    * `--csv-colname-feature-name` (str): Column of the gene name. *(run_together: `--colname-transcript-feature`)*
    * `--csv-colnames-others` (list): Additional columns to keep in the output (e.g., `cell_id overlaps_nucleus`). *(run_together: profile list; `--colname-transcript-cell` puts a cell-ID column first; config `ingest.csv_colnames_others`)*
    * `--csv-colnames-str` (list): Columns to read as text rather than numbers, so that IDs keep their exact form: a numeric `cell_id` column with missing values stays `17`, not `17.0`. *(run_together: `--colname-transcript-cell` adds the cell-ID column here)*
    * `--csv-colnames-positive` (list): Columns that must be strictly positive; rows with a zero, negative or non-numeric value are dropped as malformed (default: `lane tile X Y` for the Seq-Scope TSV route).
    * `--csv-colname-phredscore` (str): Column of the Phred-scaled quality score (default: `qv` for `10x_xenium`).
    * `--min-phred-score` (float): Minimum quality score to keep a transcript (default: `20` for `10x_xenium`; no filtering for others).

    **Auxiliary Output Parameters**:

    * `--out-transcript` (str): File name of the output transcript TSV (default: `transcripts.unsorted.tsv.gz`).
    * `--out-minmax` (str): File name of the coordinate min/max TSV (default: `coordinate_minmax.tsv`).
    * `--out-feature` (str): File name of the per-gene count TSV (default: `feature.clean.tsv.gz`).
    * `--precision-um` (int): Decimal places for output coordinates; `0` rounds to integers (default: 2).
    * `--colname-x`, `--colname-y` (str): Output X/Y column names (defaults: `X`, `Y`).
    * `--colname-count` (str): Output count column name (default: `count`).
    * `--colname-feature-name` (str): Output gene column name (default: `gene`).
    * `--jitter-xy` (float): Maximum random jitter (µm) added to each coordinate (default: 0, off). *(run_together: `--jitter-xy`, config `ingest.jitter_xy`)*

    **Environment Parameters**:

    * `--gzip` (str): Path to `gzip` (default: `gzip`; e.g., `"pigz -p 4"` for speed). *(run_together: fixed, `pigz`)*
    * `--spatula` (str): Path to `spatula` (default: `<cartloader_dir>/submodules/spatula/bin/spatula`).
    * `--pigz` (str), `--pigz-threads` (int): `pigz` binary and threads used for parquet conversion (defaults: `pigz`, 4). *(run_together: `--pigz-threads` from `--threads`)*
    * `--use-parquet-tools` (flag): Convert parquet with `parquet-tools` instead of `polars`/`pigz` (may be slower for large files).
    * `--parquet-tools` (str): Path to `parquet-tools` (used only with `--use-parquet-tools`; default: `parquet-tools`).

    **Run Parameters**:

    * `--dry-run` (flag): Write the Makefile and print the commands without executing.
    * `--restart` (flag): Ignore existing outputs and rerun all steps.
    * `--makefn` (str): Makefile name under `--out-dir` (default: `sge_convert.mk`).
    * `--n-jobs`, `-j` (int): Number of parallel jobs (default: 1). *(run_together: `-j`)*

### Density‑based Filtering Parameters

!!! warning "Not reachable from `run_together`"
    These options have no effect on a `run_together` run: its later stages always read the unfiltered transcripts. Use `run_together --geojson` to restrict a sample to a region (see [How `run_together` runs this stage](#how-run_together-runs-this-stage)).

* `--filter-by-density` (flag): Enable density-based filtering.
* `--out-filtered-prefix` (str): Prefix of the filtered outputs under `--out-dir` (default: `filtered`).

??? note "Auxiliary Density‑based Filtering Parameters"
    We recommend using default values; override only if needed.

    * `--radius` (int): Radius for the polygon area calculation (default: 15).
    * `--quartile` (int): Quartile for the polygon area calculation (default: 2).
    * `--hex-n-move` (int): Sliding step (default: 1).
    * `--polygon-min-size` (int): Minimum polygon size (default: 500).

### SGE Visualization Parameters
* `--sge-visual` (flag): Draw the SGE image. *(run_together: on in the Xenium, Visium HD, Illumina and Seq-Scope profiles, through `ingest.extra_flags`)*
* `--north-up` (flag): Also write a north-up GeoTIFF (with `--sge-visual`).

??? note "Auxiliary SGE Visualization Parameters"
    We recommend using default values; override only if needed.

    * `--out-xy` (str): File name of the SGE image (default: `xy.png`; the filtered image is prefixed by `--out-filtered-prefix`).
    * `--out-northup-tif` (str): File name of the north-up image (default: `xy_northup.tif`).
    * `--scale-xy` (float): µm per pixel of the image (default: 1.0).
    * `--srs` (str): Spatial reference system (with `--north-up`; default: `EPSG:3857`).
    * `--resample` (str): Resampling method (with `--north-up`; e.g., `near`, `bilinear`, `cubic`; default: `cubic`).
    * `--gdal_translate`, `--gdalwarp` (str): Paths to the GDAL binaries (with `--north-up`; defaults: `gdal_translate`, `gdalwarp`).

---

## Output

All outputs are written under `--out-dir`.

### Unified SGE matrix

SGE conversion writes:

{%
  include-markdown "../../includes/includemd_vigenettes_sgeformat.md"
%}

With `--filter-by-density`, the filtered SGE uses fixed names (independent of `--out-transcript`/`--out-feature`/`--out-minmax`):

* `<prefix>.transcripts.unsorted.tsv.gz`, `<prefix>.feature.lenient.tsv.gz`, `<prefix>.coordinate_minmax.tsv` (`<prefix>` = `--out-filtered-prefix`)
* tissue boundaries from `ficture filter_by_density` (`<prefix>.boundary.lenient.geojson`, `<prefix>.boundary.strict.geojson`, and PNG previews)

### SGE Images

* `--sge-visual`: monochrome PNG of the SGE (`xy.png`, plus `<prefix>.xy.png` when filtered).
* `--north-up`: georeferenced north-up GeoTIFF (`xy_northup.tif`, plus `<prefix>.xy_northup.tif` when filtered).

### In a `run_together` run

`run_together` writes this stage's output to `<out-dir>/tsv/<sample>/`, together with a few files of its own:

??? note "Contents of `<out-dir>/tsv/` (single Xenium sample `rep1`)"
    ```text
    tsv/
    ├── in_list.tsv                      # sample id and transcript path, read by run_ficture2_multi
    ├── in_xy.cartloader.tsv             # per-analysis input lists, read by run_ficture2_multi_cells
    ├── in_boundaries.cartloader.tsv
    ├── in_xy.xeniumranger.tsv
    ├── in_boundaries.xeniumranger.tsv
    ├── in_clusters.xeniumranger.tsv
    └── rep1/
        ├── transcripts.unsorted.tsv.gz  # the unified SGE (see above)
        ├── feature.clean.tsv.gz
        ├── coordinate_minmax.tsv
        ├── xy.png                       # with --sge-visual
        ├── sge_convert.mk
        └── sge_convert.done
    ```

    Depending on the inputs, a sample directory can also hold `parquet2csv/` (`.parquet` inputs converted to `.csv.gz` before ingest) and `transcripts.roi.tsv.gz` (the molecules inside the `--geojson` polygon, used instead of `transcripts.unsorted.tsv.gz`).

### Other files

* `sge_convert.done` (and `sge_density_filtering.done`): done flags used to skip completed steps on rerun.
* `sge_convert.mk`: the generated Makefile.
* `transcripts.parquet.csv.gz`: CSV converted from `--in-parquet` (10x Xenium only).

!!! info "Related guides"
    - What the `ingest` stage is for: [How the Pipeline Works](../vignettes/concepts.md).
    - The files it writes, in context: [Understanding Your Results](../vignettes/results.md).
    - Changing ingest settings from `run_together`: [Customizing a Run](../vignettes/customize.md).
    - A failed ingest (wrong delimiter, missing column): [Troubleshooting](../faq/troubleshooting.md).

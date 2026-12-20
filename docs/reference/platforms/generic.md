# Platform: Generic (`--platform generic`)

Built-in profile (`assets/run_together_profiles/generic.json`) for spatial data from **any source** that can be written as a transcript table: one row per molecule (or per spatial bin and gene) with X, Y, gene, and optionally a count and a cell ID. Use it for platforms without a dedicated profile (for example Pixel-seq or Nova-ST), for tables taken from GEO or a paper, or for data you have already converted yourself. It is also the fallback when a deposit from a supported platform has lost everything but its molecule table.

---
## How generic relates to the platform profiles

Every `--platform` name loads a JSON profile from `assets/run_together_profiles/<name>.json`, and the pipeline code has no special case for any platform name. `generic` is the profile with the fewest settings: it has no `ingest` block, so ingest is `sge_convert --platform generic`; it auto-detects three file names; it uses the generic cell rule; and it imports no images. Each of the other eight profiles is a set of settings on top of the same code. Put those settings in a `--config`, and `--platform generic` plans the same run: for all eight platforms, the two dry runs wrote byte-identical `run_together.mk` files on the mock inputs used for the regression dry runs.

The rows that matter most (summarized from the nine profile files; every key and every platform is in [How Each Platform Is Configured](../platform_profiles.md)):

| Setting | `generic` | What the other profiles set |
|---|---|---|
| Ingest step (`ingest.method`) | `sge_convert` | `reformat_atera` (10x Atera), `reformat_cosmx` (CosMx SMI), SAW then `sge_convert` (Stereo-seq); `sge_convert` on the other five |
| `sge_convert` preset (`ingest.sge_platform`) | `generic`: columns `X`, `Y`, `gene`, tab-separated | `10x_xenium`, `10x_visium_hd`, `vizgen_merscope` (profile `merfish`), `illumina`, `bgi_stereoseq` (Stereo-seq), `seqscope` |
| Where the transcript is found | `transcripts.tsv.gz` in `--in-dir` (already ingested), else `--raw-transcript` | Xenium: `transcripts.csv.gz` or `transcripts.parquet`; MERSCOPE: `detected_transcripts.csv.gz` and three other names; Visium HD: the `binned_outputs/square_002um/` files; Seq-Scope: `--in-dir` itself; Illumina: the `mex` sheet column; Stereo-seq: `<prefix>.tissue.gef` |
| Coordinate unit | not set, so 1 unit per µm | Stereo-seq 2 (`ingest.units_per_um`); Seq-Scope 1000 (inside `ingest.extra_flags`); Visium HD from `scalefactors_json.json`; Illumina read from the barcodes; CosMx 0.12028 µm per pixel inside `reformat_cosmx` |
| Cell analysis | `cartloader`, only with `--colname-cell` or a `mex` in every sample | Outlines and centroids (Xenium, Atera, CosMx), plus the platform's own clusters (Xenium, Atera); the segmented cell matrix (Visium HD); outlines, a cell matrix or a cell-ID column (MERSCOPE); outlines (Illumina); cell bins (Stereo-seq); none (Seq-Scope) |
| Images found automatically | none | Xenium and Atera morphology channels, plus the Atera H&E; Stereo-seq H&E, ssDNA and DAPI; none on the others |
| Factor models and packaging | width 12, `n_factor` 12,24,48; `pmpoint`, 500 gene bins | The same on every platform, except that CosMx trains only on hexagons with at least 100 molecules (50 elsewhere) and Visium HD draws its images at 2 µm per pixel |

So a platform without a profile gets the `generic` defaults plus what you add to them: a preset with `ingest.sge_platform` (for example `pixel_seq` or `nova_st`, see [Presets](#presets-for-other-platforms)), column names with `--colname-transcript-*`, the unit with `--units-per-um`, and, for data you load often, a profile of your own with `--platform-json` ([Writing your own profile](../platform_profiles.md#writing-your-own-profile)). [Each platform as a generic run](../platform_profiles.md#each-platform-as-a-generic-run) shows, for every platform, the `--platform generic --config ...` command that reproduces it and why each of its settings is chosen.

---
## Expected Input

### What run_together assumes

There is no vendor output to assume. The profile takes one of two transcript forms per sample:

| Form | How to give it | What happens |
|---|---|---|
| **Already ingested**: a TSV in CartLoader's own transcript layout, in µm | `--in-dir <dir>` holding `transcripts.tsv.gz`; or `--in-transcript <file>`; or a `transcript` (alias `tsv`) sheet column | Used as-is; the ingest stage is skipped |
| **Raw**: any CSV/TSV with a header row and X, Y and gene columns | `--raw-transcript <file>`, or a `raw_transcript` sheet column / config key | Converted by `sge_convert --platform generic` (or another preset, see [Presets](#presets-for-other-platforms)) |

A raw table is never auto-detected: `--in-dir` finds only the already-ingested file names below. The table must be unpacked (a `.gz` file is fine; a `.tar.gz` or `.zip` is not).

### Standard layout

The `--in-dir` layout (already-ingested files under fixed names):

```text
/data/sample1/                 <- --in-dir
├── transcripts.tsv.gz         required: X, Y, gene, count[, cell_id]
├── cells.csv.gz               optional: cell centroids
└── cell_boundaries.csv.gz     optional: cell polygons
```

Every other file in the folder is ignored. No image is found automatically; add one with [`--image` / `--images`](../run_together_images.md).

| Path or input | Status | Used for | If it is missing |
|---|---|---|---|
| `transcripts.tsv.gz` (or `--in-transcript`, or `--raw-transcript`) | required | every stage: FICTURE, the molecule and factor layers; its fifth column is the cell ID for the cell analysis | **Error at planning**: `ERROR: 1 sample(s) have no transcript source: rep1: no transcript input` |
| `cells.csv.gz` (or `--in-cell-xy`, sheet `xy` / `cell_xy`) | optional | cell-point positions of the `cartloader` cell analysis | Nothing reported; dropped from the cell analysis, which still runs |
| `cell_boundaries.csv.gz` (or `--in-cell-boundary`, sheet `boundaries`) | optional | the cell-boundary layer (drawing only; it assigns no molecule to a cell) | Nothing reported; no cell-boundary layer |
| cell-feature MEX (sheet `mex` / `mex_dir`, or a `mex_bcd`+`mex_ftr`+`mex_mtx` triple) | optional | cell counts for the cell analysis, when every sample has one | No MEX-based cell analysis |
| cell-by-gene CSV (`--in-cellxgene`, sheet `cellxgene` / `cell_by_gene`) | optional, raw transcripts only | converted to a MEX at ingest, then as above | — |

The three file rows were checked with `--dry-run` on mock data with each file removed in turn (run with `--colname-cell cell_id`).

### File contents

**Already-ingested transcript** (`transcripts.tsv.gz`, `--in-transcript`): tab-separated, gzip-compressed, header row, columns in this order. Columns are read by position, so the order matters; keep the names as shown (packaging looks up `count` by name).

| Column | Meaning | Unit | Used for |
|---|---|---|---|
| `X`, `Y` | position | µm | everything |
| `gene` | gene name | — | factors; the gene list in CartoScope |
| `count` | count at this position | integer | everything |
| 5th column, e.g. `cell_id` (optional) | cell ID | — | cell analysis, with `--colname-cell` |

```text
X	Y	gene	count	cell_id
2350.02	4153.68	Sox10	1	133793
2351.10	4150.22	Mbp	2	133793
2410.75	4098.31	Gfap	1	UNASSIGNED
```

(illustrative). Ingest options (`--units-per-um`, `--jitter-xy`, the `--ingest-*-feature-*` filters) do not apply to this form; the run warns when you give them.

**Raw table** (`--raw-transcript`): the minimal contract.

| Needed | Default column name | Change it with | Notes |
|---|---|---|---|
| X coordinate | `X` | `--colname-transcript-x` | divided by `--units-per-um` (default 1, i.e. µm) |
| Y coordinate | `Y` | `--colname-transcript-y` | same |
| Gene name | `gene` | `--colname-transcript-feature` | use the symbol, which is what CartoScope shows and the filters match |
| Count (optional) | none: each row counts 1 | `--colname-transcript-count` | rows whose count is 0 are dropped |
| Cell ID (optional) | none | `--colname-transcript-cell` | carried to the fifth column of the ingested transcript |
| Delimiter | tab | `ingest.extra_flags: ["--csv-delim ,"]` in a `--config` | there is no command-line flag for it |

Rules the conversion relies on:

- The first line is the header and columns are found by name; a missing column stops ingest (`Missing input column(s) ...`). A header that starts with `#` is read as the header with the `#` removed. Lines starting with `#` are kept as data unless `--csv-comment` is added to `ingest.extra_flags`; with `--csv-comment` (and with the `nova_st` preset) the first line that does not start with `#` becomes the header, unless it lacks the expected columns and the last leading `#` line has them all: that `#` line is then used as the header, with `NOTE: --csv-comment skips '#' lines, so the column names are taken from the last leading '#' line: [...]`.
- `.gz` is read directly. A `.parquet` file is converted to `.csv.gz` first (`NOTE: sample ...: 'raw_transcript' is a parquet file ...`). The converted file is **comma**-separated, and ingest is given `--csv-delim ,` for it automatically (unless `ingest.extra_flags` already sets a `--csv-delim`).
- Coordinates are rounded to 0.01 µm, and rows with the same X, Y, gene (and cell ID) are summed into one.
- Other columns are ignored.
- Gene names matching `^(Unassigned|Neg|BLANK|Blank|Intergenic|Deprecated|System|NCS-|NCP-)` are dropped at ingest (change with `--ingest-exclude-feature-regex`; `''` keeps everything).

```text
x_um,y_um,gene_name,UMI,cell
1021.4,388.2,Slc17a7,1,c_000012
1021.9,389.0,Gad1,2,c_000012
1440.0,95.5,Mbp,1,NA
```

(illustrative; read with the command in [the worked example](#if-your-data-is-not-in-the-standard-layout)).

**Cell IDs.** The cell analysis treats `UNASSIGNED`, `NA`, `0` and `-1` as "no cell". The IDs in the transcript, the centroid file, the boundary file and a MEX's barcodes must be the same strings. The column named with `--colname-transcript-cell` is read as text (`sge_convert --csv-colnames-str`), so numeric cell IDs keep their exact form: `17` stays `17`, and an empty field is written as `NA`, which counts as "no cell" (checked on a test table).

**Cell centroids** (`cells.csv.gz`, `--in-cell-xy`): comma- or tab-separated (detected from the first line), header row, optionally gzip-compressed. Columns `X`, `Y` (µm) and a cell ID column, named by `--colname-xy-cell`, else by `--colname-cell`, else `cell_id`. Other columns are ignored.

```text
cell_id,X,Y
133793,2351.4,4152.0
```

**Cell boundaries** (`cell_boundaries.csv.gz`, `--in-cell-boundary`): comma-separated, header row; the first three columns are `cell_id`, `vertex_x`, `vertex_y` (µm), one row per vertex, the vertices of a cell on consecutive rows. `.parquet` is converted first. `--colname-boundary-*` has no effect on this platform.

```text
cell_id,vertex_x,vertex_y
133793,2347.9,4149.1
133793,2355.0,4149.6
133793,2354.2,4156.3
```

**Cell-feature MEX** (`mex`): a folder with `barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz` (10x layout); the barcodes are the cell IDs. **Cell-by-gene CSV** (`cellxgene`): one row per cell, first column the cell ID, one column per gene; columns starting with `Blank` are dropped. It is converted only when the sample's transcript is raw (the run warns otherwise).

### Presets for other platforms

`ingest.sge_platform` (in a `--config` or `--platform-json`) swaps the `generic` column defaults for another platform's. The coordinate unit is not part of a preset; give `--units-per-um` (or `ingest.units_per_um`).

| `ingest.sge_platform` | X | Y | Gene | Count | Delimiter |
|---|---|---|---|---|---|
| `generic` (default) | `X` | `Y` | `gene` | none | tab |
| `pixel_seq` (Pixel-seq) | `xcoord` | `ycoord` | `geneName` | none | tab |
| `nova_st` (Nova-ST) | `x` | `y` | `geneID` | `MIDCount` | tab; lines starting with `#` skipped |

```json
{ "ingest": { "sge_platform": "pixel_seq", "units_per_um": 3.076923 } }
```

The value 3.076923 is the Pixel-seq pixel size of 0.325 µm, taken from the [Pixel-seq starter tutorial](../../vignettes/subregion_tutorials/pixelseq.md#coordinate-units). The full list of presets, with units, comment-line handling and the matrix presets, is in [Ingest presets of `sge_convert`](../platform_profiles.md#ingest-presets-of-sge_convert). The `--colname-transcript-*` options override a preset's columns.

### If your data is not in the standard layout

This profile is itself the route for deposits that fit no other profile. Typical differences and remedies, in order of preference:

| How the deposit differs | Remedy |
|---|---|
| A CartLoader-layout transcript under another name (`GSM0000001_transcripts.tsv.gz`) | Link it: `mkdir -p /data/S1 && ln -s /data/GSE000000/GSM0000001_transcripts.tsv.gz /data/S1/transcripts.tsv.gz` (likewise `cells.csv.gz`, `cell_boundaries.csv.gz`), then `--in-dir /data/S1`; or give each file with `--in-transcript`, `--in-cell-xy`, `--in-cell-boundary` |
| A raw table with its own column names | `--raw-transcript` with `--colname-transcript-*` (worked example below) |
| Comma-separated | `"--csv-delim ,"` in `ingest.extra_flags` |
| Coordinates in nm or pixels | `--units-per-um` (1000 for nm; pixels per µm for pixels) |
| Parquet | give it as is; it is converted and read as comma-separated by itself |
| Still packed (`.tar.gz`, `.zip`) | unpack first (`tar -xzf`, `unzip`) |
| A per-molecule cell ID column | `--colname-transcript-cell <col>` and `--colname-cell <col>` |
| Several samples | a sample sheet with `raw_transcript` (or `transcript`) per row; column names and delimiter are run-wide, so the tables must share them |

**Worked example.** A GEO deposit holds `GSM0000001_molecules.csv.gz` (the rows shown above: comma-separated, µm, columns `x_um`, `y_um`, `gene_name`, `UMI`, `cell`) plus `GSM0000001_cells.csv.gz` (`cell_id,X,Y`) and `GSM0000001_cell_boundaries.csv.gz`. With a one-line config `generic.json` containing `{ "ingest": { "extra_flags": ["--csv-delim ,"] } }`:

```bash
cartloader run_together --platform generic \
    --raw-transcript   /data/GSE000000/GSM0000001_molecules.csv.gz \
    --colname-transcript-x x_um --colname-transcript-y y_um \
    --colname-transcript-feature gene_name --colname-transcript-count UMI \
    --colname-transcript-cell cell --colname-cell cell \
    --in-cell-xy       /data/GSE000000/GSM0000001_cells.csv.gz --colname-xy-cell cell_id \
    --in-cell-boundary /data/GSE000000/GSM0000001_cell_boundaries.csv.gz \
    --config generic.json --id S1 --out-dir OUT
```

`--colname-xy-cell cell_id` is needed because `--colname-cell cell` would otherwise also be taken as the centroid file's ID column. The same run as a single config file:

```json
{
  "platform": "generic", "out_dir": "OUT",
  "colname_cell": "cell",
  "samples": [
    { "id": "S1",
      "raw_transcript": "/data/GSE000000/GSM0000001_molecules.csv.gz",
      "xy":             "/data/GSE000000/GSM0000001_cells.csv.gz",
      "boundaries":     "/data/GSE000000/GSM0000001_cell_boundaries.csv.gz" }
  ],
  "roles":  { "xy": { "colname_cell": "cell_id" } },
  "ingest": { "csv_colnames": { "x": "x_um", "y": "y_um", "feature": "gene_name", "count": "UMI" },
              "csv_colname_cell": "cell",
              "extra_flags": ["--csv-delim ,"] }
}
```

Both forms were checked with `--dry-run` on a copy of these files and plan the same ingest and cell commands.

**What is lost** compared with a dedicated profile: platform cell layers such as Xenium Ranger or Space Ranger clusters, morphology images (add them yourself with `--image`), and the assignment of molecules to cells from boundaries (here, boundaries only draw outlines; cell IDs must already be in the table, or come from a MEX).

**Cannot be used:** a cell-by-gene matrix or a cell-level count table with no molecule or bin coordinates. `run_together` needs X and Y for every count.

### Check before you run

```bash
cartloader run_together --platform generic ... --dry-run
```

- **Already-ingested input:** there is no `sge_convert` line; the first command is `cartloader run_ficture2_multi --in-list OUT/tsv/in_list.tsv ...`, and `OUT/tsv/in_list.tsv` names your transcript.
- **Raw input:** the ingest line shows each column mapping, for example `cartloader sge_convert --platform generic ... --in-csv .../GSM0000001_molecules.csv.gz --csv-colname-x x_um --csv-colname-y y_um --csv-colname-feature-name gene_name --csv-colname-count UMI --csv-colnames-others cell --csv-delim ,`.
- **Cells:** a `cartloader run_ficture2_multi_cells ...` line with `--list-xy` / `--list-boundaries` for the files you gave and `--xy-colname-cell-id` naming the centroid ID column. Without it, read the warning, for example `WARNING: no cell-level analysis is planned (cell analysis 'cartloader' skipped): ... The transcript of sample rep1 has a 5th column, 'cell_id': add --colname-cell cell_id to run the cell analysis from it.`
- `OUT/run_together.resolved.json`: `samples[].roles` (`transcript`, `xy`, `boundaries`, `mex`), `samples[].raw_transcript`, and the top-level `colname_cell`.

The dry run does not read the raw table, so a wrong column name or delimiter surfaces only when ingest runs. Run `--only ingest` first and inspect `OUT/tsv/<id>/`: `coordinate_minmax.tsv` (X/Y range in µm; a range 1000 times too large means nanometers were read as µm), `feature.clean.tsv.gz` (genes and their counts), and the first lines of `transcripts.unsorted.tsv.gz`. Add `"--sge-visual"` to `ingest.extra_flags` to also get `xy.png` (one pixel per µm).

---
## Profile defaults

FICTURE `width=12`, `n_factor=12,24,48`, single-molecule mode; packaging with `--pmtiles-pmpoint --bin-count 500`; no images; no `xy.png` unless `--sge-visual` is added to `ingest.extra_flags`. Ingest reads a tab-separated table with columns `X`, `Y`, `gene` unless the options of [File contents](#file-contents) or a [preset](#presets-for-other-platforms) say otherwise. The stage table for every platform is in [How the Pipeline Works](../../vignettes/concepts.md#at-a-glance), and the same defaults side by side with every other profile's in [How Each Platform Is Configured](../platform_profiles.md#what-a-profile-can-contain).

---

## Cell-level analysis

The `cartloader` cell analysis is selected **explicitly**, for all samples of a run at once:

| Cell-count source | How to turn it on |
|---|---|
| A cell ID in the transcript's fifth column | `--colname-cell <name>` (config: top-level `colname_cell`). For a raw table also name the column with `--colname-transcript-cell`, which carries it to position 5 |
| A MEX (or cell-by-gene CSV) in **every** sample | Provide it per sample; no flag |

Giving both is an error. With neither, cell analysis is skipped and the run is pixel-level. When present, `xy` and `boundaries` add cell points and outlines.

---

## Running it

```bash
cartloader run_together --platform generic \
    --in-dir /data/sample1 --colname-cell cell_id --out-dir OUT
```

A lone sample is `rep1` unless `--id` is given. The result is packaged in `cartl/<out-dir name>-<id>/` (here `OUT/cartl/OUT-rep1/`), shortened to `cartl/<id>/` when the last part of `--out-dir` is the id itself.

- **A raw table from another tool, worked through with every option explained**: the [Generic tutorial](../../vignettes/subregion_tutorials/generic.md); the shortest recipe is in [Unsupported platform?](../../faq/unsupported_platform.md).
- **What the run produces**: [Understanding Your Results](../../vignettes/results.md). **Uploading it**: [Share and Publish](../../vignettes/publish.md).
- **The whole run as one JSON file** (top-level `colname_cell`, and a `samples` list whose entries take the sheet columns as keys): [Specifying Inputs](../run_together_inputs.md); other changes: [Customizing a Run](../../vignettes/customize.md).

### Several samples (sample sheet)

One joint FICTURE model across samples sharing `--out-dir` ([Multiple Samples with run_together](../../vignettes/pipelines/run_together_multi.md)). Here every sample has a cell-feature MEX, so the cell analysis is MEX-based. The sheet is tab-separated with a header row; columns aligned with spaces for display only.

```
id    transcript                     mex                   xy
s1    /data/s1/transcripts.tsv.gz    /data/s1/cell_mex     /data/s1/cells.csv.gz
s2    /data/s2/transcripts.tsv.gz    /data/s2/cell_mex     /data/s2/cells.csv.gz
```

```bash
cartloader run_together --platform generic \
    --samples samples.tsv --out-dir OUT -j 8
```

---

## See also

- [Specifying Inputs](../run_together_inputs.md) · [Image Modalities](../run_together_images.md) · [Overview](../run_together.md) · [Supported Platforms](../supported_platforms.md) · [How Each Platform Is Configured](../platform_profiles.md)
- Guides that use this profile: [Generic](../../vignettes/subregion_tutorials/generic.md) · [Pixel-seq](../../vignettes/subregion_tutorials/pixelseq.md) · [Nova-ST](../../vignettes/subregion_tutorials/novast.md) · [Open-ST](../../vignettes/subregion_tutorials/openst.md) · [Salus-STS](../../vignettes/subregion_tutorials/salus.md) · [STARmap PLUS](../../vignettes/subregion_tutorials/starmap.md) · [seqFISH+](../../vignettes/subregion_tutorials/seqfish.md) · [Singular G4X](../../vignettes/subregion_tutorials/g4x.md)
- [`sge_convert`](../sge_convert.md): the CSV/TSV ingest options.
- [Unsupported platform?](../../faq/unsupported_platform.md)

!!! info "Related guides"
    - What each stage does: [How the Pipeline Works](../../vignettes/concepts.md).
    - After the run: [Understanding Your Results](../../vignettes/results.md), [Share and Publish](../../vignettes/publish.md).
    - Changing defaults: [Customizing a Run](../../vignettes/customize.md).
    - A failed run: [Troubleshooting](../../faq/troubleshooting.md).

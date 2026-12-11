# CosMx SMI Reformatting

## Overview

`reformat_cosmx` converts the raw AtoMx / CosMx SMI flat-file export into the inputs the
CartLoader pipeline consumes. Unlike other imaging platforms, CosMx is not ingested through
[`sge_convert`](./sge_convert.md) by `run_together`; instead this step reads three CSVs and writes:

* a transcript TSV (`X`, `Y`, `gene`, `count`, `cell_id`, `Z`, plus `CellComp` when the input has it) for FICTURE,
* a cell-metadata CSV (`cell_id`, `X`, `Y`): the `xy` role (cell centroids) for cell decode, and
* a polygon CSV (`cell_id`, `vertex_x`, `vertex_y`): the `boundaries` role (cell outlines).

Global-pixel coordinates are multiplied by `--um-per-px` (default `0.12028` µm per pixel, about 1/8.3)
to give micrometres; the same factor is applied to all three files, so they stay aligned.
Cell ids are formed as `<fov>_<cell_ID>`. Transcripts with `cell_ID = 0` are kept but tagged
`UNASSIGNED`; a `cell_ID` of `0` in the metadata or polygon file is an error. `System*` control
probes are dropped. Spaces in gene names are replaced with `-`.
If the transcript CSV has a `CellComp` column (the subcellular compartment, e.g. `Nuclear`, `None`; present
in some exports only), it is kept as a trailing `CellComp` column; rename the input column with `--tx-col-cellcomp`.

!!! tip "Usually run for you"
    The [`cosmx_smi` profile of `run_together`](./platforms/cosmx_smi.md) calls `reformat_cosmx` as its ingest stage. This page documents what the stage does, its options, and its outputs. The platform page explains how the input files are found and how to change this stage's settings from `run_together`.

!!! note "Pixel size: 0.12028 µm or 120 nm?"
    The default here is `0.12028` µm per pixel. The CosMx starter tutorial and the [units FAQ](../faq/define_units_per_um.md) use 120 nm per pixel (`--units-per-um 8.333333`), the value in the example dataset's README. The two differ by about 0.2%. Which value applies to a given instrument is not established ([Known Gaps](../faq/known_gaps.md#platforms)). From `run_together`, set another value with `{"ingest": {"extra_flags": ["--um-per-px <value>"]}}` (see [Pixel size](./platforms/cosmx_smi.md#pixel-size)).

---
## Usage

```bash
cartloader reformat_cosmx \
    --tx   <slide>_tx_file.csv.gz \
    --meta <slide>_metadata_file.csv.gz \
    --poly <slide>-polygons.csv.gz \
    --out  OUT/PREFIX \
    --exclude-feature-regex '^(Negative|NegPrb)'
```

Writes `OUT/PREFIX.transcripts.tsv.gz`, `OUT/PREFIX.metadata.csv.gz`, and
`OUT/PREFIX.polygons.csv.gz`. `--meta` and `--poly` are optional for this command; omit them to reformat only
the transcript file. (The `cosmx_smi` profile of `run_together` always needs all three files.)

Within `run_together`, the output prefix is `<out-dir>/tsv/<id>/<id>`, so a sample `rep1` gives
`tsv/rep1/rep1.transcripts.tsv.gz`, `tsv/rep1/rep1.metadata.csv.gz` and `tsv/rep1/rep1.polygons.csv.gz`.

---
## Key options

The last column says how each option is set when `run_together` runs this stage. `ingest.extra_flags` is a list in the `--config` file whose items are appended to the `reformat_cosmx` command.

| Option | Default | Description | Set from run_together by |
|--------|---------|-------------|--------------------------|
| `--tx` | *(required)* | Transcript CSV (`*_tx_file.csv[.gz]`) | the `--tx` pattern in config `ingest.inputs` (default `*tx_file.csv.gz`) |
| `--meta` | — | Cell-metadata CSV (`*_metadata_file.csv[.gz]`) | the `--meta` pattern in `ingest.inputs` (default `*metadata*.csv.gz`) |
| `--poly` | — | Polygon CSV (`*-polygons.csv[.gz]`) | the `--poly` pattern in `ingest.inputs` (default `*polygons.csv.gz`) |
| `--out` | *(required)* | Output prefix | fixed: `<out-dir>/tsv/<id>/<id>` |
| `--out-suffix-tx` | `.transcripts.tsv.gz` | Suffix of the output transcript TSV | not settable from run_together |
| `--out-suffix-meta` | `.metadata.csv.gz` | Suffix of the output cell-metadata CSV | not settable from run_together |
| `--out-suffix-poly` | `.polygons.csv.gz` | Suffix of the output polygon CSV | not settable from run_together |
| `--um-per-px` | `0.12028` | Microns per pixel scaling factor | `ingest.extra_flags` |
| `--offset-x`, `--offset-y` | `0.0` | Global offsets (microns) added to all coordinates | `ingest.extra_flags` |
| `--tx-col-*`, `--meta-col-*`, `--poly-col-*` | CosMx standard | Column-name overrides per input file | `ingest.extra_flags` |

Column defaults follow the standard CosMx export: transcripts `fov`, `cell_ID`, `target`,
`x_global_px`, `y_global_px`, `z` (all required) and `CellComp` (optional); metadata `fov`, `cell_ID`,
`CenterX_global_px`, `CenterY_global_px`; polygons `fov`, `cellID`, `x_global_px`, `y_global_px`.
Override them if your export uses different headers.

Lines are split on commas without CSV quoting rules (quotes around a value are removed), so a value that itself contains a comma is read wrongly.

### Feature filtering

Applied while the transcript TSV is written, so a dropped feature is absent from every downstream product of this ingest. The metadata and polygon files are not affected.

| Option | Description | Set from run_together by |
|--------|-------------|--------------------------|
| `--include-feature-list` | File listing the feature names to keep (one per line) | `--ingest-include-feature-list` |
| `--exclude-feature-list` | File listing the feature names to drop (one per line) | `--ingest-exclude-feature-list` |
| `--include-feature-regex` | Keep only features whose name matches | `--ingest-include-feature-regex` |
| `--exclude-feature-regex` | Drop features whose name matches | `--ingest-exclude-feature-regex` (default `^(Unassigned|Neg|BLANK|Blank|Intergenic|Deprecated|System|NCS-|NCP-)`) |

A feature is kept only if it passes every filter given; an exclusion wins over an inclusion. Regexes use **substring (search)** semantics (anchor with `^`/`$` as needed) and are matched against the gene name after spaces are replaced with `-`. See [Feature Customization](./feature_customization.md) for how filters behave across commands.

!!! info "Related guides"
    - Where this command sits in a run: [How the Pipeline Works](../vignettes/concepts.md).
    - A failed ingest: [Troubleshooting](../faq/troubleshooting.md).

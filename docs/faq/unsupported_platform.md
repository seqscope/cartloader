# My platform is not in the supported list. Can I still use `CartLoader`?

Yes. Any platform that can produce a transcript-level table works, through the `generic` profile of `run_together`.

## 1. Prepare a transcript table

A transcript-level table (CSV or TSV, plain or gzipped) with one row per molecule, or per spot and gene, and these fields:

- X coordinate
- Y coordinate
- feature name (typically the gene)
- count (optional: without a count column, each row counts as one molecule)

Other columns, such as a cell ID, may be present. They are dropped unless you ask to keep them: a cell ID with `--colname-transcript-cell` (see the table in step 3), any other column with `ingest.csv_colnames_others` (see [Keep extra columns](#keep-extra-columns)).

## 2. Run `run_together` with the generic profile (recommended)

```bash
cartloader run_together \
  --platform generic \
  --raw-transcript /path/to/input.tsv.gz \
  --colname-transcript-x x \
  --colname-transcript-y y \
  --colname-transcript-feature gene \
  --colname-transcript-count count \
  --units-per-um 1 \
  --out-dir /path/to/out/my_sample \
  --width 18 --n-factor 12
```

| Option | Meaning |
|---|---|
| `--platform generic` | use the generic profile, which makes no assumption about the platform |
| `--raw-transcript` | the table to read; it goes through the ingest stage, which converts it to CartLoader's standard format |
| `--colname-transcript-x`, `--colname-transcript-y` | names of the X and Y columns (default `X` and `Y`) |
| `--colname-transcript-feature` | name of the gene column (default `gene`) |
| `--colname-transcript-count` | name of the count column; leave it out when each row is one molecule |
| `--units-per-um` | how many coordinate units make one micrometre (`1` if the coordinates are already in µm; see [How do I define scaling?](./define_units_per_um.md)) |
| `--out-dir` | where all results go |
| `--width`, `--n-factor` | hexagon width in µm and number of factors for FICTURE; leave them out to use the defaults (`12`, and `12,24,48`); see [How the Pipeline Works](../vignettes/concepts.md) |

The [Generic tutorial](../vignettes/subregion_tutorials/generic.md) walks through this on real data, including a comma-separated file and a cell-ID column. See the [Generic platform page](../reference/platforms/generic.md) for every input, including cell centroids and outlines for cell analyses.

## 3. Tell ingest how to read the file

The generic profile expects a **tab-separated** table with a header line and columns `X`, `Y` and `gene`. When your table differs, use the options below.

### Options with a `run_together` flag

| What differs | Flag | Config key (in a `--config` file) |
|---|---|---|
| Column names of X, Y, gene, count | `--colname-transcript-x`, `-y`, `-feature`, `-count` | `ingest.csv_colnames` with keys `x`, `y`, `feature`, `count` |
| Coordinate unit | `--units-per-um` | `ingest.units_per_um` |
| A cell-ID column in the table, used for cell analyses | `--colname-transcript-cell <column>` together with `--colname-cell <column>` (see the [Generic platform page](../reference/platforms/generic.md)) | `ingest.csv_colname_cell` |
| Random jitter for molecules that sit on a grid | `--jitter-xy` | `ingest.jitter_xy` |
| Genes to drop from the data | `--ingest-exclude-feature-regex`, `--ingest-include-feature-regex`, and the `-list` forms | — |

### Options without a flag: `ingest.extra_flags`

These options of the ingest command ([`sge_convert`](../reference/sge_convert.md)) have no `run_together` flag. Put them in the `ingest.extra_flags` list of a config file. Each list item is passed to the ingest command unchanged.

| Option in `ingest.extra_flags` | Use it when |
|---|---|
| `--csv-delim ,` | The table is comma-separated. Tab is the default and needs no option. |
| `--csv-comment` | The table has comment lines starting with `#` that must be skipped. |
| `--csv-colname-phredscore <column>` and `--min-phred-score <value>` | The table has a quality-score column and you want to drop molecules below a score (the Xenium profile uses column `qv` and score `20`). |
| `--csv-colnames-positive <column> [<column> ...]` | Rows whose value in any of these columns is zero, negative or not a number are bad records and should be dropped. The columns are not kept in the output. |
| `--precision-um <digits>` | You want a different number of decimal places for the converted coordinates (default `2`). |
| `--sge-visual` | You want `tsv/<id>/xy.png`, a picture of every molecule position, as a quick check of shape and scale. The generic profile does not draw it by default. |

For column names, prefer the `--colname-transcript-*` flags above over the corresponding `--csv-colname-*` options of `sge_convert`: `run_together` passes the flags on itself.

### Keep extra columns { #keep-extra-columns }

To carry extra columns of your table into the converted table, list them in `ingest.csv_colnames_others`. For example, to keep a `z` column and a `qv` column:

```json
{ "ingest": { "csv_colnames_others": ["z", "qv"] } }
```

**For a cell ID, use `--colname-transcript-cell`, not this list.** The cell analysis reads the cell ID from the fifth column of the converted table, and `--colname-transcript-cell` always puts its column there, ahead of the columns of `csv_colnames_others`. A cell column listed only in `csv_colnames_others` lands in the fifth position only if it is listed first. In both cases the cell analysis also needs `--colname-cell <column>`.

### A complete example

A comma-separated table `/data/sample1/molecules.csv.gz` with the header `x_um,y_um,target,quality,cell`, coordinates in µm, one row per molecule, and a quality score you want to filter on.

First write the config file, `my_platform.json`:

```json
{
  "ingest": {
    "extra_flags": ["--csv-delim ,", "--csv-colname-phredscore quality", "--min-phred-score 20", "--sge-visual"]
  }
}
```

Then run:

```bash
cartloader run_together \
  --platform generic \
  --raw-transcript /data/sample1/molecules.csv.gz \
  --colname-transcript-x x_um \
  --colname-transcript-y y_um \
  --colname-transcript-feature target \
  --units-per-um 1 \
  --config my_platform.json \
  --out-dir /data/out/sample1
```

- No `--colname-transcript-count`: each row counts as one molecule.
- The `cell` column is dropped. To use it for cell analyses, add `--colname-transcript-cell cell --colname-cell cell`.
- Open `/data/out/sample1/tsv/rep1/xy.png` after ingest to check that the tissue has the expected shape and size. `rep1` is the default sample id; set another with `--id`.

## Other input formats

- **A format that one of [`sge_convert`](../reference/sge_convert.md)'s input presets reads (e.g. Pixel-seq):** select the preset with `ingest.sge_platform` in a config file, which sets that format's delimiter and column names. See [Custom profiles](../reference/supported_platforms.md#custom-profiles).
- **A `.parquet` table:** give it with `--raw-transcript`. It is converted to a comma-separated `.csv.gz` before ingest, and ingest is given `--csv-delim ,` for it by itself, so no delimiter option is needed.

## Notes

- Start with a small subset to check the format and the scale, for example the first 100,000 lines: `gzip -cd input.tsv.gz | head -n 100001 | gzip > subset.tsv.gz`. Run it with `--only ingest` and open `tsv/<id>/xy.png` (with `--sge-visual`).
- If ingest stops with `Missing input column(s) (...) in the header of the input file`, the list at the end of the message is the header as ingest read it. One long item means a wrong delimiter; otherwise a column name differs. See [Troubleshooting](./troubleshooting.md).

See also:

- [How do I define scaling (`--units-per-um`)?](./define_units_per_um.md)
- [SGE Format Conversion reference](../reference/sge_convert.md)
- [Troubleshooting](./troubleshooting.md)

!!! info "Related guides"
    - After the run: [Understanding Your Results](../vignettes/results.md).
    - Changing model settings: [Customizing a Run](../vignettes/customize.md).

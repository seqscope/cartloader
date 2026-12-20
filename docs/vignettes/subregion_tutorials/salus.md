# Salus-STS Guide

This guide runs the whole CartLoader pipeline on **Salus-STS data** with a single [`run_together`](../../reference/run_together.md) command. It assumes you have Salus-STS data for one tissue section as a **molecule table**: a delimited text file with one row per molecule (or per spatial spot and gene), and columns for the X and Y position, the gene and, optionally, a count.

!!! warning "Placeholder paths and column names, not run on real data"
    No public Salus-STS example dataset comes with CartLoader, and CartLoader has no profile or ingest preset for Salus-STS: it does not know the vendor's file names, column names or coordinate unit. This page is therefore a **template**: you fill in the file name, the column names and the unit from your own table. The maintainers of this page have not run it on real Salus-STS data. The commands were checked with `--dry-run`, and the ingest stage was also run, on a small made-up table whose columns carry the placeholder names used below. Nothing on this page describes the Salus-STS output format; confirm every value against your file.

Salus-STS data goes through the [generic profile](../../reference/platforms/generic.md) (`--platform generic`), the route for any platform without a dedicated profile. A **profile** is the set of defaults `run_together` uses for one platform: where it looks for files, which columns it reads, and which models it trains.

| Page | Use it to |
|---|---|
| This guide | Run a Salus-STS molecule table from start to finish |
| [Generic platform page](../../reference/platforms/generic.md) | Look up [every table layout the generic profile accepts](../../reference/platforms/generic.md#expected-input), cell inputs, and a full config |
| [Generic tutorial](./generic.md) | See the same route worked through on a real table |

---

## What This Run Does

One `run_together` command runs these stages in order and skips, on a rerun, the ones that already finished. Each stage is explained in [How the Pipeline Works](../concepts.md#at-a-glance).

- **`ingest`**: reads the X, Y, gene and count columns you name, divides the coordinates by `--units-per-um`, drops rows with a count of 0 and control features, writes CartLoader's standard molecule table (the **SGE**, spatial gene expression: `X`, `Y`, `gene`, `count`), and draws `xy.png`, a picture of every molecule position.
- **`ficture-hex`**: finds spatial factors with FICTURE. It trains one model per hexagon width and factor count (with the defaults `t12_f12`, `t12_f24` and `t12_f48`), decodes every molecule with each model, and draws a UMAP.
- **`ficture-cells`**: not run unless your table has a cell ID column (see [Cells](#cells)); the analysis stays at the pixel level.
- **`cartload`**: packages the molecules and the results as PMTiles files with a `catalog.yaml`, the form CartoScope reads.
- **`upload`**: only when you ask for it with `--s3-upload` (see [Publishing](#publishing) below).

{%
  include-markdown "../../../includes/includemd_vigenettes_run_together_defaults.md"
%}

---

## Inputs

### What You Need

You need a table that CartLoader can read as text. If your Salus-STS data came only in another form (for example a binary or AnnData file), export a molecule table from it first; CartLoader has no reader for such files. A table that lists counts per cell with no positions cannot be used: every count needs an X and a Y.

Look at the first lines of the table (`zcat your_table.tsv.gz | head`, or `head` for an uncompressed file) and note:

| What `run_together` needs | Find it in your table | Option |
|---|---|---|
| X and Y coordinates | the two position columns | `--colname-transcript-x`, `--colname-transcript-y` |
| Gene | the column with gene **symbols** (what CartoScope shows and the model filter matches); not a column of database identifiers when both exist | `--colname-transcript-feature` |
| Count (optional) | a column with the number of molecules at that row; leave it out when each row is one molecule | `--colname-transcript-count` |
| Coordinate unit | see [Coordinate units](#coordinate-units) | `--units-per-um` |
| Delimiter | tab (the default) or comma | comma: `"--csv-delim ,"` in `ingest.extra_flags` (see [Configuration](#configuration)) |
| Comment lines | lines starting with `#` before the header | `"--csv-comment"` in `ingest.extra_flags` |
| Cell ID (optional) | a cell or segment ID on every row | see [Cells](#cells) |

Columns are found by name, so their order does not matter, and other columns are ignored. The table is named with `--raw-transcript`, so its file name does not matter; it may be gzip-compressed (`.gz`) but must not be packed (unpack a `.tar.gz` or `.zip` first). A `.parquet` table is converted to a comma-separated file first and read with `--csv-delim ,` automatically. All the rules of the conversion are on the [generic platform page](../../reference/platforms/generic.md#file-contents).

### Coordinate Units

FICTURE and CartoScope work in micrometers, so ingest must know how many coordinate units make one µm (`--units-per-um`). Without the option, one coordinate unit is taken as 1 µm. CartLoader has no stored value for Salus-STS, so find the unit for your data:

1. Look up what one coordinate step is in the documentation of the pipeline that wrote your table, or ask whoever produced it. If one step is *d* µm (for example a pixel or spot pitch), then `--units-per-um` is 1/*d*. If the coordinates are in nanometers, it is `1000`. See [How do I define scaling?](../../faq/define_units_per_um.md).
2. Check the result before running FICTURE: run the command below with `--only ingest` added, then open `tsv/<id>/xy.png`. It is drawn at 1 µm per pixel, so its width and height in pixels are the size of the tissue in µm. Compare them with the known size of your section. `tsv/<id>/coordinate_minmax.tsv` gives the same range as numbers.

---

## Configuration

The delimiter, comment lines and the `xy.png` check image have no command-line options. Set them in a small config file in the work directory:

```bash
cat > salus.json <<'EOF'
{ "ingest": { "extra_flags": ["--sge-visual"] } }
EOF
```

| Key | Value | Why |
|---|---|---|
| `ingest.extra_flags` | `["--sge-visual"]` | A list of options passed unchanged to the ingest stage (`sge_convert`). `--sge-visual` draws `tsv/<id>/xy.png`, which the generic profile does not draw by default. |

Add to the same list when your table needs it:

| Add to `ingest.extra_flags` | When |
|---|---|
| `"--csv-delim ,"` | The table is comma-separated. A `.parquet` table does not need it: it gets `--csv-delim ,` by itself. |
| `"--csv-comment"` | The table has lines starting with `#` before the header. The header line itself must not start with `#`. |

For example, a comma-separated table with comment lines: `{ "ingest": { "extra_flags": ["--csv-delim ,", "--csv-comment", "--sge-visual"] } }`.

---

## Command

First fill in your values, from the first lines of your table and from [Coordinate units](#coordinate-units). The upper-case names are placeholders, not Salus-STS column names:

```bash
work_dir=/path/to/work/directory   # replace: holds your table and salus.json
raw_table=salus_molecules.tsv.gz   # replace: the file name of your table, in ${work_dir}
col_x=X_COLUMN_NAME                # replace: header name of the X column
col_y=Y_COLUMN_NAME                # replace: header name of the Y column
col_gene=GENE_COLUMN_NAME          # replace: header name of the gene-symbol column
col_count=COUNT_COLUMN_NAME        # replace: header name of the count column
units_per_um=1                     # replace: coordinate units per µm
cd ${work_dir}
```

Then run the pipeline, either with a local [installation](../../installation.md) (activate the environment where CartLoader is installed first) or with the [Docker image](../quickstart/run_in_docker.md):

=== "Locally"

    ```bash
    cartloader run_together \
      --platform generic \
      --raw-transcript ./${raw_table} \
      --config salus.json \
      --colname-transcript-x ${col_x} \
      --colname-transcript-y ${col_y} \
      --colname-transcript-feature ${col_gene} \
      --colname-transcript-count ${col_count} \
      --units-per-um ${units_per_um} \
      --out-dir ./out/salus \
      --id salus \
      --threads 4 -j 4
    ```

=== "Docker"

    ```bash
    docker run --rm -v ${work_dir}:/data hyunminkang/cartloader:latest \
      run_together \
      --platform generic \
      --raw-transcript /data/${raw_table} \
      --config /data/salus.json \
      --colname-transcript-x ${col_x} \
      --colname-transcript-y ${col_y} \
      --colname-transcript-feature ${col_gene} \
      --colname-transcript-count ${col_count} \
      --units-per-um ${units_per_um} \
      --out-dir /data/out/salus \
      --id salus \
      --threads 4 -j 4
    ```

If each row of your table is one molecule (no count column), delete the `--colname-transcript-count` line: every row then counts as 1.

| Option | Stage | Meaning, and why this value |
|---|---|---|
| `--platform generic` | all | Use the [generic profile](../../reference/platforms/generic.md). Salus-STS has no profile of its own, so the generic profile supplies the stages and their defaults. |
| `--raw-transcript ./${raw_table}` | `ingest` | Your molecule table, converted at ingest. A raw table is never found automatically, so it is always named. |
| `--config salus.json` | `ingest` | Turns on `xy.png`, and sets the delimiter or comment lines when you add them (see [Configuration](#configuration)). |
| `--colname-transcript-x ${col_x}`, `--colname-transcript-y ${col_y}` | `ingest` | The coordinate columns of your table. Without them, ingest looks for columns named `X` and `Y`. |
| `--colname-transcript-feature ${col_gene}` | `ingest` | The gene column. Without it, ingest looks for `gene`. |
| `--colname-transcript-count ${col_count}` | `ingest` | The count column; rows with a count of 0 are dropped. Without it, every row counts as 1. |
| `--units-per-um ${units_per_um}` | `ingest` | Coordinate units per µm, the value you found under [Coordinate units](#coordinate-units). 1 (the default) means the coordinates are already in µm. |
| `--out-dir ./out/salus` | all | Where every output goes. |
| `--id salus` | `cartload` | The sample ID (no spaces). It names `tsv/<id>/` and the packaged directory. Because it equals the `--out-dir` basename, the packaged directory is `cartl/salus/`. Default: `rep1`. |
| (no `--width`, `--n-factor`) | `ficture-hex` | The defaults: 12 µm hexagons with 12, 24 and 48 factors, the same on every platform. See [Choosing `--width` and `--n-factor`](../concepts.md#choosing-width-and-n-factor). |
| `--threads 4` | all | Threads per job (default: `4`). |
| `-j 4` | all | Number of jobs run at the same time (default: `1`). Up to `-j` × `--threads` CPU cores are used. |
| `--dry-run` | — | (optional) Write the Makefile and print every command without running it. |
| `--only ingest` | — | (optional) Run only the ingest stage, to check `xy.png` before FICTURE. Run the command again without it to continue. |

!!! note "Expected warning"
    Without a cell column, the run starts with `WARNING: no cell-level analysis is planned (cell analysis 'cartloader' skipped)`. That is expected: the run stays at the pixel level.

A dry run shows your column mapping on the ingest line, for example `cartloader sge_convert --platform generic ... --in-csv ./salus_molecules.tsv.gz --csv-colname-x X_COLUMN_NAME --csv-colname-y Y_COLUMN_NAME --csv-colname-feature-name GENE_COLUMN_NAME --csv-colname-count COUNT_COLUMN_NAME --units-per-um 1.0 --sge-visual`. The dry run does not open the table, so a wrong column name or delimiter shows up only when ingest runs: run `--only ingest` first.

---

## Check Your Run

{%
  include-markdown "../../../includes/includemd_vigenettes_check_run.md"
%}

For this run (this config draws `xy.png` too):

- `out/salus/tsv/salus/xy.png`: open it first. You should see the outline of your tissue. A picture that is tiny, huge or stretched means `--units-per-um` is wrong; a run that stops in `ingest` usually means a column name or the delimiter is wrong.
- `out/salus/tsv/salus/coordinate_minmax.tsv`: the X and Y range in µm.
- The first lines of `out/salus/tsv/salus/transcripts.unsorted.tsv.gz`: the header is `X  Y  gene  count`, and `gene` should hold gene symbols.
- `out/salus/tsv/salus/feature.clean.tsv.gz`: every gene kept, with its total count. Check that the genes you know are there and that control features are gone.

---

## Outputs

Everything is written under `--out-dir`: `tsv/` (the converted molecules), `fic/` (the factor results), `mk/` (the done flags) and `cartl/` (the packaged directory). [Understanding Your Results](../results.md#where-everything-is) shows the full layout.

The result to deploy is `out/salus/cartl/salus/`: a `catalog.yaml` and the files it lists. With no cells and no images, it holds these layers:

| Layer in CartoScope | Files in `cartl/salus/` |
|---|---|
| SGE overview (all molecules as a gray image, dark and light versions) | `sge-mono-dark.pmtiles`, `sge-mono-light.pmtiles` |
| Molecules, searchable by gene | `genes_all.pmtiles` and `genes_bin*.pmtiles` (genes split into up to `--bin-count` files, default 500) |
| Factors on hexagons, one per model | `t12-f12.pmtiles`, `t12-f24.pmtiles`, `t12-f48.pmtiles` |
| Decoded factor image, one per model | `t12-f12-pixel-pixel-raster.pmtiles`, and the same for `t12-f24` and `t12-f48` |
| Factor UMAP, one per model | `t12-f12-umap.pmtiles`, and the same for the other models |
| Factor tables (top genes, colors, differential expression) | `t12-f*-info.tsv`, `t12-f*-rgb.tsv`, `t12-f*-bulk-de.tsv`, `t12-f*-model.tsv` |

With a cell column (see [Cells](#cells)), the cell layers `cartloader-cells.pmtiles`, `cartloader-pixel-raster.pmtiles` and `cartloader-umap.pmtiles` are added, with their tables. See [Understanding Your Results](../results.md) for what each file means and which to open first.

---

## Viewing

<div class="grid cards generic" markdown>

-   ![Reference image from an earlier CartLoader run on Salus-STS data](../../images/starter_vignettes/salus.t18_f12_p18_a6.png)

    ---

    #### Reference image (earlier run)

    A decoded factor image of what appears to be a hippocampal region (judged from the image only; the tissue is not recorded), kept from an earlier CartLoader run on Salus-STS data (as its file name records), made with an earlier version of CartLoader and the settings used at the time. The input table, its columns and the command of that run are not recorded, so it is not the output of the command on this page and cannot be reproduced from it. Use it only as an impression of what Salus-STS data can look like after factor decoding. Its name follows the older model naming (`t18_f12_p18_a6`: 18 µm hexagons, 12 factors), while a current run names a model like `t12-f12`.

</div>

## Publishing

{%
  include-markdown "../../../includes/includemd_vigenettes_publish.md"
%}

---

## Variations

### Cells

If your table has a cell or segment ID on every row, carry it into the molecule table and turn on the cell analysis by adding two options to the command (`col_cell` set like the other column names):

```bash
col_cell=CELL_COLUMN_NAME          # replace: header name of the cell-ID column
```

```bash
  --colname-transcript-cell ${col_cell} \
  --colname-cell ${col_cell}
```

`--colname-transcript-cell` makes ingest keep that column as the fifth column of the molecule table; `--colname-cell` runs the `ficture-cells` stage from it, with the model that has the most factors. Rows whose cell ID is `-1`, `0`, `NA` or `UNASSIGNED` belong to no cell. Cell centroids and outlines from a separate segmentation are added with `--in-cell-xy` and `--in-cell-boundary`; their formats are on the [generic platform page](../../reference/platforms/generic.md#file-contents).

### A Histology Image

The generic profile finds no image by itself. An RGB image (for example H&E) that is **already aligned** to the molecule coordinates, with its upper-left corner at coordinate (0, 0), can be added with:

```bash
  --image type=hne,source=/path/to/he_image.tif,georef_plain=true,um_per_pixel=0.5
```

`georef_plain=true` places the image from (0, 0) to its size in pixels times `um_per_pixel`; replace `0.5` with your image's µm per pixel. If the image is not aligned that way, it will not line up with the molecules; [Background Images](../images.md) and [Image Modalities](../../reference/run_together_images.md) explain the other placements, and [Image orientation](../../faq/background_image_orientation.md) the rotation and flip options.

### Several Sections

To fit one joint model across sections, list the tables in a tab-separated sample sheet with a header row (columns aligned with spaces for display only):

```
id      raw_transcript
sec1    /data/sec1_molecules.tsv.gz
sec2    /data/sec2_molecules.tsv.gz
```

```bash
cartloader run_together \
  --platform generic \
  --samples samples.tsv \
  --config salus.json \
  --colname-transcript-x ${col_x} \
  --colname-transcript-y ${col_y} \
  --colname-transcript-feature ${col_gene} \
  --colname-transcript-count ${col_count} \
  --units-per-um ${units_per_um} \
  --out-dir ./out/salus_joint \
  --threads 4 -j 8
```

The column names, the delimiter and the unit apply to every table of the run, so the tables must share them. Each section is packaged in `cartl/salus_joint-<id>/` next to a `multi-catalog.yaml`; see [Multiple Samples](../pipelines/run_together_multi.md).

### Molecules on a Grid

If the molecules of a spot or pixel all carry its single coordinate, they form a regular grid of stacked points. `--jitter-xy <µm>` spreads each one by a random offset of up to that many µm in X and Y as the molecule table is written; about half the grid pitch is the usual choice. It is off by default and changes the data for every later stage. See [Coordinate jitter at ingest](../../reference/run_together_inputs.md#coordinate-jitter-at-ingest).

---

## Troubleshooting

- **`Missing input column(s) (...) in the header of the input file: [...]`** at ingest. The list in brackets is what ingest read as the header. If it is one long name, the delimiter is wrong (add `"--csv-delim ,"` for a comma-separated table). If it shows your column names, one of the `col_*` values does not match; names are case-sensitive. If it shows a comment line, add `"--csv-comment"`. See [Missing input column](../../faq/troubleshooting.md#missing-input-column).
- **The tissue is the wrong size.** `--units-per-um` is wrong; see [Coordinate units](#coordinate-units) and [The tissue is the wrong size or in the wrong place](../../faq/troubleshooting.md#wrong-scale).
- **Mitochondrial or ribosomal genes dominate the factors, or CartoScope shows identifiers instead of gene names.** The gene column holds identifiers; name the gene-symbol column instead.
- Anything else: [Troubleshooting](../../faq/troubleshooting.md). To resume after fixing the cause, run the same command again; finished stages are skipped (see [Resume or Restart](../../faq/restart_or_resume.md)).

---

## Next Steps

- [Understanding Your Results](../results.md): what each output file is and what to open first.
- [Customizing a Run](../customize.md): changing filters, models, cell analyses and packaging.
- [Generic platform page](../../reference/platforms/generic.md): every input the generic profile accepts.
- [Generic tutorial](./generic.md) and [Pixel-seq tutorial](./pixelseq.md): the same route on real data.
- [What if my platform is not supported?](../../faq/unsupported_platform.md)
- [Share and Publish](../publish.md): uploading and depositing the result.
- How these defaults are set: the generic profile next to every platform profile, key by key, in [How Each Platform Is Configured](../../reference/platform_profiles.md).

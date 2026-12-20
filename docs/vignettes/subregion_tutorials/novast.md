# Nova-ST Guide

This guide runs the whole CartLoader pipeline on **Nova-ST data in the table format that CartLoader's `nova_st` ingest preset reads**, with a single [`run_together`](../../reference/run_together.md) command. It assumes you have such a table for one tissue section.

!!! warning "Placeholder paths, not run on real data"
    No public Nova-ST example dataset comes with CartLoader. The commands on this page use placeholder file names, and the maintainers of this page have not run them on real Nova-ST data. They were checked with `--dry-run`, and the ingest stage was also run, on a small made-up table laid out the way the `nova_st` preset expects. What CartLoader expects of the file comes from that preset, not from a real Nova-ST delivery. The coordinate unit and the content of the gene column are **not verified against real data**: confirm both for your own file (see [Inputs](#inputs)).

Nova-ST has no dedicated `run_together` profile. Its table goes through the [generic profile](../../reference/platforms/generic.md) (`--platform generic`), together with the `nova_st` ingest preset of `sge_convert`. A **profile** is the set of defaults `run_together` uses for one platform: where it looks for files, which columns it reads, and which models it trains. An **ingest preset** is a smaller thing: the column names and the delimiter of one platform's table.

| Page | Use it to |
|---|---|
| This guide | Run a Nova-ST table from start to finish |
| [Generic platform page](../../reference/platforms/generic.md) | Look up [every table layout the generic profile accepts](../../reference/platforms/generic.md#expected-input), cell inputs, and a full config |
| [Generic tutorial](./generic.md) | See a raw table worked through on real data, with the full list of [ingest presets](./generic.md#ingest-presets) |

---

## What This Run Does

One `run_together` command runs these stages in order and skips, on a rerun, the ones that already finished. Each stage is explained in [How the Pipeline Works](../concepts.md#at-a-glance).

- **`ingest`**: reads the table with the `nova_st` preset (skips the lines that start with `#`, reads `x`, `y`, `geneID` and `MIDCount`), divides the coordinates by `--units-per-um`, drops rows with a count of 0 and control features, writes CartLoader's standard molecule table (the **SGE**, spatial gene expression: `X`, `Y`, `gene`, `count`), and draws `xy.png`, a picture of every molecule position.
- **`ficture-hex`**: finds spatial factors with FICTURE. It trains one model per hexagon width and factor count (with the defaults `t12_f12`, `t12_f24` and `t12_f48`), decodes every molecule with each model, and draws a UMAP.
- **`ficture-cells`**: not run. The table has no cell IDs, so the analysis stays at the pixel level. See [Cells](#cells) if your table has them.
- **`cartload`**: packages the molecules and the results as PMTiles files with a `catalog.yaml`, the form CartoScope reads.
- **`upload`**: only when you ask for it with `--s3-upload` (see [Publishing](#publishing) below).

{%
  include-markdown "../../../includes/includemd_vigenettes_run_together_defaults.md"
%}

---

## Inputs

### The Table

CartLoader reads one tab-separated table per section, optionally gzip-compressed (`.gz`). It is not auto-detected: you name it with `--raw-transcript`, so its file name does not matter. Unpack it first if it came in a `.tar.gz` or `.zip`.

What the `nova_st` preset expects:

| What | Expected by the preset | Notes |
|---|---|---|
| Comment lines | lines starting with `#` before the header | skipped. A header line that itself starts with `#` (`#geneID<TAB>x<TAB>y<TAB>MIDCount`) is still found: when it is the last `#` line and holds the expected columns, it is used as the header and a `NOTE: --csv-comment skips '#' lines, so the column names are taken from the last leading '#' line: [...]` is printed |
| Delimiter | tab | |
| X coordinate | column `x` | divided by `--units-per-um` |
| Y coordinate | column `y` | divided by `--units-per-um` |
| Gene | column `geneID` | becomes the gene name shown in CartoScope (see [Gene names](#gene-names)) |
| Count | column `MIDCount` | rows with a count of 0 are dropped |
| Other columns | — | ignored |

Columns are found by name, so their order does not matter. The shape of a file the preset reads (illustrative, made up; not a real Nova-ST file):

```text
#comment line
#comment line
geneID	x	y	MIDCount
Snap25	1203	884	2
Mbp	1203	885	1
```

Before you run, look at the first lines of your own file (`zcat your_table.tsv.gz | head`, or `head` for an uncompressed file) and confirm that it has these column names. If any name differs, keep the preset and name that column with the matching `--colname-transcript-*` option (`-x`, `-y`, `-feature`, `-count`), which overrides the preset's column.

### Coordinate Units

FICTURE and CartoScope work in micrometers, so ingest must know how many coordinate units make one µm (`--units-per-um`). The `nova_st` preset does not set a unit: without `--units-per-um`, one coordinate unit is taken as 1 µm. Whether that is right for Nova-ST is **not verified against real data**.

Find the unit for your data:

1. Look up what one coordinate step is in the documentation of the pipeline that wrote your table, or ask whoever produced it. If one step is *d* µm (for example the pitch of the capture spots), then `--units-per-um` is 1/*d*. If the coordinates are in nanometers, it is `1000`. See [How do I define scaling?](../../faq/define_units_per_um.md).
2. Check the result before running FICTURE: run the command below with `--only ingest` added, then open `tsv/<id>/xy.png`. It is drawn at 1 µm per pixel, so its width and height in pixels are the size of the tissue in µm. Compare them with the known size of your section. `tsv/<id>/coordinate_minmax.tsv` gives the same range as numbers.

### Gene Names

The preset takes the gene from `geneID`. CartoScope shows this column as the gene name, and the default model filter (`^(Gm[0-9]|MT-|mt-|Rps|Rpl)`, see the defaults box above) matches gene **symbols**. If your `geneID` column holds database identifiers (for example Ensembl IDs) and the table also has a symbol column, name the symbol column with `--colname-transcript-feature <column>`. Which of the two a Nova-ST table holds is not verified here.

---

## Configuration

The preset is selected with the config key `ingest.sge_platform`. There are two equivalent ways to give it; both were checked with `--dry-run` and plan the same ingest command.

**Route 1: a `--config` file (used in the command below).** Write it in the work directory:

```bash
cat > novast.json <<'EOF'
{ "ingest": { "sge_platform": "nova_st", "extra_flags": ["--sge-visual"] } }
EOF
```

| Key | Value | Why |
|---|---|---|
| `ingest.sge_platform` | `nova_st` | Ingest with the `nova_st` preset of `sge_convert` instead of the generic one (columns `X`, `Y`, `gene`). Spell it exactly: a wrong name stops planning (also with `--dry-run`) with `ERROR: ingest.sge_platform '<name>' is not a sge_convert platform; choose one of: ...`. |
| `ingest.extra_flags` | `["--sge-visual"]` | Options passed unchanged to `sge_convert`. `--sge-visual` draws `tsv/<id>/xy.png`, which the generic profile does not draw by default. |

**Route 2: a `--platform-json` file.** `--platform-json` adds settings to the built-in profile before anything else is read, so a file kept with your Nova-ST data acts as a reusable "Nova-ST profile". It can carry the unit too:

```bash
cat > novast_profile.json <<'EOF'
{ "ingest": { "sge_platform": "nova_st", "units_per_um": 1, "extra_flags": ["--sge-visual"] } }
EOF
```

`ingest.units_per_um` is the config form of `--units-per-um`; replace `1` with the value for your data. With this file, give `--platform generic --platform-json novast_profile.json` and leave out `--config` and `--units-per-um`. A `--config` file and command-line options still override it.

**What the preset sets.** The preset is only a shortcut. Without it, the same ingest is:

```bash
cat > novast_explicit.json <<'EOF'
{ "ingest": { "extra_flags": ["--csv-comment", "--sge-visual"] } }
EOF
```

with `--colname-transcript-x x --colname-transcript-y y --colname-transcript-feature geneID --colname-transcript-count MIDCount` on the command line. `--csv-comment` makes ingest skip lines starting with `#`; tab is already the default delimiter. On the test table, both forms wrote the same molecule table. The preset sets no coordinate unit in either form.

---

## Command

Set the two values, then run the pipeline, either with a local [installation](../../installation.md) (activate the environment where CartLoader is installed first) or with the [Docker image](../quickstart/run_in_docker.md). The table and `novast.json` must be in the work directory.

```bash
work_dir=/path/to/work/directory   # replace: holds your table and novast.json
units_per_um=1                     # replace: coordinate units per µm (see Coordinate units)
cd ${work_dir}
```

=== "Locally"

    ```bash
    cartloader run_together \
      --platform generic \
      --raw-transcript ./novast_input.tsv.gz \
      --config novast.json \
      --units-per-um ${units_per_um} \
      --out-dir ./out/novast \
      --id novast \
      --threads 4 -j 4
    ```

=== "Docker"

    ```bash
    docker run --rm -v ${work_dir}:/data hyunminkang/cartloader:latest \
      run_together \
      --platform generic \
      --raw-transcript /data/novast_input.tsv.gz \
      --config /data/novast.json \
      --units-per-um ${units_per_um} \
      --out-dir /data/out/novast \
      --id novast \
      --threads 4 -j 4
    ```

`novast_input.tsv.gz` stands for your Nova-ST table under whatever name it has.

| Option | Stage | Meaning, and why this value |
|---|---|---|
| `--platform generic` | all | Use the [generic profile](../../reference/platforms/generic.md). Nova-ST has no profile of its own, so the generic profile supplies the stages and their defaults, and the preset supplies the columns. |
| `--raw-transcript ./novast_input.tsv.gz` | `ingest` | The Nova-ST table, converted at ingest. A raw table is never found automatically, so it is always named. |
| `--config novast.json` | `ingest` | Selects the `nova_st` preset and turns on `xy.png` (see [Configuration](#configuration)). |
| `--units-per-um ${units_per_um}` | `ingest` | Coordinate units per µm. The preset sets none, and 1 (the default) means the coordinates are already in µm; set the value you found under [Coordinate units](#coordinate-units). |
| (no `--colname-transcript-*`) | `ingest` | The preset already names `x`, `y`, `geneID` and `MIDCount`. Add an option only for a column whose name differs in your file. |
| `--out-dir ./out/novast` | all | Where every output goes. |
| `--id novast` | `cartload` | The sample ID (no spaces). It names `tsv/<id>/` and the packaged directory. Because it equals the `--out-dir` basename, the packaged directory is `cartl/novast/`. Default: `rep1`. |
| (no `--width`, `--n-factor`) | `ficture-hex` | The defaults: 12 µm hexagons with 12, 24 and 48 factors, the same on every platform. See [Choosing `--width` and `--n-factor`](../concepts.md#choosing-width-and-n-factor). |
| `--threads 4` | all | Threads per job (default: `4`). |
| `-j 4` | all | Number of jobs run at the same time (default: `1`). Up to `-j` × `--threads` CPU cores are used. |
| `--dry-run` | — | (optional) Write the Makefile and print every command without running it. |
| `--only ingest` | — | (optional) Run only the ingest stage, to check `xy.png` before FICTURE. Run the command again without it to continue. |

With `--platform-json` (Route 2), the command is the same without `--config` and `--units-per-um`:

```bash
cartloader run_together \
  --platform generic \
  --raw-transcript ./novast_input.tsv.gz \
  --platform-json novast_profile.json \
  --out-dir ./out/novast \
  --id novast \
  --threads 4 -j 4
```

!!! note "Expected warning"
    The run starts with `WARNING: no cell-level analysis is planned (cell analysis 'cartloader' skipped)`. That is expected: the generic profile can analyze cells, but this table has no cell-ID column, so the run stays at the pixel level.

A dry run shows the preset at work: its ingest line is `cartloader sge_convert --platform nova_st ... --in-csv ./novast_input.tsv.gz --units-per-um 1.0 --sge-visual` (with your unit in place of `1.0`).

---

## Check Your Run

{%
  include-markdown "../../../includes/includemd_vigenettes_check_run.md"
%}

For this run (this config draws `xy.png` too):

- `out/novast/tsv/novast/xy.png`: open it first. You should see the outline of your tissue. A picture that is tiny, huge or stretched means `--units-per-um` is wrong.
- `out/novast/tsv/novast/coordinate_minmax.tsv`: the X and Y range in µm.
- The first lines of `out/novast/tsv/novast/transcripts.unsorted.tsv.gz`: the header is `X  Y  gene  count`, and `gene` should hold the names you expect to see in CartoScope.
- `out/novast/tsv/novast/feature.clean.tsv.gz`: every gene kept, with its total count. Check that the genes you know are there and that control features are gone.

---

## Outputs

Everything is written under `--out-dir`: `tsv/` (the converted molecules), `fic/` (the factor results), `mk/` (the done flags) and `cartl/` (the packaged directory). [Understanding Your Results](../results.md#where-everything-is) shows the full layout.

The result to deploy is `out/novast/cartl/novast/`: a `catalog.yaml` and the files it lists. With no cells and no images, it holds these layers:

| Layer in CartoScope | Files in `cartl/novast/` |
|---|---|
| SGE overview (all molecules as a gray image, dark and light versions) | `sge-mono-dark.pmtiles`, `sge-mono-light.pmtiles` |
| Molecules, searchable by gene | `genes_all.pmtiles` and `genes_bin*.pmtiles` (genes split into up to `--bin-count` files, default 500) |
| Factors on hexagons, one per model | `t12-f12.pmtiles`, `t12-f24.pmtiles`, `t12-f48.pmtiles` |
| Decoded factor image, one per model | `t12-f12-pixel-pixel-raster.pmtiles`, and the same for `t12-f24` and `t12-f48` |
| Factor UMAP, one per model | `t12-f12-umap.pmtiles`, and the same for the other models |
| Factor tables (top genes, colors, differential expression) | `t12-f*-info.tsv`, `t12-f*-rgb.tsv`, `t12-f*-bulk-de.tsv`, `t12-f*-model.tsv` |

See [Understanding Your Results](../results.md) for what each file means and which to open first.

---

## Viewing

There is no reference result for Nova-ST on this site. To look at your own result, publish it as below.

## Publishing

{%
  include-markdown "../../../includes/includemd_vigenettes_publish.md"
%}

---

## Variations

### Cells

The table the preset reads has no cell column. If your table has one (a cell or segment ID on every row), carry it into the molecule table and turn on the cell analysis by adding two options to the command (`cell_id` stands for your column's name):

```bash
  --colname-transcript-cell cell_id \
  --colname-cell cell_id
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
sec1    /data/sec1_novast.tsv.gz
sec2    /data/sec2_novast.tsv.gz
```

```bash
cartloader run_together \
  --platform generic \
  --samples samples.tsv \
  --config novast.json \
  --units-per-um ${units_per_um} \
  --out-dir ./out/novast_joint \
  --threads 4 -j 8
```

The preset, the column names and the unit apply to every table of the run, so the tables must share them. Each section is packaged in `cartl/novast_joint-<id>/` next to a `multi-catalog.yaml`; see [Multiple Samples](../pipelines/run_together_multi.md).

### Molecules on a Grid

If every molecule of a capture spot carries the spot's single coordinate, the molecules form a regular grid of stacked points. `--jitter-xy <µm>` spreads each one by a random offset of up to that many µm in X and Y as the molecule table is written; about half the spot pitch is the usual choice. It is off by default and changes the data for every later stage. See [Coordinate jitter at ingest](../../reference/run_together_inputs.md#coordinate-jitter-at-ingest).

---

## Troubleshooting

- **`Missing input column(s) (x) in the header of the input file: [...]`** at ingest. The list in brackets is what ingest read as the header. If it shows your real column names, name the differing column with a `--colname-transcript-*` option. If it shows the values of your first data row, the real header was not found among the lines that start with `#`. A `#` header is used only when it is the **last** line starting with `#` before the data and holds every column the preset (or your `--colname-transcript-*` options) asks for; the message then adds `With --csv-comment every line starting with '#' is skipped, ...`. Check the column names in that line, or make a copy of the table whose header does not start with `#`.
- **`ERROR: ingest.sge_platform '...' is not a sge_convert platform; choose one of: ...`** before anything runs. The preset name is misspelled; use `nova_st`.
- **The tissue is the wrong size.** `--units-per-um` is wrong; see [Coordinate units](#coordinate-units) and [The tissue is the wrong size or in the wrong place](../../faq/troubleshooting.md#wrong-scale).
- **Mitochondrial or ribosomal genes dominate the factors, or CartoScope shows identifiers instead of gene names.** The gene column holds identifiers, not symbols; see [Gene names](#gene-names).
- Anything else: [Troubleshooting](../../faq/troubleshooting.md). To resume after fixing the cause, run the same command again; finished stages are skipped (see [Resume or Restart](../../faq/restart_or_resume.md)).

---

## Next Steps

- [Understanding Your Results](../results.md): what each output file is and what to open first.
- [Customizing a Run](../customize.md): changing filters, models, cell analyses and packaging.
- [Generic platform page](../../reference/platforms/generic.md): every input the generic profile accepts.
- [Generic tutorial](./generic.md) and [Pixel-seq tutorial](./pixelseq.md): the same route on real data.
- [Share and Publish](../publish.md): uploading and depositing the result.
- How these defaults are set: the columns and delimiter of each ingest preset, and the generic profile next to every platform profile, in [How Each Platform Is Configured](../../reference/platform_profiles.md#ingest-presets-of-sge_convert).

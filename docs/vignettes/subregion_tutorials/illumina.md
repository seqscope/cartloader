# Illumina StrataMap Tutorial

This tutorial runs the whole CartLoader pipeline on **Illumina StrataMap** data with a single [`run_together`](../../reference/run_together.md) command. It assumes that you have StrataMap data in its standard output format: a MEX count matrix (`barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz`) whose barcodes carry the spatial position of each spot. A cell-boundary file is optional.

!!! warning "No example dataset: placeholder paths"
    There is no public StrataMap example dataset for this tutorial, so it has nothing to download. Every path on this page is a placeholder (`data/S1/...`). Replace each one with the path of your own files. The maintainers of this page have not run it on real StrataMap data. Every command and the sample sheet were checked with `--dry-run` on small mock files laid out as described below. The ingest command (`cartloader sge_convert --platform illumina`) and the cell assignment command (`spatula tsv-add-cell-id`) that the dry run prints were also run on those mock files, one by one.

| Page | What it covers | Use it to |
|---|---|---|
| This tutorial | One command for one sample, then the variations: no cells, an H&E image, several samples | Run your own StrataMap data from start to finish |
| [Illumina StrataMap platform page](../../reference/platforms/illumina.md) | The file reference | Look up [which files, columns and units are expected](../../reference/platforms/illumina.md#expected-input), and [what to do when your files are named or laid out differently](../../reference/platforms/illumina.md#if-your-data-is-not-in-the-standard-layout) |

Every command here uses the Illumina profile: the built-in settings that `--platform illumina` selects ([written out in full below](#what-the-profile-sets)).

---

## What This Run Does

One `run_together` command runs these stages in order and skips, on a rerun, the ones that already finished. Each stage is explained in [How the Pipeline Works](../concepts.md#at-a-glance).

- **`ingest`**: reads the three MEX files and takes X and Y from each barcode. It works out from the barcodes whether the coordinates are in nanometers or micrometers, converts them to µm, and drops control features. It draws `xy.png`, a picture of every spot. If you give a cell-boundary file, it then assigns each spot to the cell polygon that contains it.
- **`ficture-hex`**: finds spatial factors with FICTURE. It trains one model per hexagon width and factor count (with the defaults, `t12_f12`, `t12_f24` and `t12_f48`), decodes every spot with each model, and draws a UMAP.
- **`ficture-cells`**: runs only with a cell-boundary file. The `cartloader` cell analysis counts the genes in each cell, describes each cell with the 48-factor model, clusters the cells, and decodes the pixels again with those clusters.
- **`cartload`**: packages the spots and the results as PMTiles files with a `catalog.yaml`, the form CartoScope reads.
- **`images`**: runs only if you add an image; the profile finds none by itself (see [Adding an H&E image](#adding-an-he-image)).
- **`upload`**: runs only when you ask for it with `--s3-upload` (see [Publishing](#publishing)).

StrataMap has no per-molecule records. Each row of the ingested table is one barcode position, one gene, and the count of that gene at that position.

{%
  include-markdown "../../../includes/includemd_vigenettes_run_together_defaults.md"
%}

---

## Inputs

### The Files

Install CartLoader (see [Installation](../../installation.md)) and activate its Python environment, or use the [Docker image](../quickstart/run_in_docker.md) `hyunminkang/cartloader`. Then put your files in a work directory. This page uses this layout:

```text
${work_dir}/
└── data/
    └── S1/
        ├── mex/
        │   ├── barcodes.tsv.gz      required
        │   ├── features.tsv.gz      required
        │   └── matrix.mtx.gz        required
        ├── cell_boundaries.csv      optional: turns on the cell analysis
        └── cells.csv                optional: cell centroids
```

Only the three file names inside `mex/` are fixed. The folder names and the two cell file names can be anything, because you give every path in the sample sheet (see [Configuration](#configuration)). The profile does not search a directory for StrataMap files, so `--in-dir` does not work on this platform. The platform page lists every file, what happens when it is missing, and how to handle other layouts: [Illumina StrataMap: Expected Input](../../reference/platforms/illumina.md#expected-input).

### What Ingest Reads from Each File

| File | What is read | Notes |
|---|---|---|
| `mex/barcodes.tsv.gz` | One barcode per line, no header. Each barcode is split on `:`. Field 2 is **Y** and field 3 is **X**. Field 1 (for example `SBC`) is not used. | Example: `SBC:686.951:4668.15` gives X = 4668.15 and Y = 686.951. |
| `mex/features.tsv.gz` | Column 1 is the feature ID and column 2 the gene name. | The gene name becomes the `gene` of every row, so it is the name CartoScope shows and the name the gene filters match. |
| `mex/matrix.mtx.gz` | The Matrix Market coordinate file (features × barcodes). The first count column after the row and column indices is used (`--icols-mtx 1`). | |
| `cell_boundaries.csv` (optional) | Comma-separated with a header row: `cell_id`, `vertex_x`, `vertex_y`, one row per polygon vertex, in µm. It can also be gzip-compressed (`.csv.gz`). | Consecutive rows with the same `cell_id` make one polygon. The polygons are never rescaled, so they must be in µm and in the same frame as the barcode coordinates. |
| `cells.csv` (optional) | A header row with `cell_id`, `X`, `Y` (µm). | The cell centers of the cell layer. The IDs must match those in `cell_boundaries.csv`. |

These columns are what the profile and `sge_convert` read; they are not taken from a published Illumina specification. The [File contents](../../reference/platforms/illumina.md#file-contents) section of the platform page shows example rows of every file.

Gene names that match `^(Unassigned|Neg|BLANK|Blank|Intergenic|Deprecated|System|NCS-|NCP-)` are removed at ingest (change with `--ingest-exclude-feature-regex`).

### Coordinate Units

FICTURE and CartoScope work in micrometers. StrataMap barcodes come in two forms, and the two differ by a factor of 1000:

| Barcode | Coordinate unit | `--units-per-um` |
|---|---|---|
| `SBC:433503:2393851` (older) | nanometers | `1000` |
| `SBC:686.951:4668.15` (current) | micrometers | `1` |

You do not set the unit. Ingest reads the barcode file and decides:

1. Any coordinate with a decimal point means micrometers (`1`).
2. Otherwise, coordinates of 100,000 or more mean nanometers (`1000`), and smaller ones mean micrometers (`1`).
3. If the file has no readable coordinate, ingest warns and assumes nanometers (`1000`).

It prints the value it used, for example:

```text
Detected micron barcode coordinates in data/S1/mex/barcodes.tsv.gz: using --units-per-um 1
```

To set the unit yourself, see [Setting the unit by hand](#setting-the-unit-by-hand). For the general question, see [How to define units per µm](../../faq/define_units_per_um.md).

---

## Configuration {#configuration}

### The Sample Sheet

On this platform, the MEX directory can only be given in a **sample sheet** (`--samples`), even for one sample. No single-sample flag names it. The sheet is tab-separated with a header row. In the block below, the columns are aligned with spaces for display only:

```text
id      mex                         boundaries                          xy
S1      ${work_dir}/data/S1/mex     ${work_dir}/data/S1/cell_boundaries.csv   ${work_dir}/data/S1/cells.csv
```

Write it from the work directory. `printf` puts real tabs between the columns:

```bash
work_dir=/path/to/work/directory        # replace with your work directory
cd ${work_dir}
printf 'id\tmex\tboundaries\txy\n%s\t%s\t%s\t%s\n' \
  S1 ${work_dir}/data/S1/mex ${work_dir}/data/S1/cell_boundaries.csv ${work_dir}/data/S1/cells.csv \
  > samples.tsv
```

| Column | Required | Meaning |
|---|---|---|
| `id` | yes | Sample ID (no spaces). It names `tsv/<id>/`, and with the last part of `--out-dir` the packaged directory. |
| `mex` | yes | The MEX directory that holds the three files. The alias `mex_dir` is accepted too. |
| `boundaries` | no | The cell-boundary CSV. With it, ingest assigns spots to cells and the `cartloader` cell analysis runs. Without it, the run has no cell layer. The aliases `cell_boundary` and `cell_boundaries` are accepted too. |
| `xy` | no | The cell-centroid CSV. The alias `cell_xy` is accepted too. |

Use absolute paths. A relative path is resolved against the directory you run from first, and only then against any `in_dir`.

### No `--config` File Is Needed

The profile already sets the barcode parsing, the unit detection, the cell assignment and `xy.png`. The run below needs only the sample sheet. [The whole run as one JSON file](#the-whole-run-as-one-json-file) shows the same run written as a `--config` file instead of a sheet.

### What the Profile Sets { #what-the-profile-sets }

This is the profile that `--platform illumina` loads (`assets/run_together_profiles/illumina.json` in the CartLoader repository), in full:

```json
{
  "platform": "illumina",
  "ingest": {
    "sge_platform": "illumina",
    "input_roles": { "--in-mex": "mex" },
    "assign_cell_id": true,
    "extra_flags": ["--sge-visual"]
  },
  "roles": {
    "xy":         { "colname_cell": "cell_id", "colname_x": "X", "colname_y": "Y" },
    "boundaries": { "colname_cell": "cell_id", "colname_x": "vertex_x", "colname_y": "vertex_y" }
  },
  "ficture": [
    { "id": "denovo", "mode": "train", "width": "12", "n_factor": "12,24,48" }
  ],
  "cell_analyses": [
    { "id": "cartloader", "uses": ["boundaries"], "optional_uses": ["xy"] }
  ],
  "cartload": { "pmtiles": "pmpoint", "bin_count": 500 },
  "images": []
}
```

| Key | Value | What it does, and why it has this value on StrataMap |
|---|---|---|
| `platform` | `illumina` | The profile name. |
| `ingest.sge_platform` | `illumina` | Ingest runs `cartloader sge_convert --platform illumina`. That preset splits each barcode on `:` and takes X from field 3 and Y from field 2. It counts the first count column of the matrix. It picks `--units-per-um` from the barcodes, as described in [Coordinate units](#coordinate-units). |
| `ingest.input_roles` | `{"--in-mex": "mex"}` | Passes the sample's `mex` path to `sge_convert --in-mex`. This is why the MEX directory comes from a sheet column and not from `--in-dir`: StrataMap has no standard folder around the MEX for the profile to search. |
| `ingest.assign_cell_id` | `true` | When a sample has a `boundaries` file, ingest runs `spatula tsv-add-cell-id`. That step adds a `cell_id` column to the spot table: the polygon that contains each spot, or `UNASSIGNED`. The MEX itself carries no cell assignment. |
| `ingest.extra_flags` | `["--sge-visual"]` | Draws `tsv/<id>/xy.png`. The profile does not set `units_per_um`, so the unit detection decides. |
| `roles.boundaries.colname_cell`, `colname_x`, `colname_y` | `cell_id`, `vertex_x`, `vertex_y` | The column names of the boundary CSV, passed to `tsv-add-cell-id`. Change them with `--colname-boundary-cell/-x/-y`. |
| `roles.xy.colname_cell`, `colname_x`, `colname_y` | `cell_id`, `X`, `Y` | The column names of the centroid CSV, passed to the cell analysis. Change them with `--colname-xy-cell/-x/-y`. |
| `ficture[denovo]` | width `12`, n_factor `12,24,48` | The factor models. Every platform profile has the same defaults. Change them with `--width` and `--n-factor`. |
| `cell_analyses[cartloader]` | `uses: ["boundaries"]`, `optional_uses: ["xy"]` | The cell analysis runs for each sample that has a `boundaries` file. A sample's `xy` file is used when it is given. |
| `cartload` | `pmtiles: pmpoint`, `bin_count: 500` | Packaging: the spots are tiled with `pmpoint` and the genes are spread over up to 500 files. Every profile has these values. |
| `images` | `[]` | No image is looked for. Add one as shown in [Adding an H&E image](#adding-an-he-image). |

The profile sets no `ingest.units_per_um`. It also leaves `ficture_defaults` and every other key at the defaults shared by all platforms ([How the Pipeline Works](../concepts.md#at-a-glance)). To change any of these values for one run, use the flags named in the table, or a `--config` file ([Customizing a Run](../customize.md)).

**How this relates to the generic profile.** The [Generic platform](generic.md) runs `sge_convert` on a table you describe yourself. The Illumina profile runs the same `sge_convert` with three additions: the `illumina` preset, which supplies the barcode parsing and the unit detection; the `mex` input role; and the cell assignment from boundaries. A StrataMap MEX cannot be given to `--platform generic`, which reads tables, not MEX directories. If all you have is a table of X, Y, gene and count, see option (c) on the [platform page](../../reference/platforms/illumina.md#if-your-data-is-not-in-the-standard-layout).

---

## Command {#command}

=== "Locally"

    ```bash
    cartloader run_together \
      --platform illumina \
      --samples samples.tsv \
      --out-dir ./out/S1 \
      --threads 4 -j 4
    ```

=== "Docker"

    Inside the container, the work directory is `/data`. The paths in the sheet must be container paths, so write a second sheet for Docker:

    ```bash
    printf 'id\tmex\tboundaries\txy\n%s\t%s\t%s\t%s\n' \
      S1 /data/data/S1/mex /data/data/S1/cell_boundaries.csv /data/data/S1/cells.csv \
      > samples.docker.tsv

    docker run --rm -v ${work_dir}:/data hyunminkang/cartloader:latest \
      run_together \
      --platform illumina \
      --samples /data/samples.docker.tsv \
      --out-dir /data/out/S1 \
      --threads 4 -j 4
    ```

| Option | Meaning |
|---|---|
| `--platform illumina` | Use the [Illumina profile](#what-the-profile-sets): MEX input from the `mex` column, coordinates from the barcodes, unit detection, cell assignment from boundaries, and `xy.png`. |
| `--samples samples.tsv` | The sample sheet. On this platform it is the only way to give the MEX directory, even for one sample. |
| `--out-dir ./out/S1` | Output directory. Everything the run writes goes under it. Its last part (`S1`) is the same as the sample ID, so the packaged directory is `cartl/S1/` and not `cartl/S1-S1/`. |
| `--threads 4` | Threads per job. Default: `4`. |
| `-j 4` | Number of jobs run at the same time. Default: `1`. Up to `-j` × `--threads` CPU cores are used. |
| `--dry-run` | (optional) Write the Makefile and print every command without running it. Useful to check what will run. |

Options this command leaves out on purpose:

- **`--units-per-um`**: ingest detects the unit from the barcodes and prints the value it used. Give it only when the detection is wrong (see [Setting the unit by hand](#setting-the-unit-by-hand)).
- **`--width` and `--n-factor`**: the profile defaults apply (12 µm hexagons; 12, 24 and 48 factors). See [Choosing `--width` and `--n-factor`](../concepts.md#choosing-width-and-n-factor).
- **`--id`**: the sample ID comes from the `id` column of the sheet.
- **`--in-dir`, `--raw-transcript`**: neither works on this platform. `--in-dir` stops with `no 'mex' input: give it as a 'mex' (or 'mex_dir') column of a --samples sheet; this platform does not look for it inside in_dir`, and `--raw-transcript` stops with `illumina ingest needs the 'mex' role for --in-mex`.

---

## Check Your Run

Before the real run, add `--dry-run` to the command. In the printed commands, check that:

- the ingest line names your MEX directory: `cartloader sge_convert --platform illumina ... --in-mex <work_dir>/data/S1/mex --sge-visual`;
- the next line assigns cells: `spatula tsv-add-cell-id ... --boundaries-csv <work_dir>/data/S1/cell_boundaries.csv --csv-colname-cell-id cell_id --csv-colname-x vertex_x --csv-colname-y vertex_y`;
- a `cartloader run_ficture2_multi_cells ... --list-boundaries ... --list-xy ...` line is present. If it is missing, look for the warning `no cell-level analysis is planned`.

The dry run does not open the MEX files or the boundary file. A wrong file name inside the MEX folder shows up only when ingest runs.

{%
  include-markdown "../../../includes/includemd_vigenettes_check_run.md"
%}

For this run, check these too:

- **The unit.** The ingest log has a line `Detected micron barcode coordinates in ...: using --units-per-um 1` (or `nanometer ... 1000`). Compare it with the first lines of your barcode file: `gzip -cd data/S1/mex/barcodes.tsv.gz | head`.
- **`out/S1/tsv/S1/xy.png`**: every spot drawn at 1 µm per pixel, so its width and height in pixels are the size of the tissue in µm. A picture 1000 times too small or too large means the unit is wrong.
- **`out/S1/tsv/S1/coordinate_minmax.tsv`**: the X and Y range in µm.
- **`out/S1/tsv/S1/feature.clean.tsv.gz`**: the genes kept and their total counts. Control features should be gone.
- **`out/S1/tsv/S1/transcripts.cell_id.tsv.gz`** (with boundaries): the fifth column is the cell of each spot. If almost every row says `UNASSIGNED`, the polygons are not in the frame or the unit of the barcodes.

To check only the ingest step before FICTURE runs, add `--only ingest` to the command, look at these files, then run the command again without `--only`.

If a stage failed, see [Troubleshooting](#troubleshooting) below and the general [Troubleshooting](../../faq/troubleshooting.md) page. To resume after fixing the cause, run the same command again; finished stages are skipped (see [Resume or Restart](../../faq/restart_or_resume.md)).

---

## Outputs

Everything is written under `--out-dir`: `tsv/` (the converted spots), `fic/` (the factor results), `mk/` (the done flags) and `cartl/` (the packaged directory). [Understanding Your Results](../results.md#where-everything-is) shows the full layout.

`cartl/S1/` holds these layers:

| Layer | Main files in `cartl/S1/` | With boundaries | Without boundaries |
|---|---|---|---|
| Spots, by gene | `genes_all.pmtiles`, `genes_bin*.pmtiles` (one per gene bin) | yes | yes |
| Spot overview (dark and light basemaps) | `sge-mono-dark.pmtiles`, `sge-mono-light.pmtiles` | yes | yes |
| Factor model, per model (`t12-f12`, `t12-f24`, `t12-f48`) | `<model>.pmtiles` (hexagons), `<model>-pixel-pixel-raster.pmtiles` (pixel decode), `<model>-umap.pmtiles`, and tables of factor genes and colors | yes | yes |
| `cartloader` cells | `cartloader-cells.pmtiles` (centroids), `cartloader-boundaries.pmtiles`, `cartloader-pixel-raster.pmtiles`, `cartloader-umap.pmtiles` | yes | no |
| H&E image | `hne.pmtiles` | only if you add one ([below](#adding-an-he-image)) | only if you add one |

[Understanding Your Results](../results.md) explains what each file is and which to open first.

---

## Viewing

No reference result exists in CartoScope for StrataMap data. To look at your own result, open the files listed in [Check Your Run](#check-your-run), then publish the `cartl/` directory as described below. [Share and Publish](../publish.md) explains what is known about opening your own data in CartoScope.

## Publishing

{%
  include-markdown "../../../includes/includemd_vigenettes_publish.md"
%}

---

## Variations

Each variation below was checked with `--dry-run` on the mock layout above.

### Without Cell Boundaries

Leave out the `boundaries` and `xy` columns:

```bash
printf 'id\tmex\n%s\t%s\n' S1 ${work_dir}/data/S1/mex > samples.nocells.tsv
cartloader run_together --platform illumina --samples samples.nocells.tsv --out-dir ./out/S1 --threads 4 -j 4
```

The planning output says `WARNING: no cell-level analysis is planned (cell analysis 'cartloader' skipped) ...`. This is expected. The run trains and decodes the factor models and packages them, with no cell layer and no `tsv-add-cell-id` step.

### Boundary or Centroid Columns with Other Names

If your boundary CSV calls its columns, for example, `CellID`, `vx` and `vy`, name them on the command line:

```bash
cartloader run_together --platform illumina --samples samples.tsv --out-dir ./out/S1 \
  --colname-boundary-cell CellID --colname-boundary-x vx --colname-boundary-y vy \
  --threads 4 -j 4
```

These names reach the cell assignment step (`tsv-add-cell-id --csv-colname-cell-id CellID --csv-colname-x vx --csv-colname-y vy`). The cell-boundary layer is still built from the first three columns of the file, so keep them in the order cell ID, vertex X, vertex Y ([File contents](../../reference/platforms/illumina.md#file-contents)). For the centroid file, use `--colname-xy-cell`, `--colname-xy-x` and `--colname-xy-y`.

### Adding an H&E Image { #adding-an-he-image }

Add an `hne` column to the sheet:

```bash
printf 'id\tmex\tboundaries\txy\thne\n%s\t%s\t%s\t%s\t%s\n' \
  S1 ${work_dir}/data/S1/mex ${work_dir}/data/S1/cell_boundaries.csv ${work_dir}/data/S1/cells.csv \
  ${work_dir}/data/S1/S1_he_registered.ome.tif > samples.hne.tsv
cartloader run_together --platform illumina --samples samples.hne.tsv --out-dir ./out/S1 --threads 4 -j 4
```

`--image "type=hne,source=${work_dir}/data/S1/S1_he_registered.ome.tif"` added to the original command does the same thing for one sample. Either way, the `images` stage runs `cartloader image_png2pmtiles --in-img <file> ... --georef-detect ome` and writes `cartl/S1/hne.pmtiles`.

An `.ome.tif` is placed by the pixel size in its own OME metadata. For that to line up with the spots, the image must already be registered to the barcode coordinates in µm. Any other image needs its µm-per-pixel stated ([Image Modalities](../../reference/run_together_images.md)). The file name `S1_he_registered.ome.tif` is a placeholder. Whether StrataMap delivers a registered H&E, and under what name, has not been verified against real data ([Known Gaps](../../faq/known_gaps.md#platforms)). See also [Background Images](../images.md).

### Several Samples in One Joint Model

Give one row per sample. The samples share one set of factor models, so factor numbers mean the same thing in every sample ([Multiple Samples](../pipelines/run_together_multi.md)). Here `S2` has no cell files:

```text
id      mex                         boundaries                                xy
S1      ${work_dir}/data/S1/mex     ${work_dir}/data/S1/cell_boundaries.csv   ${work_dir}/data/S1/cells.csv
S2      ${work_dir}/data/S2/mex
```

```bash
printf 'id\tmex\tboundaries\txy\n%s\t%s\t%s\t%s\n%s\t%s\t\t\n' \
  S1 ${work_dir}/data/S1/mex ${work_dir}/data/S1/cell_boundaries.csv ${work_dir}/data/S1/cells.csv \
  S2 ${work_dir}/data/S2/mex \
  > samples.joint.tsv
cartloader run_together --platform illumina --samples samples.joint.tsv --out-dir ./out/stratamap_joint --threads 4 -j 8
```

Each sample is ingested on its own, so each one gets its own unit detection. The planning output warns `WARNING: sample(s) S2 get no cell layer from cell analysis 'cartloader', which cover(s) sample(s) S1 only ...`. `S1` keeps its cell layer. Give `S2` a `boundaries` file to give it one too. The packaged directories are `cartl/stratamap_joint-S1/` and `cartl/stratamap_joint-S2/`, next to a `multi-catalog.yaml` ([Joint runs of several samples](../results.md#joint-runs-of-several-samples)).

### Several Samples, Each on its Own

To run each row of the same sheet as an independent single-sample run, with its own models, use `--out-root` instead of `--out-dir`:

```bash
cartloader run_together --platform illumina --samples samples.joint.tsv --out-root ./out/stratamap_each --threads 4 -j 8
```

Each sample gets `out/stratamap_each/<id>/`, with its packaged directory in `out/stratamap_each/<id>/cartl/<id>/`. `S2`, which has no `boundaries` file, gets the warning `no cell-level analysis is planned for sample(s) S2 ...` and no cell layer ([One sample, a joint run, or independent runs](../concepts.md#joint-run)).

### The Whole Run as One JSON File

The sheet and the options can also be written as one `--config` file. A `samples` list takes the sheet columns as keys:

```bash
cat > stratamap_S1.json <<EOF
{
  "platform": "illumina",
  "out_dir": "out/S1",
  "samples": [
    { "id": "S1",
      "mex": "${work_dir}/data/S1/mex",
      "boundaries": "${work_dir}/data/S1/cell_boundaries.csv",
      "xy": "${work_dir}/data/S1/cells.csv" }
  ]
}
EOF
cartloader run_together --config stratamap_S1.json --threads 4 -j 4
```

| Key | Meaning |
|---|---|
| `platform` | The same as `--platform illumina`. |
| `out_dir` | The same as `--out-dir`. As on the command line, its last part (`S1`) equals the sample ID, so the packaged directory is `cartl/S1/`. |
| `samples` | One object per sample, with the keys `id`, `mex`, `boundaries` and `xy`, as in the sheet. |

The heredoc is unquoted (`<<EOF`) so that the shell fills in `${work_dir}`. [Specifying Inputs](../../reference/run_together_inputs.md) lists every top-level key.

### Setting the Unit by Hand { #setting-the-unit-by-hand }

If the detection picks the wrong unit, give the unit yourself. One case where it would: nanometer barcodes whose coordinates all stay below 100,000, that is, within 100 µm of the origin, are read as micrometers.

```bash
cartloader run_together --platform illumina --samples samples.tsv --out-dir ./out/S1 --units-per-um 1000 --threads 4 -j 4
```

The value reaches the ingest step as `--units-per-um 1000.0` and always wins over the detection. If it contradicts the barcodes, ingest prints `WARNING: --units-per-um ... was given, but the barcodes in ... look like ...` and uses your value. In a `--config` file, the key is `{"ingest": {"units_per_um": 1000}}`. The value applies to every sample of the run.

### MEX Files Under Other Names

If the three files carry a sample prefix or sit in a folder with other files, either link them under the standard names, or pass `--mex-bcd`, `--mex-ftr` and `--mex-mtx` through `ingest.extra_flags`. Both are written out on the platform page: [If your data is not in the standard layout](../../reference/platforms/illumina.md#if-your-data-is-not-in-the-standard-layout).

---

## Troubleshooting {#troubleshooting}

| What you see | Cause and fix |
|---|---|
| `ERROR: 1 sample(s) have no transcript source:` followed by `no 'mex' input: give it as a 'mex' (or 'mex_dir') column of a --samples sheet; this platform does not look for it inside in_dir` | The run was given `--in-dir`, or the sheet has no `mex` column. Give the MEX directory in a `mex` column of a sheet. |
| `mex input not found: <path>` | The `mex` path in the sheet does not exist. Check for a typo, or a relative path run from another directory. |
| `illumina ingest needs the 'mex' role for --in-mex` | The run was given `--raw-transcript`. That flag reads tables and does not apply here. |
| `AssertionError: Input file --mex_bcd does not exist: <mex>/barcodes.tsv.gz` (or `--mex_ftr`, `--mex_mtx`) when ingest runs | The MEX directory does not hold a file under the standard name. Link it under that name, or see [MEX files under other names](#mex-files-under-other-names). |
| `WARNING: could not tell the barcode coordinate units from ...; assuming nanometers` | The barcodes did not split into numbers at fields 2 and 3. Look at the first lines of the barcode file. Give `--units-per-um` yourself, and if the barcode layout differs, the `--bcd-delim`, `--icol-bcd-x` and `--icol-bcd-y` flags described on the [platform page](../../reference/platforms/illumina.md#if-your-data-is-not-in-the-standard-layout). |
| `xy.png` is tiny, huge, or a blur | The unit is wrong by a factor of 1000. Check the `Detected ...` line, then see [Setting the unit by hand](#setting-the-unit-by-hand). |
| Almost every spot is `UNASSIGNED` in `transcripts.cell_id.tsv.gz` | The boundary polygons are in pixels, or in another frame than the barcodes. They are never rescaled; convert them to µm in the barcode frame. |
| The run fails at `tsv-add-cell-id` | The `boundaries` path does not exist; a dry run does not check it. Fix the path in the sheet. |
| `WARNING: no cell-level analysis is planned` | No sample has a `boundaries` file. Expected for a run without cells. |

---

## Next Steps

- Every file the profile reads, what happens when one is missing, and other layouts: [Illumina StrataMap platform page](../../reference/platforms/illumina.md).
- Change the models, the gene filters or the cell analysis: [Customizing a Run](../customize.md).
- Add or position background images: [Background Images](../images.md).
- Analyze several sections together: [Multiple Samples](../pipelines/run_together_multi.md).
- What each output file is: [Understanding Your Results](../results.md).
- How these defaults are set: every key of the Illumina profile, what it does and why, and the same run written as a generic config, in [How Each Platform Is Configured](../../reference/platform_profiles.md#illumina).

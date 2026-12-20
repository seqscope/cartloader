# Singular G4X Guide

This guide runs the whole CartLoader pipeline on data from the Singular Genomics G4X instrument with a single [`run_together`](../../reference/run_together.md) command. It assumes your G4X data include a transcript table with one row per decoded transcript, giving each transcript's position and gene and, when cells were segmented, the cell it belongs to; cell positions or outlines and images may come with it. What a G4X output contains, and in what form, is not verified against real data.

!!! warning "Placeholder paths; not run on real data"
    CartLoader ships no G4X example dataset and has no G4X profile or ingest preset. This page uses placeholder file names and a made-up table header. The maintainers of this page have not run it on real G4X output, and have not checked the G4X file names, column names or coordinate unit. Every command and config on the page was checked with `--dry-run` on small invented files laid out as shown below, and the `ingest` stage was also run on them. Read the file names, column names, delimiter and coordinate unit from your own output.

G4X data go through the [generic profile](../../reference/platforms/generic.md) (`--platform generic`). You bring a molecule table with X, Y and gene columns (a cell ID and a count are optional) and tell `run_together` which column is which. A **profile** is the set of defaults `run_together` uses for one platform: where it looks for files, which columns it reads, and which models it trains. The generic profile has no G4X-specific defaults, so every setting below comes from your files.

New to the terms used here (SGE, factor, hexagon, decoding, catalog)? Read [How the Pipeline Works](../concepts.md) first.

---

## What This Run Does

One `run_together` command runs these stages in order. On a rerun it skips the stages that already finished. Each stage is explained in [How the Pipeline Works](../concepts.md#at-a-glance).

- **`ingest`**: reads the table using the column mapping below and divides X and Y by `--units-per-um` to put them in µm. It counts each row as one molecule, keeps the cell-ID column and drops control features. Then it writes CartLoader's standard molecule table (the **SGE**: one row per molecule with `X`, `Y`, `gene`, `count` and the cell ID). With the config below it also draws `xy.png`, a picture of every molecule position.
- **`ficture-hex`**: finds spatial factors with FICTURE. With the defaults it trains three models, `t12_f12`, `t12_f24` and `t12_f48`. It then decodes every molecule with each model and draws a UMAP.
- **`ficture-cells`**: runs because `--colname-cell` is given. It groups the molecules into cells by their cell ID and describes each cell with the factors of the largest model (`t12_f48`). Then it clusters the cells (Leiden clustering) and decodes the tissue with the clusters. Molecules whose cell ID is `-1`, `0`, `NA` or `UNASSIGNED` belong to no cell and are left out. An empty cell ID is read as `NA`.
- **`cartload`**: packages the molecules and the results as PMTiles files with a `catalog.yaml`, the form CartoScope reads.
- **`images`**: only when you add an image with `--image` or `--images` (see [Variations](#variations)). No image is found automatically.
- **`upload`**: only when you ask for it with `--s3-upload` (see [Publishing](#publishing)).

{%
  include-markdown "../../../includes/includemd_vigenettes_run_together_defaults.md"
%}

---

## Inputs

### What CartLoader Reads

[Generic: Expected Input](../../reference/platforms/generic.md#expected-input) describes every input the generic profile accepts. From a G4X output CartLoader needs only the transcript table. Optional cell and image files add more layers:

| Input | Required | Columns or format | Option |
|---|---|---|---|
| Transcript table | yes | X, Y, gene; optionally cell ID and count | `--raw-transcript` |
| Cell centroids | no | `X`, `Y` (µm) and a cell-ID column | `--in-cell-xy` |
| Cell outlines | no | first three columns `cell_id`, `vertex_x`, `vertex_y` (µm), one row per vertex | `--in-cell-boundary` |
| H&E or fluorescence image | no | TIFF or OME-TIFF | `--image` |

In the transcript table, the first line must be the header, and columns are found by name. All other columns are ignored, so quality-score columns are not used for filtering unless you ask for it (see [Configuration](#configuration)). The file can be gzip-compressed (`.gz`). A `.tar.gz` or `.zip` must be unpacked first. A `.parquet` file is converted to a comma-separated file first.

### Example Header

The column names below are invented for this page. They are not taken from a G4X file. Replace them in the command with the names in your own header (`zcat transcripts.csv.gz | head -3`).

```text
x,y,gene,cell_id
10.5,20.5,Cd3e,c1
11.0,21.0,Ms4a1,c1
40.0,60.0,Cd3e,
```

The third row has no cell: it is read as `NA` and left out of the cell analysis.

### Describe Your Table

| What `run_together` needs | In the example | Option |
|---|---|---|
| X and Y columns | `x`, `y` | `--colname-transcript-x`, `--colname-transcript-y` |
| Gene column | `gene` | `--colname-transcript-feature` |
| Count column | none: one row per transcript | `--colname-transcript-count` (omitted here) |
| Cell-ID column | `cell_id` | `--colname-transcript-cell cell_id` and `--colname-cell cell_id` |
| Coordinate unit | must be confirmed (see [Coordinate units](#coordinate-units)) | `--units-per-um` |
| Delimiter | comma | `"--csv-delim ,"` in `ingest.extra_flags` (see [Configuration](#configuration)); tab is the default |
| Comment lines starting with `#` before the header | none | `"--csv-comment"` in `ingest.extra_flags` |

### Coordinate Units

FICTURE and CartoScope work in micrometers, so ingest must know how many coordinate units make one µm (`--units-per-um`). The maintainers of this page have not checked whether G4X transcript coordinates are written in µm or in image pixels. Look it up in the documentation of your G4X output, or compare the coordinate range with the size of the tissue:

- **Coordinates in µm:** `--units-per-um 1`.
- **Coordinates in image pixels:** `--units-per-um` is 1 / (µm per pixel) of the image the coordinates refer to. For example, 0.3 µm per pixel gives 3.333333. This number is only an example of the arithmetic, not a G4X value.

See [How do I define scaling?](../../faq/define_units_per_um.md). After ingest, [Check your run](#check-your-run) shows how to confirm the value.

---

## Configuration

The delimiter has no command-line option, so set it in a small config file in the work directory. The same file turns on the `xy.png` check image, which the generic profile does not draw by default. Write it before you run the command:

```bash
cat > g4x.json <<'EOF'
{ "ingest": { "extra_flags": ["--csv-delim ,", "--sge-visual"] } }
EOF
```

| Key | Value | Why |
|---|---|---|
| `ingest` | a block | Settings for the ingest stage (`sge_convert`). |
| `ingest.extra_flags` | a list | Options passed unchanged to `sge_convert`. The generic profile sets none of its own, so this list is the complete set. |
| `"--csv-delim ,"` | | The example table is comma-separated. Leave it out for a tab-separated table. |
| `"--sge-visual"` | | Writes `tsv/<id>/xy.png`, the first thing to check (see [Check your run](#check-your-run)). |

Other flags you can add to the list when your table needs them:

| Flag in `ingest.extra_flags` | Use it when |
|---|---|
| `"--csv-comment"` | The file starts with comment lines beginning with `#`. |
| `"--csv-colname-phredscore <column>"`, `"--min-phred-score 20"` | Your table has a per-transcript quality score and you want to drop transcripts scoring below 20. Pick the threshold from your G4X documentation; 20 is only an example. |

---

## Command

Go to the work directory that holds your table and `g4x.json`, and set the coordinate unit you worked out in [Coordinate units](#coordinate-units):

```bash
work_dir=/path/to/work/directory        # replace with your work directory
cd ${work_dir}
units_per_um=FILL_IN                    # replace with the coordinate units per µm of your table
```

If you leave `FILL_IN` in place, the command stops at once with `argument --units-per-um: invalid float value: 'FILL_IN'`.

Run the pipeline with a local [installation](../../installation.md) (activate the environment where CartLoader is installed first) or with the [Docker image](../quickstart/run_in_docker.md). Replace `transcripts.csv.gz` with the path of your transcript table and the column names with those in your header:

=== "Locally"

    ```bash
    cartloader run_together \
      --platform generic \
      --raw-transcript ./transcripts.csv.gz \
      --config g4x.json \
      --colname-transcript-x x \
      --colname-transcript-y y \
      --colname-transcript-feature gene \
      --colname-transcript-cell cell_id \
      --colname-cell cell_id \
      --units-per-um ${units_per_um} \
      --out-dir ./out/g4x_sample \
      --id g4x_sample \
      --threads 4 -j 4
    ```

=== "Docker"

    ```bash
    docker run --rm -v ${work_dir}:/data hyunminkang/cartloader:latest \
      run_together \
      --platform generic \
      --raw-transcript /data/transcripts.csv.gz \
      --config /data/g4x.json \
      --colname-transcript-x x \
      --colname-transcript-y y \
      --colname-transcript-feature gene \
      --colname-transcript-cell cell_id \
      --colname-cell cell_id \
      --units-per-um ${units_per_um} \
      --out-dir /data/out/g4x_sample \
      --id g4x_sample \
      --threads 4 -j 4
    ```

| Option | Stage | Meaning, and why it has this value here |
|---|---|---|
| `--platform generic` | all | Use the [generic profile](../../reference/platforms/generic.md). There is no G4X profile, so the table is described with the options below. |
| `--raw-transcript ./transcripts.csv.gz` | `ingest` | The transcript table, converted to the SGE at ingest. A raw table is never found automatically, so it is named directly. |
| `--config g4x.json` | `ingest` | Sets the comma delimiter and turns on `xy.png` (see [Configuration](#configuration)). |
| `--colname-transcript-x x`, `--colname-transcript-y y` | `ingest` | The coordinate columns of your table. |
| `--colname-transcript-feature gene` | `ingest` | The gene column. Use the column with gene symbols if the table also has gene IDs. |
| (no `--colname-transcript-count`) | `ingest` | Each row is one transcript, so each row counts as one molecule. If your table has a count column, name it here. |
| `--colname-transcript-cell cell_id` | `ingest` | Carries the cell-ID column into the SGE as its fifth column. |
| `--colname-cell cell_id` | `ficture-cells` | Turns on the cell analysis from that fifth column. Leave both cell options out for a pixel-level run. |
| `--units-per-um ${units_per_um}` | `ingest` | Coordinate units per µm. X and Y are divided by it. The generic profile assumes 1 (µm) when it is not given. |
| `--out-dir ./out/g4x_sample` | all | Where every output goes. |
| `--id g4x_sample` | all | The sample ID (no spaces). It names `tsv/<id>/` and, with the last part of `--out-dir`, the packaged directory. They are equal here, so the packaged directory is `cartl/g4x_sample/`. Default: `rep1`. |
| `--threads 4` | all | Threads per job (default: `4`). |
| `-j 4` | all | Number of jobs run at the same time (default: `1`). Up to `-j` × `--threads` CPU cores are used. |
| `--dry-run` | (optional) | Writes the Makefile and prints every command without running it. |

`--width` and `--n-factor` are not given, so the defaults apply: 12 µm hexagons with 12, 24 and 48 factors. These are the same on every platform profile. They were not tuned for G4X. See [Choosing `--width` and `--n-factor`](../concepts.md#choosing-width-and-n-factor) before you change them.

The dry run does not read the table. A wrong column name or delimiter shows up only when `ingest` runs. Run the command once with `--only ingest` added, check the result as below, then run it again without `--only`. Finished stages are skipped.

---

## Check Your Run

{%
  include-markdown "../../../includes/includemd_vigenettes_check_run.md"
%}

For this run:

- `out/g4x_sample/tsv/g4x_sample/xy.png` shows every molecule at 1 µm per pixel, so its width and height in pixels are the size of the tissue in µm. You should see the outline of your tissue. An image that is far too small or far too large means `--units-per-um` is wrong.
- `out/g4x_sample/tsv/g4x_sample/coordinate_minmax.tsv` gives the X and Y range in µm. The range should match the physical size of the tissue.
- The first lines of `out/g4x_sample/tsv/g4x_sample/transcripts.unsorted.tsv.gz` should have the header `X  Y  gene  count  cell_id`. Transcripts without a cell show `NA` in the last column.
- `out/g4x_sample/fic/cartloader.umap.png` shows the cells' UMAP, colored by cluster.

If the scale was wrong, fix `units_per_um` and rerun the command with `--restart`. Ingest has already finished, and without `--restart` its output would be reused (see [Resume or Restart](../../faq/restart_or_resume.md)).

---

## Outputs

Everything is written under `--out-dir`: `tsv/` (the converted molecules), `fic/` (the factor results), `mk/` (the done flags) and `cartl/` (the packaged directory). [Understanding Your Results](../results.md#where-everything-is) shows the full layout.

The result to share is `out/g4x_sample/cartl/g4x_sample/`, a `catalog.yaml` and the files it lists:

| Layer in CartoScope | Files in `cartl/g4x_sample/` | This command | With the variations below |
|---|---|---|---|
| SGE overview (all molecules as a gray image, dark and light versions) | `sge-mono-dark.pmtiles`, `sge-mono-light.pmtiles` | yes | yes |
| Molecules, searchable by gene | `genes_all.pmtiles` and `genes_bin*.pmtiles` (up to `--bin-count` files, default 500) | yes | yes |
| Factors on hexagons, decoded factor image and factor UMAP, one set per model | `t12-f12.pmtiles`, `t12-f12-pixel-pixel-raster.pmtiles`, `t12-f12-umap.pmtiles`, and the same for `t12-f24` and `t12-f48` | yes | yes |
| Cells colored by cluster, tissue decoded with the clusters, cell UMAP | `cartloader-cells.pmtiles`, `cartloader-pixel-raster.pmtiles`, `cartloader-umap.pmtiles` | yes, from the cell-ID column | yes |
| Cell outlines | `cartloader-boundaries.pmtiles` | no | with `--in-cell-boundary` |
| Images | `hne.pmtiles`, `dapi.pmtiles`, ... (one per image, named by its `id`, default its `type`) | no | with `--image` |

See [Understanding Your Results](../results.md) for what each file means and how to read a factor table.

---

## Viewing

CartLoader has no reference result for G4X data. To look at your own result in CartoScope, upload it as below.

## Publishing

{%
  include-markdown "../../../includes/includemd_vigenettes_publish.md"
%}

---

## Variations

Each variation below was checked with `--dry-run` on invented files. All of them use the `g4x.json` config and the `units_per_um` variable from above.

### Cells, Outlines and Images

If your output includes cell centroids, cell outlines or images, add them to the same command. File names here are placeholders:

```bash
cartloader run_together \
  --platform generic \
  --raw-transcript ./transcripts.csv.gz \
  --config g4x.json \
  --colname-transcript-x x --colname-transcript-y y \
  --colname-transcript-feature gene \
  --colname-transcript-cell cell_id --colname-cell cell_id \
  --units-per-um ${units_per_um} \
  --in-cell-xy ./cells.csv \
  --in-cell-boundary ./cell_boundaries.csv \
  --image type=hne,source=./he.tif,georef_plain=true,um_per_pixel=0.5 \
  --image type=dapi,source=./dapi.ome.tif \
  --out-dir ./out/g4x_sample --id g4x_sample \
  --threads 4 -j 4
```

What each new option needs:

- **`--in-cell-xy ./cells.csv`**: comma- or tab-separated, with a header, columns `X`, `Y` and the cell ID. The cell-ID column is named by `--colname-cell` (here `cell_id`); use `--colname-xy-cell` if it differs, and `--colname-xy-x` / `--colname-xy-y` if the coordinate columns are not `X` and `Y`.
- **`--in-cell-boundary ./cell_boundaries.csv`**: comma-separated, with a header. The first three columns are `cell_id`, `vertex_x`, `vertex_y`, one row per vertex, and the vertices of a cell sit on consecutive rows. On this profile the outlines only draw the cell-outline layer. They do not assign transcripts to cells, which comes from the cell-ID column.
- Both cell files must already be in **µm**. `--units-per-um` converts only the transcript table. If your cell files are in pixels, convert them first. The cell IDs must be the same strings in all three files.
- **`--image type=hne,source=./he.tif,georef_plain=true,um_per_pixel=0.5`**: an RGB H&E image, kept in its own colors. `georef_plain=true` places the top-left pixel at (0, 0) µm and the bottom-right at the image size × `um_per_pixel`. Here `um_per_pixel` is a placeholder for your image's pixel size. This placement is right only if the image is registered to the transcript coordinates with the same origin. The maintainers of this page have not checked whether a G4X H&E image is. An OME-TIFF H&E with pixel-size metadata can be given without `georef_plain` and `um_per_pixel`.
- **`--image type=dapi,source=./dapi.ome.tif`**: a single-channel image, colored blue. Its pixel size is read from the OME-TIFF and its top-left pixel is placed at (0, 0) µm. For a plain TIFF add `um_per_pixel=<µm per pixel>`. Use another `type` (for example `protein`) or an explicit `color` for other channels.

See [Image Modalities](../../reference/run_together_images.md) for every image field, [Background Images](../images.md) for worked examples, and [Image orientation](../../faq/background_image_orientation.md) if an image is rotated or mirrored.

### No Cell IDs

If your table has no cell-ID column, leave out `--colname-transcript-cell` and `--colname-cell`. The run then stays at the pixel level and starts with `WARNING: no cell-level analysis is planned (cell analysis 'cartloader' skipped)`. That warning is expected.

### Several Samples (One Joint Model)

Write a tab-separated sample sheet with one row per sample, and an image sheet with one row per image:

```text
id	raw_transcript	xy	boundaries
slideA	/data/g4x/slideA/transcripts.csv.gz	/data/g4x/slideA/cells.csv	/data/g4x/slideA/cell_boundaries.csv
slideB	/data/g4x/slideB/transcripts.csv.gz	/data/g4x/slideB/cells.csv	/data/g4x/slideB/cell_boundaries.csv
```

```text
sample	type	source	georef_plain	um_per_pixel
slideA	hne	/data/g4x/slideA/he.tif	true	0.5
slideB	hne	/data/g4x/slideB/he.tif	true	0.5
```

```bash
cartloader run_together \
  --platform generic \
  --samples samples.tsv \
  --images images.tsv \
  --config g4x.json \
  --colname-transcript-x x --colname-transcript-y y \
  --colname-transcript-feature gene \
  --colname-transcript-cell cell_id --colname-cell cell_id \
  --units-per-um ${units_per_um} \
  --out-dir ./out/g4x_joint \
  --threads 4 -j 4
```

The column names, delimiter and `--units-per-um` apply to every sample, so all tables must share them. The run trains one set of factor models on all samples together and packages each sample in `cartl/g4x_joint-<id>/`, next to a `multi-catalog.yaml`. See [Multiple Samples](../pipelines/run_together_multi.md).

---

## Troubleshooting

| What you see | Likely cause and fix |
|---|---|
| `Missing input column(s) (x) in the header of the input file: ['x,y,gene,cell_id']` (the whole header in one name) | The table is comma-separated but was read as tab-separated. Add `"--csv-delim ,"` to `ingest.extra_flags`. |
| `Missing input column(s) (x) in the header of the input file: [...]` listing separate names | A column name in the command does not match the header. Copy the names exactly; they are case-sensitive. |
| `Missing input column(s) ...` listing the text of a comment line | The file starts with `#` lines. Add `"--csv-comment"` to `ingest.extra_flags`. |
| `xy.png` is tiny or huge | `--units-per-um` is wrong (see [Coordinate units](#coordinate-units)). Fix it and rerun with `--restart`. |
| Cell points or outlines are far from the molecules | The cell files are not in µm, or not in the same frame as the transcripts. |
| An image does not line up with the molecules | The image origin or pixel size differs from the transcript coordinates. See [Image orientation](../../faq/background_image_orientation.md). |
| `georeferencing bounds not found or ambiguous` in the `images` stage | An RGB plain TIFF was given without `georef_plain=true,um_per_pixel=...`. |

For anything else, see [Troubleshooting](../../faq/troubleshooting.md) and [What if my platform is not supported?](../../faq/unsupported_platform.md).

---

## Next Steps

- [Generic tutorial](./generic.md): the same route on a real table, with the full list of ingest presets.
- [Generic platform page](../../reference/platforms/generic.md): every input the generic profile accepts and a full config.
- [Background Images](../images.md): more about adding H&E and fluorescence images.
- [Understanding Your Results](../results.md) and [Customizing a Run](../customize.md).
- [Multiple Samples](../pipelines/run_together_multi.md): a joint model over several samples.
- How these defaults are set: the generic profile next to every platform profile, key by key, in [How Each Platform Is Configured](../../reference/platform_profiles.md).

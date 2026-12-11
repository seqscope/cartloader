# STARmap PLUS Guide

This guide runs the whole CartLoader pipeline on STARmap PLUS data with a single [`run_together`](../../reference/run_together.md) command. It assumes you have STARmap PLUS data as a table of detected spots, one row per spot, that gives each spot's position and gene and, when cells were segmented, the cell it belongs to. Whether a STARmap PLUS delivery contains such a table, and in what form, is not verified against real data.

!!! warning "Placeholder paths; not run on real data"
    CartLoader ships no STARmap PLUS example dataset and has no STARmap profile or ingest preset. This page uses placeholder paths and a made-up table header. The maintainers of this page have not run it on real STARmap PLUS data. Every command and config on the page was checked with `--dry-run` on a small invented table laid out as shown below, and the `ingest` stage was also run on that table. Read the column names, the delimiter and the coordinate unit from your own file.

STARmap PLUS data go through the [generic profile](../../reference/platforms/generic.md) (`--platform generic`). You bring a molecule table with X, Y and gene columns (a cell ID and a count are optional) and tell `run_together` which column is which. A **profile** is the set of defaults `run_together` uses for one platform: where it looks for files, which columns it reads, and which models it trains. The generic profile has no STARmap-specific defaults, so every setting below comes from your table.

New to the terms used here (SGE, factor, hexagon, decoding, catalog)? Read [How the Pipeline Works](../concepts.md) first.

---

## What This Run Does

One `run_together` command runs these stages in order. On a rerun it skips the stages that already finished. Each stage is explained in [How the Pipeline Works](../concepts.md#at-a-glance).

- **`ingest`**: reads the table using the column mapping below and divides X and Y by `--units-per-um` to put them in µm. It counts each row as one molecule, keeps the cell-ID column and drops control features. Then it writes CartLoader's standard molecule table (the **SGE**: one row per molecule with `X`, `Y`, `gene`, `count` and the cell ID). With the config below it also draws `xy.png`, a picture of every molecule position.
- **`ficture-hex`**: finds spatial factors with FICTURE. With the defaults it trains three models, `t12_f12`, `t12_f24` and `t12_f48`. It then decodes every molecule with each model and draws a UMAP.
- **`ficture-cells`**: runs because `--colname-cell` is given. It groups the molecules into cells by their cell ID and describes each cell with the factors of the largest model (`t12_f48`). Then it clusters the cells (Leiden clustering) and decodes the tissue with the clusters. Molecules whose cell ID is `-1`, `0`, `NA` or `UNASSIGNED` belong to no cell and are left out. An empty cell ID is read as `NA`. If the cell IDs are numbers, write `0` or `-1` instead of leaving them empty: a numeric column with empty (or `NA`) entries is written with decimals (`17` becomes `17.0`, `0` becomes `0.0`), so the IDs no longer match a centroid file and `0.0` is not recognized as "no cell" (checked on a test table).
- **`cartload`**: packages the molecules and the results as PMTiles files with a `catalog.yaml`, the form CartoScope reads.
- **`images`**: only when you add an image with `--image` (see [Variations](#variations)).
- **`upload`**: only when you ask for it with `--s3-upload` (see [Publishing](#publishing)).

{%
  include-markdown "../../../includes/includemd_vigenettes_run_together_defaults.md"
%}

---

## Inputs

### What CartLoader Reads

[Generic: Expected Input](../../reference/platforms/generic.md#expected-input) describes every table layout the generic profile accepts. For STARmap PLUS you need one table per section with these columns:

| Needed | Required | Notes |
|---|---|---|
| X position | yes | One coordinate frame for the whole section. |
| Y position | yes | Same frame and unit as X. |
| Gene | yes | The gene symbol. CartoScope shows it, and the feature filters match against it. |
| Cell ID | no | Turns on the cell analysis. |
| Count | no | Without it, each row counts as one molecule. Rows with a count of 0 are dropped. |

The first line must be the header, and columns are found by name. All other columns are ignored, including a **z** column. CartLoader works in 2D, so spots from every z plane are drawn together at their X, Y position. Coordinates are rounded to 0.01 µm. The file can be gzip-compressed (`.gz`). A `.tar.gz` or `.zip` must be unpacked first.

### Example Header

The column names below are invented for this page. They are not taken from a STARmap PLUS file. Replace them in the command with the names in your own header (`zcat spots.csv.gz | head -3`, or `head -3 spots.csv`).

```text
x,y,z,gene,cell
1021.4,388.2,12,Slc17a7,17
1021.9,389.0,13,Gad1,17
1440.0,95.5,8,Mbp,0
```

### Describe Your Table

| What `run_together` needs | In the example | Option |
|---|---|---|
| X and Y columns | `x`, `y` | `--colname-transcript-x`, `--colname-transcript-y` |
| Gene column | `gene` | `--colname-transcript-feature` |
| Count column | none: one row per spot | `--colname-transcript-count` (omitted here) |
| Cell-ID column | `cell` | `--colname-transcript-cell cell` and `--colname-cell cell` |
| Coordinate unit | must be confirmed (see [Coordinate units](#coordinate-units)) | `--units-per-um` |
| Delimiter | comma | `"--csv-delim ,"` in `ingest.extra_flags` (see [Configuration](#configuration)); tab is the default |
| Comment lines starting with `#` before the header | none | `"--csv-comment"` in `ingest.extra_flags` |

### Coordinate Units

FICTURE and CartoScope work in micrometers, so ingest must know how many coordinate units make one µm (`--units-per-um`). Imaging methods often write spot positions in image pixels (voxels) rather than in µm. The maintainers of this page have not checked the unit of STARmap PLUS tables. Take it from your data's metadata or from the methods section of the paper that produced the data:

- **Coordinates in µm:** `--units-per-um 1`.
- **Coordinates in image pixels:** `--units-per-um` is 1 / (µm per pixel) of the image the spots were called on, in X and Y. For example, 0.2 µm per pixel gives 5. This number is only an example of the arithmetic, not a STARmap PLUS value. A different z step does not matter because z is not read.

See [How do I define scaling?](../../faq/define_units_per_um.md). After ingest, [Check your run](#check-your-run) shows how to confirm the value.

---

## Configuration

The delimiter has no command-line option, so set it in a small config file in the work directory. The same file turns on the `xy.png` check image, which the generic profile does not draw by default. Write it before you run the command:

```bash
cat > starmap.json <<'EOF'
{ "ingest": { "extra_flags": ["--csv-delim ,", "--sge-visual"] } }
EOF
```

| Key | Value | Why |
|---|---|---|
| `ingest` | a block | Settings for the ingest stage (`sge_convert`). |
| `ingest.extra_flags` | a list | Options passed unchanged to `sge_convert`. The generic profile sets none of its own, so this list is the complete set. |
| `"--csv-delim ,"` | | The example table is comma-separated. Leave it out for a tab-separated table. |
| `"--sge-visual"` | | Writes `tsv/<id>/xy.png`, the first thing to check (see [Check your run](#check-your-run)). |

If your file starts with comment lines beginning with `#`, add `"--csv-comment"` to the list. Otherwise ingest reads the first comment line as the header.

---

## Command

Go to the work directory that holds your table and `starmap.json`, and set the coordinate unit you worked out in [Coordinate units](#coordinate-units):

```bash
work_dir=/path/to/work/directory        # replace with your work directory
cd ${work_dir}
units_per_um=FILL_IN                    # replace with the coordinate units per µm of your table
```

If you leave `FILL_IN` in place, the command stops at once with `argument --units-per-um: invalid float value: 'FILL_IN'`.

Run the pipeline with a local [installation](../../installation.md) (activate the environment where CartLoader is installed first) or with the [Docker image](../quickstart/run_in_docker.md). Replace `spots.csv` with the name of your table and the column names with those in your header:

=== "Locally"

    ```bash
    cartloader run_together \
      --platform generic \
      --raw-transcript ./spots.csv \
      --config starmap.json \
      --colname-transcript-x x \
      --colname-transcript-y y \
      --colname-transcript-feature gene \
      --colname-transcript-cell cell \
      --colname-cell cell \
      --units-per-um ${units_per_um} \
      --out-dir ./out/starmap_sample \
      --id starmap_sample \
      --threads 4 -j 4
    ```

=== "Docker"

    ```bash
    docker run --rm -v ${work_dir}:/data hyunminkang/cartloader:latest \
      run_together \
      --platform generic \
      --raw-transcript /data/spots.csv \
      --config /data/starmap.json \
      --colname-transcript-x x \
      --colname-transcript-y y \
      --colname-transcript-feature gene \
      --colname-transcript-cell cell \
      --colname-cell cell \
      --units-per-um ${units_per_um} \
      --out-dir /data/out/starmap_sample \
      --id starmap_sample \
      --threads 4 -j 4
    ```

| Option | Stage | Meaning, and why it has this value here |
|---|---|---|
| `--platform generic` | all | Use the [generic profile](../../reference/platforms/generic.md). There is no STARmap profile, so the table is described with the options below. |
| `--raw-transcript ./spots.csv` | `ingest` | The spot table, converted to the SGE at ingest. A raw table is never found automatically, so it is named directly. |
| `--config starmap.json` | `ingest` | Sets the comma delimiter and turns on `xy.png` (see [Configuration](#configuration)). |
| `--colname-transcript-x x`, `--colname-transcript-y y` | `ingest` | The coordinate columns of your table. |
| `--colname-transcript-feature gene` | `ingest` | The gene column. Use the column with gene symbols if the table also has gene IDs. |
| (no `--colname-transcript-count`) | `ingest` | Each row is one spot, so each row counts as one molecule. If your table has a count column, name it here. |
| `--colname-transcript-cell cell` | `ingest` | Carries the cell-ID column into the SGE as its fifth column. |
| `--colname-cell cell` | `ficture-cells` | Turns on the cell analysis from that fifth column. Leave both cell options out for a pixel-level run. |
| `--units-per-um ${units_per_um}` | `ingest` | Coordinate units per µm. X and Y are divided by it. The generic profile assumes 1 (µm) when it is not given, which is wrong for pixel coordinates. |
| `--out-dir ./out/starmap_sample` | all | Where every output goes. |
| `--id starmap_sample` | all | The sample ID (no spaces). It names `tsv/<id>/` and, with the last part of `--out-dir`, the packaged directory. They are equal here, so the packaged directory is `cartl/starmap_sample/`. Default: `rep1`. |
| `--threads 4` | all | Threads per job (default: `4`). |
| `-j 4` | all | Number of jobs run at the same time (default: `1`). Up to `-j` × `--threads` CPU cores are used. |
| `--dry-run` | (optional) | Writes the Makefile and prints every command without running it. |

`--width` and `--n-factor` are not given, so the defaults apply: 12 µm hexagons with 12, 24 and 48 factors. These are the same on every platform profile. They were not tuned for STARmap PLUS. See [Choosing `--width` and `--n-factor`](../concepts.md#choosing-width-and-n-factor) before you change them.

The dry run does not read the table. A wrong column name or delimiter shows up only when `ingest` runs. Run the command once with `--only ingest` added, check the result as below, then run it again without `--only`. Finished stages are skipped.

---

## Check Your Run

{%
  include-markdown "../../../includes/includemd_vigenettes_check_run.md"
%}

For this run:

- `out/starmap_sample/tsv/starmap_sample/xy.png` shows every molecule at 1 µm per pixel, so its width and height in pixels are the size of the section in µm. You should see the outline of your tissue. An image that is far too small or far too large means `--units-per-um` is wrong.
- `out/starmap_sample/tsv/starmap_sample/coordinate_minmax.tsv` gives the X and Y range in µm. The range should match the physical size of the section.
- The first lines of `out/starmap_sample/tsv/starmap_sample/transcripts.unsorted.tsv.gz` should have the header `X  Y  gene  count  cell` (the last name is your cell column), with a count of 1 on every row.
- `out/starmap_sample/fic/cartloader.umap.png` shows the cells' UMAP, colored by cluster.

If the scale was wrong, fix `units_per_um` and rerun the command with `--restart`. Ingest has already finished, and without `--restart` its output would be reused (see [Resume or Restart](../../faq/restart_or_resume.md)).

---

## Outputs

Everything is written under `--out-dir`: `tsv/` (the converted molecules), `fic/` (the factor results), `mk/` (the done flags) and `cartl/` (the packaged directory). [Understanding Your Results](../results.md#where-everything-is) shows the full layout.

The result to share is `out/starmap_sample/cartl/starmap_sample/`, a `catalog.yaml` and the files it lists:

| Layer in CartoScope | Files in `cartl/starmap_sample/` | This command |
|---|---|---|
| SGE overview (all molecules as a gray image, dark and light versions) | `sge-mono-dark.pmtiles`, `sge-mono-light.pmtiles` | yes |
| Molecules, searchable by gene | `genes_all.pmtiles` and `genes_bin*.pmtiles` (up to `--bin-count` files, default 500) | yes |
| Factors on hexagons, decoded factor image and factor UMAP, one set per model | `t12-f12.pmtiles`, `t12-f12-pixel-pixel-raster.pmtiles`, `t12-f12-umap.pmtiles`, and the same for `t12-f24` and `t12-f48` | yes |
| Cells colored by cluster, tissue decoded with the clusters, cell UMAP | `cartloader-cells.pmtiles`, `cartloader-pixel-raster.pmtiles`, `cartloader-umap.pmtiles` | yes, from the cell-ID column |
| Cell outlines | `cartloader-boundaries.pmtiles` | only with a boundary file (see [Variations](#variations)) |
| Image | `<image id>.pmtiles`, e.g. `dapi.pmtiles` | only with `--image` |

See [Understanding Your Results](../results.md) for what each file means and how to read a factor table.

---

## Viewing

<div class="grid cards generic" markdown>

-   ![Result from an earlier run on STARmap data](../../images/starter_vignettes/starmap.t24_f12_p24_a6.png)

    ---

    #### Reference image (earlier run)

    The maintainers made this factor map from STARmap data in an earlier run; judged from the image only, it shows a hippocampal region (the tissue is not recorded). The file name records only the platform (`starmap`), the 24 µm hexagon width and the 12 factors. The input file, its columns and scale, and the pipeline version were not recorded. It shows what a factor map of this kind of data can look like. It is not the output of the command on this page.

</div>

## Publishing

{%
  include-markdown "../../../includes/includemd_vigenettes_publish.md"
%}

---

## Variations

Each variation below was checked with `--dry-run` on the invented table. All of them use the `starmap.json` config and the `units_per_um` variable from above.

### No Cell IDs

If your table has no cell-ID column, leave out `--colname-transcript-cell` and `--colname-cell`. The run then stays at the pixel level and starts with `WARNING: no cell-level analysis is planned (cell analysis 'cartloader' skipped)`. That warning is expected.

### Cell Centroids

A centroid file adds a cell-point position for each cell. It must be comma- or tab-separated with a header and contain `X`, `Y` and a cell-ID column. Its X and Y must already be in **µm**: `--units-per-um` converts only the spot table. The cell IDs must be the same strings as in the spot table.

```bash
cartloader run_together \
  --platform generic \
  --raw-transcript ./spots.csv \
  --config starmap.json \
  --colname-transcript-x x --colname-transcript-y y \
  --colname-transcript-feature gene \
  --colname-transcript-cell cell --colname-cell cell \
  --units-per-um ${units_per_um} \
  --in-cell-xy ./cells.csv --colname-xy-cell cell_id \
  --out-dir ./out/starmap_sample --id starmap_sample \
  --threads 4 -j 4
```

`--colname-xy-cell cell_id` names the centroid file's ID column. Without it, the name from `--colname-cell` (`cell`) is used for that file as well. A cell-boundary file is added the same way with `--in-cell-boundary` (format in [Generic: File contents](../../reference/platforms/generic.md#file-contents)).

### A DAPI or Other Image

Add an image with `--image`. Its placement must match the spot coordinates: the image's top-left pixel is placed at (0, 0) µm and each pixel covers the stated size. Before you rely on the overlay, confirm that your spots were called in the same pixel grid, with the same origin, as the image.

- **An OME-TIFF with pixel-size metadata:** `--image type=dapi,source=./dapi.ome.tif`. The pixel size is read from the file.
- **A plain TIFF:** give the pixel size, `--image type=dapi,source=./dapi.tif,um_per_pixel=0.2`. If the spot coordinates are pixels of this same image, `um_per_pixel` is 1 / `units_per_um`.

```bash
cartloader run_together \
  --platform generic \
  --raw-transcript ./spots.csv \
  --config starmap.json \
  --colname-transcript-x x --colname-transcript-y y \
  --colname-transcript-feature gene \
  --colname-transcript-cell cell --colname-cell cell \
  --units-per-um ${units_per_um} \
  --image type=dapi,source=./dapi.tif,um_per_pixel=0.2 \
  --out-dir ./out/starmap_sample --id starmap_sample \
  --threads 4 -j 4
```

The `dapi` type colors the image blue. Other stains use another `type` or an explicit `color` (see [Image Modalities](../../reference/run_together_images.md#fields) and [Background Images](../images.md)). CartLoader imports one 2D plane per image: for a 3D stack, give a 2D projection, or add `use_middle_page=true` to take the middle plane of a multi-page OME-TIFF.

### Several Sections (One Joint Model)

Write a tab-separated sample sheet with one row per section:

```text
id	raw_transcript
section1	/data/starmap/section1_spots.csv
section2	/data/starmap/section2_spots.csv
```

```bash
cartloader run_together \
  --platform generic \
  --samples samples.tsv \
  --config starmap.json \
  --colname-transcript-x x --colname-transcript-y y \
  --colname-transcript-feature gene \
  --colname-transcript-cell cell --colname-cell cell \
  --units-per-um ${units_per_um} \
  --out-dir ./out/starmap_joint \
  --threads 4 -j 4
```

The column names, delimiter and `--units-per-um` apply to every row, so all tables must share them. The run trains one set of factor models on all sections together and packages each section in `cartl/starmap_joint-<id>/`, next to a `multi-catalog.yaml`. See [Multiple Samples](../pipelines/run_together_multi.md).

---

## Troubleshooting

| What you see | Likely cause and fix |
|---|---|
| `Missing input column(s) (x) in the header of the input file: ['x,y,z,gene,cell']` (the whole header in one name) | The delimiter is wrong: the table is comma-separated but was read as tab-separated. Add `"--csv-delim ,"` to `ingest.extra_flags`. |
| `Missing input column(s) (x) in the header of the input file: [...]` listing separate names | A column name in the command does not match the header. Copy the names exactly; they are case-sensitive. |
| `Missing input column(s) ...` listing the text of a comment line | The file starts with `#` lines. Add `"--csv-comment"` to `ingest.extra_flags`. |
| `xy.png` is tiny, huge or a thin line | `--units-per-um` is wrong (see [Coordinate units](#coordinate-units)). Fix it and rerun with `--restart`. |
| `WARNING: no cell-level analysis is planned` although you want cells | Give both `--colname-transcript-cell` and `--colname-cell`. |
| The image does not line up with the molecules | The image origin or pixel size differs from the spot coordinates. See [A DAPI or other image](#a-dapi-or-other-image) and [Image orientation](../../faq/background_image_orientation.md). |

For anything else, see [Troubleshooting](../../faq/troubleshooting.md) and [What if my platform is not supported?](../../faq/unsupported_platform.md).

---

## Next Steps

- [Generic tutorial](./generic.md): the same route on a real table, with the full list of ingest presets.
- [Generic platform page](../../reference/platforms/generic.md): every input the generic profile accepts and a full config.
- [Understanding Your Results](../results.md) and [Customizing a Run](../customize.md).
- [Multiple Samples](../pipelines/run_together_multi.md): a joint model over several sections.
- How these defaults are set: the generic profile next to every platform profile, key by key, in [How Each Platform Is Configured](../../reference/platform_profiles.md).

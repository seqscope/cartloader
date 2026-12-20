# seqFISH+ Guide

This guide runs the whole CartLoader pipeline on seqFISH+ data with a single [`run_together`](../../reference/run_together.md) command. It assumes you have seqFISH+ data as a table of decoded transcripts, one row per transcript, that gives each transcript's position and gene and, when cells were segmented, the cell it belongs to. The table may cover the whole section or come as one file per imaged field of view (FOV); this page handles both. What a seqFISH+ delivery contains, and in what form, is not verified against real data.

!!! warning "Placeholder paths; not run on real data"
    CartLoader ships no seqFISH+ example dataset and has no seqFISH+ profile or ingest preset. This page uses placeholder paths and a made-up table header. The maintainers of this page have not run it on real seqFISH+ data. Every command and config on the page was checked with `--dry-run` on small invented tables laid out as shown below, and the `ingest` stage was also run on them. Read the column names, the delimiter, the coordinate unit and the coordinate frame from your own files.

seqFISH+ data go through the [generic profile](../../reference/platforms/generic.md) (`--platform generic`). You bring a molecule table with X, Y and gene columns (a cell ID and a count are optional) and tell `run_together` which column is which. A **profile** is the set of defaults `run_together` uses for one platform: where it looks for files, which columns it reads, and which models it trains. The generic profile has no seqFISH+-specific defaults, so every setting below comes from your table.

New to the terms used here (SGE, factor, hexagon, decoding, catalog)? Read [How the Pipeline Works](../concepts.md) first.

---

## What This Run Does

One `run_together` command runs these stages in order. On a rerun it skips the stages that already finished. Each stage is explained in [How the Pipeline Works](../concepts.md#at-a-glance).

- **`ingest`**: reads the table using the column mapping below and divides X and Y by `--units-per-um` to put them in µm. It counts each row as one molecule, keeps the cell-ID column and drops control features. Then it writes CartLoader's standard molecule table (the **SGE**: one row per molecule with `X`, `Y`, `gene`, `count` and the cell ID). With the config below it also draws `xy.png`, a picture of every molecule position.
- **`ficture-hex`**: finds spatial factors with FICTURE. With the defaults it trains three models, `t12_f12`, `t12_f24` and `t12_f48`. It then decodes every molecule with each model and draws a UMAP.
- **`ficture-cells`**: runs because `--colname-cell` is given. It groups the molecules into cells by their cell ID and describes each cell with the factors of the largest model (`t12_f48`). Then it clusters the cells (Leiden clustering) and decodes the tissue with the clusters. Molecules whose cell ID is `-1`, `0`, `NA` or `UNASSIGNED` belong to no cell and are left out.
- **`cartload`**: packages the molecules and the results as PMTiles files with a `catalog.yaml`, the form CartoScope reads.
- **`images`**: only when you add an image with `--image` or `--images` (see [Variations](#variations)).
- **`upload`**: only when you ask for it with `--s3-upload` (see [Publishing](#publishing)).

{%
  include-markdown "../../../includes/includemd_vigenettes_run_together_defaults.md"
%}

---

## Inputs

### What CartLoader Reads

[Generic: Expected Input](../../reference/platforms/generic.md#expected-input) describes every table layout the generic profile accepts. For seqFISH+ you need a table with these columns:

| Needed | Required | Notes |
|---|---|---|
| X position | yes | All rows of one table must share one coordinate frame (see [FOV coordinates](#fov-coordinates)). |
| Y position | yes | Same frame and unit as X. |
| Gene | yes | The gene symbol. CartoScope shows it, and the feature filters match against it. |
| Cell ID | no | Turns on the cell analysis. The IDs must be unique within the table. |
| Count | no | Without it, each row counts as one molecule. Rows with a count of 0 are dropped. |

The first line must be the header, and columns are found by name. All other columns are ignored, including FOV, z and quality columns. CartLoader works in 2D, so transcripts from every z plane are drawn together at their X, Y position. The file can be gzip-compressed (`.gz`). A `.tar.gz` or `.zip` must be unpacked first.

### Example Header

The column names below are invented for this page. They are not taken from a seqFISH+ file. Replace them in the command with the names in your own header (`head -3 molecules.tsv`). The example is tab-separated.

```text
x	y	gene	cell
200.5	300.1	Gfap	5
201.0	300.9	Snap25	5
50.0	60.0	Mbp	-1
```

### Describe Your Table

| What `run_together` needs | In the example | Option |
|---|---|---|
| X and Y columns | `x`, `y` | `--colname-transcript-x`, `--colname-transcript-y` |
| Gene column | `gene` | `--colname-transcript-feature` |
| Count column | none: one row per transcript | `--colname-transcript-count` (omitted here) |
| Cell-ID column | `cell` | `--colname-transcript-cell cell` and `--colname-cell cell` |
| Coordinate unit | must be confirmed (see [Coordinate units](#coordinate-units)) | `--units-per-um` |
| Delimiter | tab | tab is the default; for a comma-separated file add `"--csv-delim ,"` to `ingest.extra_flags` |
| Comment lines starting with `#` before the header | none | `"--csv-comment"` in `ingest.extra_flags` |

### FOV Coordinates

Check whether your X and Y are **global** (one frame for the whole section) or **local** to each FOV (every FOV starts again near 0). `run_together` has no option to add FOV offsets, so it cannot stitch local coordinates:

- **Global coordinates, one table:** run it as one sample. This is the [Command](#command) below.
- **Local coordinates, one table per FOV (or a table you split by FOV):** run each FOV as its own sample in a sample sheet. See [One sample per FOV](#one-sample-per-fov).

Do not run a table with local coordinates as one sample. All FOVs would land on top of each other near the origin.

### Coordinate Units

FICTURE and CartoScope work in micrometers, so ingest must know how many coordinate units make one µm (`--units-per-um`). Imaging methods often write transcript positions in camera pixels rather than in µm. The maintainers of this page have not checked the unit of seqFISH+ tables. Take it from your data's metadata or from the methods section of the paper that produced the data:

- **Coordinates in µm:** `--units-per-um 1`.
- **Coordinates in pixels:** `--units-per-um` is 1 / (µm per pixel) of the images the transcripts were decoded on. For example, 0.1 µm per pixel gives 10. This number is only an example of the arithmetic, not a seqFISH+ value.

See [How do I define scaling?](../../faq/define_units_per_um.md). After ingest, [Check your run](#check-your-run) shows how to confirm the value.

---

## Configuration

The generic profile does not draw the `xy.png` check image. Turn it on with a one-line config file in the work directory. Write it before you run the command:

```bash
cat > seqfish.json <<'EOF'
{ "ingest": { "extra_flags": ["--sge-visual"] } }
EOF
```

| Key | Value | Why |
|---|---|---|
| `ingest` | a block | Settings for the ingest stage (`sge_convert`). |
| `ingest.extra_flags` | a list | Options passed unchanged to `sge_convert`. The generic profile sets none of its own, so this list is the complete set. |
| `"--sge-visual"` | | Writes `tsv/<id>/xy.png`, the first thing to check (see [Check your run](#check-your-run)). |

The example table is tab-separated, which is the default, so no delimiter is set. For a comma-separated file use `["--csv-delim ,", "--sge-visual"]`. If the file starts with comment lines beginning with `#`, add `"--csv-comment"` to the list.

---

## Command

Go to the work directory that holds your table and `seqfish.json`, and set the coordinate unit you worked out in [Coordinate units](#coordinate-units):

```bash
work_dir=/path/to/work/directory        # replace with your work directory
cd ${work_dir}
units_per_um=FILL_IN                    # replace with the coordinate units per µm of your table
```

If you leave `FILL_IN` in place, the command stops at once with `argument --units-per-um: invalid float value: 'FILL_IN'`.

This command is for one table with global coordinates. Run it with a local [installation](../../installation.md) (activate the environment where CartLoader is installed first) or with the [Docker image](../quickstart/run_in_docker.md). Replace `molecules.tsv` with the name of your table and the column names with those in your header:

=== "Locally"

    ```bash
    cartloader run_together \
      --platform generic \
      --raw-transcript ./molecules.tsv \
      --config seqfish.json \
      --colname-transcript-x x \
      --colname-transcript-y y \
      --colname-transcript-feature gene \
      --colname-transcript-cell cell \
      --colname-cell cell \
      --units-per-um ${units_per_um} \
      --out-dir ./out/seqfish_sample \
      --id seqfish_sample \
      --threads 4 -j 4
    ```

=== "Docker"

    ```bash
    docker run --rm -v ${work_dir}:/data hyunminkang/cartloader:latest \
      run_together \
      --platform generic \
      --raw-transcript /data/molecules.tsv \
      --config /data/seqfish.json \
      --colname-transcript-x x \
      --colname-transcript-y y \
      --colname-transcript-feature gene \
      --colname-transcript-cell cell \
      --colname-cell cell \
      --units-per-um ${units_per_um} \
      --out-dir /data/out/seqfish_sample \
      --id seqfish_sample \
      --threads 4 -j 4
    ```

| Option | Stage | Meaning, and why it has this value here |
|---|---|---|
| `--platform generic` | all | Use the [generic profile](../../reference/platforms/generic.md). There is no seqFISH+ profile, so the table is described with the options below. |
| `--raw-transcript ./molecules.tsv` | `ingest` | The transcript table, converted to the SGE at ingest. A raw table is never found automatically, so it is named directly. |
| `--config seqfish.json` | `ingest` | Turns on `xy.png` (see [Configuration](#configuration)). |
| `--colname-transcript-x x`, `--colname-transcript-y y` | `ingest` | The coordinate columns of your table, in one global frame. |
| `--colname-transcript-feature gene` | `ingest` | The gene column. Use the column with gene symbols if the table also has gene IDs. |
| (no `--colname-transcript-count`) | `ingest` | Each row is one transcript, so each row counts as one molecule. If your table has a count column, name it here. |
| `--colname-transcript-cell cell` | `ingest` | Carries the cell-ID column into the SGE as its fifth column. |
| `--colname-cell cell` | `ficture-cells` | Turns on the cell analysis from that fifth column. Leave both cell options out for a pixel-level run. |
| `--units-per-um ${units_per_um}` | `ingest` | Coordinate units per µm. X and Y are divided by it. The generic profile assumes 1 (µm) when it is not given, which is wrong for pixel coordinates. |
| `--out-dir ./out/seqfish_sample` | all | Where every output goes. |
| `--id seqfish_sample` | all | The sample ID (no spaces). It names `tsv/<id>/` and, with the last part of `--out-dir`, the packaged directory. They are equal here, so the packaged directory is `cartl/seqfish_sample/`. Default: `rep1`. |
| `--threads 4` | all | Threads per job (default: `4`). |
| `-j 4` | all | Number of jobs run at the same time (default: `1`). Up to `-j` × `--threads` CPU cores are used. |
| `--dry-run` | (optional) | Writes the Makefile and prints every command without running it. |

`--width` and `--n-factor` are not given, so the defaults apply: 12 µm hexagons with 12, 24 and 48 factors. These are the same on every platform profile. They were not tuned for seqFISH+. A small region with few transcripts per hexagon may need wider hexagons. See [Choosing `--width` and `--n-factor`](../concepts.md#choosing-width-and-n-factor) before you change them.

The dry run does not read the table. A wrong column name or delimiter shows up only when `ingest` runs. Run the command once with `--only ingest` added, check the result as below, then run it again without `--only`. Finished stages are skipped.

---

## Check Your Run

{%
  include-markdown "../../../includes/includemd_vigenettes_check_run.md"
%}

For this run:

- `out/seqfish_sample/tsv/seqfish_sample/xy.png` shows every molecule at 1 µm per pixel, so its width and height in pixels are the size of the imaged region in µm. You should see the tissue, with the FOVs side by side. If several FOVs are stacked on top of each other in one corner, the coordinates are local to each FOV (see [FOV coordinates](#fov-coordinates)). An image that is far too small or far too large means `--units-per-um` is wrong.
- `out/seqfish_sample/tsv/seqfish_sample/coordinate_minmax.tsv` gives the X and Y range in µm. The range should match the physical size of the imaged region.
- The first lines of `out/seqfish_sample/tsv/seqfish_sample/transcripts.unsorted.tsv.gz` should have the header `X  Y  gene  count  cell` (the last name is your cell column).
- `out/seqfish_sample/fic/cartloader.umap.png` shows the cells' UMAP, colored by cluster.

If the scale was wrong, fix `units_per_um` and rerun the command with `--restart`. Ingest has already finished, and without `--restart` its output would be reused (see [Resume or Restart](../../faq/restart_or_resume.md)).

---

## Outputs

Everything is written under `--out-dir`: `tsv/` (the converted molecules), `fic/` (the factor results), `mk/` (the done flags) and `cartl/` (the packaged directory). [Understanding Your Results](../results.md#where-everything-is) shows the full layout.

The result to share is `out/seqfish_sample/cartl/seqfish_sample/`, a `catalog.yaml` and the files it lists:

| Layer in CartoScope | Files in `cartl/seqfish_sample/` | This command |
|---|---|---|
| SGE overview (all molecules as a gray image, dark and light versions) | `sge-mono-dark.pmtiles`, `sge-mono-light.pmtiles` | yes |
| Molecules, searchable by gene | `genes_all.pmtiles` and `genes_bin*.pmtiles` (up to `--bin-count` files, default 500) | yes |
| Factors on hexagons, decoded factor image and factor UMAP, one set per model | `t12-f12.pmtiles`, `t12-f12-pixel-pixel-raster.pmtiles`, `t12-f12-umap.pmtiles`, and the same for `t12-f24` and `t12-f48` | yes |
| Cells colored by cluster, tissue decoded with the clusters, cell UMAP | `cartloader-cells.pmtiles`, `cartloader-pixel-raster.pmtiles`, `cartloader-umap.pmtiles` | yes, from the cell-ID column |
| Cell outlines | `cartloader-boundaries.pmtiles` | only with a boundary file given with `--in-cell-boundary` |
| Image | `<image id>.pmtiles`, e.g. `dapi.pmtiles` | only with `--image` |

See [Understanding Your Results](../results.md) for what each file means and how to read a factor table.

---

## Viewing

CartLoader has no reference result for seqFISH+ data. To look at your own result in CartoScope, upload it as below.

## Publishing

{%
  include-markdown "../../../includes/includemd_vigenettes_publish.md"
%}

---

## Variations

Each variation below was checked with `--dry-run` on invented tables. All of them use the `seqfish.json` config and the `units_per_um` variable from above.

### One Sample per FOV

When the coordinates are local to each FOV, give one table per FOV in a tab-separated sample sheet:

```text
id	raw_transcript
fov01	/data/seqfish/fov01.tsv
fov02	/data/seqfish/fov02.tsv
```

```bash
cartloader run_together \
  --platform generic \
  --samples samples.tsv \
  --config seqfish.json \
  --colname-transcript-x x --colname-transcript-y y \
  --colname-transcript-feature gene \
  --colname-transcript-cell cell --colname-cell cell \
  --units-per-um ${units_per_um} \
  --out-dir ./out/seqfish_fovs \
  --threads 4 -j 4
```

The run trains one set of factor models on all FOVs together, so a factor means the same thing in every FOV. Each FOV is packaged as its own sample in `cartl/seqfish_fovs-<id>/`, next to a `multi-catalog.yaml` (see [Multiple Samples](../pipelines/run_together_multi.md)). The FOVs are not placed next to each other: each one is shown in its own coordinates. The column names, delimiter and `--units-per-um` apply to every row, so all tables must share them. Cell IDs need to be unique only within each FOV.

If your FOVs come as one table with a FOV column and local coordinates, split it into one file per FOV first. For example, if the FOV number is in column 5 of a tab-separated file with a header:

```bash
awk -F'\t' 'NR==1 {h=$0; next} {f="fov"$5".tsv"; if (!(f in seen)) {print h > f; seen[f]=1} print > f}' molecules_local.tsv
```

### No Cell IDs

If your table has no cell-ID column, leave out `--colname-transcript-cell` and `--colname-cell`. The run then stays at the pixel level and starts with `WARNING: no cell-level analysis is planned (cell analysis 'cartloader' skipped)`. That warning is expected.

### Cell Centroids or Outlines

Add a centroid file with `--in-cell-xy` (columns `X`, `Y` and a cell ID) and an outline file with `--in-cell-boundary` (columns `cell_id`, `vertex_x`, `vertex_y`, one row per vertex). Both must already be in **µm** and in the same frame as the converted transcripts: `--units-per-um` converts only the transcript table. The cell IDs must be the same strings as in the transcript table. Formats: [Generic: File contents](../../reference/platforms/generic.md#file-contents). In a sample sheet, use the `xy` and `boundaries` columns.

### An Image

Add a DAPI or other image with `--image type=dapi,source=./dapi.ome.tif` (an OME-TIFF with pixel-size metadata) or `--image type=dapi,source=./dapi.tif,um_per_pixel=0.1` (a plain TIFF). The image's top-left pixel is placed at (0, 0) µm. The overlay is right only if your transcript coordinates start at the image's top-left corner, so a stitched mosaic image works with global coordinates and a single-FOV image works with that FOV's local coordinates. For a sample sheet, attach images per FOV with an image sheet (`--images`, one row per image with a `sample` column). See [Image Modalities](../../reference/run_together_images.md) and [Background Images](../images.md).

---

## Troubleshooting

| What you see | Likely cause and fix |
|---|---|
| `Missing input column(s) (x) in the header of the input file: ['x,y,gene,cell']` (the whole header in one name) | The table is comma-separated but was read as tab-separated. Add `"--csv-delim ,"` to `ingest.extra_flags`. |
| `Missing input column(s) (x) in the header of the input file: [...]` listing separate names | A column name in the command does not match the header. Copy the names exactly; they are case-sensitive. |
| `Missing input column(s) ...` listing the text of a comment line | The file starts with `#` lines. Add `"--csv-comment"` to `ingest.extra_flags`. |
| `xy.png` shows FOVs stacked on top of each other | The coordinates are local to each FOV. Use [One sample per FOV](#one-sample-per-fov). |
| `xy.png` is tiny or huge | `--units-per-um` is wrong (see [Coordinate units](#coordinate-units)). Fix it and rerun with `--restart`. |
| Factors look noisy on a small region | Hexagons with fewer than 50 molecules (`--min-ct-per-unit-hexagon`) are left out of training, so a small or sparse region leaves few hexagons to learn from. Try wider hexagons (`--width`) or a joint run over several FOVs. See [Choosing `--width` and `--n-factor`](../concepts.md#choosing-width-and-n-factor). |

For anything else, see [Troubleshooting](../../faq/troubleshooting.md) and [What if my platform is not supported?](../../faq/unsupported_platform.md).

---

## Next Steps

- [Generic tutorial](./generic.md): the same route on a real table, with the full list of ingest presets.
- [Generic platform page](../../reference/platforms/generic.md): every input the generic profile accepts and a full config.
- [Understanding Your Results](../results.md) and [Customizing a Run](../customize.md).
- [Multiple Samples](../pipelines/run_together_multi.md): joint models over several samples.
- How these defaults are set: the generic profile next to every platform profile, key by key, in [How Each Platform Is Configured](../../reference/platform_profiles.md).

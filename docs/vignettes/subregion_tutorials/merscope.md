# Vizgen MERSCOPE Starter Tutorial

This tutorial runs the whole CartLoader pipeline on Vizgen MERSCOPE data with a single [`run_together`](../../reference/run_together.md) command. The input is an SGE dataset (spatial gene expression: a table of molecule positions and genes; see [How the Pipeline Works](../concepts.md#basic-terms)) from the adult mouse hippocampus, extracted by masking a coronal brain section (Slice Number: 2; Replicate Number: 1; file: `detected_transcripts.csv`) from the [Vizgen MERSCOPE Neuroscience Showcase](https://vizgen.com/applications/neuroscience-showcase/).

MERSCOPE is a MERFISH instrument, and its built-in profile is selected with `--platform merfish`.

The page has two parts. The quick starter runs this one cropped transcript file. The [full run](#full-run) at the end gives the complete command for a whole MERSCOPE output folder with cell boundaries, cell metadata, the cell-by-gene table and a DAPI mosaic.

---

## What This Run Does

One `run_together` command runs these stages in order and skips, on a rerun, the ones that already finished. Each stage is explained in [How the Pipeline Works](../concepts.md#at-a-glance).

- **`ingest`**: converts `detected_transcripts.csv` to CartLoader's standard molecule table (X and Y in µm, gene, count) and drops blank codewords and other control features. With the config below it also draws `xy.png`, a picture of the molecules.
- **`ficture-hex`**: finds spatial factors with FICTURE. It trains one model per hexagon width and factor count (here `t12_f6` and `t12_f12`), decodes every molecule with each model, and draws a UMAP.
- **`cartload`**: packages the molecules and the results as PMTiles files with a `catalog.yaml`, the form CartoScope reads.
- **`upload`**: only when you ask for it with `--s3-upload` (see [Publishing](#publishing) below).

This starter uses a small example file. The files, columns and units that the profile expects from a full MERSCOPE output are listed on the platform page: [MERSCOPE: Expected Input](../../reference/platforms/merscope.md#expected-input).

No cell analysis runs: the starter has only the transcript file, with no cell outlines, no cell-by-gene table and no `cell_id` column. The run says so in a `WARNING` line when it starts. The [full run](#full-run) below shows what a full MERSCOPE output adds.

{%
  include-markdown "../../../includes/includemd_vigenettes_run_together_defaults.md"
%}

---

## Inputs

### Download

Install CartLoader (see [Installation](../../installation.md)) and activate its Python environment, or use the [Docker image](../quickstart/run_in_docker.md) `hyunminkang/cartloader`. Then download the example data, hosted on Zenodo ([10.5281/zenodo.17953582](https://doi.org/10.5281/zenodo.17953582)), into a work directory. Every command on this page runs from it.

=== "curl"

    ```bash
    work_dir=/path/to/work/directory        # replace with your work directory
    mkdir -p ${work_dir} && cd ${work_dir}
    curl -O https://zenodo.org/records/17953582/files/merscope_starter.raw.tar.gz
    tar --strip-components=1 -zxvf merscope_starter.raw.tar.gz   # extracts input.tsv.gz
    ```

=== "wget"

    ```bash
    work_dir=/path/to/work/directory        # replace with your work directory
    mkdir -p ${work_dir} && cd ${work_dir}
    wget https://zenodo.org/records/17953582/files/merscope_starter.raw.tar.gz
    tar --strip-components=1 -zxvf merscope_starter.raw.tar.gz   # extracts input.tsv.gz
    ```

### Input Format

{%
  include-markdown "../../../includes/includemd_vigenettes_inputformat_merscope.md"
%}

The file is comma-separated despite its `.tsv.gz` name. Ingest uses three of its columns:

- `global_x` and `global_y` as the coordinates (in µm, for the whole section rather than one field of view).
- `gene` as the gene. Each row is one molecule, so it counts as 1.

The other columns (the index, `barcode_id`, `global_z`, the per-field `x` and `y`, `fov`) are not carried into the molecule table. Blank codewords, which MERSCOPE names `Blank-` followed by a number, are dropped at ingest by the default filter.

!!! question "How to define the scaling factor for MERSCOPE"
    `--units-per-um` is the number of coordinate units in one micrometer. The MERSCOPE coordinates `global_x` and `global_y` are already in µm, so the value is 1, which is the default; this tutorial does not set it.

    Check the coordinate unit of your own data before you rely on this (see [How to define units per µm](../../faq/define_units_per_um.md)).

---

## Configuration

The MERSCOPE profile needs no config file to run. This tutorial uses a one-line config only to get `xy.png`, the picture of the molecules that ingest can draw for a visual check: the MERSCOPE profile does not draw it by default. Write it in the work directory before running the command:

```bash
cat > merscope_starter.json <<'EOF'
{ "ingest": { "extra_flags": ["--sge-visual"] } }
EOF
```

`ingest.extra_flags` passes extra options to [`sge_convert`](../../reference/sge_convert.md), the program that runs at ingest; `--sge-visual` makes it draw `xy.png`. To skip the picture, leave out the file and the `--config` line.

---

## Command

=== "Locally"

    ```bash
    cartloader run_together \
      --platform merfish \
      --raw-transcript ./input.tsv.gz \
      --config merscope_starter.json \
      --out-dir ./out/merscope_hippo \
      --id merscope_hippo \
      --width 12 \
      --n-factor 6,12 \
      --threads 4 -j 4
    ```

=== "Docker"

    ```bash
    docker run --rm -v ${work_dir}:/data hyunminkang/cartloader:latest \
      run_together \
      --platform merfish \
      --raw-transcript /data/input.tsv.gz \
      --config /data/merscope_starter.json \
      --out-dir /data/out/merscope_hippo \
      --id merscope_hippo \
      --width 12 \
      --n-factor 6,12 \
      --threads 4 -j 4
    ```

This trains two models, `t12_f6` and `t12_f12`.

| Option | Meaning |
|---|---|
| `--platform merfish` | Use the [MERSCOPE profile](../../reference/platforms/merscope.md): MERSCOPE column names and file names, and the cell and image options of a full output. |
| `--raw-transcript` | The transcript file, named directly. A full MERSCOPE output directory would use `--in-dir` instead, which finds `detected_transcripts.csv` (or `.csv.gz`) inside it. |
| `--config` | A JSON file with settings that add to or replace the profile's; here, the option that draws `xy.png` (see [Configuration](#configuration)). |
| `--out-dir` | Output directory. Everything the run writes goes under it. |
| `--id` | Sample ID (no spaces). It names `tsv/<id>/`, and with the last part of `--out-dir` the packaged directory: the packaged directory is `cartl/<out-dir name>-<id>/`, shortened to `cartl/<id>/` when the last part of `--out-dir` is the id itself (as here). Default: `rep1`. |
| `--width` | Hexagon width(s) in µm for training the factor models; comma-separated for several. Default: `12`. |
| `--n-factor` | Number(s) of factors; comma-separated for several. One model is trained per width and factor-count combination. Default: `12,24,48`. |
| `--threads` | Threads per job. Default: `4`. |
| `-j` | Number of jobs run at the same time. Default: `1`. Up to `-j` × `--threads` CPU cores are used. |
| `--dry-run` | (optional) Write the Makefile and print every command without running it. |

The starter uses 6 and 12 factors, not the profile default (12, 24 and 48). These are the starter's settings, not a recommendation. For your own data start from the profile defaults; see [Choosing `--width` and `--n-factor`](../concepts.md#choosing-width-and-n-factor).

---

## Check Your Run

{%
  include-markdown "../../../includes/includemd_vigenettes_check_run.md"
%}

For this run, the files of step 4 and a few more are:

- `out/merscope_hippo/tsv/merscope_hippo/xy.png`: the molecules drawn at 1 µm per pixel (made because of `--sge-visual` in the config). The hippocampus should be recognizable.
- `out/merscope_hippo/fic/samples/merscope_hippo/merscope_hippo.t12_f12_pixel.png`: the pixel-decoding image, the tissue colored by the most likely factor at each position.
- `out/merscope_hippo/fic/t12_f12.factor.info.html`: a table of the factors with their top genes. Open it in a web browser.
- `out/merscope_hippo/fic/t12_f12.umap.png`: the UMAP of the hexagons, colored by factor.

If a stage failed, see [Troubleshooting](../../faq/troubleshooting.md). To resume after fixing the cause, run the same command again; finished stages are skipped (see [Resume or Restart](../../faq/restart_or_resume.md)).

---

## Outputs

Everything is written under `--out-dir`: `tsv/` (the converted molecules), `fic/` (the factor results), `mk/` (the done flags) and `cartl/` (the packaged directory). [Understanding Your Results](../results.md#where-everything-is) shows the full layout.

The packaged directory is `cartl/merscope_hippo/` (not `cartl/merscope_hippo-merscope_hippo/`) because the last part of `--out-dir` and `--id` are the same.

`cartl/merscope_hippo/` holds these layers:

| Layer | Main files |
|---|---|
| Molecules, by gene | `genes_all.pmtiles`, `genes_bin*.pmtiles` (one per gene bin) |
| Molecule overview (dark and light basemaps) | `sge-mono-dark.pmtiles`, `sge-mono-light.pmtiles` |
| Factor model, per model (`t12-f6`, `t12-f12`) | `<model>.pmtiles` (hexagons), `<model>-pixel-pixel-raster.pmtiles` (pixel decode), `<model>-umap.pmtiles`, and tables of factor genes and colors |

[Understanding Your Results](../results.md) explains what each file is and which to open first.

---

## Viewing

{%
  include-markdown "../../../includes/includemd_vigenettes_output_merscope.md"
%}

## Publishing

{%
  include-markdown "../../../includes/includemd_vigenettes_publish.md"
%}


---

## Full Run on Standard MERSCOPE Output { #full-run }

The starter above is one cropped transcript table. This section is the run for a whole **MERSCOPE output folder of one region**: the transcripts, the cell files and a DAPI mosaic, with `--platform merfish`. No full output folder is hosted with these tutorials. The commands below were checked with `--dry-run` on small mock folders with the standard file names (not on a real MERSCOPE output); the MERSCOPE row of [Known Gaps](../../faq/known_gaps.md#platforms) still applies.

### Expected Directory

The file names, columns and units the profile reads are listed on the platform page: [MERSCOPE: Expected Input](../../reference/platforms/merscope.md#expected-input).

```text
${work_dir}/merscope/sample1/                    <- --in-dir
├── detected_transcripts.csv                     transcripts (.csv.gz is found too)
├── cell_boundaries.csv                          cell outlines, one row per vertex
├── cell_metadata.csv                            cell centers
├── cell_by_gene.csv                             cell-by-gene counts
└── images/                                      not searched: named with --image
    ├── mosaic_DAPI_z3.tif                       one TIFF per stain and z-plane
    └── micron_to_mosaic_pixel_transform.csv     µm -> mosaic pixel transform
```

The cell files must be plain `.csv` with exactly these names to be found by `--in-dir`. Which MERSCOPE software versions write `cell_boundaries.csv` with one row per vertex (rather than only a parquet file) is not confirmed. If your folder has only `cell_boundaries.parquet`, or gzipped cell files, or files with a sample prefix, see [If your data is not in the standard layout](../../reference/platforms/merscope.md#if-your-data-is-not-in-the-standard-layout).

### Command for the Full Run

=== "Locally"

    ```bash
    cartloader run_together \
      --platform merfish \
      --in-dir ./merscope/sample1 \
      --image type=dapi,source=./merscope/sample1/images/mosaic_DAPI_z3.tif,merfish_csv=./merscope/sample1/images/micron_to_mosaic_pixel_transform.csv \
      --out-dir ./out/sample1 \
      --id sample1 \
      --threads 8 -j 8
    ```

=== "Docker"

    ```bash
    docker run --rm -v ${work_dir}:/data hyunminkang/cartloader:latest \
      run_together \
      --platform merfish \
      --in-dir /data/merscope/sample1 \
      --image type=dapi,source=/data/merscope/sample1/images/mosaic_DAPI_z3.tif,merfish_csv=/data/merscope/sample1/images/micron_to_mosaic_pixel_transform.csv \
      --out-dir /data/out/sample1 \
      --id sample1 \
      --threads 8 -j 8
    ```

No config file is needed. The run trains three models, `t12_f12`, `t12_f24` and `t12_f48`, and packages the result in `out/sample1/cartl/sample1/`.

| Option | Value here | Why this value, and where it comes from |
|---|---|---|
| `--platform` | `merfish` | Selects the MERSCOPE profile (`assets/run_together_profiles/merfish.json`). Ingest runs `sge_convert` with its `vizgen_merscope` preset (`ingest.sge_platform`): columns `global_x`, `global_y` and `gene`, comma-separated, one molecule per row. The coordinates are already in µm, so the profile sets no scale. |
| `--in-dir` | the region folder | The profile looks for the transcript file under the four names in `ingest.autodetect` (`detected_transcripts.csv.gz`, `detected_transcripts.csv`, `transcripts.csv.gz`, `transcripts.csv`, first match wins) and for the cell files under `roles.xy`, `roles.boundaries` and `roles.cellxgene`. |
| `--image` | `type=dapi`, the mosaic and its transform | Images are never found automatically on this platform (`images: []`). `merfish_csv` names the transform that places the mosaic on the µm coordinates (profile key `image_transform`, passed as `--micron2pixel-csv`); without it the image will not line up. Pick the z-plane yourself: each mosaic file is one plane, and no advice on which one is given here ([Known Gaps](../../faq/known_gaps.md#images)). |
| `--out-dir`, `--id` | `./out/sample1`, `sample1` | The id names `tsv/sample1/` and, because it equals the last part of `--out-dir`, the packaged directory `cartl/sample1/`. Default id: `rep1`. |
| `--threads`, `-j` | `8`, `8` | A whole region is much larger than the starter. Up to `-j` × `--threads` cores are used; set them for your machine (defaults `4` and `1`). |
| `--width`, `--n-factor` | not given: `12` and `12,24,48` | The defaults of every profile. See [Choosing `--width` and `--n-factor`](../concepts.md#choosing-width-and-n-factor). |
| `--min-ct-per-unit-hexagon` | not given: `50` | The global default; the MERSCOPE profile does not change it. |
| `--units-per-um` | not given: `1` | Do not set it here: the cell files are never rescaled, so a scale on the transcripts alone would move the molecules away from the outlines and centers. |
| (image size) | `shrink_factor` 5, high-memory mode | Set by the profile (`image_defaults`) for every MERSCOPE image, because full mosaics are very large. Add `shrink_factor=2` to the `--image` value for a sharper, larger layer. |

### Cells and Images from a Standard Folder

| Layer | Made from | How it is found and used |
|---|---|---|
| Molecules and factor models | `detected_transcripts.csv` | `ingest.autodetect`; written to `tsv/sample1/transcripts.unsorted.tsv.gz`. Blank codewords (`Blank-<n>`) are dropped by the default ingest filter. |
| Molecule-to-cell assignment | `cell_boundaries.csv` | `ingest.assign_cell_id: true`: after ingest, `spatula tsv-add-cell-id` gives each molecule the id of the outline that contains it (`UNASSIGNED` outside every outline), written to `tsv/sample1/transcripts.cell_id.tsv.gz`. |
| `cartloader` cell clusters | `cell_by_gene.csv` | Converted to a matrix folder by `convert_cellxgene` (`tsv/sample1/cellxgene_mex/`). When a matrix is present it drives the clustering, ahead of the boundaries ([Source precedence](../../reference/platforms/merscope.md#source-precedence)). Without `cell_by_gene.csv`, the cells are clustered from the boundary assignment instead. |
| Cell points | `cell_metadata.csv` | `roles.xy`: `center_x`, `center_y`, cell id in the unnamed first column. If your file's first column has a name, pass it with `--colname-xy-cell <name>`. |
| Cell outlines | `cell_boundaries.csv` | `roles.boundaries`: `cell_id`, `vertex_x`, `vertex_y`, which must be the first three columns for the outline layer. |
| DAPI | `images/mosaic_DAPI_z3.tif` | Only because it is named with `--image`; written as `dapi.pmtiles`. |

If the transcript file also has a `cell_id` column, the planning output prints a `NOTE:` that it is not used, because the boundaries and the matrix are given; that is expected. `cartl/sample1/` then holds the molecule layers, the three factor models, the `cartloader-*` cell files listed in [Understanding Your Results](../results.md#cartl-the-packaged-result), and `dapi.pmtiles`. To add more stains (PolyT, the cell boundary stains), repeat `--image` with `type=polyt`, `type=cellbound1` and so on, each with the same `merfish_csv` ([Images](../../reference/platforms/merscope.md#images)).

### Several Regions

A tab-separated sample sheet with one folder per row, and an image sheet that names each sample's mosaic and transform:

```text
id       in_dir
sample1  /data/merscope/sample1
sample2  /data/merscope/sample2
```

```text
sample   type  source                                                merfish_csv
sample1  dapi  /data/merscope/sample1/images/mosaic_DAPI_z3.tif     /data/merscope/sample1/images/micron_to_mosaic_pixel_transform.csv
sample2  dapi  /data/merscope/sample2/images/mosaic_DAPI_z3.tif     /data/merscope/sample2/images/micron_to_mosaic_pixel_transform.csv
```

```bash
cartloader run_together \
  --platform merfish \
  --samples merscope_samples.tsv \
  --images merscope_images.tsv \
  --out-dir ./out/merscope_joint \
  --threads 8 -j 8
```

Both sheets are tab-separated with a header (aligned with spaces here for display). Give absolute paths; the example shows them as seen inside the Docker container (`/data` is the mounted work directory), and a local run writes the full path of the work directory instead. One shared model is trained on all regions, and each region gets its own packaged directory (`cartl/merscope_joint-sample1/`, ...) next to `multi-catalog.yaml`. A worked five-section MERFISH example is in [Multiple Samples](../pipelines/run_together_multi.md#worked-example-five-human-cortex-merfish-sections).

### Checks

1. Add `--dry-run` to the command first. The `sge_convert --platform vizgen_merscope` line must end in `--in-csv <your detected_transcripts file>`, followed by a `spatula tsv-add-cell-id ... --boundaries-csv .../cell_boundaries.csv` line and a `convert_cellxgene --csv .../cell_by_gene.csv` line.
2. In `out/sample1/run_together.resolved.json`, the sample's `roles` must list `xy`, `boundaries`, `cellxgene` and `mex`, and its `images` entry must show `"transform_path"` set to your transform file. A cell file missing from `roles` was not found (check the name and compression).
3. The `run_ficture2_multi_cells` line must carry `--list-boundaries`, `--mex-list` and `--list-xy`, and the `import_image` line for `dapi` must carry `--micron2pixel-csv`.
4. Run with `--only ingest`, then look at `tsv/sample1/transcripts.cell_id.tsv.gz`: many `UNASSIGNED` values mean the outlines and the molecules do not overlap. This profile draws no `xy.png`; add `--config` with `{ "ingest": { "extra_flags": ["--sge-visual"] } }` as in the starter to get one.
5. Run the command again without `--only` and go through [Check Your Run](#check-your-run) above, with `sample1` as the id. In CartoScope, the DAPI layer and the cell outlines should sit on the molecules.

---

## Next Steps

- Every file the MERSCOPE profile reads, the cell sources and the image transform: [MERSCOPE platform page](../../reference/platforms/merscope.md).
- Change the models or the gene filters: [Customizing a Run](../customize.md).
- Other column names and input options: [Specifying Inputs](../../reference/run_together_inputs.md).
- Analyze several sections together: [Multiple Samples](../pipelines/run_together_multi.md).
- How these defaults are set: every key of the MERSCOPE (`merfish`) profile, what it does and why, and the same run written as a generic config, in [How Each Platform Is Configured](../../reference/platform_profiles.md#merfish).

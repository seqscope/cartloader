# 10x Visium HD Starter Tutorial

This tutorial runs the whole CartLoader pipeline on 10x Genomics Visium HD data with a single [`run_together`](../../reference/run_together.md) command. The input is a small region of the mouse hippocampus, extracted from an official 10x Genomics release of mouse brain data. It holds only the 2 µm bin data, the finest resolution of Visium HD.

For a full Space Ranger output with segmented cells, 8 µm and 16 µm bins and the H&E image, see [Visium HD Full Run](../pipelines/visiumhd.md).

---

## What This Run Does

One `run_together` command runs these stages in order and skips, on a rerun, the ones that already finished. Each stage is explained in [How the Pipeline Works](../concepts.md#at-a-glance).

- **`ingest`**: converts the 2 µm bin matrix to CartLoader's standard molecule table (one row per bin and gene, with X and Y in µm and the count), drops control probes, and draws `xy.png` at 2 µm per pixel.
- **`ficture-hex`**: finds spatial factors with FICTURE. It trains one model per hexagon width and factor count (here `t18_f6` and `t18_f12`), decodes every molecule with each model, and draws a UMAP.
- **`cartload`**: packages the molecules and the results as PMTiles files with a `catalog.yaml`, the form CartoScope reads.
- **`upload`**: only when you ask for it with `--s3-upload` (see [Publishing](#publishing) below).

This starter uses a small example file. The files, columns and units that the profile expects from a Space Ranger `outs/` directory are listed on the platform page: [10x Visium HD: Expected Input](../../reference/platforms/visium_hd.md#expected-input).

With a full Space Ranger output, more stages run: the 8 µm and 16 µm bins and the Space Ranger cells are imported, a `cartloader` cell analysis runs on the segmented cells, and the H&E image becomes a layer. The starter data has none of these files, so the run skips them and says so in `NOTE` and `WARNING` lines when it starts.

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
    curl -O https://zenodo.org/records/17953582/files/visiumhd_starter.raw.tar.gz
    tar -zxvf visiumhd_starter.raw.tar.gz   # creates raw/
    ```

=== "wget"

    ```bash
    work_dir=/path/to/work/directory        # replace with your work directory
    mkdir -p ${work_dir} && cd ${work_dir}
    wget https://zenodo.org/records/17953582/files/visiumhd_starter.raw.tar.gz
    tar -zxvf visiumhd_starter.raw.tar.gz   # creates raw/
    ```

`raw/` holds five files, all from the 2 µm bin output (`square_002um`) of Space Ranger:

```
raw/
├── barcodes.tsv.gz             # the 2 µm bins (from filtered_feature_bc_matrix/)
├── features.tsv.gz             # the genes (from filtered_feature_bc_matrix/)
├── matrix.mtx.gz               # counts per bin and gene (from filtered_feature_bc_matrix/)
├── tissue_positions.parquet    # where each bin is, in image pixels (from spatial/)
└── scalefactors_json.json      # µm per image pixel (from spatial/)
```

### Input Format

{%
  include-markdown "../../../includes/includemd_vigenettes_inputformat_visiumhd.md"
%}

Ingest combines the three matrix files with the bin positions:

- Each bin's position comes from `tissue_positions.parquet`: `pxl_col_in_fullres` becomes X and `pxl_row_in_fullres` becomes Y.
- Those positions are in pixels of the full-resolution image. They are converted to µm with `microns_per_pixel` from `scalefactors_json.json`.
- Every bin and gene with a count becomes one row of the molecule table, with that count. All the molecules of a bin share the bin's position.

!!! question "How the scaling factor is defined for Visium HD"
    Other platforms need `--units-per-um`, the number of coordinate units in one micrometer. Visium HD comes with `scalefactors_json.json`, which gives `microns_per_pixel`. Ingest reads that value and computes the conversion itself, so you do not need to work it out.

    On this profile, `--units-per-um` has no effect: the value from the JSON file always wins.

!!! tip "Molecules on a grid"
    Because all the molecules of a 2 µm bin share one position, the data lies on a regular grid. `--jitter-xy` moves each molecule by a small random amount (up to the given number of µm in X and in Y) as the molecule table is written; for 2 µm bins the option's help suggests `0.8`, about half the bin pitch. It changes the data for every later stage. It is off by default and this starter leaves it out to keep the command short; the [Visium HD Full Run](../pipelines/visiumhd.md) uses it.

---

## Configuration

The [10x Visium HD profile](../../reference/platforms/visium_hd.md) expects a Space Ranger `outs/` directory as `--in-dir`, and looks for the three inputs of ingest at these places inside it:

| Ingest input | What it is | Where the profile looks (inside `--in-dir`) |
|---|---|---|
| `--in-mex` | Folder with `barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz` | `binned_outputs/square_002um/filtered_feature_bc_matrix/` |
| `--pos-parquet` | Bin positions | `binned_outputs/square_002um/spatial/tissue_positions.parquet` |
| `--scale-json` | µm per pixel | `binned_outputs/square_002um/spatial/scalefactors_json.json` |

The starter data keeps these files side by side in `raw/` instead. A small config file tells the profile where they are. Write it in the work directory before running the command:

```bash
cat > visiumhd_starter.json <<'EOF'
{
  "ingest": {
    "inputs": {
      "--in-mex": ".",
      "--pos-parquet": "tissue_positions.parquet",
      "--scale-json": "scalefactors_json.json"
    }
  }
}
EOF
```

How to read it:

- `ingest.inputs` replaces the profile's paths, one entry per ingest input. The names on the left are the options of [`sge_convert`](../../reference/sge_convert.md) that receive the files.
- Each path is relative to `--in-dir`. `"."` means `--in-dir` itself: the three matrix files sit directly in `raw/`, not in a subfolder.

With a full Space Ranger `outs/` directory, leave the config file out: the profile's own paths are right. See [Visium HD Full Run](../pipelines/visiumhd.md).

---

## Command

=== "Locally"

    ```bash
    cartloader run_together \
      --platform 10x_visium_hd \
      --in-dir ./raw \
      --config visiumhd_starter.json \
      --out-dir ./out/visiumhd_hippo \
      --id visiumhd_hippo \
      --width 18 \
      --n-factor 6,12 \
      --threads 4 -j 4
    ```

=== "Docker"

    ```bash
    docker run --rm -v ${work_dir}:/data hyunminkang/cartloader:latest \
      run_together \
      --platform 10x_visium_hd \
      --in-dir /data/raw \
      --config /data/visiumhd_starter.json \
      --out-dir /data/out/visiumhd_hippo \
      --id visiumhd_hippo \
      --width 18 \
      --n-factor 6,12 \
      --threads 4 -j 4
    ```

This trains two models, `t18_f6` and `t18_f12`.

| Option | Meaning |
|---|---|
| `--platform 10x_visium_hd` | Use the [10x Visium HD profile](../../reference/platforms/visium_hd.md): the Space Ranger file layout, the scale from `scalefactors_json.json`, `xy.png`, and images drawn at 2 µm per pixel. |
| `--in-dir` | The input directory. The files are found inside it, at the paths the config gives. |
| `--config` | A JSON file with settings that add to or replace the profile's; here, the paths of the input files (see [Configuration](#configuration)). |
| `--out-dir` | Output directory. Everything the run writes goes under it. |
| `--id` | Sample ID (no spaces). It names `tsv/<id>/`, and with the last part of `--out-dir` the packaged directory: the packaged directory is `cartl/<out-dir name>-<id>/`, shortened to `cartl/<id>/` when the last part of `--out-dir` is the id itself (as here). Default: `rep1`. |
| `--width` | Hexagon width(s) in µm for training the factor models; comma-separated for several. Default: `12`. |
| `--n-factor` | Number(s) of factors; comma-separated for several. One model is trained per width and factor-count combination. Default: `12,24,48`. |
| `--threads` | Threads per job. Default: `4`. |
| `-j` | Number of jobs run at the same time. Default: `1`. Up to `-j` × `--threads` CPU cores are used. |
| `--dry-run` | (optional) Write the Makefile and print every command without running it. |

The starter uses an 18 µm hexagon and 6 and 12 factors, not the profile default (12 µm; 12, 24 and 48 factors). These are the starter's settings, not a recommendation. For your own data start from the profile defaults; see [Choosing `--width` and `--n-factor`](../concepts.md#choosing-width-and-n-factor).

---

## Check Your Run

{%
  include-markdown "../../../includes/includemd_vigenettes_check_run.md"
%}

For this run, the files of step 4 and a few more are:

- `out/visiumhd_hippo/tsv/visiumhd_hippo/xy.png`: the data drawn at 2 µm per pixel, made by the profile at ingest. The tissue shape should be recognizable. A blank, tiny or stretched picture means the positions or the scale were not read correctly.
- `out/visiumhd_hippo/fic/samples/visiumhd_hippo/visiumhd_hippo.t18_f12_pixel.png`: the pixel-decoding image at 2 µm per pixel, the tissue colored by the most likely factor at each position.
- `out/visiumhd_hippo/fic/t18_f12.factor.info.html`: a table of the factors with their top genes. Open it in a web browser.
- `out/visiumhd_hippo/fic/t18_f12.umap.png`: the UMAP of the hexagons, colored by factor.

If a stage failed, see [Troubleshooting](../../faq/troubleshooting.md). To resume after fixing the cause, run the same command again; finished stages are skipped (see [Resume or Restart](../../faq/restart_or_resume.md)).

---

## Outputs

Everything is written under `--out-dir`: `tsv/` (the converted molecules), `fic/` (the factor results), `mk/` (the done flags) and `cartl/` (the packaged directory). [Understanding Your Results](../results.md#where-everything-is) shows the full layout.

The packaged directory is `cartl/visiumhd_hippo/` (not `cartl/visiumhd_hippo-visiumhd_hippo/`) because the last part of `--out-dir` and `--id` are the same.

`cartl/visiumhd_hippo/` holds these layers:

| Layer | Main files | This starter | Full Space Ranger output |
|---|---|---|---|
| Molecules, by gene (2 µm bins) | `genes_all.pmtiles`, `genes_bin*.pmtiles` (one per gene bin) | yes | yes |
| Molecule overview (dark and light basemaps) | `sge-mono-dark.pmtiles`, `sge-mono-light.pmtiles` | yes | yes |
| Factor model, per model (`t18-f6`, `t18-f12`) | `<model>.pmtiles` (hexagons), `<model>-pixel-pixel-raster.pmtiles` (pixel decode), `<model>-umap.pmtiles`, and tables of factor genes and colors | yes | yes |
| Space Ranger 8 µm and 16 µm bins | layers named `spaceranger-sq008`, `spaceranger-sq016` | no | yes, when `binned_outputs/square_008um` and `square_016um` exist |
| Space Ranger cells | layers named `spaceranger` | no | yes, when `segmented_outputs/` exists |
| `cartloader` cells | `cartloader-*` files | no | yes, when `segmented_outputs/filtered_feature_cell_matrix` exists |
| H&E image | `hne` layer | no | yes, when you name the H&E file |

[Understanding Your Results](../results.md) explains what each file is and which to open first.

---

## Viewing

{%
  include-markdown "../../../includes/includemd_vigenettes_output_visiumhd.md"
%}

## Publishing

{%
  include-markdown "../../../includes/includemd_vigenettes_publish.md"
%}


---

## Next Steps

- Run a full Space Ranger `outs/` directory with cells, 8 µm and 16 µm bins and the H&E image: [Visium HD Full Run](../pipelines/visiumhd.md).
- Add or orient an H&E image: [Background Images](../images.md).
- Change the models, the gene filters or the cell analysis: [Customizing a Run](../customize.md).
- Every file the profile reads: [10x Visium HD platform page](../../reference/platforms/visium_hd.md) and [Specifying Inputs](../../reference/run_together_inputs.md).
- Analyze several sections together: [Multiple Samples](../pipelines/run_together_multi.md).
- How these defaults are set: every key of the 10x Visium HD profile, what it does and why, and the same run written as a generic config, in [How Each Platform Is Configured](../../reference/platform_profiles.md#10x_visium_hd).

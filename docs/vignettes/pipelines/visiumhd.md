# Visium HD Full Run with `run_together`

This guide processes a complete, public 10x Visium HD dataset (mouse brain, 3' chemistry) with one [`run_together`](../../reference/run_together.md) command. It uses everything Space Ranger delivers: the 2 µm bins, the 8 µm and 16 µm bins, the segmented cells, and the H&E microscope image.

It is the full-size counterpart of the [Visium HD starter tutorial](../subregion_tutorials/visiumhd.md), which uses a small cropped file and none of the cell or image layers. If terms such as *factor*, *hexagon width* or *profile* are new, read [How the Pipeline Works](../concepts.md) first. The reference for every file used here is [Visium HD: Expected Input](../../reference/platforms/visium_hd.md#expected-input).

!!! info "Before you start"
    - `CartLoader` installed [locally](../../installation.md), or [Docker](../quickstart/run_in_docker.md).
    - For a local run, `jq`, the GDAL command-line tools and R must be on your `PATH`: the H&E step reads the image scale with `jq`, and the Space Ranger imports draw their UMAP plots with R.
    - This is a full tissue section with a multi-gigabyte image. Runtime, memory and disk use have not been measured for it ([Known Gaps](../../faq/known_gaps.md#runtime-memory-and-disk)).

---

## What this run does

Space Ranger is the 10x program that turns a Visium HD sequencing run into count tables. `run_together` takes its output directory and runs these stages in order:

- **`ingest`**: converts the 2 µm bins into one row per bin and gene, with coordinates in µm.
- **`ficture-hex`**: [`FICTURE`](../../faq/ficture.md) groups the data into hexagons, trains one model per number of factors, and runs the pixel decode.
- **`ficture-cells`**: clusters the segmented cells from Space Ranger with the `FICTURE` model (the `cartloader` cell layer).
- **`cartload`**: packages everything into map tiles (PMTiles) and writes `catalog.yaml`.
- **`images`**: adds the H&E image, the 8 µm and 16 µm bins, and Space Ranger's own cell clusters to the package.

Each stage, its output directory and its done flag are in the [stage table](../concepts.md#at-a-glance).

You do not run these stages yourself. `run_together` writes one Makefile and executes it, so a run that stops can be resumed by repeating the same command.

---

## Prepare the input

### Download

The files are on the [10x Genomics dataset page](https://www.10xgenomics.com/datasets/visium-hd-three-prime-mouse-brain-fresh-frozen). Three of them are needed:

| File | What it is | Used for |
|---|---|---|
| `..._binned_outputs.tar.gz` | Count tables at 2, 8 and 16 µm, with bin positions and scale factors | molecules, `FICTURE`, the 8 µm and 16 µm layers |
| `..._segmented_outputs.tar.gz` | Space Ranger's cell segmentation: outlines, a cell-by-gene matrix, clusters | both cell layers |
| `..._tissue_image.btf` | The full-resolution H&E microscope image | the `hne` background layer |

=== "Use `curl`"

    ```bash
    work_dir=/path/to/work/directory        # replace with your work directory
    mkdir -p ${work_dir}/raw && cd ${work_dir}/raw

    url=https://cf.10xgenomics.com/samples/spatial-exp/4.0.1/Visium_HD_3prime_Mouse_Brain
    curl -L -O ${url}/Visium_HD_3prime_Mouse_Brain_binned_outputs.tar.gz
    curl -L -O ${url}/Visium_HD_3prime_Mouse_Brain_segmented_outputs.tar.gz
    curl -L -O ${url}/Visium_HD_3prime_Mouse_Brain_tissue_image.btf
    ```

=== "Use `wget`"

    ```bash
    work_dir=/path/to/work/directory        # replace with your work directory
    mkdir -p ${work_dir}/raw && cd ${work_dir}/raw

    url=https://cf.10xgenomics.com/samples/spatial-exp/4.0.1/Visium_HD_3prime_Mouse_Brain
    wget ${url}/Visium_HD_3prime_Mouse_Brain_binned_outputs.tar.gz
    wget ${url}/Visium_HD_3prime_Mouse_Brain_segmented_outputs.tar.gz
    wget ${url}/Visium_HD_3prime_Mouse_Brain_tissue_image.btf
    ```

??? note "Other files on the dataset page (not used by `run_together`)"
    The same address also serves the files below. `run_together` reads none of them.

    ```
    Visium_HD_3prime_Mouse_Brain_barcode_mappings.parquet
    Visium_HD_3prime_Mouse_Brain_cloupe_008um.cloupe
    Visium_HD_3prime_Mouse_Brain_cloupe_cell.cloupe
    Visium_HD_3prime_Mouse_Brain_feature_slice.h5
    Visium_HD_3prime_Mouse_Brain_metrics_summary.csv
    Visium_HD_3prime_Mouse_Brain_molecule_info.h5
    Visium_HD_3prime_Mouse_Brain_spatial.tar.gz
    Visium_HD_3prime_Mouse_Brain_web_summary.html
    Visium_HD_3prime_Mouse_Brain_image.tif
    ```

    `..._image.tif` is the image taken by the CytAssist instrument. It is **not** the H&E to pass to `run_together`; see [Which image is the H&E?](../../reference/platforms/visium_hd.md#which-image-is-the-he) on the platform page.

### Unpack

`run_together` does not open archives, so unpack the two `.tar.gz` files:

```bash
cd ${work_dir}/raw
tar -xzf Visium_HD_3prime_Mouse_Brain_binned_outputs.tar.gz      # creates binned_outputs/
tar -xzf Visium_HD_3prime_Mouse_Brain_segmented_outputs.tar.gz   # creates segmented_outputs/
```

### What the directory looks like now

`${work_dir}/raw` now has the layout of a Space Ranger `outs/` directory. This is what `--platform 10x_visium_hd` expects, so you do not list the files yourself.

```
${work_dir}/raw/
├── binned_outputs/
│   ├── square_002um/            # 2 µm bins: the data FICTURE analyses
│   ├── square_008um/            # 8 µm bins with Space Ranger clusters
│   └── square_016um/            # 16 µm bins with Space Ranger clusters
├── segmented_outputs/           # Space Ranger cell segmentation
└── Visium_HD_3prime_Mouse_Brain_tissue_image.btf   # the H&E, named in the sample sheet below
```

The complete tree of a Space Ranger `outs/` directory, with the files that are read, the files that are ignored, and the columns and sample rows of each file, is on the platform page: [Standard layout](../../reference/platforms/visium_hd.md#standard-layout) and [File contents](../../reference/platforms/visium_hd.md#file-contents).

---

## Name the sample and the H&E

`run_together` finds the count tables and the segmentation by itself. The H&E image is the exception: it is not inside the Space Ranger directory layout, and there is no command-line flag for it. It is named in the `hne` column of a **sample sheet**, a tab-separated table with one row per sample. For one sample, the sheet has one row.

```bash
DATA_ID="visiumhd-3prime-mouse-brain"    # a name for this dataset; change it for your own data
```

=== "Locally"

    ```bash
    cd ${work_dir}
    printf 'id\tin_dir\thne\n%s\t%s\t%s\n' \
        "${DATA_ID}" \
        "${work_dir}/raw" \
        "${work_dir}/raw/Visium_HD_3prime_Mouse_Brain_tissue_image.btf" > sample.tsv
    ```

=== "Via Docker"

    Inside the container the work directory is mounted as `/data`, so the sheet must use `/data` paths.

    ```bash
    cd ${work_dir}
    printf 'id\tin_dir\thne\n%s\t%s\t%s\n' \
        "${DATA_ID}" \
        "/data/raw" \
        "/data/raw/Visium_HD_3prime_Mouse_Brain_tissue_image.btf" > sample.tsv
    ```

The sheet is plain text with a header line. Columns are separated by a tab, which is why it is written with `printf` here; a text editor that turns tabs into spaces will break it.

| Column | Meaning |
|---|---|
| `id` | The sample name. It names the sample's folders under `tsv/`, `fic/samples/` and `cartl/`. |
| `in_dir` | The Space Ranger directory, the one that contains `binned_outputs/`. |
| `hne` | The full-resolution H&E image. Give an absolute path; it is not looked up inside `in_dir`. |

---

## Run the pipeline

=== "Locally"

    ```bash
    cartloader run_together \
        --platform 10x_visium_hd \
        --samples ${work_dir}/sample.tsv \
        --out-dir ${work_dir}/output/${DATA_ID} \
        --jitter-xy 0.8 \
        -j 8 --threads 8
    ```

=== "Via Docker"

    ```bash
    docker run --rm \
        -v ${work_dir}:/data \
        hyunminkang/cartloader:latest \
        run_together \
        --platform 10x_visium_hd \
        --samples /data/sample.tsv \
        --out-dir /data/output/${DATA_ID} \
        --jitter-xy 0.8 \
        -j 8 --threads 8
    ```

    !!! warning "Check that the image has `jq`"
        The H&E step calls `jq` to read the image scale. The repository `Dockerfile` installs it, but whether the published image was built with it is not known ([Known Gaps](../../faq/known_gaps.md#images)). Without `jq` the run stops in the `images` stage, after the analysis and packaging have finished. Check first: `docker run --rm --entrypoint which hyunminkang/cartloader:latest jq` prints a path when `jq` is there.

| Option | Meaning |
|---|---|
| `--platform 10x_visium_hd` | Use the [Visium HD profile](../../reference/platforms/visium_hd.md): the built-in list of where each Space Ranger file is and which defaults apply. |
| `--samples` | The one-row sample sheet written above. It replaces `--in-dir` and `--id`, and is the only way to name the H&E. |
| `--out-dir` | Where everything is written. |
| `--width`, `--n-factor` | Not given, so the profile defaults apply: 12 µm hexagons and three models with 12, 24 and 48 factors ([why](../concepts.md#choosing-width-and-n-factor)). |
| `--jitter-xy 0.8` | Spread the molecules of each 2 µm bin over the bin (see below). Off unless you ask for it; recommended on Visium HD. |
| `-j 8` | Run up to 8 steps at the same time. Each pixel decode job aims at 64 GB of memory, so on a machine with less than `-j` × 64 GB lower `-j` or add `--max-ram-gb` (see [How to speed up runs](../../faq/speed_up_runs.md)). |
| `--threads 8` | Let each step use up to 8 processor threads. |

**Why `--jitter-xy`.** In Visium HD every molecule of a 2 µm bin is recorded at the same point, so the molecules form a regular grid of stacked points. `--jitter-xy 0.8` spreads them over the bin. The option's own help recommends it for Visium HD 2 µm bins; it is off by default. See [Jitter for the bin grid](../../reference/platforms/visium_hd.md#jitter-for-the-bin-grid).

**No scale option is needed.** Space Ranger stores positions in pixels of the full-resolution image. The profile reads the size of one pixel (`microns_per_pixel`) from `binned_outputs/square_002um/spatial/scalefactors_json.json` and converts to µm with it. `--units-per-um` has no effect on this platform.

!!! tip "Preview before running"
    Add `--dry-run` to print every command without running anything. For this guide's command the preview lists, in order: `sge_convert`, `run_ficture2_multi`, `run_ficture2_multi_cells`, `run_cartload2`, `image_png2pmtiles` (the H&E), `import_visiumhd_square` twice (8 µm and 16 µm) and `import_visiumhd_cell`. If one of the last four is missing, the preview prints a `NOTE:` line saying which input directory was not found.

---

## Check your run

{%
  include-markdown "../../../includes/includemd_vigenettes_check_run.md"
%}

Two more checks apply to this run:

- `mk/` should also contain `images.<id>.done`. The H&E, the 8 µm and 16 µm layers and the `spaceranger` cells are added in the `images` stage, which runs after packaging, so `cartload.<id>.done` alone does not mean they are there.
- `tsv/<id>/xy.png`, a drawing of all molecules, should show the outline of the tissue section, not an empty or evenly filled square.

---

## What you get

Everything is under `${work_dir}/output/visiumhd-3prime-mouse-brain/`: `tsv/`, `fic/`, `mk/` and the packaged directory `cartl/visiumhd-3prime-mouse-brain/` ([full layout](../results.md#where-everything-is)). The packaged directory is `cartl/<catalog id>/`; the catalog id is `<out-dir name>-<id>`, shortened to `<id>` when the two are the same, as here.

Its `catalog.yaml` lists these layers:

| Layer | Name in the catalog | Where it comes from |
|---|---|---|
| Molecules | `genes_all.pmtiles` and the `genes_bin*.pmtiles` files | the 2 µm bins |
| Molecule density background | `sge-mono-dark.pmtiles`, `sge-mono-light.pmtiles` | the 2 µm bins |
| `FICTURE` factors, one set per model | `t12-f12`, `t12-f24`, `t12-f48` (hexagon map, pixel map, UMAP) | `ficture-hex` stage |
| Cells clustered by `CartLoader` | `cartloader` | `segmented_outputs/` cell-by-gene matrix, compared with the 48-factor model |
| Cells as clustered by Space Ranger | `spaceranger` (cell points, cell outlines, UMAP) | `segmented_outputs/` |
| 8 µm bins with Space Ranger clusters | `spaceranger-sq008` | `binned_outputs/square_008um/` |
| 16 µm bins with Space Ranger clusters | `spaceranger-sq016` | `binned_outputs/square_016um/` |
| H&E image | `hne` (`hne.pmtiles`) | the file in the `hne` column |

A model name such as `t12-f24` means: trained on 12 µm hexagons, with 24 factors. The same model is written `t12_f24`, with an underscore, in the files under `fic/`. When several models are trained, the `cartloader` cell layer uses the one with the most factors.

[Understanding Your Results](../results.md) explains each file and how to read a factor table.

### Reference result

<div class="grid cards generic" markdown>

-   ![Visium HD mouse brain result](../../images/pipeline_vignettes/visiumhd_3prime_mouse_brain.t18_f24_p18_a6.png)

    ---

    #### View/Explore

    A published result for this dataset. It was produced with **earlier settings** (18 µm hexagons, 24 factors, no jitter, and an older naming scheme), so its layers and model names differ from what the command above produces.

    [Explore in CartoScope](https://v3o-main.carto-scope.org/dataset?uri=s3%2Fcartostore%2Fdata%2Fbatch%3D2026_02%2Fcartloader-pipeline-example-collection%2Fvisiumhd_3prime_mouse_brain){ .md-button .md-button--primary .button-tight-small }

</div>

---

## If a layer is missing or the run stops

| What you see | Why | What to do |
|---|---|---|
| The preview prints `NOTE: no segmented_outputs under in_dir` or `NOTE: no binned_outputs/square_008um under in_dir` | The directory is absent, for example because the archive was not unpacked. That layer is left out; the run continues. | Unpack the archive and repeat the command. |
| The preview prints `NOTE: binned_outputs/square_008um is incomplete (missing ...), so the 8 um square-bin layer (spaceranger-sq008) is not imported for sample(s) ...` | A `square_0XXum/` directory exists but lacks some of its files (the message lists them). That layer is left out; the run continues. | Supply the missing files and repeat the command. |
| The `images` stage stops with `File not found: ... (--csv-clust)` or `(--csv-umap)` | `segmented_outputs/` exists but lacks its `analysis/` files. An incomplete `segmented_outputs/` stops the run; it is not skipped. | Supply the missing files, or turn that import off (see the [platform page](../../reference/platforms/visium_hd.md#turning-an-import-off)). |
| Planning stops with `ERROR: sample <id>: H&E image not found: <path> (the sample's 'hne' column/key).` | The `hne` path in the sheet does not exist; with Docker, often a path on your computer instead of the `/data` path. | Correct the path in the sheet. |
| The `images` stage stops with `unsupported extension '.btf'` | The installed CartLoader (or Docker image) is older than the one these pages describe, which accepts `.btf`. | Update it ([Errors after updating CartLoader](../../faq/troubleshooting.md#after-update)), or give the image a `.tif` name with a link (`ln -s <name>.btf <name>.tif`) and put that name in the sheet. |
| The H&E is far too large or too small next to the tissue | The image is not the full-resolution microscope image. | See [Which image is the H&E?](../../reference/platforms/visium_hd.md#which-image-is-the-he). |

After fixing the cause, run the same command again. Finished stages are skipped. More cases are on the [Troubleshooting](../../faq/troubleshooting.md) page.

---

## Share the result

{%
  include-markdown "../../../includes/includemd_vigenettes_publish.md"
%}

---

## Next steps

- Every path the profile reads, what is optional, and several samples in one run: the [Visium HD platform page](../../reference/platforms/visium_hd.md).
- Rotating or flipping the H&E, and other image types: [Background Images](../images.md).
- Changing models, filters or cell analyses after the first run: [Customizing a Run](../customize.md).
- Several sections under one joint model: [Multiple Samples](./run_together_multi.md).

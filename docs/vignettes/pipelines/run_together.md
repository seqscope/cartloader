# Single Sample with `run_together`

This guide takes one full-size 10x Xenium section from download to a packaged, published result with a single `run_together` command. It uses a public human lung cancer dataset, which is larger than the [quick start](../quickstart/intro.md) examples and closer to what you will run on your own data.

It is the third of the Xenium pages: the [quick start](../quickstart/intro.md) runs a small kidney section to show every stage working, the [starter tutorial](../subregion_tutorials/xenium.md) teaches the command on one cropped file, and the [Xenium platform page](../../reference/platforms/xenium.md#expected-input) is the reference for the files, columns and units. The steps are the same on other platforms; only `--platform` and the input folder change.

You will:

1. download the Xenium output and see what is in it;
2. run the whole pipeline with one command, locally or with Docker;
3. learn what each stage of the run does and where it writes;
4. check the results;
5. upload them.

`run_together` writes one Makefile for the whole pipeline and runs it. A Makefile is a list of steps and the files each step needs, so a run that stops can be restarted and picks up where it left off, and independent steps can run in parallel. If terms such as *factor*, *hexagon width* or *profile* are new to you, read [How the Pipeline Works](../concepts.md) first; each term is also explained briefly below where it is first used.

---
## Before You Start

You need one of:

- **A local installation** of `CartLoader` with its tools built (see the [Installation Guide](../../installation.md)). Activate the environment you installed it into in every new terminal, for example `conda activate cart_env` or `source .venv/bin/activate`.
- **Docker** and the image `hyunminkang/cartloader` (see [Quick Start with Docker](../quickstart/run_in_docker.md)). Nothing else is installed.

Disk space: the download is about 8.0 GB and unzips to about another 8.0 GB (you can delete the zip afterwards). The pipeline's outputs come on top of that.

Plan for a multi-core workstation or server rather than a laptop. Running time, peak memory and output size have not been measured for this dataset ([Known Gaps](../../faq/known_gaps.md#runtime-memory-and-disk)).

---
## Step 1: Download the Data

The dataset is the 10x Genomics [FFPE Human Lung Cancer with Xenium Multimodal Cell Segmentation](https://www.10xgenomics.com/datasets/preview-data-ffpe-human-lung-cancer-with-xenium-multimodal-cell-segmentation-1-standard) preview data: one section of a formalin-fixed, paraffin-embedded (FFPE) lung tumour, measured with a 377-gene panel. Its output was produced by Xenium Onboard Analysis 2.0, the software on the instrument, which writes the same layout as Xenium Ranger.

=== "Use `curl`"

    `curl` is preinstalled on macOS, which does not ship `wget`.

    ```bash
    work_dir=/path/to/work/directory      # replace with a directory with enough free space
    mkdir -p ${work_dir}/raw
    cd ${work_dir}/raw

    curl -L -O https://cf.10xgenomics.com/samples/xenium/2.0.0/Xenium_V1_humanLung_Cancer_FFPE/Xenium_V1_humanLung_Cancer_FFPE_outs.zip
    unzip Xenium_V1_humanLung_Cancer_FFPE_outs.zip

    # The Xenium Ranger clusters are inside an archive: unpack it so the
    # "xeniumranger" cell layer can be built (see Step 2).
    tar -xzf analysis.tar.gz
    ```

=== "Use `wget`"

    ```bash
    work_dir=/path/to/work/directory      # replace with a directory with enough free space
    mkdir -p ${work_dir}/raw
    cd ${work_dir}/raw

    wget https://cf.10xgenomics.com/samples/xenium/2.0.0/Xenium_V1_humanLung_Cancer_FFPE/Xenium_V1_humanLung_Cancer_FFPE_outs.zip
    unzip Xenium_V1_humanLung_Cancer_FFPE_outs.zip

    # The Xenium Ranger clusters are inside an archive: unpack it so the
    # "xeniumranger" cell layer can be built (see Step 2).
    tar -xzf analysis.tar.gz
    ```

`${work_dir}/raw` is now the Xenium output directory. You pass this one directory to `run_together`; you do not list the files inside it.

!!! tip "Supplemental files on the dataset page"
    The 10x dataset page also offers a post-Xenium H&E image (`..._he_image.ome.tif`) with its alignment file (`..._he_imagealignment.csv`) and a pathology annotation (`..._annotation.geojson`). The run in this guide does not use them. To add an H&E image as a background layer, see [Background Images](../images.md).

---
## Step 2: What Is in the Folder

`run_together` knows the standard Xenium layout through its **platform profile**: a built-in description of a platform's file names, column names and default settings, chosen with `--platform 10x_xenium`. You give it the folder; it finds these files inside and ignores everything else:

- `transcripts.csv.gz` (or `transcripts.parquet`): every molecule with its gene and x/y position. Without it the run stops.
- `cells.csv.gz` and `cell_boundaries.csv.gz`: cell centroids and outlines, for the cell layers.
- `analysis/clustering/gene_expression_graphclust/clusters.csv`: the Xenium Ranger cell clusters, shown as the `xeniumranger` layer. It exists only after `tar -xzf analysis.tar.gz`.
- `morphology_focus/morphology_focus_000{0,1,2,3}.ome.tif`: four background images (`dapi`, `boundary`, `rna`, `protein`).

Coordinates in Xenium files are already in micrometres (µm), so no unit conversion is needed.

The platform page is the reference for all of this: [10x Xenium: Expected Input](../../reference/platforms/xenium.md#expected-input) has the columns and sample rows of each file, what happens when one is missing, and what to do when your files are named or laid out differently (for example a GEO download). The four stains are listed under [Morphology images](../../reference/platforms/xenium.md#morphology-images).

??? note "Full directory listing after unzipping (click to expand)"

    Files that `run_together` reads are marked with `<-`.

    ```
    ${work_dir}/raw/
    ├── analysis.tar.gz                  # Xenium Ranger secondary analysis (unpack it)
    ├── analysis/                        # created by tar -xzf analysis.tar.gz
    │   ├── clustering/
    │   │   ├── gene_expression_graphclust/clusters.csv     <- xeniumranger cell clusters
    │   │   └── gene_expression_kmeans_{2..10}_clusters/clusters.csv
    │   ├── diffexp/                     # cluster marker genes (not used; recomputed by the pipeline)
    │   ├── pca/
    │   ├── tsne/
    │   └── umap/
    ├── analysis.zarr.zip
    ├── analysis_summary.html            # 10x's QC report: open it in a browser
    ├── aux_outputs.tar.gz
    ├── cell_boundaries.csv.gz                              <- cell outlines
    ├── cell_boundaries.parquet
    ├── cell_feature_matrix.h5
    ├── cell_feature_matrix.tar.gz
    ├── cell_feature_matrix.zarr.zip
    ├── cells.csv.gz                                        <- cell centroids
    ├── cells.parquet
    ├── cells.zarr.zip
    ├── experiment.xenium
    ├── gene_panel.json
    ├── metrics_summary.csv
    ├── morphology.ome.tif               # 3D DAPI z-stack (not used when morphology_focus/ exists)
    ├── morphology_focus/
    │   ├── morphology_focus_0000.ome.tif                   <- dapi
    │   ├── morphology_focus_0001.ome.tif                   <- boundary
    │   ├── morphology_focus_0002.ome.tif                   <- rna
    │   └── morphology_focus_0003.ome.tif                   <- protein
    ├── nucleus_boundaries.csv.gz
    ├── nucleus_boundaries.parquet
    ├── transcripts.csv.gz                                  <- molecules
    ├── transcripts.parquet
    └── transcripts.zarr.zip
    ```

---
## Step 3: Run the Pipeline

Set a few variables, then run one command.

```bash
DATA_ID="xenium-v1-humanlung-cancer-ffpe"   # a name for this dataset; names the output folder and the packaged result
n_jobs=4                                    # commands run at the same time (-j)
n_threads=4                                 # threads per command (--threads)
```

=== "Locally"

    ```bash
    cartloader run_together \
        --platform 10x_xenium \
        --in-dir  ${work_dir}/raw \
        --out-dir ${work_dir}/output/${DATA_ID} \
        --id ${DATA_ID} \
        -j ${n_jobs} --threads ${n_threads}
    ```

    `run_together` finds its tools in the `submodules/` directory of your checkout, so no tool paths are needed.

=== "Via Docker"

    ```bash
    docker run --rm \
        -v ${work_dir}:/data \
        hyunminkang/cartloader:latest \
        run_together \
        --platform 10x_xenium \
        --in-dir  /data/raw \
        --out-dir /data/output/${DATA_ID} \
        --id ${DATA_ID} \
        -j ${n_jobs} --threads ${n_threads}
    ```

    `-v ${work_dir}:/data` makes your work directory visible inside the container as `/data`, so every path in the command is a container path (`/data/raw` is `${work_dir}/raw`). The outputs land in `${work_dir}/output/` on your machine. On Linux they are owned by root; see [Quick Start with Docker](../quickstart/run_in_docker.md).

### Options Used

| Option | Value here | What it does |
|---|---|---|
| `--platform` | `10x_xenium` | Selects the Xenium [platform profile](../../reference/supported_platforms.md): which files to read, their columns, and the default settings (two cell analyses, four morphology images, packaging settings). |
| `--in-dir` | `${work_dir}/raw` | The Xenium output directory. Files are found inside it by their standard names (Step 2). |
| `--out-dir` | `${work_dir}/output/${DATA_ID}` | Where everything is written. Created if missing. |
| `--id` | `${DATA_ID}` | The sample ID. It names the per-sample files and, with `--out-dir`, the packaged result (see [Output](#output)). Default: `rep1`. |
| `--width` | not given: `12` | The hexagon width in µm. Molecules are first counted in hexagonal bins of this width, and the factor model is trained on those counts. Comma-separate several widths to train one model per width. |
| `--n-factor` | not given: `12,24,48` | The number of factors, that is, the gene-expression programs the model learns. One model is trained per value, so this run trains three: `t12_f12`, `t12_f24` and `t12_f48`. |
| `-j` | `4` | How many commands run at the same time (default `1`). It is passed to `make` and to each stage, which runs up to that many of its own steps in parallel. |
| `--threads` | `4` | How many threads each command uses (default `4`). |

!!! info "`-j` versus `--threads`"
    `--threads` makes one command faster; `-j` runs several commands at once. The CPU cores in use can reach about `-j` × `--threads`, so keep that product near the number of cores you have; for example, `-j 4 --threads 4` on a 16-core machine. Each parallel job also needs its own memory: the pixel decode targets up to 64 GB per job by default, and with `-j N` up to N such jobs may run at once. Lower the target with `--max-ram-gb` (a best-effort target, not a hard limit). See [How can I speed up runs?](../../faq/speed_up_runs.md).

!!! note "Width and number of factors"
    This guide keeps the profile defaults, as recommended for a first run: 12 µm hexagons and three models with 12, 24 and 48 factors. Compare the three models afterwards and change a setting only when you see a reason to; see [Choosing `--width` and `--n-factor`](../concepts.md#choosing-width-and-n-factor).

Other options you may want on this dataset (every option is in the [`run_together` reference](../../reference/run_together.md)):

| Option | What it does |
|---|---|
| `--dry-run` | Write the Makefile and print every command without running anything. Inspect `${work_dir}/output/${DATA_ID}/run_together.mk` and `run_together.resolved.json` (all settings after the profile, config and flags are combined). |
| `--restart` | Ignore finished steps and rebuild everything. |
| `--only STAGES` / `--skip STAGES` | Run only, or skip, some stages (names in the table below), for example `--skip images`. |
| `--bin-count N` | Number of gene bins for the molecule layers (profile default `500`). This panel has 377 genes, so with 500 bins each gene gets its own file; `--bin-count 50` writes 50 files of about 7 to 8 genes each. |
| `--max-ram-gb N` | Best-effort memory target (GB) per pixel decode job (default 64). |
| `--config FILE` | A JSON file for settings that have no flag (see [Customizing a Run](../customize.md)). |

!!! tip "Preview before running"
    Add `--dry-run` to the command above to see every command the run would execute, in order, before committing hours of compute.

---
## What Each Stage Does

The run has the stages below, in this order. Each stage marks itself finished by writing a **done flag** in `mk/`; a rerun skips every stage whose done flag exists. The stage names are the ones `--only` and `--skip` take. The [stage table](../concepts.md#at-a-glance) lists the command, output directory and done flag of each, and [How the Pipeline Works](../concepts.md#stages) explains each step in depth.

- **`ingest`**: converts `transcripts.csv.gz` into the pipeline's molecule table (x, y, gene, count, plus the Xenium extra columns), drops control probes, and draws `xy.png`, a picture of all molecules.
- **`ficture-hex`**: runs [FICTURE](../../faq/ficture.md). It counts molecules in hexagons, trains one factor model per width and factor count (here `t12_f12`, `t12_f24`, `t12_f48`), assigns factors to every molecule (the pixel decode) and draws UMAP plots.
- **`ficture-cells`**: two cell analyses on the model with the most factors (`t12_f48`). `cartloader` groups the segmented cells into clusters of its own; `xeniumranger` uses the clusters from `clusters.csv`.
- **`cartload`**: packages molecules, factors and cells as PMTiles (map tiles a web browser can read directly) and writes `catalog.yaml`, the index CartoScope opens.
- **`images`**: converts each morphology image to a coloured PMTiles layer and adds it to `catalog.yaml`.
- **`anno`** and **`upload`**: only when you ask for them ([Publish](#publish)).

---
## Inspect the Results

{%
  include-markdown "../../../includes/includemd_vigenettes_check_run.md"
%}

For this run, `<out-dir>` is `${work_dir}/output/${DATA_ID}`, the sample ID is `${DATA_ID}`, and the models are `t12_f12`, `t12_f24` and `t12_f48`. The files to open first (shown for `t12_f24`; the other models have the same files):

| File | What to look for |
|---|---|
| `tsv/${DATA_ID}/xy.png` | Every molecule as a dot. The outline should be the tissue section; a blank or oddly cropped picture means the input was not read correctly. |
| `fic/t12_f24.factor.info.html` | One row per factor with its top genes. Open it in a browser and check that factors look like recognizable cell types or programs. |
| `fic/samples/${DATA_ID}/${DATA_ID}.t12_f24_pixel.png` | The section coloured by factor at the molecule level. The picture in [The Result](#the-result) shows the same kind of map from an earlier run. |
| `fic/t12_f24.umap.png` | UMAP of the hexagons, coloured by factor. |
| `fic/samples/${DATA_ID}/${DATA_ID}.cartloader.umap.png`, `...xeniumranger.umap.png` | UMAP of the cells for each cell analysis. |

[Understanding Your Results](../results.md) describes every output file and how to read a factor table.

### Output

Everything is under `${work_dir}/output/${DATA_ID}/`: `tsv/` (the converted molecules), `fic/` (the factor models and cell analyses), `mk/` (the done flags) and `cartl/${DATA_ID}/` (the packaged directory). [Understanding Your Results](../results.md#where-everything-is) shows the full layout.

The packaged directory is `cartl/<catalog id>/`, where the catalog id is `<out-dir name>-<id>`, shortened to `<id>` when the two are the same, as in the command above. Without `--id` the sample ID is `rep1`, so the directory would be `cartl/xenium-v1-humanlung-cancer-ffpe-rep1/`.

`catalog.yaml` together with the PMTiles it lists is the complete result: copy the whole `cartl/${DATA_ID}/` directory to share it.

---
## The Result

<div class="grid cards generic" markdown>

-   ![Pixel-level factor map of the Xenium human lung cancer section](../../images/pipeline_vignettes/xenium_human_lung_cancer_v1.2.t18_f24_p18_a6.png)

    ---

    #### View/Explore

    A reference result for this dataset, viewable in CartoScope. It was **produced with an earlier version of the pipeline and earlier settings** (18 µm hexagons, 24 factors; the model is named `t18_f24_p18_a6` in the picture), so its layers and model names differ from what the command above produces.

    [Explore in CartoScope](https://v3o-main.carto-scope.org/dataset?uri=s3%2Fcartostore%2Fdata%2Fbatch%3D2026_02%2Fcartloader-pipeline-example-collection%2Fxenium_human_lung_cancer){ .md-button .md-button--primary .button-tight-small }

</div>

The picture shows each molecule coloured by its factor. Each colour is one of the 24 gene-expression programs that model found.

---
## Resume and Rerun

- **Resume after a failure:** run the same command again. Finished stages are skipped because their done flags exist. To find out why a run failed, see [Troubleshooting](../../faq/troubleshooting.md).
- **Run part of the pipeline:** `--only ingest,ficture-hex` or `--skip images`. Stages left out are assumed to be already done.
- **Force a clean rebuild:** `--restart`.
- **Change a setting after a finished run:** finished stages are not rerun just because an option changed. See [How a finished run reacts to a change](../customize.md#finished-run).

---
## Publish

{%
  include-markdown "../../../includes/includemd_vigenettes_publish.md"
%}

For this run, with `--s3-prefix s3://your-bucket/cartloader --collection lung-examples`, the result lands in `s3://your-bucket/cartloader/batch=<YYYY_MM>/lung-examples/xenium-v1-humanlung-cancer-ffpe/`, where `<YYYY_MM>` is the current year and month.

---
## Next Steps

- Understand every output file: [Understanding Your Results](../results.md).
- Add an H&E or another image: [Background Images](../images.md).
- Process several sections under **one joint FICTURE model**: [Multiple Samples with run_together](./run_together_multi.md).
- Change settings that have no flag, or reuse the models of an earlier run instead of training new ones (`--project-models`): [Customizing a Run](../customize.md).
- Every option and configuration key: [`run_together` reference](../../reference/run_together.md).
- The exact inputs each platform expects: the Expected Input section of each [platform page](../../reference/supported_platforms.md).

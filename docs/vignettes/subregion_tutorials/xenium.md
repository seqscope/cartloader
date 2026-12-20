# 10x Xenium Starter Tutorial

This tutorial runs the whole CartLoader pipeline on a **small cropped Xenium file** with a single [`run_together`](../../reference/run_together.md) command. The file is a crop of the adult mouse hippocampus, packed as one transcript table, so the run is short and needs no other input.

A real Xenium run starts from the output directory that Xenium Onboard Analysis or Xenium Ranger wrote, not from one file. Each Xenium page on this site covers a different step:

| Page | What it runs | Use it to |
|---|---|---|
| Quick start ([Docker](../quickstart/run_in_docker.md), [local](../quickstart/run_locally.md)), Example 2 | A public human kidney section, as a full Xenium output directory (`--in-dir`) | See every stage work, with cells and the DAPI image, in minutes |
| This starter tutorial | One cropped transcript file (`--raw-transcript`) | Learn the command and its options on the smallest input |
| [Single Sample guide](../pipelines/run_together.md) | A full-size human lung cancer section | Follow a real run from download to results and publishing |
| [10x Xenium platform page](../../reference/platforms/xenium.md) | Nothing: it is the file reference | Look up [which files, columns and units are expected](../../reference/platforms/xenium.md#expected-input), and what to do when your data differs |

Both the starter and a full directory use the [10x Xenium profile](../../reference/platforms/xenium.md), the built-in settings that `--platform 10x_xenium` selects.

---

## What This Run Does

One `run_together` command runs these stages in order and skips, on a rerun, the ones that already finished. Each stage is explained in [How the Pipeline Works](../concepts.md#at-a-glance).

- **`ingest`**: converts the raw transcripts to CartLoader's standard molecule table (X and Y in µm, gene, count), drops control probes, and draws `xy.png`, a picture of the molecules.
- **`ficture-hex`**: finds spatial factors with FICTURE. It trains one model per hexagon width and factor count (here `t12_f6` and `t12_f12`), decodes every molecule with each model, and draws a UMAP.
- **`cartload`**: packages the molecules and the results as PMTiles files with a `catalog.yaml`, the form CartoScope reads.
- **`upload`**: only when you ask for it with `--s3-upload` (see [Publishing](#publishing) below).

The starter file has no cell files and no images, so the `ficture-cells` and `images` stages do not run. With a full Xenium output directory they do: two cell analyses (`cartloader` and `xeniumranger`) and the morphology image layers. The quick start's Example 2 shows that.

{%
  include-markdown "../../../includes/includemd_vigenettes_run_together_defaults.md"
%}

---

## Inputs

### Download

Install CartLoader (see [Installation](../../installation.md)) and activate its Python environment, or use the [Docker image](../quickstart/run_in_docker.md) `hyunminkang/cartloader`. Then download the starter data, hosted on Zenodo ([10.5281/zenodo.17953582](https://doi.org/10.5281/zenodo.17953582)), into a work directory. Every command on this page runs from it.

=== "curl"

    ```bash
    work_dir=/path/to/work/directory        # replace with your work directory
    mkdir -p ${work_dir} && cd ${work_dir}
    curl -L -O https://zenodo.org/records/17953582/files/xenium_starter.raw.tar.gz
    tar --strip-components=1 -zxvf xenium_starter.raw.tar.gz   # extracts input.tsv.gz
    ```

=== "wget"

    ```bash
    work_dir=/path/to/work/directory        # replace with your work directory
    mkdir -p ${work_dir} && cd ${work_dir}
    wget https://zenodo.org/records/17953582/files/xenium_starter.raw.tar.gz
    tar --strip-components=1 -zxvf xenium_starter.raw.tar.gz   # extracts input.tsv.gz
    ```

### Input Format {#input-format}

{%
  include-markdown "../../../includes/includemd_vigenettes_inputformat_xenium.md"
%}

Ingest uses these columns of the file:

- `x_location` and `y_location` as the coordinates, and `feature_name` as the gene. Each row is one molecule, so it counts as 1.
- `qv`, to drop low-quality molecules: only rows with a quality value of 20 or more are kept (the Xenium default of `sge_convert`).
- `cell_id`, `z_location` and `overlaps_nucleus`, which are carried through to the molecule table as extra columns.

`transcript_id` is not used.

!!! question "How to define the scaling factor for Xenium"
    `run_together` needs to know how many coordinate units make one micrometer (`--units-per-um`). Xenium writes its coordinates in µm, so the value is 1, which is the default; this tutorial does not set it.

    Do not assume 1 for every dataset. Check the coordinate unit of your own data, and if it is in pixels or another unit, set `--units-per-um` to the right value (see [How to define units per µm](../../faq/define_units_per_um.md)).

---

## Configuration {#configuration}

The profile carries four extra transcript columns through ingest: `cell_id`, `z_location`, `overlaps_nucleus` and `nucleus_distance`. This starter file predates the last one. Write a small config file that lists only the three extra columns the file has. Run this before the command below, in the work directory:

```bash
cat > xenium_starter.json <<'EOF'
{ "ingest": { "csv_colnames_others": ["cell_id", "z_location", "overlaps_nucleus"] } }
EOF
```

The key `ingest.csv_colnames_others` replaces the profile's list of extra columns. The same file works for any older Xenium output without `nucleus_distance`; on such data, ingest otherwise stops with an error like `Missing input column(s) (nucleus_distance) in the header of the input file` (see [Older outputs without `nucleus_distance`](../../reference/platforms/xenium.md#older-outputs-without-nucleus_distance)).

---

## Command {#command}

=== "Locally"

    ```bash
    cartloader run_together \
      --platform 10x_xenium \
      --raw-transcript ./input.tsv.gz \
      --config xenium_starter.json \
      --out-dir ./out/xenium_hippo \
      --id xenium_hippo \
      --width 12 \
      --n-factor 6,12 \
      --threads 4 -j 4
    ```

=== "Docker"

    ```bash
    docker run --rm -v ${work_dir}:/data hyunminkang/cartloader:latest \
      run_together \
      --platform 10x_xenium \
      --raw-transcript /data/input.tsv.gz \
      --config /data/xenium_starter.json \
      --out-dir /data/out/xenium_hippo \
      --id xenium_hippo \
      --width 12 \
      --n-factor 6,12 \
      --threads 4 -j 4
    ```

This trains two models, `t12_f6` and `t12_f12`.

| Option | Meaning |
|---|---|
| `--platform 10x_xenium` | Use the [10x Xenium profile](../../reference/platforms/xenium.md): Xenium column names, the extra columns, `xy.png`, and, for a full directory, the cell analyses and the image layers. |
| `--raw-transcript` | One raw transcript file, named directly, for data that is not in a Xenium output directory. It is converted at ingest like the `transcripts.csv.gz` of a full directory. For a full directory, give `--in-dir` instead. |
| `--config` | A JSON file with settings that add to or replace the profile's; here, the list of extra columns (see [Configuration](#configuration)). |
| `--out-dir` | Output directory. Everything the run writes goes under it. |
| `--id` | Sample ID (no spaces). It names `tsv/<id>/` and, with the name of `--out-dir`, the packaged directory under `cartl/`. Default: `rep1`. |
| `--width` | Hexagon width(s) in µm for training the factor models; comma-separated for several. Default: `12`. |
| `--n-factor` | Number(s) of factors; comma-separated for several. One model is trained per width and factor-count combination. Default: `12,24,48`. |
| `--threads` | Threads per job. Default: `4`. |
| `-j` | Number of jobs run at the same time. Default: `1`. Up to `-j` × `--threads` CPU cores are used. |
| `--dry-run` | (optional) Write the Makefile and print every command without running it. Useful to check what will run. |

The starter uses `--n-factor 6,12`, fewer factors than the profile default (`12,24,48`). These are the starter's settings, not a recommendation. For your own data start from the profile defaults; see [Choosing `--width` and `--n-factor`](../concepts.md#choosing-width-and-n-factor).

---

## Check Your Run

{%
  include-markdown "../../../includes/includemd_vigenettes_check_run.md"
%}

For this run, the files of step 4 and a few more are:

- `out/xenium_hippo/tsv/xenium_hippo/xy.png`: the molecules drawn at 1 µm per pixel, made by the profile at ingest. The tissue outline should be recognizable. A blank, tiny or stretched picture means the coordinates or the units are wrong.
- `out/xenium_hippo/fic/samples/xenium_hippo/xenium_hippo.t12_f12_pixel.png`: the pixel decode image: the tissue colored by the most likely factor at each position.
- `out/xenium_hippo/fic/t12_f12.factor.info.html`: a table of the factors with their top genes. Open it in a web browser.
- `out/xenium_hippo/fic/t12_f12.umap.png`: the UMAP of the hexagons, colored by factor.

If a stage failed, see [Troubleshooting](../../faq/troubleshooting.md). To resume after fixing the cause, run the same command again; finished stages are skipped (see [Resume or Restart](../../faq/restart_or_resume.md)).

---

## Outputs

Everything is written under `--out-dir`: `tsv/` (the converted molecules), `fic/` (the factor results), `mk/` (the done flags) and `cartl/` (the packaged directory). [Understanding Your Results](../results.md#where-everything-is) shows the full layout.

The packaged directory is `cartl/xenium_hippo/` (not `cartl/xenium_hippo-xenium_hippo/`) because the last part of `--out-dir` and `--id` are the same.

`cartl/xenium_hippo/` holds these layers:

| Layer | Main files in `cartl/xenium_hippo/` | This starter | Full Xenium output directory |
|---|---|---|---|
| Molecules, by gene | `genes_all.pmtiles`, `genes_bin*.pmtiles` (one per gene bin) | yes | yes |
| Molecule overview (dark and light basemaps) | `sge-mono-dark.pmtiles`, `sge-mono-light.pmtiles` | yes | yes |
| Factor model, per model (`t12-f6`, `t12-f12`, ...) | `<model>.pmtiles` (hexagons), `<model>-pixel-pixel-raster.pmtiles` (pixel decode), `<model>-umap.pmtiles`, and tables of factor genes and colors | 2 models | 3 models with the defaults |
| `cartloader` cells | `cartloader-cells.pmtiles` (centroids), `cartloader-boundaries.pmtiles`, `cartloader-pixel-raster.pmtiles`, `cartloader-umap.pmtiles` | no | yes |
| `xeniumranger` cells | the same set, named `xeniumranger-*` | no | yes |
| Morphology image | `dapi.pmtiles` (and `boundary`, `rna`, `protein` when the output has them) | no | yes |

[Understanding Your Results](../results.md) explains what each file is and which to open first, with a [full listing of a packaged Xenium sample](../results.md#cartl-the-packaged-result).

---

## Viewing

{%
  include-markdown "../../../includes/includemd_vigenettes_output_xenium.md"
%}

## Publishing

{%
  include-markdown "../../../includes/includemd_vigenettes_publish.md"
%}


---

## Next Steps

- A full Xenium output directory: Example 2 of the quick start ([Docker](../quickstart/run_in_docker.md), [local](../quickstart/run_locally.md)), then a full-size section with results and publishing in the [Single Sample guide](../pipelines/run_together.md).
- Add a post-Xenium H&E image or choose which morphology images to keep: [Background Images](../images.md).
- Change the models, the gene filters or the cell analyses: [Customizing a Run](../customize.md).
- Every file the profile reads, and what to do when your files are named or laid out differently: [10x Xenium: Expected Input](../../reference/platforms/xenium.md#expected-input) and [Specifying Inputs](../../reference/run_together_inputs.md).
- Analyze several sections together: [Multiple Samples](../pipelines/run_together_multi.md).
- How these defaults are set: every key of the 10x Xenium profile, what it does and why, and the same run written as a generic config, in [How Each Platform Is Configured](../../reference/platform_profiles.md#10x_xenium).

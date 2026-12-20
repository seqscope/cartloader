# Quick Start: Run with Docker

This quick start runs [`run_together`](../../reference/run_together.md) inside the prebuilt Docker image, which contains `CartLoader`, every tool it calls, and a small starter dataset.

!!! info "Use Cases"
    The fastest way to try `CartLoader`: nothing to install except Docker, and the first example needs no download.

!!! warning "Requirements"
    - `Docker` on your system (see [Install Docker](#install-docker)).
    - For the second example: about 10 GB of free disk (a 1.5 GB download plus about 8 GB of outputs); it took about 11 minutes on a 12-core laptop with `--threads 4 -j 4`.

!!! question
    - [I am not sure whether to run with Docker or run locally. Which one should I choose?](../../faq/choose_run_mode.md)

---

## Install Docker

If you are new to [Docker](https://www.docker.com/), see the [Docker documentation](https://docs.docker.com/get-started/) for installation and basic usage. Then check that it works:

```bash
docker --version         # Docker is installed
docker run hello-world   # Docker can run containers
```

If these commands fail, [install Docker](https://docs.docker.com/get-docker/) first.

---

## Get the Image

```bash
docker pull hyunminkang/cartloader:latest
```

`latest` always points to the most recent release. For reproducible results, use a dated tag instead (for example `hyunminkang/cartloader:20261007-1432`); every release is listed on [Docker Hub](https://hub.docker.com/r/hyunminkang/cartloader/tags).

**How the image is used:** its entry point is the `cartloader` command, so whatever follows the image name is a `cartloader` subcommand and its options:

```bash
docker run --rm -v <host-dir>:<container-dir> hyunminkang/cartloader:latest <command> [options]
```

- `-v` mounts a directory from your machine into the container. Paths in the options must be the **container** paths.
- `--rm` removes the container when the command finishes; outputs written to a mounted directory stay on your machine.
- Every tool is built into the image, so no tool-path options are needed.
- Uploads (`--s3-upload`) need credentials inside the container: mount them read-only, e.g. `-v ${HOME}/.aws:/root/.aws:ro` for AWS.
- To look around inside the image (the repository is at `/app/cartloader`, the starter data at `/app/data`):
  ```bash
  docker run --rm -it --entrypoint bash hyunminkang/cartloader:latest
  ```

!!! note "File ownership on Linux"
    The container runs as root, so on Linux the files it writes are owned by root. Change ownership afterwards if needed, e.g. `sudo chown -R $(id -u):$(id -g) out`.

---

## Example 1: Mouse Hippocampus (preloaded, no download)

### Input

The image contains a mouse hippocampus SGE from Seq-Scope under `/app/data/sge/`, already converted to the `FICTURE`-compatible transcript format by [`sge_convert`](../../reference/sge_convert.md):

{%
  include-markdown "../../../includes/includemd_vigenettes_sgeformat.md"
%}

The same data is on Zenodo: [seqscope_starter.std.tar.gz](https://zenodo.org/records/17953582/files/seqscope_starter.std.tar.gz).

### Run

```bash
mkdir -p out
docker run --rm -v $(pwd)/out:/out hyunminkang/cartloader:latest \
  run_together \
    --platform seqscope \
    --in-transcript /app/data/sge/transcripts.unsorted.tsv.gz \
    --out-dir /out/seqscope_hippo \
    --id seqscope_hippo \
    --width 18 \
    --n-factor 6,12 \
    --threads 4 -j 4
```

| Option | Meaning |
|---|---|
| `--platform seqscope` | Use the Seq-Scope [platform profile](../../reference/supported_platforms.md) for defaults. |
| `--in-transcript` | An already-converted transcript TSV, so the SGE conversion step is skipped. |
| `--out-dir`, `--id` | Output directory and the sample ID used to name the packaged assets. |
| `--width`, `--n-factor` | `FICTURE` hexagon width (µm) and the number(s) of factors; one model per combination. |
| `--threads`, `-j` | Threads per job and number of parallel jobs. |

### Output

The deployable result is `out/seqscope_hippo/cartl/seqscope_hippo/`: a `catalog.yaml` plus the PMTiles it references (the SGE and one set of factor layers per model). See [Outputs](#outputs) for the full layout.

<div class="grid cards generic" markdown>

-   ![Interactive Exploration](../../images/starter_vignettes/seqscope.t18_f12_p18_a6.png)

    ---

    #### View/Explore

    A packaged version of this dataset is available in CartoScope and on Zenodo.

    [Explore in CartoScope](https://v3o-main.carto-scope.org/dataset?uri=s3%2Fcartostore%2Fdata%2Fbatch%3D2026_02%2Fmouse-brain-test-collection%2Fsubdata_seqscope_n17t89b_c1d2f){ .md-button .md-button--primary .button-tight-small }

    [Download from Zenodo](https://zenodo.org/records/18837725){ .md-button .button-tight-small }

</div>

### Check Your Run

{%
  include-markdown "../../../includes/includemd_vigenettes_check_run.md"
%}

Here `<out-dir>` is `out/seqscope_hippo` and the sample ID is `seqscope_hippo`. This example starts from an already-converted transcript file, so `tsv/seqscope_hippo/xy.png` is not written; start with the factor tables `out/seqscope_hippo/fic/t18_f6.factor.info.html` and `t18_f12.factor.info.html`.

---

## Example 2: Xenium Human Kidney (full pipeline)

This example starts from raw Xenium output, so every stage runs: SGE conversion, `FICTURE`, two cell analyses (`CartLoader`'s own, from the Xenium cell boundaries, and an import of the Xenium Ranger clusters), the DAPI image, and packaging. [How the Pipeline Works](../concepts.md) explains each stage.

### Input

A human kidney section from patients with IgA nephropathy ([GSE264334](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE264334); Bull et al. 2024), repackaged in the standard Xenium output layout and hosted on the [AWS Open Data Registry](https://registry.opendata.aws/) (no AWS account needed). It has a 377-gene panel.

```bash
# with the AWS CLI
aws s3 cp --no-sign-request \
  "s3://cartostore/data/batch=2026_05/xenium-geo-public-dataset-collection/xenium-human-kidney-igan-bull2024-20260516/gse264334-reformatted.tar.gz" .
# or with curl
curl -O "https://cartostore.s3.amazonaws.com/data/batch=2026_05/xenium-geo-public-dataset-collection/xenium-human-kidney-igan-bull2024-20260516/gse264334-reformatted.tar.gz"

tar -xzf gse264334-reformatted.tar.gz    # creates gse264334-reformatted/
```

`run_together` finds the inputs inside the folder by their standard Xenium names: `transcripts.csv.gz`, `cells.csv.gz`, `cell_boundaries.csv.gz`, `analysis/clustering/gene_expression_graphclust/clusters.csv`, and `morphology.ome.tif` (see the [Xenium platform page](../../reference/platforms/xenium.md)).

### Run

```bash
docker run --rm -v $(pwd):/work hyunminkang/cartloader:latest \
  run_together \
    --platform 10x_xenium \
    --in-dir /work/gse264334-reformatted \
    --out-dir /work/out/gse264334 \
    --id gse264334 \
    --bin-count 50 \
    --threads 4 -j 4
```

| Option | Meaning |
|---|---|
| `-v $(pwd):/work` | Makes the current directory visible inside the container as `/work`; every path below is a container path. |
| `--platform 10x_xenium` | Use the Xenium [platform profile](../../reference/supported_platforms.md): it knows the standard Xenium file names and sets the defaults (FICTURE settings, two cell analyses, morphology images, packaging). |
| `--in-dir` | The Xenium output folder. Its files are found by their standard names, so you do not list them. |
| `--out-dir` | Where everything is written (`out/gse264334` on your machine). |
| `--id` | The sample ID. Because it matches the last part of `--out-dir`, the packaged result is `cartl/gse264334/`. |
| `--bin-count 50` | Number of gene bins for the molecule layers (default `500`); see below. |
| `--threads 4` | Threads each command uses. |
| `-j 4` | Commands run at the same time. The cores in use can reach about `-j` × `--threads`. |

No `--width` or `--n-factor` is given, so the profile defaults apply: 12 µm hexagons and three models with 12, 24 and 48 factors (`t12_f12`, `t12_f24`, `t12_f48`). The two cell analyses use the largest model, `t12_f48`.

!!! info "Why `--bin-count 50`?"
    Packaging writes the molecules as one PMTiles file per **gene bin**, a group of genes chosen so that every bin holds about the same number of molecules. When there are more bins than genes, each gene gets its own file. The kidney panel has 377 genes, so the default of 500 bins would write 377 files; 50 bins write 50 files of 7 or 8 genes each, which packages and uploads faster. For your own data, compare the bin count with the number of genes on your panel.

### Output

The result is in `out/gse264334/cartl/gse264334/`: a `catalog.yaml` plus the PMTiles it references (molecules, three factor models, two cell layers and the `dapi` image).

### Check Your Run

{%
  include-markdown "../../../includes/includemd_vigenettes_check_run.md"
%}

Here `<out-dir>` is `out/gse264334` and the sample ID is `gse264334`. Start with `out/gse264334/tsv/gse264334/xy.png` (all molecules; it should show the tissue outline) and the factor tables `out/gse264334/fic/t12_f12.factor.info.html`, `t12_f24.factor.info.html` and `t12_f48.factor.info.html`.

The same run is available as a ready-made shell script; see [Example Scripts](./example_scripts.md).

---

## Outputs

`run_together` writes everything under `--out-dir`:

```
<out-dir>/
├── run_together.mk            # the generated Makefile (rerun the command to resume)
├── run_together.resolved.json # the fully resolved configuration of the run
├── mk/                        # per-stage done flags
├── tsv/                       # converted SGE (transcripts, features, coordinate ranges)
├── fic/                       # FICTURE models, factor maps, cell analyses
└── cartl/<catalog id>/        # catalog.yaml + PMTiles  ← the deployable result
```

`<catalog id>` is `<out-dir name>-<id>`, shortened to `<id>` when the last part of `--out-dir` is the id itself (as in both examples above, so `cartl/seqscope_hippo/` and `cartl/gse264334/`). `cartl/<catalog id>/` is what CartoScope reads. To upload it to your own S3 bucket, rerun the same command with `--s3-upload --s3-prefix s3://your-bucket/... --collection <name>` and the AWS credentials mount `-v ${HOME}/.aws:/root/.aws:ro`; only the upload stage runs. See [Share and Publish](../publish.md), which also says what is known about opening your own upload in CartoScope. [Understanding Your Results](../results.md) describes every file.

!!! tip "Interrupted or failed run?"
    Rerun the same command: finished steps are skipped. Add `--restart` to rebuild everything. See [Resume or Restart](../../faq/restart_or_resume.md).

---

## Next Steps

- Learn what each stage does: [How the Pipeline Works](../concepts.md).
- A full Xenium section, step by step: [Single Sample with run_together](../pipelines/run_together.md).
- Run your own data: [platform guides](../intro.md#platform-guides) and [Specifying Inputs](../../reference/run_together_inputs.md).
- Analyze several samples jointly: [Multiple Samples with run_together](../pipelines/run_together_multi.md).
- Publish to S3 and annotate: [Share and Publish](../publish.md).
- Something went wrong: [Troubleshooting](../../faq/troubleshooting.md).

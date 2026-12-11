# Quick Start: Run Locally

This quick start runs [`run_together`](../../reference/run_together.md) with a local installation of `CartLoader`, on the same two examples as the [Docker quick start](./run_in_docker.md).

!!! info "Use Cases"
    Use a local installation to follow the latest code on GitHub, to modify `CartLoader`, or when Docker is not available.

!!! warning "Requirements"
    - `CartLoader` and its tools installed and built as described in the [Installation Guide](../../installation.md), including `bash build.sh` in `submodules/`.
    - For the second example: about 10 GB of free disk (a 1.5 GB download plus about 8 GB of outputs); it took about 11 minutes on a 12-core laptop with `--threads 4 -j 4`.

!!! question
    - [I am not sure whether to run with Docker or run locally. Which one should I choose?](../../faq/choose_run_mode.md)

---

## Check the Installation

Activate the environment you installed `CartLoader` into (do this in every new terminal), then check that every dependency is found:

```bash
conda activate cart_env                      # your environment name; or: source .venv/bin/activate
python installation/check_dependencies.py    # run from the cartloader repository
```

`run_together` uses the tools built under `submodules/` (`punkst`, `spatula`, `pmpoint`, `tippecanoe`, `pmtiles`, `geotiff2pmtiles`), so you never pass tool paths to it.

!!! warning "After updating `CartLoader`, reinstall and rebuild"
    The pipeline expects the Python packages and tool versions pinned by the repository. After `git pull`, reinstall the Python dependencies and rebuild the submodules; otherwise a step may fail with a missing-package error (for example `requires the 'imagecodecs' package`), an "unknown option" error, or a usage message:
    ```bash
    uv pip install -e ".[ai]"                 # or: python -m pip install -e ".[ai]"
    git submodule update --init --recursive
    cd submodules && bash build.sh
    ```

---

## Example 1: Mouse Hippocampus (Seq-Scope)

### Input

Download the starter dataset, a mouse hippocampus SGE already converted to the `FICTURE`-compatible transcript format by [`sge_convert`](../../reference/sge_convert.md):

```bash
work_dir=/path/to/work/directory
mkdir -p ${work_dir} && cd ${work_dir}

curl -L -O https://zenodo.org/records/17953582/files/seqscope_starter.std.tar.gz
# or: wget https://zenodo.org/records/17953582/files/seqscope_starter.std.tar.gz
tar -xzf seqscope_starter.std.tar.gz      # creates ./sge/
```

{%
  include-markdown "../../../includes/includemd_vigenettes_sgeformat.md"
%}

### Run

```bash
cartloader run_together \
    --platform seqscope \
    --in-transcript ./sge/transcripts.unsorted.tsv.gz \
    --out-dir ./out/seqscope_hippo \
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

The deployable result is `out/seqscope_hippo/cartl/seqscope_hippo/`: a `catalog.yaml` plus the PMTiles it references. See [Outputs](./run_in_docker.md#outputs) for the full layout.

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

### Run

```bash
cartloader run_together \
    --platform 10x_xenium \
    --in-dir ./gse264334-reformatted \
    --out-dir ./out/gse264334 \
    --id gse264334 \
    --bin-count 50 \
    --threads 4 -j 4
```

`run_together` finds the inputs inside the folder by their standard Xenium names: `transcripts.csv.gz`, `cells.csv.gz`, `cell_boundaries.csv.gz`, `analysis/clustering/gene_expression_graphclust/clusters.csv`, and `morphology.ome.tif` (see the [Xenium platform page](../../reference/platforms/xenium.md)).

| Option | Meaning |
|---|---|
| `--platform 10x_xenium` | Use the Xenium [platform profile](../../reference/supported_platforms.md): it knows the standard Xenium file names and sets the defaults (FICTURE settings, two cell analyses, morphology images, packaging). |
| `--in-dir` | The Xenium output folder. Its files are found by their standard names, so you do not list them. |
| `--out-dir` | Where everything is written. |
| `--id` | The sample ID. Because it matches the last part of `--out-dir`, the packaged result is `cartl/gse264334/`. |
| `--bin-count 50` | Number of gene bins for the molecule layers (default `500`); see below. |
| `--threads 4` | Threads each command uses. |
| `-j 4` | Commands run at the same time. The cores in use can reach about `-j` × `--threads`. |

No `--width` or `--n-factor` is given, so the profile defaults apply: 12 µm hexagons and three models with 12, 24 and 48 factors (`t12_f12`, `t12_f24`, `t12_f48`). The two cell analyses use the largest model, `t12_f48`.

!!! info "Why `--bin-count 50`?"
    Packaging writes the molecules as one PMTiles file per **gene bin**, a group of genes chosen so that every bin holds about the same number of molecules. When there are more bins than genes, each gene gets its own file. The kidney panel has 377 genes, so the default of 500 bins would write 377 files; 50 bins write 50 files of 7 or 8 genes each, which packages and uploads faster. For your own data, compare the bin count with the number of genes on your panel.

### Output

The result is in `out/gse264334/cartl/gse264334/`: a `catalog.yaml` plus the PMTiles it references (molecules, three factor models, two cell layers and the `dapi` image). See [Outputs](./run_in_docker.md#outputs) for the full layout.

### Check Your Run

{%
  include-markdown "../../../includes/includemd_vigenettes_check_run.md"
%}

Here `<out-dir>` is `out/gse264334` and the sample ID is `gse264334`. Start with `out/gse264334/tsv/gse264334/xy.png` (all molecules; it should show the tissue outline) and the factor tables `out/gse264334/fic/t12_f12.factor.info.html`, `t12_f24.factor.info.html` and `t12_f48.factor.info.html`.

The same run is available as a ready-made shell script; see [Example Scripts](./example_scripts.md).

!!! tip "Interrupted or failed run?"
    Rerun the same command: finished steps are skipped. Add `--restart` to rebuild everything. See [Resume or Restart](../../faq/restart_or_resume.md).

---

## Next Steps

- Learn what each stage does: [How the Pipeline Works](../concepts.md).
- A full Xenium section, step by step: [Single Sample with run_together](../pipelines/run_together.md).
- Run your own data: [platform guides](../intro.md#platform-guides) and [Specifying Inputs](../../reference/run_together_inputs.md).
- Analyze several samples jointly: [Multiple Samples with run_together](../pipelines/run_together_multi.md).
- Publish to S3 and annotate factors with an LLM: [Share and Publish](../publish.md).
- Something went wrong: [Troubleshooting](../../faq/troubleshooting.md).

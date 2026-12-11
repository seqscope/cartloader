# Example Scripts

The repository's [`examples/`](https://github.com/seqscope/cartloader/tree/main/examples) directory holds two shell scripts that take a public Xenium dataset from download to a CartoScope-ready result. They run the same `run_together` command as Example 2 of the [quick starts](./intro.md), wrapped with the download and folder setup, so a single `bash` command does everything. Use them to try the pipeline without typing anything, or as a template for scripting your own runs.

---

## Available Scripts

| Dataset | Docker | Local |
|---|---|---|
| Xenium human kidney, IgA nephropathy ([GSE264334](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE264334); Bull et al. 2024) | [`xenium_human_kidney_igan_bull2024_end_to_end.docker.sh`](https://github.com/seqscope/cartloader/blob/main/examples/xenium_human_kidney_igan_bull2024_end_to_end.docker.sh) | [`xenium_human_kidney_igan_bull2024_end_to_end.local.sh`](https://github.com/seqscope/cartloader/blob/main/examples/xenium_human_kidney_igan_bull2024_end_to_end.local.sh) |

- The **Docker** script needs only Docker. It pulls `hyunminkang/cartloader:latest` at the start and runs `run_together` inside the container (see [Quick Start with Docker](./run_in_docker.md)).
- The **Local** script calls the `cartloader` command of a local installation (see the [Installation Guide](../../installation.md)). Activate that environment before running it.

The dataset is a kidney section in the standard Xenium output layout: a 377-gene panel. The download is about 1.5 GB, most of it the 1.3 GB `morphology.ome.tif` image.

---

## What the Scripts Do

1. **Download and unpack the input** from the public `cartostore` S3 bucket with `wget`, unless the input folder already contains `transcripts.csv.gz`. The archive is deleted after unpacking.
2. **Run `run_together`** once, with `--platform 10x_xenium --in-dir <input> --bin-count 50`. With this profile, one run:
    - converts `transcripts.csv.gz` into the pipeline's transcript table and draws `xy.png` (stage `ingest`);
    - trains three FICTURE models on 12 µm hexagons, with 12, 24 and 48 factors, and assigns a factor to every molecule (stage `ficture-hex`; profile defaults, because the scripts give no `--width` or `--n-factor`);
    - runs two cell analyses that project the largest model, `t12_f48`, onto the segmented cells: `cartloader`, which clusters the cells itself, and `xeniumranger`, which uses the Xenium Ranger clusters from `analysis/clustering/gene_expression_graphclust/clusters.csv` (stage `ficture-cells`);
    - packages molecules, factors and cells into PMTiles with a `catalog.yaml`, grouping the 377 genes into 50 gene bins (stage `cartload`);
    - converts `morphology.ome.tif` into a blue `dapi` background image (stage `images`; it reads the middle page of the 3D image).
3. **Leave publishing to you.** A commented block at the end of each script shows the upload command (see [Publishing](#publishing)).

[How the Pipeline Works](../concepts.md) explains each stage. Why 50 bins instead of the default 500 is explained in Example 2 of the [Docker quick start](./run_in_docker.md).

---

## Running the Scripts

Run them from a clone of the repository. The Docker script also works on its own: download it from the link above and run it from anywhere.

=== "Docker"

    ```bash
    bash examples/xenium_human_kidney_igan_bull2024_end_to_end.docker.sh
    ```

    By default the input goes to `examples/data/` and the outputs to `examples/out/`, both next to the script, whatever directory you run it from.

=== "Local"

    ```bash
    conda activate cart_env      # your CartLoader environment; or: source .venv/bin/activate
    bash examples/xenium_human_kidney_igan_bull2024_end_to_end.local.sh
    ```

    By default the outputs go to `./out` and the input to `./out/outs`, relative to the directory you run the script from.

!!! warning "`wget` is required"
    Both scripts download with `wget`, which macOS does not include. Install it (for example `brew install wget`), or download and unpack the input yourself as in the [quick start](./run_in_docker.md) and point the script at it with the variables below.

### Settings You Can Change

| Variable | Script | Default | How to change it | Meaning |
|---|---|---|---|---|
| `REAL_INDIR` | Docker | `<script dir>/data` | environment variable | Input folder on your machine. If it already holds `transcripts.csv.gz`, the download is skipped. |
| `REAL_OUTDIR` | Docker | `<script dir>/out` | environment variable | Output folder on your machine. |
| `INDIR` | Local | `${OUTDIR}/outs` | environment variable | Input folder. If it already holds `transcripts.csv.gz`, the download is skipped. |
| `OUTDIR` | Local | `./out` | environment variable | Output folder. |
| `THREADS` | both | `4` | edit the script | Threads per command (`--threads`). |
| `JOBS` | both | `4` | edit the script | Commands run at the same time (`-j`). |

For example, to reuse a copy of the data you already unpacked (the `gse264334-reformatted/` folder from the quick start):

```bash
# Docker
REAL_INDIR=/path/to/gse264334-reformatted bash examples/xenium_human_kidney_igan_bull2024_end_to_end.docker.sh

# Local
INDIR=/path/to/gse264334-reformatted bash examples/xenium_human_kidney_igan_bull2024_end_to_end.local.sh
```

In the Docker script, `REAL_INDIR` and `REAL_OUTDIR` are mounted into the container as `/data` and `/out`; the `run_together` command inside uses those container paths.

!!! info "Running time"
    The same command took about 11 minutes on a 12-core laptop with `--threads 4 -j 4` (see the [quick start](./run_in_docker.md)), plus the download.

---

## Outputs

Both scripts name the sample `xenium-human-kidney-igan-bull2024` and write everything under `<output folder>/xenium-human-kidney-igan-bull2024/`:

```
<output folder>/xenium-human-kidney-igan-bull2024/
├── run_together.mk               # the generated pipeline (Makefile)
├── run_together.resolved.json    # every setting of the run
├── mk/                           # one done flag per finished stage
├── tsv/xenium-human-kidney-igan-bull2024/     # converted transcripts and xy.png
├── fic/                          # FICTURE models, factor tables, UMAPs, cell analyses
└── cartl/xenium-human-kidney-igan-bull2024/   # catalog.yaml + PMTiles  <- the result
```

{%
  include-markdown "../../../includes/includemd_vigenettes_check_run.md"
%}

Here `<out-dir>` is `<output folder>/xenium-human-kidney-igan-bull2024` and the sample ID is `xenium-human-kidney-igan-bull2024`.

If a script stops (for example, the machine was turned off), run it again: the download is skipped because the input is already there, and `run_together` skips every finished stage. With the Docker script on Linux, the output files are owned by root; see [Quick Start with Docker](./run_in_docker.md).

---

## Publishing

The scripts do not upload anything. To publish the result to your own S3 bucket, run the same `run_together` command again with the publishing options added; only the upload stage runs, because every other stage is finished:

```bash
# Local: from the directory you ran the script in
cartloader run_together \
    --platform 10x_xenium \
    --in-dir ./out/outs \
    --out-dir ./out/xenium-human-kidney-igan-bull2024 \
    --id xenium-human-kidney-igan-bull2024 \
    --bin-count 50 \
    --threads 4 -j 4 \
    --s3-upload \
    --s3-prefix s3://your-bucket/cartloader \
    --collection kidney-examples
```

With the Docker script, add `-v ${HOME}/.aws:/root/.aws:ro` to the `docker run` line so the container can use your AWS credentials; the commented block at the end of the script shows the full command. Replace `s3://your-bucket/cartloader` with a bucket you can write to; the default, `s3://cartostore/data`, is the maintainers' bucket. See [Share and Publish](../publish.md).

---

## Adapting a Script to Your Own Data

To run your own Xenium output the same way, copy the script and change:

- `URL` and the download block: remove them, and set the input folder to your Xenium output directory;
- `ID`: a name for your dataset;
- `--bin-count 50`: remove it to use the default of 500, or set it with your panel size in mind (see Example 2 of the [quick start](./run_in_docker.md)).

For other platforms, change `--platform` and the input options as described in the [platform guides](../intro.md#platform-guides).

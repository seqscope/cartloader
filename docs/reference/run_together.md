# Unified Pipeline Orchestrator (`run_together`)

## Overview

`run_together` is the **recommended way to run CartLoader**. One command takes raw platform output to a directory that CartoScope can display. Along the way it converts the transcripts, finds spatial factors with FICTURE, analyses cells, packages everything as map tiles, adds background images, and can optionally annotate the factors and upload the result. It does this for one sample or many, on any [supported platform](./supported_platforms.md).

`run_together` writes the whole run as **one Makefile** (`run_together.mk`) and then executes it. Two things follow from that:

- A run is **resumable**: if it stops, run the same command again and finished steps are skipped.
- A run is **parallel**: independent steps run side by side with `-j`.

A multi-sample run trains **one joint FICTURE model** shared by all samples.

Use it whenever your data comes from a platform with a built-in profile, or can be described with the [`generic`](./platforms/generic.md) profile.

A minimal single-sample run:

```bash
cartloader run_together --platform 10x_xenium \
    --in-dir /data/xenium/outs --out-dir /work/xenium-lung
```

- `--platform 10x_xenium` picks the Xenium profile: which files to look for, and the default settings.
- `--in-dir` is the Xenium Ranger output directory. The profile finds every input inside it.
- `--out-dir` is where everything is written.

The profile also supplies the FICTURE defaults (here `width=12`, `n_factor=12,24,48`). The directory to view or publish is `/work/xenium-lung/cartl/xenium-lung-rep1/` (see [Output naming](#output-naming)).

- New to CartLoader? Start with [Get Started](../vignettes/quickstart/intro.md) and [How the Pipeline Works](../vignettes/concepts.md).
- Worked examples: [Single Sample with run_together](../vignettes/pipelines/run_together.md) · [Multiple Samples with run_together](../vignettes/pipelines/run_together_multi.md) · [Visium HD Full Run](../vignettes/pipelines/visiumhd.md).

### Read next

| To… | See |
|-----|-----|
| Specify inputs (single-sample CLI, sample sheet, or config JSON) | [**Specifying Inputs**](./run_together_inputs.md) |
| Attach DAPI / H&E / protein images | [**Image Modalities**](./run_together_images.md) · [Background Images](../vignettes/images.md) |
| See the files, columns and units expected from your platform | [**Platforms**](./supported_platforms.md) (each page has an **Expected Input** section): [Xenium](./platforms/xenium.md) · [Atera](./platforms/atera.md) · [Visium HD](./platforms/visium_hd.md) · [CosMx SMI](./platforms/cosmx_smi.md) · [MERSCOPE](./platforms/merscope.md) · [Illumina StrataMap](./platforms/illumina.md) · [Stereo-seq](./platforms/stereoseq.md) · [Seq-Scope](./platforms/seqscope.md) · [Generic](./platforms/generic.md) |
| Understand the files a run writes | [Understanding Your Results](../vignettes/results.md) |
| Change one part of a run | [Customizing a Run](../vignettes/customize.md) |
| Upload, annotate, or share | [Share and Publish](../vignettes/publish.md) |
| Fix a failed run | [Troubleshooting](../faq/troubleshooting.md) |
| See what these docs do not cover yet | [Known Gaps](../faq/known_gaps.md) |

---
## How a run is configured

> **Convenience for the default case; full control in JSON.**

Three layers assemble one configuration, each refining the previous one:

1. **Profile** (`--platform <name>`, optionally deep-merged with `--platform-json`): per-platform defaults, such as which input files to detect, which analyses to run, and how to place images.
2. **CLI**: the common settings (`--in-dir` or `--samples`, `--width` and `--n-factor` or `--project-models`, `--out-dir`, …).
3. **Config JSON** (`--config`): adds to or replaces anything.

The layers compose: set the base run on the CLI and put only the extra analyses or images in JSON. The fully assembled result is written to `run_together.resolved.json`, so you can see afterwards exactly what was run.

---
## Requirements

- `make`, `python3`, and `pigz` (every stage is run with `--gzip pigz`).
- The tools bundled as repository submodules: `spatula`, `punkst` (FICTURE2), `pmpoint`, `tippecanoe`, `pmtiles`, `geotiff2pmtiles`. The CartLoader modules that `run_together` calls look for them at their built locations under `submodules/`, so build them once with `submodules/build.sh` (see [Installation → 4](../installation.md#4-initializing-and-building-submodules)). `run_together` has no per-tool path flags.
- GDAL command-line tools (`gdal_translate`, `gdaladdo`, `gdalinfo`) for image layers; `jq` for the Visium HD H&E scale.
- Only when used: the SAW binary (`--saw`, Stereo-seq GEF input), the `aws` CLI (`--s3-upload`), and annotation API access (`--anno` / `--anno-deep`).

The Docker image `hyunminkang/cartloader:latest` (dated tags such as `hyunminkang/cartloader:20261007-1432` for reproducibility) contains all of the above. Its entry point is `cartloader`, so the command starts with `run_together`:

```bash
docker run --rm -v /data:/data -v /work:/work hyunminkang/cartloader:latest \
    run_together --platform 10x_xenium --in-dir /data/xenium/outs --out-dir /work/xenium-lung
```

Each `-v host:container` makes a host directory visible inside the container; paths given to `run_together` are container paths.

---
## Stages, selection & resume

A **stage** is one step of the pipeline. Each stage writes a **done flag** (a `.done` file in `OUT/mk/`) when it finishes; the next run skips a stage whose done flag is up to date.

### What each stage runs

The stage table (stage names for `--only` / `--skip`, the main command of each stage, the directory it writes to and its done flags) is in [How the Pipeline Works](../vignettes/concepts.md#at-a-glance). This section adds what that table leaves out: the helper commands and the order in which the flags depend on each other.

**Helper commands, by stage**

- `ingest`: besides the platform's converter, as needed `parquet_to_csv_rapid` (a `.parquet` cell file or raw transcript), `spatula tsv-add-cell-id` (cell ids from boundaries), `convert_cellxgene` (cell-by-gene CSV to MEX) and `spatula filter-tsv --polygon` (`geojson`). On `stereoseq`: SAW `gef2gem`, then `sge_convert` and `convert_stereoseq_cellbin`.
- `ficture-hex`: one [`run_ficture2_multi`](./run_ficture2_multi.md) call per FICTURE analysis, run one after another. `--no-ficture` replaces this work with tiling only (`run_ficture2_multi --prepare-only`) and drops `ficture-cells`.
- `ficture-cells`: one [`run_ficture2_multi_cells`](./run_ficture2_multi_cells.md) call per active cell analysis, and one more with `--cell-fit` for the fit.
- `images`: [`import_image`](./import_image.md), `image_png2pmtiles`, `image_xenium_hne2pmtiles` (an H&E placed by an alignment CSV), a copy for prebuilt PMTiles ([`image_pmtiles_flip_y`](./image_pmtiles_flip_y.md) when `flip_y=true`); on Visium HD [`import_visiumhd_square`](./import_square.md) and [`import_visiumhd_cell`](./import_cell.md); on joint runs, per-sample [`import_xenium_cell`](./import_cell.md).

**Order of the flags**

- Each stage's done flag is a prerequisite of the next one in `run_together.mk`: `ingest` → `ficture-hex` → `ficture-cells` → `cartload` → `images` → `anno` → `upload`.
- A stage with nothing to do has no target, and the next stage waits on the one before. For example, with no cell analysis `cartload` waits on `ficture-hex`; a sample with no images has no `images.<id>.done`, and its `anno` or `upload` waits on `cartload` directly.
- With `--out-root`, each sample's done flags are in `ROOT/<id>/mk/`, while the master Makefile and `run_together.resolved.json` are in `ROOT/`.

Packaging bundles everything produced: every FICTURE model's pixel decode plus every cell analysis that ran.

### Run only some stages (`--only`, `--skip`)

`--only` takes a comma-separated list of stage names and runs just those. `--skip` runs everything except the stages named.

```bash
# Convert and fit the hexagon model only; package later
cartloader run_together --platform 10x_xenium --in-dir /data/xenium/outs \
    --out-dir /work/xenium-lung --only ingest,ficture-hex

# Everything except the background images
cartloader run_together --platform 10x_xenium --in-dir /data/xenium/outs \
    --out-dir /work/xenium-lung --skip images
```

- Stages left out are **assumed done**: their prerequisites are removed from the Makefile, so `make` does not stop for them.
- When `ingest` is not selected, the check that every sample has a transcript source is skipped too, since a resumed run reuses the converted transcripts.
- Naming the `anno` or `upload` stage in `--only` without `--anno` / `--s3-upload` prints a `WARNING:`; that stage then does nothing.

### Resume, restart, and changed settings

- **Resume:** run the same command again (or `make -f OUT/run_together.mk -j N`). Steps whose done flags are up to date are skipped.
- **Rebuild everything:** add `--restart` (`make -B`). It rebuilds every selected stage.
- **Changed settings are not detected.** The done flags do not record parameters, so changing, say, `--n-factor` and re-running does nothing on a finished run. Delete the `mk/*.done` file of the earliest affected stage (only that one), or use `--restart`. Each stage's flag is a normal prerequisite of the next stage's flag in `run_together.mk`, so once a stage runs again, `make` also re-runs the later stages. Inside a stage, steps whose outputs already exist are kept (the stage commands have their own Makefiles); `--restart` rebuilds those too.

[Customizing a Run](../vignettes/customize.md) has recipes for common changes, such as adding a model to a finished run.

### Preview a run (`--dry-run`)

`--dry-run` writes the Makefile and prints every command it would run (`make -n`), without running anything:

```bash
cartloader run_together --platform 10x_xenium --in-dir /data/xenium/outs \
    --out-dir /work/xenium-lung --dry-run
```

The output ends with the `make` command that would execute the plan. Planning still writes `run_together.mk`, `run_together.resolved.json` and the list files under `OUT/tsv/`, and it runs every planning-time check, so a dry run is the quickest way to catch a missing input or a misspelled config key.

### Cell fit (`--cell-fit`)

By default each cell gets one cluster (`topK`). `--cell-fit` adds a second view: every cell is also fitted as a mixture of the cluster pseudobulks of its cell analysis ([`run_ficture2_multi_cells --cell-fit`](./run_ficture2_multi_cells.md)). It is off by default.

```bash
cartloader run_together --platform 10x_xenium --in-dir /data/xenium/outs \
    --out-dir /work/xenium-lung --cell-fit
```

**What it adds**

- New `<id>.cellfit.*` tables in the FICTURE directory, comparing each cell's assigned and fitted clusters.
- In the packaged cell layers: the fitted cluster and its weight (`maxK`, `maxP`) in the cell-point and cell-boundary PMTiles, and the weight of every cluster above the threshold in the cell-point PMTiles.
- `topK` stays the assigned cluster. `maxP` is a mixture share, not a confidence (see [`run_ficture2_multi_cells`](./run_ficture2_multi_cells.md)).

**When it runs.** After the `ficture-cells` stage and before packaging (flag `mk/cellfit.done`).

**Adding it to a finished run.** Run the same command again with `--cell-fit` added:

- The fit is built, and the cell layers are packaged again (flag `mk/cartload.cellfit.done` on a joint run, or `mk/cartload.<sample>.cellfit.done`; a joint run uses `run_cartload2_multi --cell-fit-only`).
- Only the cell-point and cell-boundary PMTiles of the cell analyses are rebuilt. The catalogs are not rewritten, and images and annotation are not re-run (when still pending, they wait for it).
- An upload stage, if enabled, runs again.
- In a run that packages with the fit already built, that packaging flag is only touched.

**With `--only` / `--skip`.** The fit is built when `ficture-cells` is selected, and packaged when `cartload` is selected and the fit exists. So `--only ficture-cells --cell-fit` followed by `--only cartload --cell-fit` works. Otherwise a `WARNING:` says the option had no effect.

**Removing it.** Leaving `--cell-fit` out later does not remove the fit from layers that are already built; they keep it until they are rebuilt without the option.

---
## Output naming

| Run | Sample id (when not given) | Packaged directory |
|-----|----------------------------|--------------------|
| **Single sample**, `--out-dir OUT/name` | `rep1` | `OUT/name/cartl/name-<id>/`, or `cartl/<id>/` when the out-dir basename equals the id |
| **Joint run** (two or more samples sharing `--out-dir OUT/name`) | `in_dir` / `in_prefix` basename | `OUT/name/cartl/name-<id>/` per sample, plus `cartl/multi-catalog.yaml` |
| **`--out-root ROOT`** (independent per-sample models) | `in_dir` / `in_prefix` basename | `ROOT/<id>/cartl/<id>/` |

- A lone `--out-dir` sample without an id (from `--in-dir`, the `--in-*` file flags, a one-row sample sheet, or one config sample) is always `rep1`. Set `--id` (or an `id` column or key) to name it. The descriptive name lives in `--out-dir`.
- The packaged directory name is also the catalog id (`run_cartload2 --id`).
- The catalog title is the catalog id, and there is no description. `run_together` has no option to set either; to change them, edit the `catalog.yaml` of the packaged directory.
- A **joint run** packages every sample with one [`run_cartload2_multi`](./run_cartload2_multi.md) call. Each sample is a self-contained `cartl/<multi_id>-<sample_id>/` (`multi_id` = out-dir basename). `cartl/multi-catalog.yaml` links every per-sample `catalog.yaml` and holds the shared factor files (`post`/`rgb`/`de`/`info`/`umap`) at the `cartl/` root, so `cartl/` deploys as one unit. `run_cartload2_multi` finds the samples and shared files through the `ficture.multi.params.json` manifest that `run_ficture2_multi` writes.

---
## Output

Everything is written under `--out-dir`: `run_together.mk`, `run_together.resolved.json`, `mk/` (done flags), `tsv/` (ingest output and list files), `fic/` (FICTURE results) and `cartl/` (the packaged directories; deploy this). For `--out-root` runs this layout is created under `<out_root>/<id>/` for each sample, and the master Makefile and `run_together.resolved.json` are written to `<out_root>/`.

The layout is shown once, in [Understanding Your Results](../vignettes/results.md#where-everything-is), which also walks through the directories file by file and says what to open first.

---
## Publishing

Publishing is **opt-in** and **CLI-only** (there is no config block for it). There are two independent actions; enable either or both. When both run, `upload` waits on `anno` (which edits `catalog.yaml`).

Uploading to Zenodo is not a `run_together` stage; use [`upload_zenodo`](./upload_zenodo.md) on the packaged directory after the run. It stops when a deposit would hold more than 100 files, and every built-in profile packages 500 gene bins (`--bin-count`), so a default output must be repackaged with fewer bins first. [Share and Publish](../vignettes/publish.md#deposit-on-zenodo) shows how.

### Annotation (`--anno`, `--anno-deep`)

- **`--anno`**: AI-annotate each packaged directory with [`anno_cartload_folder`](./anno_cartload_folder.md) (one `annotate_bulk_de_with_ai` call per factor). **Requires `--tissue` and `--organism`.** Writes `<factor>-alias-ai.tsv` files and records them under each factor's `alias_ai` key.
- **`--anno-deep`**: annotate with [`annotate_factors_with_llm`](./annotate_factors_with_llm.md) instead: all factors of a model in **one** deep-reasoning LLM call, with alternative interpretations and an interactive HTML report (`<factor>-alias-ai.html`). Implies `--anno`. **Requires `--organism`**, and `--tissue` unless every sample has a `tissue` (sample-sheet column or JSON sample key); a sample without one falls back to `--tissue`. On a joint run the per-sample tissues are written to `OUT/mk/anno.tissues.tsv` and passed as `--sample-sheet`.

| Option | `--anno` default | `--anno-deep` default |
|--------|------------------|-----------------------|
| `--anno-api-type` | `umgpt` | `claude` |
| `--anno-model` | by provider, see below | by provider, see below |
| `--anno-effort` | — | `high` (`low`, `medium`, `high`, `xhigh`, `max`) |
| `--spatial` | — | off; adds [where the factors lie](./annotate_factors_with_llm.md#spatial-evidence) to the evidence |
| `--anno-threads` | `10` | `10` |

The default `--anno-model` depends on the provider: `claude-opus-5-6` for `claude` and `umgpt`, `gpt-6.2-sol` for `openai`, `gemini-4-neon` for `google`.

A joint run annotates the shared factors **once** at the `cartl/` root (`--multi-sample`) and reuses them in every sample. Factors that already carry `alias` (e.g. from a cell analysis `alias` file) or `alias_ai` are skipped.

Which API provider and key to use, and how the two annotators differ, is described in [Share and Publish](../vignettes/publish.md#ai-annotation-optional).

```bash
cartloader run_together --platform 10x_xenium --in-dir /data/xenium/outs \
    --out-dir /work/xenium-lung \
    --anno-deep --tissue "lung" --organism human
```

#### Redoing the annotation (`--redo-anno`)

Once a run is annotated, repeating the command does nothing: the annotation is marked done, and `anno_cartload_folder` skips every factor that already has `alias_ai`. To annotate an existing output again, for example to switch between `--anno` and `--anno-deep` or to another model, repeat the original command with the new annotation options and add `--redo-anno`:

```bash
cartloader run_together <original options> --anno-deep --redo-anno --only anno,upload
```

- The annotation always re-runs and replaces the earlier AI annotations (`alias_ai`). Manual `alias` labels are kept. With `--anno-deep` the model is always asked again, even when a saved response matches the request.
- With `--s3-upload`, the upload re-runs after it and sends only the files that changed (see below).
- `--only anno,upload` leaves every earlier stage untouched. Without it, `make` also re-runs any earlier stage that is out of date. Add `--dry-run` first to see what would run.
- Pass the original `--batch` when the first upload was in an earlier month. The default is the current month, which is a different S3 destination, so everything would be uploaded again there.
- Do not use `--restart` for this: it rebuilds every selected stage.

### S3 upload (`--s3-upload`)

The files listed in each packaged directory's `catalog.yaml` are uploaded with `aws s3 sync` to

```
<s3-prefix>/batch=<batch>/<collection>/<catalog id>/
```

[Share and Publish](../vignettes/publish.md#upload-to-aws-s3) is the one place that explains each part of this path, the default collection for each kind of run, what the upload sends, the Docker form of the command and what is known about opening the result in CartoScope. The options:

| Option | Default |
|--------|---------|
| `--s3-prefix` | `s3://cartostore/data`. This is the CartLoader maintainers' bucket, which you cannot write to: always give your own. |
| `--batch` | current `YYYY_MM` |
| `--collection` | depends on the kind of run; see [Where the files go](../vignettes/publish.md#where-the-files-go) |
| `--aws-profile` | `default` |
| `--aws` | `aws` |
| `--s3-jobs` | deprecated and ignored (`aws s3 sync` parallelizes on its own) |

`--collection` is optional: without it, a one-sample run uses the name of the folder that holds `--out-dir`, and any other run the name of the `--out-dir` (or `--out-root`) folder itself.

A joint run with annotation and upload:

```bash
cartloader run_together --platform 10x_xenium --samples samples.tsv --out-dir /work/kidney \
    --anno --tissue "Kidney" --organism human \
    --s3-upload --s3-prefix s3://your-bucket/cartloader --collection my-collection
```

---
## Command-line parameters

Grouped as in `cartloader run_together --help`. A CLI flag wins over the same setting in `--config` or the profile, except where noted.

### Run options

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--dry-run` | off | Write the Makefile and print the commands without executing. See [Preview a run](#preview-a-run-dry-run). |
| `--restart` | off | Ignore existing outputs and rebuild (`make -B`). |
| `-j`, `--n-jobs` | `1` | Parallel `make` jobs; also each command's `--n-jobs` unless the config sets `resources.n_jobs`. |
| `--threads` | `4` | Each command's `--threads`, unless the config sets `resources.threads`. |
| `--max-ram-gb` | `64` (the FICTURE commands' own) | Best-effort RAM target, in decimal GB, per pixel-decode job. See [Memory target](#memory-target-max-ram-gb). |
| `--makefn` | `run_together.mk` | Master Makefile name. |
| `--only` | all | Comma-separated stages to run exclusively (`ingest,ficture-hex,ficture-cells,cartload,images,anno,upload`). `ficture-hex` fits the FICTURE model on hexagons and `ficture-cells` on cells; both decode pixels. The earlier names `ficture` and `cells` are still accepted. See [Run only some stages](#run-only-some-stages-only-skip). |
| `--skip` | none | Comma-separated stages to skip (same names). |
| `--skip-image-errors` | off | Tolerate an unreadable or corrupt OME-TIFF in a single-channel image import: it is skipped with a warning and left out of the catalog instead of failing the run. Re-run with this flag to resume past a corrupt image. See [Image Modalities](./run_together_images.md). |
| `--cell-fit` | off | Also fit every cell against the cluster pseudobulk of each cell analysis, and store the fitted cluster (`maxK`), its weight (`maxP`) and the per-cluster weights in the cell PMTiles; `topK` stays the assigned cluster. See [Cell fit](#cell-fit-cell-fit). |
| `--skip-umap-png` | off | Draw and package no UMAP figure: neither `.umap.png` nor the per-factor grid `.umap.single.prob.png` of the pixel factor models, nor the `.umap.png` of the cell analyses, shared or per sample. The UMAP tables and the interactive UMAP layers (`-umap.pmtiles`) are still built, and the catalogs list no `png` or `ind_png` under `umap`. Useful for runs with many factors and many hexagons, where the grid is slow and very large. |
| `--allow-unknown-config-keys` | off | Ignore, instead of rejecting, unrecognized keys in `--config` (top-level keys, sample keys, closed-schema blocks, and sample roles the platform cannot consume). See [Specifying Inputs → Validation](./run_together_inputs.md#validation-of-config-keys). |

!!! note "Resources: the config wins"
    `resources.n_jobs` / `resources.threads` in `--config` take precedence over `-j` / `--threads` for the values passed to each command. `make` itself always runs with the CLI `-j`. `resources.max_ram_gb` is the exception: `--max-ram-gb` on the command line wins over it.

`-j` and `--threads` multiply: `-j 4 --threads 8` lets up to four steps run at once, each using up to eight threads.

#### Memory target (`--max-ram-gb`)

`--max-ram-gb` sets a best-effort RAM target, in decimal GB, for each memory-hungry job. This table is the one place on the site that lists what it reaches:

| Job | With `--max-ram-gb` | Without it |
|---|---|---|
| Pixel decode in `ficture-hex` and `ficture-cells` (punkst `pixel-decode`, through `run_ficture2_multi` and `run_ficture2_multi_cells`) | the value you give; `0` removes the target | 64 GB per job |
| Starting models of `--cooc-init` in `ficture-hex` (punkst `cooc-init`, through `run_ficture2_multi`) | the value you give, which is a hard limit for its gene-pair matrix; `0` removes it | 64 GB per job |
| Tiling jobs of packaging, `cartload` (punkst `tile-op`, through `run_cartload2` / `run_cartload2_multi`) | the value you give | no target |
| Image imports, `images` | `geotiff2pmtiles` gets `--mem-limit <GB × 1024>` (a cap on its tile store before it spills to disk, not on the whole process) and `--concurrency <threads>` | no cap: the tile store may grow to about 90% of the machine's memory, and on a run of several samples with `-j` above 1 the images of different samples can be converted at the same time |

Except for `cooc-init`, it is not a hard limit, and it applies to each job: with `-j N` up to N such jobs can run at once, so keep `-j` × `--max-ram-gb` below the memory of the machine, with room to spare. Unlike `-j` / `--threads`, the command-line value wins over the config's `resources.max_ram_gb`.

```bash
# Two jobs at a time, eight threads each, each decode aiming at 24 GB
cartloader run_together --platform 10x_xenium --in-dir /data/xenium/outs \
    --out-dir /work/xenium-lung -j 2 --threads 8 --max-ram-gb 24
```

### Input / output

| Parameter | Description |
|-----------|-------------|
| `--platform` | Profile name: `10x_xenium`, `10x_atera`, `10x_visium_hd`, `cosmx_smi`, `merfish`, `illumina`, `stereoseq`, `seqscope`, `generic`. May instead come from the config's `platform`. Each has a page under [Supported Platforms](./supported_platforms.md). |
| `--in-dir` | Single sample: input directory; roles are auto-detected inside it. |
| `--in-prefix` | Single sample: input path prefix; roles are auto-detected by suffix (Stereo-seq). E.g. `--in-prefix /data/C04687E314` picks up `C04687E314.tissue.gef`, `C04687E314.cellbin.gef` and `C04687E314_{HE,ssDNA,DAPI}_regist.tif`; missing files are skipped. |
| `--in-transcript` | Single sample: an **already-ingested** transcript TSV (`X, Y, gene, count[, cell_id]`); skips ingest. |
| `--raw-transcript` | Single sample: a **raw** transcript CSV/TSV (or `.parquet`) to ingest through `sge_convert`. Mutually exclusive with `--in-transcript`. Not for `stereoseq`. |
| `--in-cell-xy` | Single sample: cell centroid / metadata file (`xy` role). |
| `--in-cell-boundary` | Single sample: cell boundary polygon file (`boundaries` role). |
| `--in-cellxgene` | Single sample: cell-by-gene matrix CSV, converted to a MEX that drives cell clustering. |
| `--geojson` | Single sample: GeoJSON polygon(s) in µm; only transcripts inside are kept ([polygon filtering](./run_together_inputs.md#polygon-filtering)). For a sheet, use its `geojson` column. |
| `--samples` | TSV sample sheet, one row per sample. |
| `--images` | TSV of image specs, one row per image (attached by its `sample` column). |
| `--image` | One image as comma-separated `key=value` pairs; repeatable. |
| `--out-dir` | Output directory (single sample, or a joint run with one shared model). |
| `--out-root` | Output root; each sample gets `<out-root>/<id>/` and an independent model. Mutually exclusive with `--out-dir`. |
| `--id` | Sample id of the single sample built from the flags above (default `rep1` with `--out-dir`). Ignored for `--samples` / config samples. |
| `--config` | Config JSON that augments the profile and CLI. |
| `--platform-json` | JSON deep-merged over the built-in profile named by `--platform` (see [Supported Platforms](./supported_platforms.md#custom-profiles)). |
| `--saw` | Path to the SAW binary; required only when a Stereo-seq `.gef` is converted. |

`--in-dir`, `--in-prefix`, and the `--in-*`/`--raw-transcript` flags together describe **one** sample. It is added to any `--samples` rows and config `samples`; all of them sharing one `--out-dir` form a joint run. Details: [Specifying Inputs](./run_together_inputs.md).

```bash
# One MERSCOPE sample from individually named files
cartloader run_together --platform merfish \
    --raw-transcript /data/merscope/detected_transcripts.csv \
    --in-cellxgene /data/merscope/cell_by_gene.csv \
    --id brain1 --out-dir /work/merscope-brain
```

### Ready-made cell input lists

Each supplies a `run_ficture2_multi_cells` list file as given, instead of the one `run_together` derives from the samples, for every cell analysis. See [Specifying Inputs → Supplying your own `--list-*` files](./run_together_inputs.md#supplying-your-own-list-files).

| Parameter | Feeds | Line format |
|-----------|-------|-------------|
| `--list-cluster` | `--list-cluster` | `SAMPLE_ID<TAB>CLUSTER_FILE` (external cluster labels; without it clusters are computed on demand) |
| `--list-xy` | `--list-xy` | `SAMPLE_ID<TAB>XY_FILE` |
| `--list-boundaries` | `--list-boundaries` | `SAMPLE_ID<TAB>BOUNDARY_FILE` |
| `--list-mex` | `--mex-list` | `SAMPLE_ID<TAB>MEX_DIR` (or a bcd/ftr/mtx triple) |
| `--list-cell-tsv` | `--tsv-list` | `SAMPLE_ID<TAB>CELL_TSV` |

### Input column overrides

They set profile-level values, so they apply to **every** sample in the run.

| Parameter | Sets |
|-----------|------|
| `--colname-transcript-x` / `--colname-transcript-y` / `--colname-transcript-feature` / `--colname-transcript-count` | Raw transcript columns read by `sge_convert` (`ingest.csv_colnames`). Without a count column each row counts as 1. |
| `--colname-transcript-cell` | A cell-id column already present in the raw transcript: carried to transcript column 5 and used for cell analysis without `tsv-add-cell-id` (`ingest.csv_colname_cell`). On MERFISH a `cell_id` column is picked up automatically when every raw transcript has one and no sample supplies boundaries or a cell-by-gene matrix; `none` turns that off. A `cellxgene` MEX, if present, still drives clustering. |
| `--colname-xy-cell` / `--colname-xy-x` / `--colname-xy-y` | Columns of the `xy` file (`roles.xy`); `--colname-xy-cell ''` for an unnamed index column. |
| `--colname-boundary-cell` / `--colname-boundary-x` / `--colname-boundary-y` | Columns of the `boundaries` file read by `spatula tsv-add-cell-id` (`roles.boundaries`). |

```bash
# A generic table whose columns are called x_um, y_um, target and n
cartloader run_together --platform generic --raw-transcript /data/spots.csv.gz \
    --colname-transcript-x x_um --colname-transcript-y y_um \
    --colname-transcript-feature target --colname-transcript-count n \
    --out-dir /work/spots
```

### FICTURE mode

| Parameter | Description |
|-----------|-------------|
| `--width` | De-novo hexagon width(s) in µm, comma-separated (overrides the profile's training entry). |
| `--n-factor` | De-novo factor count(s), comma-separated; widths × factors are all trained. |
| `--cooc-init [MODEL_ID,...]` | De-novo: start the training from molecule co-occurrence instead of a random model, for every model or only for those named. See below. |
| `--project-models` | Projection only: existing FICTURE dir(s), comma-separated, each the `fic/` directory of an earlier `run_together` output (or that output directory itself). Every model listed in its `ficture.multi.params.json` (else `ficture.params.json`) is reused, with model files resolved relative to that directory. No training. See below. |
| `--no-ficture` | Tiling only: package transcripts, raster, and images with no factor layers. See below. |
| `--segment-10x` | Also export the hexagon files as 10x MEX directories (any mode). |
| `--segment-width-10x` | Widths to export with `--segment-10x` (default: each analysis' own width). |
| `--tile-size` | punkst tiling size in µm (default: `500`, raised automatically for wide hexagons, e.g. `600` for width 48). |
| `--tile-buffer` | punkst per-tile line buffer (default: `run_ficture2_multi`'s `1000`). |

**De-novo training** (the default) trains every combination of `--width` and `--n-factor`. Either alone keeps the profile's value for the other.

```bash
# Six models: widths 12 and 18, each with 12, 24 and 48 factors
cartloader run_together --platform 10x_xenium --in-dir /data/xenium/outs \
    --out-dir /work/xenium-lung --width 12,18 --n-factor 12,24,48
```

**Projection** (`--project-models`) reuses already-trained models on new data. The run stops at planning time if a model file is missing or two directories list the same model id. To reuse only some models, see [Specifying Inputs → FICTURE mode](./run_together_inputs.md#ficture-mode-de-novo-vs-projection).

```bash
cartloader run_together --platform 10x_xenium --in-dir /data/xenium/section2 \
    --out-dir /work/section2 --project-models /work/section1/fic
```

**No factor analysis** (`--no-ficture`) hosts the transcripts, raster and images only. Cell analyses are skipped (with a `WARNING:` when `--config` or a `--list-*` flag asks for one). It cannot be combined with `--n-factor` / `--project-models` or a `ficture` block in `--config`.

```bash
cartloader run_together --platform seqscope --in-dir /data/seqscope/mex \
    --out-dir /work/seqscope-raw --no-ficture
```

`--cooc-init` starts the training from the co-occurrence of nearby molecules instead of a random model ([what it does](./run_ficture2_multi.md#cooc-init)): alone for every model, or `--cooc-init t12_f24,t12_f48` for those models only. The `cooc_init` key of a [`ficture` entry](./run_together_inputs.md#cooc-init) sets it per entry.

`--segment-10x`, `--segment-width-10x`, `--tile-size` and `--tile-buffer` are explained in [Specifying Inputs → FICTURE mode](./run_together_inputs.md#ficture-mode-de-novo-vs-projection).

### Common decode overrides

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--exclude-feature-regex` | <code>^(Gm[0-9]&#124;MT-&#124;mt-&#124;Rps&#124;Rpl)</code> | Features kept out of the factor models (data and packaging keep them). `''` disables. |
| `--include-feature-list` / `--exclude-feature-list` | none | File of feature names (one per line) to restrict the factor models to / exclude from them. There is no include **regex** for the factor models. |
| `--min-ct-per-feature-prepare` | `1` | Minimum count a gene must have in **every** sample to enter the joint model of a multi-sample run. See below. |
| `--min-ct-per-feature-hexagon` | `20` | Minimum total count (over all samples) for a gene to be used by a model trained on the hexagons, and hence by the pixel decode and the cell analyses that project that model. Data, hexagon files, and packaging keep every gene. Not applied to `--project-models`. |
| `--min-ct-per-unit-hexagon` | `50` | Minimum count per hexagon (all genes). |
| `--min-ct-per-unit-train` | punkst's own | Minimum count per hexagon during training, over the features the model uses. Lower it when a feature list restricts the model to a small panel. |
| `--min-ct-per-unit-cell` | `run_ficture2_multi_cells`' own (`50`) | Minimum count per cell for cells built from a transcript or cell TSV. |
| `--min-ct-per-feature-cell-sample` | `run_ficture2_multi_cells`' own (`0`, no filter) | Minimum count per feature, counted within each sample, in the cell analysis. Not needed by default: the cell analyses project the pixel model, whose genes are set by `--min-ct-per-feature-hexagon`. |
| `--always-single-molecule` / `--never-single-molecule` | ON for pixel FICTURE, OFF for cells | Force single-molecule mode on or off for both. |
| `--colname-cell` | none | `generic` platform: turns on cell analysis from the transcript's 5th column (`cell_id`); also the default cell-id column of the `xy` file. Not combinable with `mex` inputs. See [Generic](./platforms/generic.md). |

**`--min-ct-per-feature-prepare`.** With the default `1`, a gene missing from any sample is left out of the joint model, and hence out of the pixel decode and the cell analyses that project it. `0` keeps every gene seen in any sample. Data, per-sample hexagon files, and packaging keep every gene either way. It is run-wide (config: top-level `min_ct_per_feature_prepare`); changing it on an existing output rebuilds the hexagons and everything after them. Not applied to `--project-models`.

```bash
# Joint run over samples with different gene panels: keep every gene
cartloader run_together --platform 10x_xenium --samples samples.tsv \
    --out-dir /work/kidney --min-ct-per-feature-prepare 0
```

**Cell decode width** is not a flag: each cell analysis decodes pixels at the hexagon width of the model it projects (`run_ficture2_multi_cells --decode-fit-width`, e.g. `12` for `t12_f48`), as pixel FICTURE does, instead of that command's own default of 18 µm.

```bash
# Train the models on a highly-variable-gene list only
cartloader run_together --platform 10x_xenium --in-dir /data/xenium/outs \
    --out-dir /work/xenium-lung --include-feature-list /work/hvg.txt \
    --min-ct-per-unit-train 20
```

See [Specifying Inputs → Feature filtering](./run_together_inputs.md#feature-filtering-two-independent-layers) for how the two kinds of filter differ.

### Ingest feature filters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--ingest-exclude-feature-regex` | <code>^(Unassigned&#124;Neg&#124;BLANK&#124;Blank&#124;Intergenic&#124;Deprecated&#124;System&#124;NCS-&#124;NCP-)</code> | Features dropped while the transcript TSV is written (gone from every later stage). Replaces `sge_convert`'s per-platform default. `''` disables. |
| `--ingest-include-feature-regex` | none | Features kept while the transcript TSV is written. |
| `--ingest-include-feature-list` / `--ingest-exclude-feature-list` | none | Files of feature names to keep / drop at ingest. |

Ingest filters (and the two coordinate options below) are ignored, with a warning, for a sample that supplies an already-ingested transcript.

On the platforms whose ingest reads a MEX folder (`10x_visium_hd`, `illumina`, Seq-Scope MEX input), ingest takes one exclude and one include filter. There, an exclude list replaces the default exclude regex (with a `NOTE:`), and a list combined with a regex you gave yourself stops planning with `ERROR: --ingest-exclude-feature-list and --ingest-exclude-feature-regex cannot be combined on platform '<platform>' ...` (likewise for `include`). On the other platforms the example below keeps the default regex as well.

```bash
# Also drop the genes named in drop_genes.txt (one name per line) from the dataset;
# the default artifact regex still applies
cartloader run_together --platform 10x_xenium --in-dir /data/xenium/outs \
    --out-dir /work/xenium-lung \
    --ingest-exclude-feature-list /work/drop_genes.txt
```

See [Specifying Inputs → Feature filtering](./run_together_inputs.md#feature-filtering-two-independent-layers).

### Ingest coordinate options

| Parameter | Description |
|-----------|-------------|
| `--jitter-xy` | Uniform random ± µm offset added to each transcript's X and Y at ingest (default `0`, off). About half the bin pitch on lattice platforms (`0.8` for Visium HD 2 µm bins). Not supported on `cosmx_smi` or `10x_atera`. See [Coordinate jitter](./run_together_inputs.md#coordinate-jitter-at-ingest). |
| `--units-per-um` | Input coordinate units per µm (default: each platform's convention). Not supported on `cosmx_smi` or `10x_atera`; on `seqscope` it replaces the profile's `--units-per-um 1000`; no effect on `10x_visium_hd` (derived from the scale factors JSON). See [Coordinate units](./run_together_inputs.md#coordinate-units-at-ingest). |

```bash
cartloader run_together --platform 10x_visium_hd --in-dir /data/visiumhd/outs \
    --out-dir /work/visiumhd-brain --jitter-xy 0.8
```

### Packaging overrides

| Parameter | Description |
|-----------|-------------|
| `--bin-count` | Number of gene bins for the point PMTiles layers (`cartload.bin_count`; `500` in every built-in profile). |
| `--max-point-tile-bytes` | Maximum size in bytes of each tile of the molecule (point) PMTiles (`cartload.max_point_tile_bytes`; default: `run_cartload2`'s own, `3000000`). See [Molecule tile limits](#molecule-tile-limits). |
| `--max-point-feature-counts` | Maximum number of points in each tile of the molecule (point) PMTiles (`cartload.max_point_feature_counts`; default: `run_cartload2`'s own, `300000`). See [Molecule tile limits](#molecule-tile-limits). |
| `--point-max-zoom` | Maximum zoom level of the molecule (point) PMTiles, the level that holds every molecule (`cartload.point_max_zoom`; default: `run_cartload2`'s own, `18`). Only with `--pmtiles-ficture2`. Each level above 18 divides the molecules per full-zoom tile by about 4, for datasets too dense to render at zoom 18; the levels below it, zoom 18 included, are then thinned to the molecule tile limits. |
| `--pmtiles-pmpoint` | Build the molecule (point) PMTiles with `pmpoint` (`cartload.pmtiles: "pmpoint"`; the default). |
| `--pmtiles-tippecanoe` | Build the molecule (point) PMTiles with tippecanoe (`cartload.pmtiles: "tippecanoe"`). |
| `--pmtiles-ficture2` | Build the molecule (point), hexagon, and cell-boundary PMTiles with punkst (FICTURE2) alone, without `pmpoint` or `spatula` (`cartload.pmtiles: "ficture2"`). Cell-centroid and UMAP layers still use tippecanoe. See [`run_cartload2`](./run_cartload2.md) for how the output differs. |
| `--tile-format` | Tile format of the molecule (point) PMTiles: `MVT` (default) or `MLT` (`cartload.tile_format`). `MLT` needs the pmpoint or ficture2 backend. |
| `--bin-pmtiles-from-joined` | Legacy: build the gene-bin molecule PMTiles (`genes_bin*.pmtiles`) from the factor-joined molecules, so they also carry the factor columns (`cartload.bin_pmtiles_from_joined: true`). By default they are built from the tiled transcripts and carry only its columns (e.g., `cell_id`); the factor columns are in `genes_all.pmtiles`. Works with every backend. |

The three `--pmtiles-*` flags are mutually exclusive, and one given on the command line wins over `cartload.pmtiles` in the profile or `--config`.

```bash
# Fewer gene bins (e.g. before a Zenodo deposit), built with punkst
cartloader run_together --platform 10x_xenium --in-dir /data/xenium/outs \
    --out-dir /work/xenium-lung --bin-count 50 --pmtiles-ficture2
```

#### Molecule tile limits

`--max-point-tile-bytes` and `--max-point-feature-counts` bound each tile of the molecule layers (`genes_all`, `genes_bin*`); no other layer is affected. They apply to every backend.

- A tile over either limit has points dropped. A higher value keeps more molecules visible when zoomed out, in larger tiles.
- `pmpoint` and `ficture2` thin only the zoomed-out levels and keep every molecule at full zoom. tippecanoe applies the limit at every zoom level.
- On an already packaged output a new value takes effect only with `--restart --only cartload`, followed by a normal re-run for the later stages.

```bash
# Allow 6 MB tiles, then let images, annotation and upload follow
cartloader run_together <original options> --max-point-tile-bytes 6000000 --restart --only cartload
cartloader run_together <original options> --max-point-tile-bytes 6000000
```

### Publish

`--anno`, `--anno-deep`, `--redo-anno`, `--tissue`, `--organism`, `--anno-api-type`, `--anno-model`, `--anno-effort`, `--spatial`, `--anno-threads`, `--s3-upload`, `--collection`, `--batch`, `--s3-prefix`, `--aws-profile`, `--aws`, `--s3-jobs`: see [Publishing](#publishing). An annotation or upload option given without `--anno` / `--s3-upload` prints a `WARNING:` that it has no effect.

---
## Not settable from run_together

Some options of the stage commands have no `run_together` flag and no config key. Their values are fixed at the stage command's own default in every `run_together` run:

| Stage | Not settable from run_together |
|---|---|
| `ingest` | Unpacking archives: `run_together` expects an unpacked `--in-dir` (for example, Xenium `analysis.tar.gz` and Space Ranger `*_outputs.tar.gz` must be extracted first). Density filtering: `sge_convert --filter-by-density` can be passed in `ingest.extra_flags`, but it writes a separate filtered file that the run does not read, so it has no effect on the result. |
| `ficture-hex` | Anchor resolution, decode pixel resolution, training epochs, minibatch size, random seed, colour map, the differential-expression thresholds, skipping the UMAP, and an include **regex** for the factor models (`run_ficture2_multi` `--anchor-res`, `--decode-pixel-res`, `--train-epoch`, `--minibatch-size`, `--seed`, `--cmap-file`, `--de-*`, `--skip-umap`, `--include-feature-regex`). The `ficture` block has no `extra_flags`. |
| `cartload` | Catalog title and description (edit `catalog.yaml` afterwards); zoom ranges of the polygon, UMAP and raster layers, and the minimum zoom of the point layers; the polygon tile limits; skipping the UMAP or raster layers. The `cartload` block has no `extra_flags`. |
| `upload` | An arbitrary S3 path: the destination is always `<s3-prefix>/batch=<batch>/<collection>/<catalog id>/`. Zenodo: not a stage (use [`upload_zenodo`](./upload_zenodo.md) afterwards). |

By contrast, the cell analyses **are** open: any `run_ficture2_multi_cells` option (for example `--leiden-resolution`, `--anchor-resolution`, `--seed`, `--cmap-file`, `--tsne`) can be added to one analysis through its `extra_flags` (see [Specifying Inputs → `cell_analyses`](./run_together_inputs.md#cell_analyses)). Any `sge_convert` option can likewise be added through `ingest.extra_flags`.

---
## If you used the older per-platform commands

Earlier CartLoader versions had one command per platform (Xenium and Visium HD), in which each step was a separate action flag. Those commands are retired. This table maps each old action to what `run_together` does instead.

| Old action | In `run_together` |
|---|---|
| Detect the Ranger / Space Ranger outputs and write an assets JSON | The platform profile (`--platform 10x_xenium` or `10x_visium_hd`) finds the inputs under `--in-dir`. No assets JSON is written; `run_together.resolved.json` records what was used. |
| Extract `.tar.gz` archives | Not done: unpack them before the run. |
| Convert the SGE | `ingest` stage |
| Filter the SGE by molecule density | Not settable (see [above](#not-settable-from-run_together)) |
| Train and decode FICTURE | `ficture-hex` stage (`--width`, `--n-factor`) |
| Package an existing FICTURE directory | `--project-models` with the `fic/` directory of an earlier `run_together` output |
| Import the Ranger / Space Ranger cell clusters | Xenium: the `xeniumranger` cell analysis (`ficture-cells` stage on a single sample, per-sample import in the `images` stage on a joint run). Visium HD: the segmented-cell import in the `images` stage. |
| Import the Visium HD square bins | The `squares` imports of the Visium HD profile, in the `images` stage |
| Import background images | `images` stage. Xenium morphology images are found automatically; a Visium HD H&E is named with the sample's `hne` column ([Image Modalities](./run_together_images.md)) |
| Package the assets | `cartload` stage |
| Upload to an S3 directory | `--s3-upload` with `--s3-prefix` ([Publishing](#publishing)); the folder layout below the prefix is fixed |
| Upload to Zenodo | No stage; run [`upload_zenodo`](./upload_zenodo.md) on `cartl/<catalog id>/` |
| Set the catalog id | The packaged directory name (`<out-dir basename>-<id>`, or `<id>` when the out-dir basename is the id) |
| Set the catalog title and description | Not settable; edit `catalog.yaml` |
| Name the cell layer and pick its colours | `name` on a `cell_analyses` entry; colours through its `extra_flags` (`--cmap-file`), for an analysis decoded by `run_ficture2_multi_cells` (not a per-sample import on a joint run) |

---
## See also

- [Specifying Inputs](./run_together_inputs.md) · [Image Modalities](./run_together_images.md) · [Supported Platforms](./supported_platforms.md)
- Guides: [single sample](../vignettes/pipelines/run_together.md) · [multiple samples](../vignettes/pipelines/run_together_multi.md) · [How the Pipeline Works](../vignettes/concepts.md) · [Customizing a Run](../vignettes/customize.md)
- [Stage commands](./intro.md): what each stage runs, its options, and its output files

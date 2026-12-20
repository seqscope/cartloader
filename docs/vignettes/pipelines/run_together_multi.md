# Multiple Samples with `run_together`

This guide is for runs with **two or more samples**: replicate sections, serial sections, or a cohort. It assumes you have read the [Single Sample guide](./run_together.md) or one of the starter tutorials, and covers what changes when there is more than one sample.

The page is one path in six steps (choose, write the sheet, run, check, a worked example, publish), followed by sections for special cases: Visium HD, independent samples, projection, changing a finished run and a JSON config.

!!! info "Terms used on this page"
    - **Sample**: one tissue section, with its own raw output folder (for example one Xenium Ranger `outs/` folder or one MERSCOPE region).
    - **Factor**: a spatial gene-expression program that FICTURE learns from the data. A **model** is a set of factors, named `t<width>_f<number of factors>`, for example `t24_f96`.
    - **Joint model**: one model trained on the molecules of all samples together, so factor 7 means the same thing in every sample.
    - **Projection**: applying an existing model to new data without training a new one.
    - **Sample sheet**: a tab-separated table that lists the samples, one row each.

    All terms: [How the Pipeline Works](../concepts.md#quick-reference). What each platform's `in_dir` must contain: the **Expected Input** section of its [platform page](../../reference/supported_platforms.md).

---
## 1. Choose how the samples relate

`run_together` handles several samples in three ways. Pick one before you start. This table is the one place on the site that compares them; other pages link here.

| You want | Use | What you get |
|---|---|---|
| Factors that are directly comparable across all samples (replicates, serial sections, a cohort) | `--samples sheet.tsv --out-dir OUT` | One **joint model** trained on all samples; each sample is decoded and packaged against it. |
| Each sample analysed on its own (unrelated samples processed in one batch) | `--samples sheet.tsv --out-root ROOT` | One independent run per sample, each with its own model. |
| New samples described with factors you already have (from an earlier run) | `--samples sheet.tsv --out-dir OUT --project-models EARLIER_OUT` | No training; the earlier models are projected onto the new samples. |

Points to keep in mind:

- **One platform per run.** `--platform` applies to every row of the sheet, so a joint model cannot mix, for example, Xenium and MERSCOPE samples.
- **Different gene panels.** By default a gene must be detected at least once in **every** sample to enter a joint model (`--min-ct-per-feature-prepare`, default `1`). A gene missing from one sample is left out of the model, of the pixel decode and of the cell analyses that use the model. It is still kept in the data and in the browser's gene list. If your samples use different panels and you want every gene in the model, pass `--min-ct-per-feature-prepare 0`.
- **Adding samples later.** Adding a sample to a finished joint run retrains the joint model (see [Changing a finished joint run](#changing-a-finished-joint-run)). If the earlier factors must stay fixed, project them onto the new samples instead.

Why a joint model helps: [Why use multi-sample analysis?](../../faq/why_multi-sample.md) How many samples a joint model can take, and how it behaves on very different tissues, is not covered on this site ([Known Gaps](../../faq/known_gaps.md#analysis-choices)).

---
## 2. Write the sample sheet

A multi-sample run is a single-sample run with `--samples samples.tsv` in place of `--in-dir`. The sheet is a plain text table:

- **Tab-separated.** Columns must be separated by a tab character, not spaces or commas.
- **A header row.** The first line names the columns. Column names are case-sensitive.
- **One row per sample.** The order of the columns does not matter.
- **Empty cells.** An empty cell, `-`, `.` or `NA` means "not given".

For most platforms two columns are enough: `id` and `in_dir`.

| Column | Meaning |
|---|---|
| `id` | Sample name. It is used in file and directory names, so use letters, digits, `_` and `-`, with no spaces. If omitted, the basename of `in_dir` is used. Each id must be unique. |
| `in_dir` | The platform's raw output folder for this sample. `run_together` finds the files it needs inside it, as for `--in-dir` in a single-sample run. |

A complete sheet for three Xenium sections:

```text
id	in_dir
rep1	/data/kidney/rep1/outs
rep2	/data/kidney/rep2/outs
rep3	/data/kidney/rep3/outs
```

!!! tip "Make sure the separators are tabs"
    Many editors turn a tab into spaces. Writing the sheet with `printf` avoids that:
    ```bash
    printf "id\tin_dir\n" > samples.tsv
    for s in rep1 rep2 rep3; do
      printf "%s\t/data/kidney/%s/outs\n" "${s}" "${s}" >> samples.tsv
    done
    cat -t samples.tsv   # tabs are shown as ^I
    ```

### More columns

Extra columns give a sample a file directly instead of letting `run_together` find it in `in_dir`. An explicit column always wins over what is found in `in_dir`.

| Column (accepted aliases) | Meaning |
|---|---|
| `raw_transcript` | A raw transcript file to convert, for example MERSCOPE `detected_transcripts.csv`. Not resolved against `in_dir`: give an absolute path or one relative to the directory you run the command from. |
| `transcript` (`tsv`) | A transcript file that is already in CartLoader format (the output of the ingest stage). The ingest stage is skipped for this sample. |
| `xy` (`cell_xy`) | Cell centroid file. |
| `boundaries` (`cell_boundary`, `cell_boundaries`) | Cell boundary polygons. |
| `clusters` | Cell cluster labels made outside CartLoader. |
| `mex` (`mex_dir`) | A 10x-style matrix folder (barcodes, features, matrix). |
| `cellxgene` (`cell_by_gene`) | A cell-by-gene count table, for example MERSCOPE `cell_by_gene.csv`. |
| `hne` | An H&E image for this sample. On Visium HD it is placed using the Space Ranger scale factors. |
| `dapi` | A DAPI OME-TIFF for this sample. |
| `tissue` | The tissue of this sample, read only by `--anno-deep` (AI annotation). |
| `geojson` | A polygon file in µm; only molecules inside it are kept. |

Columns that `run_together` does not recognize are ignored with a `NOTE:` or `WARNING:`, so you can keep your own bookkeeping columns (for example `donor`). Other images are not sheet columns; see [Background Images](../images.md). The full column list, including Stereo-seq and matrix-file columns, is in [Specifying Inputs](../../reference/run_together_inputs.md).

A sheet that mixes sources, one sample per row. This one is for a MERSCOPE run (`--platform merfish`), where the `cellxgene` column is read; a column that the chosen platform does not read (`cellxgene` on `10x_xenium`, for example) is ignored with a `WARNING:`:

```text
id	in_dir	transcript	boundaries	cellxgene
rep1	/data/rep1
rep2		/data/rep2/transcripts.tsv.gz	/data/rep2/bounds.csv.gz
rep3	/data/rep3			/data/rep3/cell_by_gene.csv
```

---
## 3. Run a joint model

```bash
cartloader run_together \
    --platform 10x_xenium \
    --samples samples.tsv \
    --out-dir /path/to/output/kidney-cohort \
    --threads 8 -j 3 --max-ram-gb 32
```

No `--width` or `--n-factor` is given, so the profile defaults apply: 12 µm hexagons and three joint models with 12, 24 and 48 factors ([why](../concepts.md#choosing-width-and-n-factor)).

| Option | Meaning |
|---|---|
| `--platform` | The platform profile, applied to every sample. See [Supported Platforms](../../reference/supported_platforms.md). |
| `--samples` | The sample sheet. |
| `--out-dir` | One output directory shared by all samples. Sharing it is what makes the model joint. Its basename (`kidney-cohort`) names the run. |
| `-j` | How many steps run at the same time. Samples are ingested and packaged in parallel. |
| `--threads` | Threads given to each step. `-j` and `--threads` multiply: `-j 3 --threads 8` can keep about 24 cores busy. |
| `--max-ram-gb` | Memory target, in GB, of each memory-hungry job. Without it each pixel decode job aims at 64 GB, and up to `-j` of them run at once. Keep `-j` × `--max-ram-gb` below the memory of the machine (here 3 × 32 = 96 GB). See [How to speed up runs](../../faq/speed_up_runs.md). |

Add `--dry-run` first: it writes the plan (`run_together.mk`, `run_together.resolved.json`) and prints every command without running anything. It also checks that every sample has its input files.

With Docker, mount the directories that hold the sheet, the inputs and the output, and use the **container** paths on the command line and inside the sheet:

```bash
docker run --rm -v /data:/data hyunminkang/cartloader:latest \
    run_together --platform 10x_xenium \
    --samples /data/kidney/samples.tsv --out-dir /data/output/kidney-cohort \
    --threads 8 -j 3 --max-ram-gb 32
```

To keep a log, to fix the ownership of files written by the container on Linux, and to pass credentials for an upload, see [Docker-specific problems](../../faq/troubleshooting.md#docker).

### What a joint run does

Every [stage](../concepts.md#at-a-glance) of a single-sample run runs, but the factor analysis is shared. The plan fans in on the joint model, then fans back out per sample:

```text
ingest (sample 1) ─┐                               ┌─► package sample 1 ─► images 1 ─► publish 1
ingest (sample 2) ─┼─► FICTURE (one joint model) ──┼─► package sample 2 ─► images 2 ─► publish 2
ingest (sample 3) ─┘   cell analyses (all samples) └─► package sample 3 ─► images 3 ─► publish 3
```

| Stage | In a joint run |
|---|---|
| `ingest` | Converts each sample's transcripts to `tsv/<id>/`, in parallel. |
| `ficture-hex` | One `run_ficture2_multi` call: tiles every sample, builds hexagons from all of them, trains each model once on the pooled hexagons, then runs the pixel decode of each sample against the shared model. |
| `ficture-cells` | One `run_ficture2_multi_cells` call per cell analysis, over all samples, when cell inputs are available. |
| `cartload` | One `run_cartload2_multi` call packages every sample into its own folder and writes the shared factor files and `multi-catalog.yaml`. |
| `images`, `anno`, `upload` | Per sample, as in a single-sample run. |

### Filters

The gene filters are the same as for one sample: an ingest filter removes control probes from the data, and a model filter keeps predicted, mitochondrial and ribosomal protein genes out of the models. Both, with their patterns and flags, are in [Ingest filters and model filters](../concepts.md#feature-filters). Two points matter more in a joint run:

- **A gene must be present in every sample** to enter the joint model (`--min-ct-per-feature-prepare`, default `1`), and needs a total count of at least 20 over all samples (`--min-ct-per-feature-hexagon`).
- **The model filter is case-sensitive.** `Rps` and `Rpl` match mouse-style names (`Rps6`) but not human ones (`RPS6`), so on human data only `MT-` genes are kept out of the models by default. To exclude human ribosomal genes as well, pass for example `--exclude-feature-regex '^(MT-|RPS|RPL)'`.

---
## 4. Check the run

{%
  include-markdown "../../../includes/includemd_vigenettes_check_run.md"
%}

A joint run writes the same four directories as a single-sample run (`tsv/`, `fic/`, `mk/`, `cartl/`). What differs: `fic/` holds the joint models at the top and each sample's results under `fic/samples/<id>/`, and `cartl/` holds one packaged directory per sample, named `<run name>-<id>` (the run name is the `--out-dir` basename, so `kidney-cohort-rep1` here), plus the shared factor files and `multi-catalog.yaml`. The full listing of a two-sample run and its `multi-catalog.yaml` are in [Understanding Your Results](../results.md#joint-runs-of-several-samples).

### Where the joint model, DE and colours are

For a model `t24_f96`, the joint files sit at the top of `fic/`:

| File | What it is |
|---|---|
| `fic/t24_f96.model.tsv` | The model: one row per gene, one column per factor. This is the file other runs reuse with `--project-models`. |
| `fic/t24_f96.bulk_chisq.tsv` | Differential expression: genes enriched in each factor (`gene`, `factor`, `Chi2`, `pval`, `FoldChange`, `gene_total`, `log10pval`). |
| `fic/t24_f96.cmap.tsv` | The colour of each factor (`R`, `G`, `B`, `Color_hex`, `Name`), shared by all samples. |
| `fic/t24_f96.factor.info.tsv` and `.html` | One row per factor: colour, weight, and top genes ranked three ways. Open the `.html` in a browser. |
| `fic/t24_f96.umap.png` | UMAP of the hexagons from all samples, coloured by factor. |
| `fic/ficture.multi.params.json` | The manifest listing the samples and models. `--project-models` and packaging read it. |

Per sample, under `fic/samples/<id>/`:

| File | What it is |
|---|---|
| `<id>.t24_f96_pixel.png` | Image of this sample's pixel decode. The quickest way to look at a result without CartoScope. |
| `<id>.t24_f96_pixel.factor.info.html` | Factor summary computed on this sample alone. |
| `<id>.t24_f96.umap.png` | UMAP of this sample's hexagons. |

File formats: [FICTURE analysis reference](../../reference/run_ficture2_multi.md). Packaged files: [Multi-sample packaging reference](../../reference/run_cartload2_multi.md).

Upload `cartl/` as one unit so that the relative paths in `multi-catalog.yaml` keep working.

---
## 5. Worked example: five human cortex MERFISH sections { #worked-example-five-human-cortex-merfish-sections }

This example trains one joint model on five sections of developing human occipital cortex (gestational week 20) from [Walsh et al. Nature 2025](https://www.nature.com/articles/s41586-025-09010-1), measured with MERFISH.

### Download the data

The source data is about 8 GB to download and 29 GB unzipped.

```bash
# Define the work directory
work_dir=/path/to/work/directory
mkdir -p ${work_dir}/raw
cd ${work_dir}/raw

sample_ids=(FB080_O1a FB080_O1b FB080_O1c FB080_O1d FB121_O1)
for s in "${sample_ids[@]}"; do
  curl -L -o ${s}.zip "https://zenodo.org/records/15127709/files/${s}.zip?download=1"
  # or: wget -O ${s}.zip "https://zenodo.org/records/15127709/files/${s}.zip?download=1"
done

# The FB080_O1* archives hold their files at the top level; FB121_O1 has its own folder
for s in FB080_O1a FB080_O1b FB080_O1c FB080_O1d; do
  unzip ${s}.zip -d ${s}
done
unzip FB121_O1.zip -x '__MACOSX/*'
```

Each sample now has its own folder, `raw/<sample_id>/`, holding `detected_transcripts.csv`, `cell_metadata.csv` and `cell_by_gene.csv`.

??? info "Format of `detected_transcripts.csv`"
    ```text
    ,barcode_id,global_x,global_y,global_z,x,y,fov,gene,transcript_id,cell_id
    36,0,154.75854,8197.335,0.0,1790.1895,303.81055,0,HS3ST1,ENST00000002596,224295401131100634
    53,0,157.40007,8211.97,0.0,1814.648,439.31885,0,HS3ST1,ENST00000002596,-1
    76,0,154.28473,8230.835,0.0,1785.8022,614.0,0,HS3ST1,ENST00000002596,224295401131100700
    ```

    * Column 1: unique numeric index for each transcript within a field of view (non-consecutive, ascending).
    * `barcode_id`: zero-based index of the transcript barcode in the codebook; forms a composite key with `fov`.
    * `global_x`: transcript x coordinate (µm) in the experimental region; may be negative due to alignment.
    * `global_y`: transcript y coordinate (µm) in the experimental region; may be negative due to alignment.
    * `global_z`: zero-based z-position index.
    * `x`: x coordinate of the transcript (µm) within the field of view.
    * `y`: y coordinate of the transcript (µm) within the field of view.
    * `fov`: zero-based field-of-view index; forms a composite key with `barcode_id`.
    * `gene`: gene name.
    * `transcript_id`: unique identifier for the transcript.
    * `cell_id`: identifier of the cell the transcript was assigned to (`-1` when unassigned).

    The `merfish` profile reads `global_x`, `global_y` and `gene`, and carries `cell_id` along for the cell analysis. The coordinates are already in µm, so no scaling is needed. Every file the profile reads is described under [MERSCOPE: Expected Input](../../reference/platforms/merscope.md#expected-input).

### Write the sample sheet

From `${work_dir}`, write a sheet that points each sample at its raw transcript file:

```bash
cd ${work_dir}
sample_ids=(FB080_O1a FB080_O1b FB080_O1c FB080_O1d FB121_O1)
printf "id\traw_transcript\n" > samples.tsv
for s in "${sample_ids[@]}"; do
  printf "%s\traw/%s/detected_transcripts.csv\n" "${s}" "${s}" >> samples.tsv
done
cat samples.tsv
```

The result (columns separated by tabs):

```text
id	raw_transcript
FB080_O1a	raw/FB080_O1a/detected_transcripts.csv
FB080_O1b	raw/FB080_O1b/detected_transcripts.csv
FB080_O1c	raw/FB080_O1c/detected_transcripts.csv
FB080_O1d	raw/FB080_O1d/detected_transcripts.csv
FB121_O1	raw/FB121_O1/detected_transcripts.csv
```

The paths are relative, so run the next command from `${work_dir}`.

### Run

```bash
cd ${work_dir}
cartloader run_together \
  --platform merfish \
  --samples samples.tsv \
  --out-dir ./out/walsh2025-human-cortex-fb080-O1 \
  --width 24 \
  --n-factor 96,192 \
  --threads 8 -j 5
```

| Option | Meaning in this example |
|---|---|
| `--platform merfish` | The MERFISH / MERSCOPE profile: reads `detected_transcripts.csv` with coordinates in µm. |
| `--samples samples.tsv` | The five sections above. |
| `--out-dir ./out/walsh2025-human-cortex-fb080-O1` | The shared output folder. Its basename names the run, the packaged folders (`walsh2025-human-cortex-fb080-O1-<id>`) and, by default, the upload collection. |
| `--width 24` | Train on 24 µm hexagons (the default is 12). |
| `--n-factor 96,192` | Train two joint models, `t24_f96` and `t24_f192` (the default is `12,24,48`). |
| `--threads 8 -j 5` | Up to five steps at once (one per sample during ingest and packaging), 8 threads each. Set `-j` × `--threads` close to your number of CPU cores. |

This example keeps 24 µm hexagons and 96 and 192 factors because this walkthrough has used them since its first version; they are not a recommendation. For your own data start from the defaults ([Choosing `--width` and `--n-factor`](../concepts.md#choosing-width-and-n-factor)).

!!! note "Machine size"
    Each pixel decode job aims to stay under `--max-ram-gb` (default 64 GB), and with `-j 5` up to five of them may run at once. Lower `-j` or `--max-ram-gb` on a smaller machine. Runtime, peak memory and disk use of this run have not been measured ([Known Gaps](../../faq/known_gaps.md#runtime-memory-and-disk)).

With Docker, mount the work directory and make it the working directory (`-w /data`), so the relative paths in the sheet resolve inside the container:

```bash
docker run --rm -v ${work_dir}:/data -w /data hyunminkang/cartloader:latest \
  run_together \
  --platform merfish \
  --samples samples.tsv \
  --out-dir ./out/walsh2025-human-cortex-fb080-O1 \
  --width 24 \
  --n-factor 96,192 \
  --threads 8 -j 5
```

### What happens

1. **Ingest**: each `detected_transcripts.csv` is converted to `out/walsh2025-human-cortex-fb080-O1/tsv/<id>/`. Blanks and other technical probes are dropped here (see [Filters](#filters)).
2. **Joint factor analysis**: the five sections are tiled and pooled, `t24_f96` and `t24_f192` are trained once on all of them, and the pixel decode runs for each section. `MT-` genes are left out of the models but stay in the data; human ribosomal genes (`RPS*`, `RPL*`) are not excluded by default (see [Filters](#filters)).
3. **Cells**: each sheet row gives only a transcript file, so cells are formed from the transcripts' `cell_id` column, and their factors come from the model with the most factors (`t24_f192`).
4. **Packaging**: each section goes to `out/walsh2025-human-cortex-fb080-O1/cartl/walsh2025-human-cortex-fb080-O1-<id>/`, next to a `multi-catalog.yaml` that links them.

The joint models are `fic/t24_f96.*` and `fic/t24_f192.*`, and each section's maps are `fic/samples/<id>/<id>.t24_f96_pixel.png` and `<id>.t24_f192_pixel.png`.

!!! tip "Use the vendor's cells instead"
    Each `raw/<id>/` folder also has `cell_metadata.csv` (cell centroids) and `cell_by_gene.csv` (counts per cell). To use them, give the folder as `in_dir` instead of naming the transcript file:
    ```bash
    printf "id\tin_dir\n" > samples.tsv
    for s in "${sample_ids[@]}"; do
      printf "%s\traw/%s\n" "${s}" "${s}" >> samples.tsv
    done
    ```
    The profile then finds `detected_transcripts.csv`, `cell_metadata.csv` and `cell_by_gene.csv` in each folder, and builds cells from the cell-by-gene table rather than from the transcripts' `cell_id` column.

### A published result

<div class="grid cards generic" markdown>

-   ![Interactive Exploration](../../images/multisample_vigenettes/multi-sample_results.png)

    ---

    #### View/Explore

    A published analysis of these five sections is available in CartoScope. It was **produced with earlier settings**, before the current `run_together` defaults, so a new run will not match it exactly.

    [Explore in CartoScope](https://v3o-main.carto-scope.org/datasets?collections=multi-sample+analysis+of+human+occipital+cortex+%28gw20%29+development){ .md-button .md-button--primary .button-tight-small }

</div>

---
## 6. Publish { #publishing-a-joint-run }

Publishing is off by default. [Share and Publish](../publish.md) explains the upload path, the options, the Docker form, AI annotation, and what is known about opening the result in CartoScope. Only what is specific to a joint run is listed here:

```bash
cartloader run_together \
    --platform merfish \
    --samples samples.tsv \
    --out-dir ./out/walsh2025-human-cortex-fb080-O1 \
    --width 24 --n-factor 96,192 --threads 8 -j 5 \
    --s3-upload --s3-prefix s3://your-bucket/cartloader
```

- **Where it goes.** Each sample's packaged directory is uploaded to `<s3-prefix>/batch=<YYYY_MM>/<collection>/<catalog id>/` (here the catalog id is `<run name>-<id>`), and `multi-catalog.yaml` with the shared factor files to `<s3-prefix>/batch=<YYYY_MM>/<collection>/`, so the catalog's relative paths still resolve. For the command above:
    ```text
    s3://your-bucket/cartloader/batch=2026_12/walsh2025-human-cortex-fb080-O1/multi-catalog.yaml
    s3://your-bucket/cartloader/batch=2026_12/walsh2025-human-cortex-fb080-O1/walsh2025-human-cortex-fb080-O1-FB080_O1a/
    ...
    ```
- **Use your own bucket.** Always pass `--s3-prefix`; the default is the maintainers' bucket.
- **Collection and batch.** `--collection` defaults to the `--out-dir` basename; `--batch` defaults to the current year and month. Pass the original `--batch` when you re-upload in a later month.
- **Share one sample.** Each sample folder in `cartl/` is self-contained, so a single sample can be uploaded on its own, for example with `cartloader upload_aws --in-dir out/walsh2025-human-cortex-fb080-O1/cartl/walsh2025-human-cortex-fb080-O1-FB080_O1a --s3-dir s3://your-bucket/cartloader/FB080_O1a`. See [upload_aws](../../reference/upload_aws.md).
- **AI annotation.** The shared factors are annotated once and the labels copied into every sample. The number of requests grows with the number of factors: with `--anno`, one per factor of every model (288 for the two models of the worked example, plus one per cell cluster); with `--anno-deep`, one per model and per cell analysis. With `--anno-deep`, a `tissue` column in the sheet gives each sample its own tissue; `--tissue` is the fallback for samples without one. `--organism` is required. See [AI annotation](../publish.md#ai-annotation-optional).
- **Zenodo** takes one packaged directory per deposition and does not carry `multi-catalog.yaml` ([details](../publish.md#joint-runs)).

---
## Visium HD sections

On Visium HD, give each section's Space Ranger `outs/` folder as `in_dir`, and its full-resolution H&E image in an `hne` column. The profile then also packages the 8 µm and 16 µm square bins, the Space Ranger cells and the H&E layer for each section. No public multi-section Visium HD example is given here, so the sheet below is a template for your own data:

```text
id	in_dir	hne
section1	/data/visiumhd/section1/outs	/data/visiumhd/section1/section1_tissue_image.tif
section2	/data/visiumhd/section2/outs	/data/visiumhd/section2/section2_tissue_image.tif
```

```bash
cartloader run_together \
    --platform 10x_visium_hd \
    --samples samples.tsv \
    --out-dir /data/visiumhd/out/vhd-cohort \
    --threads 4 -j 4
```

- The `hne` image must be the full-resolution microscope image that was given to Space Ranger, with a name ending in `.tif`, `.tiff`, `.btf`, `.tf8` or `.png`, and given as a full path to a file that exists (a missing file stops planning with `ERROR: sample <id>: H&E image not found: ...`). Which file that is, and what goes wrong with another image are explained once, on the platform page: [Which image is the H&E?](../../reference/platforms/visium_hd.md#which-image-is-the-he)
- What each `outs/` folder must contain: [Visium HD: Expected Input](../../reference/platforms/visium_hd.md#expected-input).
- No `--width` or `--n-factor` is given, so the defaults apply (12 µm, 12/24/48 factors).

A complete single-section walkthrough is the [Visium HD Full Run](./visiumhd.md).

---
## Independent samples in one batch: `--out-root`

For many **unrelated** samples, each with its own model, use `--out-root` instead of `--out-dir`:

```bash
cartloader run_together \
    --platform 10x_xenium \
    --samples samples.tsv \
    --out-root /path/to/output/2026_07 \
    --threads 4 -j 6
```

Each row becomes a complete single-sample run in `<out_root>/<id>/`, with its own `tsv/`, `fic/` and `mk/`, and its packaged folder at `<out_root>/<id>/cartl/<id>/`. One plan (`<out_root>/run_together.mk`) drives them all, so `-j` runs samples in parallel. There is no `multi-catalog.yaml`, and factor numbers mean different things in different samples. With `--s3-upload`, the collection name defaults to the `--out-root` basename (`2026_07` here).

---
## Project an existing model onto new samples

Projection applies the models of an earlier run to new samples without training. Use it to add sections to a study whose factors are already named or published, or to describe a new cohort with a reference model.

Point `--project-models` at the earlier run's output directory (or its `fic/` folder):

```bash
cartloader run_together \
    --platform merfish \
    --samples new_samples.tsv \
    --out-dir ./out/cortex-new-sections \
    --project-models ./out/walsh2025-human-cortex-fb080-O1 \
    --threads 8 -j 4
```

- Every model listed in the earlier run's `fic/ficture.multi.params.json` is reused (here `t24_f96` and `t24_f192`), at the width it was trained with unless you pass `--width`.
- Ingest, the pixel decode, cell analyses and packaging run as usual on the new samples; only training is skipped.
- `--project-models` cannot be combined with `--n-factor`, since the factor counts come from the models.
- `--min-ct-per-feature-prepare` and `--min-ct-per-feature-hexagon` do not apply to projection: the genes are those of the model.
- The earlier directory can also come from a single-sample run.
- To reuse only some of the models, list them in a `--config` instead; see [Customizing a Run](../customize.md#project).
- Projecting onto samples with a different gene panel is not covered ([Known Gaps](../../faq/known_gaps.md#analysis-choices)).

---
## Changing a finished joint run

Rerunning the same command resumes a run: finished stages are skipped. What happens when you change something:

| Change | What happens | What to do |
|---|---|---|
| Add a row to the sheet | The new sample is ingested. Because the pooled hexagons change, every joint model is **trained again** on all samples, and every sample is decoded and packaged again. (Steps inside a stage are kept only while their inputs are unchanged; here they change.) Factor numbers and colours can change, so earlier uploads of this run go out of date. | Fine if the run is still in progress. If the earlier factors must stay fixed, run the new samples in a new `--out-dir` with `--project-models`. |
| Remove a row from the sheet | Nothing is retrained: the done flags do not depend on the sheet, so the joint model still includes the removed sample, and its files stay on disk. | Start a new `--out-dir`. |
| Change `--n-factor`, `--width` or a filter | Not detected: the done flags do not record settings, so the stage is not rerun. | Delete the done flag of the earliest affected stage, and only that one (later stages rerun by themselves), or use `--restart`. See [How a finished run reacts to a change](../customize.md#finished-run). |
| One sample fails | The run stops at that step. | Fix the input and rerun the same command; finished steps are not repeated. See [Troubleshooting](../../faq/troubleshooting.md). |

More recipes (adding a model to a finished run, rebuilding only the packaging): [Customizing a Run](../customize.md).

---
## Different inputs per sample: a JSON config

Use a `--config` JSON when samples need inputs a sheet cannot express (for example their own `images` list), or to change run-wide settings beyond the command-line flags. Per-sample inputs go in `samples` entries; run-wide blocks such as `cartload` sit at the top level. A joint run packages all samples with one `run_cartload2_multi` call, so packaging settings apply to every sample:

```jsonc
{
  "cartload": { "bin_count": 300 },
  "samples": [
    { "id": "rep3", "in_dir": "/data/kidney/rep3/outs",
      "hne": "/data/kidney/rep3/he.ome.tif" }
  ]
}
```

!!! warning "Samples from the config and the sheet are combined"
    `samples` entries in the JSON are added to the rows of `--samples`, and sample ids must be unique: a sample listed in both stops the run with an error. List each sample in only one place.

Unknown keys abort the run, so a typo is caught instead of silently ignored. Every key is listed in [Specifying Inputs](../../reference/run_together_inputs.md).

---
## Next steps

- Customize models, filters and packaging: [Customizing a Run](../customize.md).
- Read the layers of a finished run: [Understanding Your Results](../results.md).
- Full option and configuration reference: [`run_together` reference](../../reference/run_together.md) and [Specifying Inputs](../../reference/run_together_inputs.md).
- The files each platform expects: [Supported Platforms](../../reference/supported_platforms.md), the index of every platform page's Expected Input section.

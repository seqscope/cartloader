# How the Pipeline Works

`cartloader run_together` turns the raw output of a spatial transcriptomics instrument into a set of map layers that CartoScope can display. You give it one command. It works out the steps for your platform, writes them into a Makefile, and runs them in order.

This page explains what happens inside that one command: the steps (called **stages**), what each one does, how you can change it from `run_together`, and where its files go. It also defines the words used across the rest of this site, such as *factor*, *hexagon width* and *model id*.

You do not need this page to run your first dataset. Read it when a tutorial uses a term you do not know, when you want to change a default, or when a run stops and you need to know which step failed.

---
## The pipeline at a glance { #at-a-glance }

```text
 raw instrument output (a folder, or named files)
        │
        ▼
 ingest ──────────────► OUT/tsv/<sample id>/        one molecule table per sample
        │
        ▼
 ficture-hex ─────────► OUT/fic/                    tiles, hexagons, factor models,
        │                                           pixel decode, UMAP
        ▼
 ficture-cells ───────► OUT/fic/                    cell analyses (when cell inputs exist)
        │
        ▼
 cartload ────────────► OUT/cartl/<catalog id>/     PMTiles layers + catalog.yaml
        │
        ▼
 images ──────────────► OUT/cartl/<catalog id>/     adds image and imported layers
        │
        ▼
 anno     (opt-in) ───► OUT/cartl/<catalog id>/     AI labels for factors
        │
        ▼
 upload   (opt-in) ───► <s3-prefix>/batch=<YYYY_MM>/<collection>/<catalog id>/
```

`OUT` is the directory you pass as `--out-dir`. The same stages, in the same order:

| Stage (name for `--only` / `--skip`) | Command it runs | What it does | Writes to | Done flag in `OUT/mk/` |
|---|---|---|---|---|
| `ingest` | [`sge_convert`](../reference/sge_convert.md); [`reformat_cosmx`](../reference/reformat_cosmx.md) on CosMx; `reformat_atera` on Atera; SAW then `sge_convert` on Stereo-seq | Reads the raw files and writes one standard molecule table per sample | `tsv/<sample id>/` | `sge.<sample id>.done`; also `parquet2csv.<sample id>.done` when a `.parquet` cell file or raw transcript file is converted to CSV first |
| `ficture-hex` | [`run_ficture2_multi`](../reference/run_ficture2_multi.md) | Tiles the molecules, builds hexagons, trains the factor models, decodes every pixel, draws UMAPs | `fic/` | `ficture.done` |
| `ficture-cells` | [`run_ficture2_multi_cells`](../reference/run_ficture2_multi_cells.md), once per cell analysis | Groups molecules into cells, projects the model onto them, clusters the cells, decodes pixels with the clusters | `fic/` | `cells.done`; `cellfit.done` with `--cell-fit` |
| `cartload` | [`run_cartload2`](../reference/run_cartload2.md) (one sample) or [`run_cartload2_multi`](../reference/run_cartload2_multi.md) (joint run) | Packages molecules, factors and cells into PMTiles and writes `catalog.yaml` | `cartl/<catalog id>/` | `cartload.<sample id>.done` (joint run: `cartload.done`); with `--cell-fit` also `cartload.<sample id>.cellfit.done` (joint run: `cartload.cellfit.done`) |
| `images` | [`import_image`](../reference/import_image.md) and the H&E importer; on Visium HD [`import_visiumhd_square`](../reference/import_square.md) and [`import_visiumhd_cell`](../reference/import_cell.md); on a joint Xenium run `import_xenium_cell` | Adds background images and the platform's own cell or bin results as extra layers | `cartl/<catalog id>/` | `images.<sample id>.done` |
| `anno` (opt-in, `--anno` or `--anno-deep`) | [`anno_cartload_folder`](../reference/anno_cartload_folder.md) | Asks a large language model to suggest a label for each factor | `cartl/<catalog id>/` | `anno.<sample id>.done` (joint run: `anno.done`) |
| `upload` (opt-in, `--s3-upload`) | `aws s3 sync` | Copies each packaged directory to Amazon S3 | your S3 bucket | `upload.<sample id>.done`; on a joint run also `upload.multi-catalog.done` |

Three things to know when you read this table:

- **Each stage waits for the done flag of the stage above it.** When a stage runs again, every stage below it runs again too.
- **A stage that has nothing to do is left out.** For example, `ficture-cells` is skipped when no cell input is found, and `images` is skipped when there are no images to add. The next stage then waits for the one before.
- **Names.** The earlier stage names `ficture` and `cells` are still accepted for `ficture-hex` and `ficture-cells`, and the done flags keep them (`ficture.done`, `cells.done`). With `--out-root`, each sample's flags are in `<out-root>/<sample id>/mk/`.

The exact commands each stage runs, including the helper steps, are listed in the [`run_together` reference](../reference/run_together.md#what-each-stage-runs).

### Files at the top of the output directory

Besides the stage directories, every run writes three things directly under `OUT/`:

| Path | What it is |
|---|---|
| `run_together.mk` | The Makefile that `run_together` wrote and ran. Each stage is one or more targets in it. |
| `run_together.resolved.json` | The full settings of the run after the profile, your `--config` and your command-line flags were combined. Open it to check which value was actually used. |
| `mk/` | The done flags: one empty file per finished step (the last column of the table above). |

A finished single-sample Xenium run looks like this (listing from a small test run; your sample and catalog names will differ):

??? note "Directory layout of a finished single-sample run"

    ```text
    OUT/
    ├── run_together.mk
    ├── run_together.resolved.json
    ├── mk/
    │   ├── sge.rep1.done
    │   ├── ficture.done
    │   ├── cells.done
    │   └── cartload.rep1.done
    ├── tsv/
    │   ├── in_list.tsv                     # sample id -> molecule table, read by ficture-hex
    │   ├── in_xy.cartloader.tsv            # per-analysis lists of cell input files
    │   ├── in_boundaries.cartloader.tsv
    │   └── rep1/
    │       ├── transcripts.unsorted.tsv.gz # the molecule table
    │       ├── feature.clean.tsv.gz        # molecules per gene
    │       ├── coordinate_minmax.tsv       # x/y range in µm
    │       └── xy.png                      # picture of all molecules (on some platforms)
    ├── fic/
    │   ├── t12_f24.model.tsv               # one set of files per model ...
    │   ├── t12_f24.factor.info.html
    │   ├── cartloader.*                    # ... and per cell analysis
    │   └── samples/rep1/                   # per-sample hexagons, decode and UMAP
    └── cartl/
        └── OUT-rep1/                       # the packaged directory: deploy this
            ├── catalog.yaml
            ├── genes_all.pmtiles
            ├── genes_bin1.pmtiles ...
            ├── t12-f24.pmtiles
            └── ...
    ```

For a file-by-file listing of a real run, and which file to open first, see [Understanding Your Results](results.md).

---
## Basic terms { #basic-terms }

These words appear in every tutorial.

**Sample.** One tissue section, as one instrument run produced it. Each sample has a short **sample id** (for example `rep1`). A single-sample run that names no id uses `rep1`; set another with `--id`.

**Molecules and the SGE.** Every platform reports where it detected each RNA molecule and which gene it came from. CartLoader calls this table of positions the **SGE** (spatial digital gene expression). On bin-based platforms such as Visium HD, one row is one gene in one small bin, with a count, rather than one molecule.

**Platform and profile.** `--platform` names your instrument (`10x_xenium`, `10x_visium_hd`, `cosmx_smi`, `merfish`, `stereoseq`, `seqscope`, `illumina`, `10x_atera`, or `generic`). Each platform has a built-in **profile**: a JSON file of defaults stored in the CartLoader repository at `assets/run_together_profiles/<platform>.json`. The profile says which files to look for, how to read them, which cell analyses and images to add, and the default FICTURE and packaging settings. You change profile values with command-line flags or with a `--config` JSON file. A command-line flag wins over `--config`, which wins over the profile. See [Specifying Inputs](../reference/run_together_inputs.md) for the few exceptions. [How Each Platform Is Configured](../reference/platform_profiles.md) lists what each profile sets and shows every platform's run written as a `generic` run.

**Role.** A named kind of input file. The molecule table is the `transcript` role. Cell centroids are `xy`, cell outlines are `boundaries`, precomputed cell clusters are `clusters`, and a cell-by-gene matrix is `mex` (or `cellxgene` for a CSV). Given `--in-dir`, the profile finds each role's file by its standard name. With a sample sheet, each role is a column. With single files, each role has its own flag (for example `--in-cell-boundary`).

**Stage.** One step of the pipeline, as in the table above. Run part of a pipeline with `--only` or `--skip`, for example `--only cartload` or `--skip images,anno`.

**Done flag.** An empty file in `OUT/mk/` written when a step finishes. Running the same command again skips every step whose flag exists, so an interrupted run resumes where it stopped. The flags do not record settings: after you change a setting, delete the done flag of the earliest stage the setting affects (the later stages then rerun on their own), or add `--restart` to rebuild everything. See [How a finished run reacts to a change](customize.md#finished-run).

---
## The stages, one by one { #stages }

### 1. Ingest: one standard molecule table per sample { #ingest }

Every instrument writes its results in its own format and units. The ingest stage reads them and writes one table per sample in a common layout, with coordinates converted to micrometres (µm). Every later stage reads only this table, so the rest of the pipeline is the same on every platform.

The table, `tsv/<sample id>/transcripts.unsorted.tsv.gz`, is tab-separated. It has the columns `X`, `Y` (µm), `gene` and `count`, and on platforms that assign molecules to cells a fifth column, `cell_id`. Platforms may keep extra columns after these. The first lines of a Xenium table look like this (from a test dataset with made-up gene names):

```text
X       Y       gene    count   cell_id   z_location  overlaps_nucleus  nucleus_distance
0.00    1.08    Gene199 1       c00x00-1  5.00        0                 1.00
0.00    17.00   Gene65  1       c00x01-1  5.00        0                 1.00
```

Ingest also writes `feature.clean.tsv.gz` (the number of molecules per gene) and `coordinate_minmax.tsv` (the x and y range). On the `10x_xenium`, `10x_visium_hd`, `seqscope` and `illumina` profiles it also draws `xy.png`, a picture of every molecule. Open `xy.png` first: if the tissue shape looks wrong, nothing after it will be right. To get the picture on another profile, see [the orientation FAQ](../faq/background_image_orientation.md).

How ingest reads each platform:

| `--platform` | Ingest step | Notes |
|---|---|---|
| `10x_xenium` | `sge_convert` | Reads `transcripts.csv.gz` from `--in-dir`, or `transcripts.parquet` when there is no `.csv.gz`. Molecules already carry a cell id. |
| `10x_visium_hd` | `sge_convert` | Reads the 2 µm bins under `binned_outputs/square_002um/`. |
| `cosmx_smi` | `reformat_cosmx` | Turns the CosMx flat-file export into the molecule table plus cell centroid and outline files. |
| `merfish` | `sge_convert` | Reads `detected_transcripts.csv`. Cell ids are added from the cell outlines when they are given. |
| `stereoseq` | SAW, then `sge_convert` | Needs the SAW program (`--saw`) to expand the binary `.gef` files. |
| `seqscope`, `illumina`, `generic` | `sge_convert` | See each platform page. `generic` reads any CSV or TSV with x, y and gene columns. |
| `10x_atera` | `reformat_atera` | Reads the three `.zarr.zip` stores of an Atera bundle. See the [Atera page](../reference/platforms/atera.md). |

Settings you can change from `run_together` at this stage: which genes are dropped (the [ingest filters](#feature-filters)), the coordinate unit (`--units-per-um`), random jitter for bin-based data (`--jitter-xy`), a polygon to keep only part of the tissue (`--geojson`), and the column names of a raw CSV (`--colname-transcript-*`). Each platform page has an **Expected Input** section that lists the files, columns and units it reads; [Supported Platforms](../reference/supported_platforms.md) is the index.

If you already have a molecule table in this layout, pass it with `--in-transcript` and ingest is skipped for that sample.

### 2. Tiling { #tiling }

*Part of the `ficture-hex` stage.*

The molecule table can hold hundreds of millions of rows. Tiling cuts the tissue into square tiles and rewrites the molecules tile by tile, with an index file, so that later steps can read one area at a time and run in parallel.

- **Control:** `--tile-size` (µm; default 500, raised automatically for wide hexagons, for example to 600 for `--width 48`) and `--tile-buffer`. You rarely need either.
- **Writes:** `fic/samples/<sample id>/<sample id>.tiled.tsv` and `.tiled.index`, plus the gene lists `fic/multi.features.tsv` and `fic/multi.union_features.tsv`.

### 3. Hexagons { #hexagons }

*Part of the `ficture-hex` stage.*

To learn which genes tend to occur together, FICTURE first needs units larger than a single molecule. It lays a grid of regular **hexagons** over the tissue and adds up the molecules of each gene inside each hexagon. A hexagon is a local sample of the tissue, not a cell: it ignores cell borders.

The **hexagon width** is the distance between two opposite flat sides, in µm. You set it with `--width`; the default on every profile is `12`. A hexagon of width *w* covers about 0.87 × *w*² µm², so a 12 µm hexagon covers about 125 µm² and an 18 µm hexagon about 281 µm².

Hexagons with a total count below 50 are dropped (below 100 on `cosmx_smi`). Change that with `--min-ct-per-unit-hexagon`.

- **Writes:** `fic/samples/<sample id>/<sample id>.hex_<width>.txt` (one row per hexagon) and the joint hexagon file `fic/multi.hex_<width>.txt`.
- **Option:** `--segment-10x` also writes each hexagon file as a 10x-style matrix (`fic/samples/<sample id>/<sample id>.hex_<width>.mex/`), for use with tools designed for 10x data.

### 4. LDA training: learning the factors { #lda-training }

*Part of the `ficture-hex` stage.*

**FICTURE** is the method CartLoader uses to find spatial patterns without drawing cell outlines first ([Si et al., *Nature Methods* 2024](https://www.nature.com/articles/s41592-024-02415-2)). CartLoader runs its successor, **FICTURE2** ([Si et al., *bioRxiv* 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13734110/)), through the **punkst** software (hence stage commands such as `run_ficture2_multi`). See [What is FICTURE?](../faq/ficture.md).

FICTURE fits a topic model, **latent Dirichlet allocation (LDA)**, to the hexagons. LDA describes every hexagon as a mixture of a fixed number of **factors**.

**Factor.** A gene expression program that the model learns from the data: a set of genes that tend to be detected together in the same places. A factor often matches a cell type, but it can also be a cell state, a part of a cell, or a tissue region. Factors are numbered from `0`. Each gets a colour, and CartoScope shows it as a coloured area on the tissue.

**Number of factors.** How many factors the model learns, set with `--n-factor`. The default on every profile is `12,24,48`, which trains three models.

**Model.** The result of one training run: a table of how strongly each gene belongs to each factor. `--width` and `--n-factor` both accept comma-separated lists, and **one model is trained for every combination**. `--width 12,18 --n-factor 12,24` trains four models.

Genes that would dominate or distort the model are kept out of the fitting, though not out of the data. By default these are predicted genes (`Gm` followed by a digit), mitochondrial genes (`MT-`, `mt-`) and ribosomal protein genes (`Rps`, `Rpl`). See [ingest filters and model filters](#feature-filters).

- **Writes, per model:** `fic/<model id>.model.tsv` (the model), `fic/<model id>.factor.info.html` and `.tsv` (a summary table with the top genes of each factor), `fic/<model id>.cmap.tsv` (the colours), and a differential-expression table.
- **Instead of training:** `--project-models <earlier output>` reuses every model of an earlier run, so a new sample is described with the same factors. Nothing is trained. See [Customizing a Run](customize.md).

After training, each model is **projected** onto each sample's hexagons, which gives each hexagon its factor mixture (`fic/samples/<sample id>/<sample id>.<model id>.results.tsv.gz`, with the best factor `topK` and its share `topP`).

### 5. Pixel decode: a factor for every spot { #pixel-decode }

*Part of the `ficture-hex` stage.*

Hexagons are too coarse to show fine structure. The **pixel decode** applies the trained model back to the tiled molecules at a much finer scale. It slides overlapping hexagon windows of the model's width across the tissue, and for every spot it computes the most likely factors and their probabilities, using the molecules around that spot as context.

What a "spot" is depends on **single-molecule mode**, which is on by default for this stage (see [Single-molecule mode](#single-molecule)):

- **On:** every molecule gets its own factor assignment.
- **Off:** factors are assigned on a regular grid of 0.5 µm pixels.

- **Writes, per sample and model:** `fic/samples/<sample id>/<sample id>.<model id>_pixel.bin` and `.index` (the decoded result), `<sample id>.<model id>_pixel.png` (a picture of the decode, coloured by factor), a pseudobulk table (molecules per gene per factor) and its factor summary `<sample id>.<model id>_pixel.factor.info.html`.
- **Not settable from `run_together`:** the decode pixel size (0.5 µm), the anchor resolution of the sliding windows (6), training epochs, minibatch size and random seed. The decode always uses the model's own hexagon width.

### 6. UMAP { #umap }

*Part of the `ficture-hex` stage.*

A **UMAP** is a two-dimensional map in which hexagons with similar factor mixtures sit close together. It helps you judge whether factors are well separated. Each model gets a UMAP over all samples and one per sample.

- **Writes:** `fic/<model id>.umap.png` (coloured by factor), `fic/<model id>.umap.single.prob.png` (a gallery with one panel per factor, coloured by probability), and the coordinates in `.umap.tsv.gz`. Per-sample versions are under `fic/samples/<sample id>/`.

### 7. Cell analyses { #cell-analyses }

*The `ficture-cells` stage, plus imports in the `images` stage.*

Many platforms also report cells: which molecules belong to which cell, cell centroids, cell outlines, and sometimes the instrument software's own clusters. A **cell analysis** turns these into cell layers. Each cell analysis has an id, which becomes the name of its layers. For each analysis, `run_ficture2_multi_cells`:

1. counts the molecules of each gene in each cell;
2. describes every cell with the pixel model's factors (by default the model with the most factors, for example `t12_f48`);
3. groups the cells into clusters with the Leiden method, or reads clusters the platform already made;
4. computes a UMAP of the cells, per-cluster pseudobulk, differential expression and a factor-by-cluster heatmap;
5. decodes the pixels again, this time using the cell clusters as the "factors".

A cell analysis runs only when its input files (its roles) are found, and only when factors are computed (not with `--no-ficture`). The analyses each profile defines:

| `--platform` | Cell analyses | What they use |
|---|---|---|
| `10x_xenium` | `cartloader`, `xeniumranger` | `cartloader`: clusters computed by CartLoader from the cells and outlines. `xeniumranger`: Xenium Ranger's own clusters (`clusters.csv`); in a joint run it is imported per sample in the `images` stage instead. |
| `10x_visium_hd` | `cartloader`; imported `spaceranger`, `spaceranger-sq008`, `spaceranger-sq016` | `cartloader`: clusters computed by CartLoader from Space Ranger's segmented cells (`segmented_outputs/`). The imports, in the `images` stage, bring in Space Ranger's own analysis of those cells and of its 8 µm and 16 µm square bins. |
| `cosmx_smi` | `cartloader` | Cells and outlines from `reformat_cosmx`. |
| `merfish` | `cartloader` | Cell ids from the outlines, from a cell-by-gene CSV, or from a `cell_id` column in the molecule CSV. |
| `stereoseq` | `cartloader` | The cell-bin file (`.cellbin.gef`). |
| `illumina` | `cartloader` | Cell outlines (centroids optional). |
| `generic` | `cartloader` | A cell id column in the molecule table (`--colname-cell`) or a cell-by-gene matrix. |
| `10x_atera` | `cartloader`, `graphclust`, `azimuth-broad`, `azimuth-coarse`, `azimuth-fine` | `cartloader`: clusters computed by CartLoader. The other four are cluster sets shipped in the bundle. See the [Atera page](../reference/platforms/atera.md). |
| `seqscope` | none | Seq-Scope has no cell segmentation. |

- **Writes:** `fic/<analysis id>.*` (shared results) and `fic/samples/<sample id>/<sample id>.<analysis id>.*` (per sample).
- **Control:** the `cell_analyses` block of a `--config` file chooses the model, adds or turns off analyses, and passes extra options such as the Leiden resolution through `extra_flags`. `--min-ct-per-unit-cell` sets the minimum molecules per cell. `--cell-fit` adds a per-cell fit against the cluster profiles. See [Customizing a Run](customize.md) and [Specifying Inputs](../reference/run_together_inputs.md).

### 8. Packaging (cartload) { #packaging }

*The `cartload` stage.*

Packaging turns everything above into files a web browser can stream. The main format is **PMTiles**: a single file holding a map cut into tiles at several zoom levels, so the viewer loads only the part of the tissue on screen.

The packaged directory, `cartl/<catalog id>/`, is the one you deploy. It holds:

| Layer | Files (model `t12_f24`, cell analysis `cartloader`) |
|---|---|
| Molecules (**point layers**) | `genes_all.pmtiles` (every molecule) and `genes_bin1.pmtiles`, `genes_bin2.pmtiles`, ... (see **gene bins** below) |
| Molecule density picture | `sge-mono-dark.pmtiles`, `sge-mono-light.pmtiles` |
| Factor model | `t12-f24.pmtiles` (hexagons), `t12-f24-pixel-pixel-raster.pmtiles` (pixel decode), `t12-f24-umap.pmtiles`, and tables: `-info.tsv`, `-bulk-de.tsv`, `-rgb.tsv`, `-model.tsv` |
| Cell analysis | `cartloader-cells.pmtiles` (centroids), `cartloader-boundaries.pmtiles` (outlines), `cartloader-pixel-raster.pmtiles`, `cartloader-umap.pmtiles`, and tables |
| Index | `catalog.yaml` |

**Gene bins.** The genes are split into groups with roughly equal molecule totals, called gene bins, and the molecules of each bin go into one PMTiles file. The profile default is 500 bins (`--bin-count`). A panel with fewer genes than that gets about one file per gene.

**Point-layer backend.** The program that builds the molecule PMTiles: `pmpoint` by default (`--pmtiles-pmpoint`), or `--pmtiles-tippecanoe`, or `--pmtiles-ficture2` (punkst). All three produce layers for the same viewer.

**Catalog.** `catalog.yaml` is the index of one packaged directory: its id, its title and every layer file. A viewer reads the catalog to find the layers. The **catalog id** is the packaged directory's name: `<out-dir name>-<sample id>` (for example `--out-dir /work/lung` with sample `rep1` gives `lung-rep1`), or just the sample id when the two are the same. This site writes the packaged directory as `cartl/<catalog id>/`. `run_together` has no option for the catalog title or description; the title is the catalog id.

For what every file contains, see [Understanding Your Results](results.md).

### 9. Images { #images }

*The `images` stage.*

Background images, such as a DAPI stain or an H&E slide, are converted into PMTiles, placed in the same µm coordinates as the molecules, and added to the catalog. The profile adds the standard images it finds (for example, the four Xenium `morphology_focus` channels as `dapi`, `boundary`, `rna` and `protein`). You add others with `--image`, `--images` or the `images` block of a `--config`.

The same stage imports the platform's own cell or bin results that are packaged as separate layers: Space Ranger cells and square bins on Visium HD, and, in a joint Xenium or Atera run, each sample's Ranger cluster sets.

See [Background Images](images.md).

### 10. Annotation (optional) { #annotation }

*The `anno` stage, on with `--anno` or `--anno-deep`.*

Factors are only numbered. Annotation sends each factor's differentially expressed genes to a large language model, together with the tissue and organism you name (`--tissue`, `--organism`), and stores the suggested label beside the factor in the catalog (key `alias_ai`, file `<factor>-alias-ai.tsv`). `--anno-deep` annotates all factors of a model in one call and also writes an HTML report. Treat the labels as suggestions to check.

See [Share and Publish](publish.md#ai-annotation-optional) for setting up a provider and key.

### 11. Upload (optional) { #upload }

*The `upload` stage, on with `--s3-upload`.*

Upload copies the files listed in each catalog to Amazon S3, to

```text
<s3-prefix>/batch=<batch>/<collection>/<catalog id>/
```

**Collection.** A name for a group of datasets (`--collection`); it becomes a folder in the S3 path.

**Batch.** A second folder level, `batch=<YYYY_MM>`, by default the current year and month (`--batch`).

Always set `--s3-prefix` to your own bucket: the default, `s3://cartostore/data`, is the CartLoader maintainers' bucket. The defaults of each part, the options and a worked example are in [Share and Publish](publish.md#upload-to-aws-s3).

---
## Model names { #model-names }

Every model and cell analysis has an **id**. The id is used in file names and as the layer name in the catalog.

| Kind | Id | Example | Meaning |
|---|---|---|---|
| Trained model | `t<width>_f<n_factor>` | `t12_f24` | Hexagon width 12 µm, 24 factors |
| Model reused with `--project-models` | the id from the earlier run | `t12_f24` | Same model, applied to new data |
| Pixel decode of a model | `<model id>_pixel` | `t12_f24_pixel` | The decode of `t12_f24` |
| Cell analysis | the analysis id | `cartloader`, `xeniumranger`, `spaceranger` | See [Cell analyses](#cell-analyses) |

In `fic/` the ids keep the underscore (`fic/t12_f24.model.tsv`). In the packaged directory and in the catalog the underscores become hyphens (`cartl/<catalog id>/t12-f24.pmtiles`; in `catalog.yaml` the factor id is `t12-f24` and its decode `t12-f24-pixel`).

Older figures on this site have longer names such as `t18_f24_p18_a6`. These come from earlier versions: hexagon width 18 µm, 24 factors, decoded with 18 µm hexagons (`p18`) at anchor resolution 6 (`a6`). Current runs do not add the `_p.._a..` part.

---
## Single-molecule mode { #single-molecule }

A pixel decode can assign factors in two ways:

| Mode | What gets a factor | Used by default for |
|---|---|---|
| Single-molecule | Each molecule, at its own position | the pixel decode of the factor models (`ficture-hex`) |
| Pixel grid | Each 0.5 µm pixel of a regular grid | the pixel decode of the cell analyses (`ficture-cells`) |

Single-molecule mode does not change the model, only the decode. The decode's manifest records it as `pixel_res` `0`.

Two flags change both decodes at once:

| Flag | Pixel decode of models | Pixel decode of cell analyses |
|---|---|---|
| *(neither)* | single-molecule | pixel grid |
| `--always-single-molecule` | single-molecule | single-molecule |
| `--never-single-molecule` | pixel grid | pixel grid |

The profile defaults are a reasonable start. When to change them is not covered on this site yet (see [Known Gaps](../faq/known_gaps.md#analysis-choices)).

---
## Ingest filters and model filters { #feature-filters }

CartLoader drops genes at two different points. They are independent, and confusing them is a common source of surprise.

| | Ingest filters | Model filters |
|---|---|---|
| Acts on | the molecule table, as ingest writes it | the factor models only |
| A dropped gene is... | gone everywhere: from the table, the packaged molecules, the browser's gene list and every analysis | still in the data and visible in the browser, but not used to train or decode factors |
| Default (regex below) | negative controls, blanks, unassigned and deprecated codewords | predicted, mitochondrial and ribosomal protein genes |
| Flags | `--ingest-exclude-feature-regex`, `--ingest-include-feature-regex`, `--ingest-exclude-feature-list`, `--ingest-include-feature-list` | `--exclude-feature-regex`, `--include-feature-list`, `--exclude-feature-list` |
| `--config` keys (top level) | `ingest_exclude_feature_regex`, `ingest_include_feature_regex`, `ingest_exclude_feature_list`, `ingest_include_feature_list` | `exclude_feature_regex`, `include_feature_list`, `exclude_feature_list` |
| Turn off | `--ingest-exclude-feature-regex ''` | `--exclude-feature-regex ''` |

The default patterns are:

```text
ingest filter:  ^(Unassigned|Neg|BLANK|Blank|Intergenic|Deprecated|System|NCS-|NCP-)
model filter:   ^(Gm[0-9]|MT-|mt-|Rps|Rpl)
```

Giving `--ingest-exclude-feature-regex` or `--exclude-feature-regex` replaces that default pattern; it does not add to it. To keep the default and drop more genes, include the default pattern in yours, or leave the regex alone and add an exclude list.

Rules worth knowing:

- A regex matches anywhere in the gene name. Anchor it with `^` (start) or `$` (end). `'^mt-'` drops `mt-Co1` but not `Gmt-1`.
- A list file is plain text with one gene name per line.
- Ingest filters have no effect on a sample whose molecule table you supply ready-made (`--in-transcript`, or a `transcript` column). A warning says so.
- Cell analyses count molecules with the ingest filters only. A gene left out of the models still appears in the cell pseudobulk and differential expression, but it plays no part in the cell clusters, because clustering uses the model's factors.
- Two count thresholds also drop genes from the models: `--min-ct-per-feature-hexagon` (a gene needs a total count of at least 20, by default) and, in a joint run, `--min-ct-per-feature-prepare` (a gene must be seen at least once in every sample, by default).

The full filter options are on [Feature Customization](../reference/feature_customization.md).

---
## One sample, a joint run, or independent runs { #joint-run }

- A **single-sample run** is one sample with `--out-dir`. It trains its own models and packages one directory, `cartl/<catalog id>/`.
- A **joint run** is several samples (a `--samples` sheet) sharing one `--out-dir`. One **joint model** is trained on all samples together, so factor 3 means the same thing in every sample. Each sample gets its own packaged directory, and `cartl/multi-catalog.yaml` links them.
- **Independent runs** are several samples with `--out-root`: a separate model per sample, so factors are not comparable between samples.

The table that compares these, and projection of an existing model, is in the Multiple Samples guide: [Choose how the samples relate](pipelines/run_together_multi.md#1-choose-how-the-samples-relate).

A single-sample run uses the same multi-sample commands with one sample, which is why its files are named like those of a joint run.

---
## Choosing `--width` and `--n-factor` { #choosing-width-and-n-factor }

**For a first run, keep the profile defaults:** 12 µm hexagons and 12, 24 and 48 factors. Leave out `--width` and `--n-factor` and you get three models (`t12_f12`, `t12_f24`, `t12_f48`) on every platform. Then compare the three models in the viewer and in their factor tables, and change a setting only when you see a reason to:

| What you see | What to try | Why |
|---|---|---|
| Broad factors that mix structures you want apart | A model with more factors (add a value to `--n-factor`) | More factors let the model split a broad program into finer ones. |
| Many factors with near-identical top genes, or factors too fine to name | The model with fewer factors | Fewer factors give broader programs that are easier to name. |
| Sparse data: many hexagons are dropped, leaving large empty patches in the hexagon layer | A wider hexagon (for example `--width 18`) | A wider hexagon pools more molecules, so fewer hexagons fall below the minimum count (50 by default, `--min-ct-per-unit-hexagon`). The cost is that neighbouring structures are mixed more. |

These follow from what the two settings mean; they are not tuned per platform or tissue. No measured, platform-specific advice exists on this site yet (see [Known Gaps](../faq/known_gaps.md#analysis-choices)).

What each extra value costs:

- Every combination of width and factor count is a separate model. Each model is trained, projected, drawn as a UMAP, decoded for every sample, and packaged as its own set of layers.
- Each extra width also builds its own set of hexagons. The width also sets the size of the windows the pixel decode slides across the tissue.
- Cell analyses use one model only, by default the one with the most factors. Choose another with `model_id` (see [Customizing a Run](customize.md#model-id)).

You do not have to decide everything before the first run: a model can be added to a finished run ([how](customize.md#add-a-model)).

!!! note "Why some examples on this site use other values"
    The starter tutorials and the two quick-start examples on the small bundled files use `--n-factor 6,12`, and some use `--width 18`. These are the settings those small example files have always been run with; fewer factors also keep a test run short. The [five-section MERFISH example](pipelines/run_together_multi.md#worked-example-five-human-cortex-merfish-sections) uses 24 µm and 96 and 192 factors, the settings that walkthrough has used since its first version. None of these is a recommendation for your data.

---
## Quick reference { #quick-reference }

| Term | Short meaning | More |
|---|---|---|
| Batch | Month folder in the S3 path, `batch=<YYYY_MM>` | [Upload](#upload) |
| Catalog, `catalog.yaml` | Index of one packaged directory | [Packaging](#packaging) |
| Catalog id | Name of the packaged directory, `cartl/<catalog id>/` | [Packaging](#packaging) |
| Cell analysis | Cell layers built from cells and a model | [Cell analyses](#cell-analyses) |
| Collection | Group name in the S3 path | [Upload](#upload) |
| Done flag | Empty file in `OUT/mk/` marking a finished step | [Basic terms](#basic-terms) |
| Factor | A gene expression program learned from the data | [LDA training](#lda-training) |
| FICTURE, FICTURE2, punkst | The original factor method; its successor, which CartLoader runs; the software that implements FICTURE2 | [LDA training](#lda-training) |
| Gene bins | Groups of genes, one molecule PMTiles each | [Packaging](#packaging) |
| Packaged directory | `cartl/<catalog id>/`: the PMTiles and `catalog.yaml` you view, share or upload | [Packaging](#packaging) |
| Hexagon width | Flat-to-flat size of the hexagons, in µm (`--width`) | [Hexagons](#hexagons) |
| Ingest filter / model filter | Drops a gene from the data / from the models only | [Filters](#feature-filters) |
| Joint run, joint model | Several samples, one shared model | [Joint run](#joint-run) |
| Model, model id | One trained factor model, e.g. `t12_f24` | [Model names](#model-names) |
| Number of factors | Factors per model (`--n-factor`) | [LDA training](#lda-training) |
| Pixel decode | Assigning factors at fine scale | [Pixel decode](#pixel-decode) |
| PMTiles | Tiled map file a browser can stream | [Packaging](#packaging) |
| Point layer | Molecules as points | [Packaging](#packaging) |
| Profile | Built-in defaults for a platform | [Basic terms](#basic-terms) |
| Role | A kind of input file (`transcript`, `xy`, `boundaries`, ...) | [Basic terms](#basic-terms) |
| SGE | The table of molecule positions | [Basic terms](#basic-terms) |
| Single-molecule mode | Decode each molecule instead of a pixel grid | [Single-molecule mode](#single-molecule) |
| Stage | One step of the pipeline | [At a glance](#at-a-glance) |

---
## Where to go next

- Run a full dataset: [Single Sample](pipelines/run_together.md), [Multiple Samples](pipelines/run_together_multi.md), [Visium HD Full Run](pipelines/visiumhd.md).
- Find your way around a finished run: [Understanding Your Results](results.md).
- Change a default: [Customizing a Run](customize.md).
- A run failed: [Troubleshooting](../faq/troubleshooting.md).
- Every option: [`run_together` reference](../reference/run_together.md).

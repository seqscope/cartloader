# Understanding Your Results

A finished `run_together` run leaves a lot of files behind: about 800 for one small Xenium sample. This page says which ones matter, what each one is, which ones to open first, and which ones you can delete.

New to the vocabulary? [How the Pipeline Works](./concepts.md#quick-reference) defines every term used here (factor, model id, pixel decode, cell analysis, catalog, done flag). One more word is used on this page: a **layer** is one thing you can switch on and off in the CartoScope viewer, such as the molecules, a factor map, the cells or an image. Each layer is a PMTiles file (`*.pmtiles`).

The packaged directory of a sample is written here as `cartl/<catalog id>/`. The catalog id is `<out-dir name>-<sample id>`, or just the sample id when the two names are the same.

The listings below come from two small test runs on synthetic Xenium-style data (500,000 molecules, one model `t12_f6`, 6 factors). They show real file names and layout, but not real results: a default run trains three models (`t12_f12`, `t12_f24`, `t12_f48`), so you will see each model's files three times.

---

## Check that the run finished

{%
  include-markdown "../../includes/includemd_vigenettes_check_run.md"
%}

If a step failed, see [Troubleshooting](../faq/troubleshooting.md).

---

## Where everything is

Everything goes under the `--out-dir` you gave:

```
<out-dir>/
├── run_together.mk             # the generated pipeline (a Makefile)
├── run_together.resolved.json  # every setting the run used: keep it as a record
├── mk/                         # one done flag per finished stage
├── tsv/                        # stage 1 (ingest): your input, converted to one common format
├── fic/                        # stages 2-3: factor models, pixel decode, cell analyses
└── cartl/                      # stage 4 onward: the packaged result  <- share or upload this
    └── <catalog id>/           #   the packaged directory, one per sample: catalog.yaml + PMTiles
```

This is the one place on this site that shows the whole layout; other pages link here. A single sample without an `--id` is called `rep1`, so `--out-dir /data/lung` gives the packaged directory `cartl/lung-rep1/`.

- A **joint run** (several samples sharing one `--out-dir`) writes one such directory per sample, plus `cartl/multi-catalog.yaml` and the files the samples share. See [Joint runs](#joint-runs-of-several-samples) below.
- An **`--out-root` run** (each sample analysed on its own) creates this whole layout once per sample, under `<out-root>/<id>/`. `run_together.mk` and `run_together.resolved.json` are written to `<out-root>/`.

The stage that writes each directory is in the [stage table](./concepts.md#at-a-glance); the naming rules are in the [`run_together` reference](../reference/run_together.md#output-naming).

---

## The layers a run produces

Every run, on every platform, produces:

| Layer | Files in `cartl/<catalog id>/` | What you see |
|-------|-------------------------|--------------|
| Molecules | `genes_all.pmtiles`, `genes_bin*.pmtiles` | Every detected molecule as a point, searchable by gene. The genes are spread over up to 500 files (`--bin-count`); a panel with fewer genes gets about one file per gene. |
| Tissue overview | `sge-mono-dark.pmtiles`, `sge-mono-light.pmtiles` | A grey-scale image of molecule density, on a dark or light background. |
| Factors on hexagons | `<model>.pmtiles` | Each hexagon coloured by its factors. One per model. |
| Factors on pixels | `<model>-pixel-pixel-raster.pmtiles` | The pixel decode: the sharpest view of the factors. One per model. The name is the decode id (`<model>-pixel`) followed by `-pixel-raster`, which is why "pixel" appears twice. |
| Factor UMAP | `<model>-umap.pmtiles` | The hexagons laid out by similarity, coloured by factor. One per model. |

What else you get depends on the platform profile (`--platform`) and on which input files are present:

| Platform | Cell layers | Other layers | Draws `tsv/<id>/xy.png` |
|----------|-------------|--------------|--------------------------|
| [10x Xenium](../reference/platforms/xenium.md) (`10x_xenium`) | `cartloader` (cells clustered by cartloader); `xeniumranger` (the Xenium Ranger graph-based clusters) | `dapi`, `boundary`, `rna`, `protein` from `morphology_focus/` (or `dapi` alone from an older `morphology_focus.ome.tif` / `morphology.ome.tif`) | yes |
| [10x Atera](../reference/platforms/atera.md) (`10x_atera`) | `cartloader`, `graphclust`, `azimuth-broad`, `azimuth-coarse`, `azimuth-fine` | `dapi`, `boundary`, `rna`, `protein` from `morphology_2d/`; `hne` when an `*_he_image.ome.tif` and its `*_he_imagealignment.csv` are present | no |
| [10x Visium HD](../reference/platforms/visium_hd.md) (`10x_visium_hd`) | `cartloader` (from the Space Ranger segmented cells); `spaceranger` (Space Ranger's own cells and clusters) | `spaceranger-sq008` and `spaceranger-sq016` (Space Ranger's 8 µm and 16 µm square bins with their clusters); `hne` when you name the H&E image (see [Background Images](./images.md)) | yes |
| [CosMx SMI](../reference/platforms/cosmx_smi.md) (`cosmx_smi`) | `cartloader` | none by default | no |
| [MERSCOPE](../reference/platforms/merscope.md) (`merfish`) | `cartloader` | none by default; add DAPI as described in [Background Images](./images.md) | no |
| [Stereo-seq](../reference/platforms/stereoseq.md) (`stereoseq`) | `cartloader`, when a cell-bin file is present | `hne`, `ssdna`, `dapi` when the matching `*_regist.tif` files are present | no |
| [Seq-Scope](../reference/platforms/seqscope.md) (`seqscope`) | none | none by default | yes |
| [Illumina](../reference/platforms/illumina.md) (`illumina`) | `cartloader`, when cell boundaries are given | none by default | yes |
| [Generic](../reference/platforms/generic.md) (`generic`) | `cartloader`, only with `--colname-cell` or a cell-by-gene matrix | none by default | no |

Each cell analysis `<a>` adds these layers: `<a>-cells.pmtiles` (cell centres), `<a>-boundaries.pmtiles` (cell outlines), `<a>-pixel-raster.pmtiles` (pixels decoded with the cell clusters) and `<a>-umap.pmtiles`. Clusters imported as they are (Space Ranger's cells, and Xenium Ranger's clusters in a joint run) have the files listed in the [cell import output](../reference/import_cell.md#output) instead. An image `<id>` adds `<id>.pmtiles`. A square-bin set adds `spaceranger-sq008.pmtiles` and `spaceranger-sq016.pmtiles`.

!!! note "When a layer is missing"
    A cell layer or image is made only when its input files are found, and `run_together` prints a `NOTE:` or `WARNING:` line when it skips one (for example "no segmented_outputs under in_dir"). Read the first screen of the run's output. The files each platform needs are on its platform page, linked in the table.

---

## What to open first

You do not need CartoScope to check a result. These files open in an ordinary image viewer, web browser or PDF reader:

| Order | File | What it shows | What to look for |
|-------|------|---------------|------------------|
| 1 | `tsv/<id>/xy.png` | Every molecule drawn in grey, at 1 µm per pixel (2 µm on Visium HD) | The tissue shape you expect. A blank, tiny or stretched image means the coordinates or units are wrong. Only some profiles draw it (table above); to get it on others see [background image orientation](../faq/background_image_orientation.md). |
| 2 | `fic/<model>.factor.info.html` | A table of factors: colour, share of molecules, top genes | Factors whose top genes make biological sense. See [Reading a factor table](#reading-a-factor-table). |
| 3 | `fic/samples/<id>/<id>.<model>_pixel.png` | The tissue, each pixel coloured by its most likely factor, using the colours of the factor table | Factors forming tissue structures rather than noise. |
| 4 | `fic/<model>.umap.png` and `fic/<model>.umap.single.prob.png` | The hexagons laid out by similarity (UMAP), coloured by factor; the second has one panel per factor | Factors forming separate groups. Copies are in `cartl/<catalog id>/` as `<model>.umap.png` and `<model>.umap.single.prob.png`. |
| 5 | `fic/samples/<id>/<id>.<a>.leiden.xy.png` | Cells of cell analysis `<a>` in space, coloured by cluster | Clusters forming tissue structures. Written when the cells have coordinates. |
| 6 | `fic/<a>.umap.png`, `cartl/<catalog id>/<a>-heatmap.pdf` | The cells' UMAP; a heatmap of factors by cluster | Which factors make up each cell cluster. |

To look at the whole result interactively you need CartoScope. [Share and Publish](./publish.md#open-your-data-in-cartoscope) explains how to upload `cartl/<catalog id>/` and what is known about opening it there.

!!! tip "Two factor tables per model"
    `fic/<model>.factor.info.tsv` summarises the factors of the model over the hexagons it was trained on. `fic/samples/<id>/<id>.<model>_pixel.factor.info.tsv` summarises them over the molecules after the pixel decode. The two agree closely; the numbers differ a little. In a joint run the first one describes all samples together and the second one each sample.

---

## Reading a factor table

A **factor** is a set of genes that tend to be found together in the same place: often one cell type, sometimes a tissue region or a cell state. The factor table (`*.factor.info.tsv`, and the same table with coloured boxes in `*.factor.info.html`) has one row per factor, sorted from the most to the least common.

| Column | Meaning |
|--------|---------|
| `Factor` | Factor number, starting at 0. It is the factor's name in every other file and in the viewer. |
| `RGB` | The factor's colour (red, green, blue, 0-255), the same in every image and layer. |
| `Weight` | The factor's share of all molecules. The weights of all factors add up to 1. |
| `PostUMI` | The number of molecules assigned to the factor. Since a molecule can be shared between factors, this is a weighted count. Factors with fewer than 10 are left out of the table. |
| `TopGene_pval` | Up to 20 genes most significantly enriched in the factor compared with the rest of the tissue. **Read this column first.** |
| `TopGene_fc` | The same filtered genes, ranked by fold change (how many times more frequent the gene is in this factor than elsewhere). It favours specific genes, even rare ones. |
| `TopGene_weight` | The 20 most abundant genes in the factor, whether or not they are specific to it. Common genes appear here in many factors. |

Genes in `TopGene_pval` and `TopGene_fc` pass a filter: a p-value below 0.001 and a fold change of at least 1.5. The first 9 genes by each ranking are listed even if they miss the filter.

### Example

This is part of a factor table from an **earlier run** of the human lung cancer Xenium dataset used in the [Single Sample guide](./pipelines/run_together.md), made with **earlier settings** (24 factors on 18 µm hexagons, not the current defaults). It shows 6 of its 24 factors and the first 6 of the 20 genes in each list.

| Factor | RGB | Weight | PostUMI | TopGene_pval | TopGene_fc | TopGene_weight |
|--------|-----|--------|---------|--------------|------------|----------------|
| 0 | 255,101,101 | 0.16923 | 2301508 | CYP2B6, MALL, CAPN8, CYP4B1, TFPI, CYP2A7 | CYP2A7, CYP2B6, PLIN4, ELF5, ADH1C, RAPGEF3 | CYP2B6, MALL, CAPN8, TFPI, TCIM, CYP4B1 |
| 2 | 101,255,101 | 0.09986 | 1358166 | MYC, EPCAM, MET, KRT7, COL17A1, MEST | MYC, COL17A1, STC2, MET, GLYATL1, MLANA | EPCAM, MYC, MALL, KRT7, MET, GPRC5A |
| 8 | 0,223,95 | 0.06106 | 830465 | LTBP2, SFRP4, COL5A2, PDGFRB, FBN1, THBS2 | SFRP4, THBS2, COL5A2, ASPN, LTBP2, PDGFRB | LTBP2, SFRP4, COL5A2, FBN1, VCAN, MYLK |
| 7 | 178,255,101 | 0.05904 | 802978 | TRAC, IL7R, CD2, CD3E, CXCR4, CCL5 | TRAC, CD2, CD3E, CD3D, CTLA4, CCL19 | TRAC, IL7R, CXCR4, PTPRC, CCL5, CD3E |
| 11 | 255,153,204 | 0.03582 | 487204 | VWF, CLEC14A, PECAM1, ADGRL4, MMRN1, CD34 | CLEC14A, VWF, MMRN1, ADGRL4, ACKR1, RAMP2 | PECAM1, VWF, CAVIN1, CD93, CD34, CLEC14A |
| 14 | 0,153,0 | 0.02778 | 377766 | MARCO, MCEMP1, FCGR3A, MRC1, VSIG4, C1orf162 | MARCO, MCEMP1, RETN, AQP9, ADGRE1, LPL | MARCO, MRC1, AIF1, FCGR3A, MCEMP1, C1orf162 |

How to read it:

- **Factor 7** has T-cell genes (`TRAC`, `CD2`, `CD3E`, `CD3D`) at the top of both ranked lists, so it most likely marks T cells. It covers about 6% of the molecules (`Weight` 0.059).
- **Factor 11** (`VWF`, `CLEC14A`, `PECAM1`) points to endothelial cells, **factor 8** (`COL5A2`, `PDGFRB`, `SFRP4`) to fibroblasts and **factor 14** (`MARCO`, `MRC1`, `FCGR3A`) to macrophages.
- **Factors 0 and 2** are the most common. Their genes (`EPCAM`, `KRT7`, `MYC`, `MET`) point to epithelial or tumour cells. When two factors look alike, compare their `TopGene_fc` lists: they show what sets each one apart.
- `MALL` and `TFPI` appear in `TopGene_weight` of several factors because they are abundant everywhere. Abundance alone does not make a marker.
- Then check the factor in space: find its colour (`RGB`) in the pixel image or in CartoScope and see whether it sits where that cell type should be.

These names are hypotheses to check, not conclusions. To have factors named automatically, see [AI annotation](./publish.md#ai-annotation-optional).

The tables of cell analyses (`fic/<a>.leiden.pseudobulk.factor.info.tsv`) have the same columns. There, each row is a **cell cluster** instead of a factor.

The file formats of the factor table, the model and the colour table are in the [`run_ficture2_multi` file formats](../reference/run_ficture2_multi.md#file-formats).

---

## The directories, file by file

### `mk/`: done flags

Each finished stage leaves an empty file, its done flag. On the next run, `run_together` skips every stage whose flag is present and up to date, which is how an interrupted run resumes.

| Flag | Stage (`--only` / `--skip` name) | Written when |
|------|-----------------------------------|--------------|
| `sge.<id>.done` | `ingest` | One per sample. |
| `parquet2csv.<id>.done` | `ingest` | A cell file (centroids, boundaries or clusters) or a `raw_transcript` file was given as `.parquet` and was converted to CSV first. A `transcripts.parquet` found in `--in-dir` is read directly and does not write this flag. |
| `ficture.done` | `ficture-hex` | The factor models were trained (or projected). |
| `cells.done` | `ficture-cells` | A cell analysis ran. |
| `cellfit.done` | `ficture-cells` | With `--cell-fit`. |
| `cartload.<id>.done` | `cartload` | One per sample (single sample or `--out-root`). |
| `cartload.done` | `cartload` | A joint run (all samples at once). |
| `cartload.<id>.cellfit.done`, `cartload.cellfit.done` | `cartload` | With `--cell-fit`: the cell-fit layers were added to the package. |
| `images.<id>.done` | `images` | The sample had images, Space Ranger cells or square bins to import, or (joint Xenium runs) Xenium Ranger clusters. |
| `anno.<id>.done`, `anno.done` | `anno` | With `--anno` or `--anno-deep`. |
| `upload.<id>.done`, `upload.multi-catalog.done` | `upload` | With `--s3-upload`. |

Deleting a flag makes that stage, and every stage after it, run again; how and when to do it is in [How a finished run reacts to a change](./customize.md#finished-run).

### `tsv/`: converted input

The ingest stage converts each sample's input into one common format, the *SGE* (spatial digital gene expression) table: one row per molecule or spatial bin with its position in µm, its gene and a count.

Listing of the single-sample Xenium test run (sample `rep1`):

```
tsv/
├── in_list.tsv                      # sample id and path of its transcript table, one row per sample
├── in_xy.cartloader.tsv             # cell-centre file of each sample, for cell analysis "cartloader"
├── in_boundaries.cartloader.tsv     # cell-outline file of each sample, for "cartloader"
├── in_xy.xeniumranger.tsv           # ... the same lists for "xeniumranger"
├── in_boundaries.xeniumranger.tsv
├── in_clusters.xeniumranger.tsv     # Xenium Ranger cluster file of each sample
└── rep1/
    ├── transcripts.unsorted.tsv.gz  # the SGE table: X, Y, gene, count (+ cell_id and other kept columns)
    ├── feature.clean.tsv.gz         # each gene and its total count
    ├── coordinate_minmax.tsv        # the smallest and largest X and Y
    ├── xy.png                       # picture of all molecules (profiles that draw it)
    ├── sge_convert.mk               # the ingest step's own Makefile
    └── sge_convert.done
```

The first lines of `transcripts.unsorted.tsv.gz` (synthetic gene names):

```
X	Y	gene	count	cell_id	z_location	overlaps_nucleus	nucleus_distance
0.00	1.08	Gene199	1	c00x00-1	5.00	0	1.00
0.00	17.00	Gene65	1	c00x01-1	5.00	0	1.00
```

??? note "How `tsv/<id>/` differs on other platforms"
    These names come from dry runs of each profile.

    - **MERSCOPE, Illumina:** also `transcripts.cell_id.tsv.gz`, the SGE table with each molecule's cell added from the cell boundaries. MERSCOPE also writes `cellxgene_mex/`, its `cell_by_gene.csv` converted to a cell-by-gene matrix.
    - **CosMx SMI, 10x Atera:** the input is reformatted instead, into files named after the sample: `<id>.transcripts.tsv.gz`, plus `<id>.metadata.csv.gz` and `<id>.polygons.csv.gz` (CosMx) or `<id>.cells.csv.gz`, `<id>.cell_boundaries.csv.gz` and the cluster files (Atera).
    - **Stereo-seq:** the GEM files extracted with SAW (`bin1.gem`, and `cellbin.gem` / `cellbin.tsv` when a cell-bin file is present) next to the SGE table.
    - **Generic** with a ready-made transcript table: nothing is converted; `in_list.tsv` points to your file.

    The SGE format is described in the [`sge_convert` reference](../reference/sge_convert.md#output).

### `fic/`: factor models and cell analyses

The FICTURE stages write here. They always use the multi-sample layout, even for one sample, so you will see `multi.*` files in a single-sample run too. Files shared by all samples sit at the top; files of one sample sit in `fic/samples/<id>/`.

```
fic/
├── t12_f6.factor.info.html          # factor table, for a web browser   <- open first
├── t12_f6.factor.info.tsv           # the same, tab-separated
├── t12_f6.model.tsv                 # the model: weight of each gene in each factor
├── t12_f6.cmap.tsv                  # factor colours
├── t12_f6.bulk_chisq.tsv            # differential expression of each factor
├── t12_f6.results.tsv.gz            # factor probabilities of every hexagon
├── t12_f6.umap.png                  # UMAP of the hexagons
├── t12_f6.umap.single.prob.png      # the same, one panel per factor
├── t12_f6.umap.tsv.gz
├── ficture.multi.params.json        # manifest of the models and samples (read by packaging)
├── multi.features.tsv               # genes used, with counts
├── multi.hex_12.txt                 # hexagons, 12 µm wide
├── run_ficture2_multi.mk            # the stage's own Makefile
├── cartloader.leiden.pseudobulk.factor.info.html   # cell analysis "cartloader": cluster table
├── cartloader.umap.png              # its UMAP of the cells
├── cartloader.heatmap.pdf           # its factor-by-cluster heatmap
├── xeniumranger.*                   # the same for cell analysis "xeniumranger"
├── tmp/                             # scratch space
└── samples/rep1/
    ├── rep1.t12_f6_pixel.png        # factors on the tissue                <- open first
    ├── rep1.t12_f6_pixel.factor.info.html   # factor table after the pixel decode
    ├── rep1.t12_f6_pixel.bin        # pixel decode results (binary) and its index
    ├── rep1.t12_f6_pixel.index
    ├── rep1.t12_f6_pixel.pseudobulk.tsv.gz  # gene counts per factor after decoding
    ├── rep1.t12_f6.results.tsv.gz   # factor probabilities of this sample's hexagons
    ├── rep1.tiled.tsv               # the molecules, sorted into tiles (read by packaging)
    ├── rep1.hex_12.txt              # this sample's hexagons
    ├── rep1.cartloader.leiden.xy.png        # cells in space, coloured by cluster
    ├── rep1.cartloader.pixel.png            # pixels decoded with the cell clusters
    ├── ficture.params.json          # this sample's manifest (read by packaging)
    └── ...
```

??? note "Full listing of `fic/` (single-sample test run, without `.done` and `.begin` flags)"
    ```
    fic/
    ├── cartloader.heatmap.counts.tsv
    ├── cartloader.heatmap.normfrac.tsv
    ├── cartloader.heatmap.pdf
    ├── cartloader.lda.feature_residuals.tsv
    ├── cartloader.lda.model.de.tsv
    ├── cartloader.lda.model.tsv
    ├── cartloader.lda.pseudobulk.tsv
    ├── cartloader.lda.results.tsv
    ├── cartloader.lda.unit_stats.tsv
    ├── cartloader.leiden.pseudobulk.cmap.tsv
    ├── cartloader.leiden.pseudobulk.de.tsv
    ├── cartloader.leiden.pseudobulk.factor.info.html
    ├── cartloader.leiden.pseudobulk.factor.info.tsv
    ├── cartloader.leiden.pseudobulk.tsv
    ├── cartloader.leiden.tsv.gz
    ├── cartloader.sptsv.feature.counts.tsv
    ├── cartloader.sptsv.json
    ├── cartloader.sptsv.list.tsv
    ├── cartloader.sptsv.randomized.tsv
    ├── cartloader.sptsv.tsv
    ├── cartloader.umap.leiden.tsv.gz
    ├── cartloader.umap.png
    ├── cartloader.umap.tsv.gz
    ├── ficture.multi.cartloader.params.json
    ├── ficture.multi.params.json
    ├── ficture.multi.xeniumranger.params.json
    ├── multi.features.tsv
    ├── multi.hex_12.feature.stats.tsv
    ├── multi.hex_12.json
    ├── multi.hex_12.params.json
    ├── multi.hex_12.txt
    ├── multi.persample_file_list.tsv
    ├── multi.selected_features.params.json
    ├── multi.selected_features.tsv
    ├── multi.tiles.params.json
    ├── multi.union_features.tsv
    ├── run_ficture2_multi.mk
    ├── run_ficture2_multi_cells.cartloader.mk
    ├── run_ficture2_multi_cells.xeniumranger.mk
    ├── t12_f6.bulk_chisq.tsv
    ├── t12_f6.cmap.tsv
    ├── t12_f6.factor.info.html
    ├── t12_f6.factor.info.tsv
    ├── t12_f6.model.tsv
    ├── t12_f6.results.tsv.gz
    ├── t12_f6.umap.png
    ├── t12_f6.umap.single.prob.png
    ├── t12_f6.umap.tsv.gz
    ├── t12_f6.unsorted.feature_residuals.tsv
    ├── t12_f6.unsorted.pseudobulk.tsv
    ├── t12_f6.unsorted.state.tsv
    ├── t12_f6.unsorted.unit_stats.tsv
    ├── tmp/
    ├── xeniumranger.*              (the same set as cartloader.*)
    └── samples/rep1/
        ├── ficture.cartloader.params.json
        ├── ficture.params.json
        ├── ficture.xeniumranger.params.json
        ├── rep1.cartloader.heatmap.counts.tsv
        ├── rep1.cartloader.heatmap.normfrac.tsv
        ├── rep1.cartloader.heatmap.pdf
        ├── rep1.cartloader.lda.feature_residuals.tsv
        ├── rep1.cartloader.lda.pseudobulk.tsv
        ├── rep1.cartloader.lda.results.tsv
        ├── rep1.cartloader.lda.unit_stats.tsv
        ├── rep1.cartloader.leiden.pseudobulk.cmap.tsv
        ├── rep1.cartloader.leiden.pseudobulk.de.tsv
        ├── rep1.cartloader.leiden.pseudobulk.factor.info.html
        ├── rep1.cartloader.leiden.pseudobulk.factor.info.tsv
        ├── rep1.cartloader.leiden.pseudobulk.tsv
        ├── rep1.cartloader.leiden.tsv.gz
        ├── rep1.cartloader.leiden.xy.png
        ├── rep1.cartloader.leiden.xy.tsv.gz
        ├── rep1.cartloader.pixel.bin
        ├── rep1.cartloader.pixel.confusion.tsv
        ├── rep1.cartloader.pixel.denoised_pseudobulk.tsv
        ├── rep1.cartloader.pixel.index
        ├── rep1.cartloader.pixel.png
        ├── rep1.cartloader.pixel.pseudobulk.tsv
        ├── rep1.cartloader.sptsv.cell.metadata.tsv
        ├── rep1.cartloader.sptsv.cell.xy.tsv
        ├── rep1.cartloader.sptsv.feature.counts.tsv
        ├── rep1.cartloader.sptsv.json
        ├── rep1.cartloader.sptsv.tsv
        ├── rep1.cartloader.umap.leiden.tsv.gz
        ├── rep1.cartloader.umap.png
        ├── rep1.cartloader.umap.tsv.gz
        ├── rep1.features.tsv
        ├── rep1.hex_12.count_hist.tsv
        ├── rep1.hex_12.feature.stats.tsv
        ├── rep1.hex_12.json
        ├── rep1.hex_12.txt
        ├── rep1.t12_f6.results.tsv.gz
        ├── rep1.t12_f6.umap.png
        ├── rep1.t12_f6.umap.single.prob.png
        ├── rep1.t12_f6.umap.tsv.gz
        ├── rep1.t12_f6.unsorted.feature_residuals.tsv
        ├── rep1.t12_f6.unsorted.pseudobulk.tsv
        ├── rep1.t12_f6.unsorted.unit_stats.tsv
        ├── rep1.t12_f6_pixel.bin
        ├── rep1.t12_f6_pixel.bulk_chisq.tsv
        ├── rep1.t12_f6_pixel.confusion.tsv
        ├── rep1.t12_f6_pixel.denoised_pseudobulk.tsv
        ├── rep1.t12_f6_pixel.factor.info.html
        ├── rep1.t12_f6_pixel.factor.info.tsv
        ├── rep1.t12_f6_pixel.index
        ├── rep1.t12_f6_pixel.png
        ├── rep1.t12_f6_pixel.pseudobulk.tsv.gz
        ├── rep1.tiled.coord_range.tsv
        ├── rep1.tiled.features.hdr.tsv
        ├── rep1.tiled.features.tsv
        ├── rep1.tiled.index
        ├── rep1.tiled.tsv
        └── rep1.xeniumranger.*     (the same set as rep1.cartloader.*)
    ```

What each file contains:

- Models, hexagons, pixel decode and manifests: [`run_ficture2_multi` output](../reference/run_ficture2_multi.md#output), with examples of each format under [File formats](../reference/run_ficture2_multi.md#file-formats).
- Cell analyses (`<a>.*`, `<id>.<a>.*`): [`run_ficture2_multi_cells` output](../reference/run_ficture2_multi_cells.md#output).

### `cartl/<catalog id>/`: the packaged result { #cartl-the-packaged-result }

This is what CartoScope reads. `catalog.yaml` names every file the viewer needs, and those files are exactly what `--s3-upload` uploads. The other files in the directory are build steps and bookkeeping.

Listing of the single-sample test run (`cartl/out-rep1/`, 532 files, 454 of them `genes_bin*.pmtiles`):

```
cartl/out-rep1/
├── catalog.yaml                       # the list of layers   <- what CartoScope opens
│
├── genes_all.pmtiles                  # molecules, all genes, with their decoded factors
├── genes_bin1.pmtiles ... genes_bin454.pmtiles   # molecules, one file per gene bin
├── genes_pmtiles_index.tsv            # which gene bin file holds how many molecules
├── genes_bin_counts.json              # which gene is in which gene bin
├── sge-mono-dark.pmtiles              # tissue overview, dark background
├── sge-mono-light.pmtiles             # tissue overview, light background
│
├── t12-f6.pmtiles                     # factors on hexagons
├── t12-f6-pixel-pixel-raster.pmtiles  # factors on pixels
├── t12-f6-umap.pmtiles                # factor UMAP
├── t12-f6-info.tsv                    # factor table (= fic/t12_f6.factor.info.tsv)
├── t12-f6-pixel-info.tsv              # factor table after the pixel decode
├── t12-f6-model.tsv                   # model
├── t12-f6-rgb.tsv                     # factor colours
├── t12-f6-bulk-de.tsv                 # differential expression of each factor
├── t12-f6-pixel-bulk-de.tsv
├── t12-f6-pixel-pseudobulk.tsv.gz     # gene counts per factor after decoding
├── t12-f6.umap.png                    # UMAP pictures
├── t12-f6.umap.single.prob.png
├── t12-f6-umap.tsv.gz
│
├── cartloader-cells.pmtiles           # cell analysis "cartloader": cell centres
├── cartloader-boundaries.pmtiles      #   cell outlines
├── cartloader-pixel-raster.pmtiles    #   pixels decoded with the cell clusters
├── cartloader-umap.pmtiles            #   UMAP of the cells
├── cartloader-info.tsv                #   cluster table
├── cartloader-rgb.tsv                 #   cluster colours
├── cartloader-bulk-de.tsv             #   differential expression of each cluster
├── cartloader-pseudobulk.tsv.gz       #   gene counts per cluster
├── cartloader-heatmap.pdf             #   factor-by-cluster heatmap
├── cartloader-heatmap.tsv
├── cartloader.umap.png
├── cartloader-umap.tsv.gz
├── xeniumranger-*                     # the same for "xeniumranger"
│
├── ficture_assets.json                # factor layers, read when writing catalog.yaml
├── transcripts_pixel_joined.tsv       # molecules with their factors: build step, large
├── transcripts_pixel_joined.index
├── cartloader-cells.csv, cartloader-boundaries.geojson   # build steps of the cell layers
├── *_assets.json, *.mk, *.done, tmp/  # bookkeeping
```

An image adds `<id>.pmtiles` (for example `dapi.pmtiles`); a Visium HD run adds the `spaceranger-*` files of its Space Ranger cells and square bins. The formats are in the [`run_cartload2` output](../reference/run_cartload2.md#output) (molecules, factor and cell layers), the [cell import output](../reference/import_cell.md#output) (`xeniumranger` in joint runs, `spaceranger`), the [square import output](../reference/import_square.md#output) (`spaceranger-sq008`, `spaceranger-sq016`) and [Image Modalities](../reference/run_together_images.md#what-a-row-runs) (images).

### `catalog.yaml`

The catalog of the same run, with the 454 gene bins cut to three:

```yaml
id: out-rep1                    # the catalog id: the packaged directory name
title: out-rep1                 # the name shown in the viewer
assets:
  sge:
    all: genes_all.pmtiles      # molecules, all genes
    bins:                       # molecules, one file per gene bin
    - genes_bin1.pmtiles
    - genes_bin2.pmtiles
    - genes_bin3.pmtiles
    counts: genes_bin_counts.json
  overview: sge-mono-dark.pmtiles
  factors:                      # one entry per model and per cell analysis
  - id: t12-f6                  # a factor model
    name: t12-f6
    model_id: t12-f6
    decode_id: t12-f6-pixel
    de: t12-f6-bulk-de.tsv
    info: t12-f6-info.tsv
    model: t12-f6-model.tsv
    post: t12-f6-pixel-pseudobulk.tsv.gz
    rgb: t12-f6-rgb.tsv
    pmtiles:
      hex: t12-f6.pmtiles                     # factors on hexagons
      raster: t12-f6-pixel-pixel-raster.pmtiles   # factors on pixels
    umap:
      tsv: t12-f6-umap.tsv.gz
      pmtiles: t12-f6-umap.pmtiles
      png: t12-f6.umap.png
      ind_png: t12-f6.umap.single.prob.png
  - id: cartloader              # a cell analysis
    name: cartloader
    model_id: cartloader
    decode_id: cartloader
    cells_id: cartloader
    de: cartloader-bulk-de.tsv
    info: cartloader-info.tsv
    post: cartloader-pseudobulk.tsv.gz
    rgb: cartloader-rgb.tsv
    heatmap_pdf: cartloader-heatmap.pdf
    heatmap_tsv: cartloader-heatmap.tsv
    pmtiles:
      cells: cartloader-cells.pmtiles
      boundaries: cartloader-boundaries.pmtiles
      raster: cartloader-pixel-raster.pmtiles
    umap:
      tsv: cartloader-umap.tsv.gz
      pmtiles: cartloader-umap.pmtiles
      png: cartloader.umap.png
  - id: xeniumranger            # (same keys as cartloader)
    ...
  basemap:                      # background layers you can switch between
    sge:
      default: dark
      dark: sge-mono-dark.pmtiles
      light: sge-mono-light.pmtiles
```

- Every file name is relative to the directory of `catalog.yaml`, so the directory can be moved or uploaded as a whole.
- Images are added at the end, under `basemap`, as `<id>: <id>.pmtiles`.
- `title` is the catalog id and there is no description. `run_together` has no option to set either; to change them, edit `catalog.yaml`.

---

## Joint runs of several samples

A joint run trains one model on all samples. `tsv/` holds one directory per sample; `fic/` keeps the shared model at the top and each sample's pixel decode in `fic/samples/<id>/`. `cartl/` holds one self-contained directory per sample, plus the shared files and `multi-catalog.yaml`, which ties them together.

Listing of the two-sample test run (`--out-dir out`, samples `sa` and `sb`):

```
cartl/
├── multi-catalog.yaml          # links the per-sample catalogs and the shared files
├── t12-f6-info.tsv             # factor table of the shared model (all samples)
├── t12-f6-model.tsv, t12-f6-rgb.tsv, t12-f6-de.tsv
├── t12-f6-umap.pmtiles, t12-f6-umap.png, t12-f6-umap.tsv.gz
├── cartloader-info.tsv         # cell analysis tables over all samples
├── cartloader-rgb.tsv, cartloader-de.tsv, cartloader-pseudobulk.tsv.gz
├── cartloader-heatmap.pdf, cartloader-heatmap.tsv
├── cartloader-umap.pmtiles, cartloader-umap.png, cartloader-umap.tsv.gz
├── genes_bin_counts.json
├── out-sa/                     # sample sa: catalog.yaml + its layers, as for one sample
└── out-sb/                     # sample sb
```

Each sample directory has the same files as a single-sample run, plus `-shared` copies of the UMAPs and cell tables computed over all samples (for example `t12-f6-shared-umap.pmtiles` and `cartloader-shared-info.tsv`). In a joint Xenium run the `xeniumranger` clusters are imported per sample during the `images` stage, so their files (`xeniumranger-cells-bulk-de.tsv`, `xeniumranger_assets.json`, ...) follow the [cell import output](../reference/import_cell.md#output).

The beginning of `multi-catalog.yaml`:

```yaml
id: out
analysis_type: multi-sample
n_samples: 2
samples:                        # the per-sample catalogs
  sa: out-sa/catalog.yaml
  sb: out-sb/catalog.yaml
assets:
  sge:
    counts: genes_bin_counts.json
  factors:                      # shared factor files, at the cartl/ root
    t12-f6:
      post: t12-f6-model.tsv
      rgb: t12-f6-rgb.tsv
      de: t12-f6-de.tsv
      info: t12-f6-info.tsv
      umap:
        pmtiles: t12-f6-umap.pmtiles
        png: t12-f6-umap.png
        tsv: t12-f6-umap.tsv.gz
    cartloader:
      ...
```

`mk/` has `sge.sa.done`, `sge.sb.done`, `ficture.done`, `cells.done`, a single `cartload.done`, and one `images.<id>.done` per sample (here for the Xenium Ranger import). See the [Multiple Samples guide](./pipelines/run_together_multi.md) and the [`run_cartload2_multi` reference](../reference/run_cartload2_multi.md#output).

---

## What to keep and what you can delete

| Keep or delete | What | Why |
|----------------|------|-----|
| **Keep** | `cartl/` | Your result: what CartoScope reads. Upload it as a whole. |
| **Keep** | `run_together.resolved.json` | The exact settings of the run, for your methods section and for reruns. |
| Keep while you may change the analysis | `tsv/`, `fic/`, `mk/`, `run_together.mk` | Needed to add a model, add a cell analysis or repackage without starting over ([how](./customize.md#finished-run)). Packaging reads `fic/`, so `cartl/` cannot be rebuilt without it. |
| Safe to delete after a successful run | `fic/tmp/`, `cartl/<catalog id>/tmp/`, `cartl/tmp/` | Scratch space. |
| Safe to delete if you will not repackage | `cartl/<catalog id>/transcripts_pixel_joined.tsv` and `.index` | Uncompressed and among the largest files of the package, but not listed in `catalog.yaml` and not uploaded. If the `cartload` stage runs again it is rebuilt from `fic/`. |
| Delete only when you are completely done | `tsv/`, `fic/` | They can be large. After this, changing the analysis means rerunning it from the start. |

Do not delete files inside `cartl/<catalog id>/` that `catalog.yaml` names: the viewer needs every one of them. Do not delete the done flags in `mk/` unless you mean to rerun that stage.

---

## See also

- [Where are outputs written, and which files should I keep?](../faq/find_outputs.md) (short answer)
- [Share and Publish](./publish.md): upload, deposit, annotate, and what is known about opening the result in CartoScope
- [Customizing a Run](./customize.md): change models, widths or cell analyses
- [`run_together` reference: Output](../reference/run_together.md#output)

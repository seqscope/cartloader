# What is `FICTURE` and `punkst`?

## FICTURE

[`FICTURE`](https://www.nature.com/articles/s41592-024-02415-2) is a segmentation-free method: it does not need cell outlines. It reconstructs the fine-scale tissue structure by first decomposing gene expression patterns across the tissue section into spatial factors and then assigning each pixel to these factors using local context. Biologically, these inferred factors may correspond to specific cell types, functional or physiological states, subcellular domains, or extracellular transcriptomic signatures.

By default, [`FICTURE`](https://www.nature.com/articles/s41592-024-02415-2) learns the spatial factors by fitting a standard latent Dirichlet allocation (LDA) model on a hexagonal grid overlaid on the spatial coordinates. Optionally, spatial factors can also be derived from external sources, such as single-cell or single-nucleus RNA-seq reference datasets, or from spatially agnostic factor learning methods (e.g., Seurat, Scanpy).

Reference (FICTURE): Si Y, Lee C, Hwang Y, et al. FICTURE: scalable segmentation-free analysis of submicron-resolution spatial transcriptomics. *Nature Methods* (2024). [doi:10.1038/s41592-024-02415-2](https://www.nature.com/articles/s41592-024-02415-2)

## punkst and FICTURE2

`CartLoader` does not run the original FICTURE Python package. It runs [`punkst`](https://github.com/Yichen-Si/punkst), which is bundled as a submodule. `punkst` includes a pipeline for the same pixel-level factor analysis as FICTURE, with improved efficiency and flexibility; its own documentation notes that the earlier Python package is still available but no longer maintained.

**FICTURE2** is the successor of FICTURE, implemented in `punkst`. Its paper describes it as a statistical model that infers the transcriptional program each individual molecule comes from, using gene identity and spatial context without segmentation or binning, with both unsupervised and reference-guided inference. The [ecosystem figure](../index.md#ecosystem-overview) says that CartLoader's pixel-level analysis is "enabled by FICTURE2", and the stage commands carry the name (`run_ficture2_multi`, `run_ficture2_multi_cells`).

Reference (FICTURE2): Si Y, Lee C, Cheng W, et al. Molecule-resolved inference reveals the spatial organization of transcriptional programs. *bioRxiv* (2026). [doi:10.64898/2026.10.29.762960](https://doi.org/10.64898/2026.10.29.762960) ([full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13734110/)) On these pages, "FICTURE" means the method, and "FICTURE2" or `punkst` means the software that `run_together` runs.

For the software, see the [`punkst` repository](https://github.com/Yichen-Si/punkst).

## Where FICTURE runs in `run_together`

`run_together` runs `FICTURE` through `punkst` in two stages:

- **`ficture-hex`** lays hexagons over the tissue, trains one LDA model per combination of `--width` and `--n-factor`, then applies each model at fine resolution (the **pixel decode**) and draws a UMAP of the hexagons.
- **`ficture-cells`** uses one trained model to describe cells (from cell outlines, centroids or a cell-by-gene matrix) and clusters them.

The commands, output directories and done flags of both are in the [stage table](../vignettes/concepts.md#at-a-glance), and [How the Pipeline Works](../vignettes/concepts.md#stages) explains each step in full. A model has a name like `t12_f24`: hexagon width 12 µm, 24 factors.

## How to control FICTURE from `run_together`

| What | Flag | Default on every profile |
|---|---|---|
| Hexagon width in µm (comma-separated for several) | `--width` | `12` |
| Number of factors (comma-separated for several) | `--n-factor` | `12,24,48` |
| Minimum molecules per hexagon | `--min-ct-per-unit-hexagon` | `50` (`100` on `cosmx_smi`) |
| Reuse the models of an earlier run instead of training | `--project-models <earlier output>` | — |
| Skip factor analysis entirely | `--no-ficture` | — |
| Genes left out of the models (they stay in the data) | `--exclude-feature-regex`, `--include-feature-list`, `--exclude-feature-list` | mitochondrial, ribosomal and predicted genes excluded |
| Single-molecule mode | `--always-single-molecule`, `--never-single-molecule` | on for the pixel decode, off for cells |

One model is trained for every combination of width and factor count, so `--width 12,18 --n-factor 12,24` trains four models. Every model is decoded and packaged as its own set of layers, which adds time and output size.

Some FICTURE settings, such as the training epochs, the random seed, the decode resolution and the color map, are not settable from `run_together`. The full list of what can and cannot be set is in [Customizing a Run](../vignettes/customize.md#settable).

## Choosing the width and the number of factors

For a first run keep the defaults (12 µm hexagons; 12, 24 and 48 factors) and compare the three models. The recommendation, what each number means and when to change it are in one place: [Choosing `--width` and `--n-factor`](../vignettes/concepts.md#choosing-width-and-n-factor).

See also:

- [How the Pipeline Works](../vignettes/concepts.md)
- [Understanding Your Results](../vignettes/results.md)
- [FICTURE Analysis reference](../reference/run_ficture2_multi.md)

!!! info "Related guides"
    - Changing widths, factor counts or filters, and adding models to a finished run: [Customizing a Run](../vignettes/customize.md).

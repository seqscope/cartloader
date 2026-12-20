*[ST]: Spatial transcriptomics
*[SGE]: Spatial Digital Gene Expression; the table of molecule positions (X, Y, gene, count) that ingest writes
*[µm]: micrometer
*[UMI]: Unique Molecular Identifier
*[MEX]: Matrix Exchange (10x sparse matrix format)
*[DNB]: DNA Nanoball (DNB)
*[MERFISH]: Multiplexed Error Robust Fluorescence In Situ Hybridization
*[FICTURE]: Segmentation-free method inferring latent spatial factors from SGE (Si et al., Nature Methods 2024)
*[punkst]: Fast implementation of FICTURE that CartLoader runs
*[PMTiles]: Single-file archive format for map tiles and web visualization
*[UMAP]: Uniform Manifold Approximation and Projection; nonlinear dimensionality reduction
*[PCA]: Principal Component Analysis; linear dimensionality reduction
*[LDA]: Latent Dirichlet Allocation
*[parquet]: Columnar storage format for large tabular datasets
*[DE]: Differential Expression; comparing groups to find significantly changed genes
*[OME‑TIFF]: Microscopy TIFF format from OME with rich metadata and pyramids
*[DAPI]: Fluorescent DNA stain that labels cell nuclei
*[MIP]: Maximum intensity projection of a z‑stack
*[GeoTIFF]: TIFF image with embedded geospatial referencing
*[GeoJSON]: JSON-based format for vector geospatial features
*[georeference]: Assign image pixels to spatial coordinates or a reference system
*[TSV]: Tab-separated values (plain-text table)
*[CSV]: Comma-separated values (plain-text table)
*[H&E]: Hematoxylin and eosin; standard histology stain
*[ROI]: Region of interest
*[LLM]: Large language model
*[S3]: Amazon Simple Storage Service (cloud file storage)
*[Leiden]: Graph-based clustering method used to group cells
*[hexagon width]: Flat-to-flat size of the FICTURE hexagons in µm (--width)
*[pixel decode]: FICTURE step that applies a trained model to assign factors to each molecule or 0.5 µm pixel
*[single-molecule mode]: Pixel decode that assigns factors to each molecule instead of a 0.5 µm pixel grid
*[joint run]: Several samples sharing one output directory and one factor model
*[joint model]: One factor model trained on all samples of a joint run
*[gene bins]: Groups of genes, each packaged as one molecule PMTiles file (--bin-count)

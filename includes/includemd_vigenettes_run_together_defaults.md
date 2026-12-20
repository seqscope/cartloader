!!! info "What `run_together` does unless you tell it otherwise"
    These defaults are the same on every platform. [How the Pipeline Works](../docs/vignettes/concepts.md) explains each term.

    - **Factor models:** 12 µm hexagons (`--width`) with 12, 24 and 48 factors (`--n-factor`), so three models. One model is trained per combination of the two.
    - **Pixel decode:** each model gives every molecule its most likely factors, at the molecule's own position (*single-molecule* mode). Cell analyses use the model with the most factors and decode on a grid of 0.5 µm pixels.
    - **Genes removed at ingest:** control and blank features (names starting with `Unassigned`, `Neg`, `BLANK`/`Blank`, `Intergenic`, `Deprecated`, `System`, `NCS-` or `NCP-`) are removed from the data completely. Change this with `--ingest-exclude-feature-regex`.
    - **Genes left out of the models:** predicted genes (`Gm` followed by a digit), mitochondrial genes (`mt-`, `MT-`) and ribosomal protein genes (`Rps`, `Rpl`) stay in the data but are not used for the factor models. Change this with `--exclude-feature-regex`.
    - **Molecule layers:** genes are grouped into up to 500 gene bins (`--bin-count`), one PMTiles file each.
    - **Molecules only:** `--no-ficture` packages the molecules without training any model; cell analyses are skipped as well.

    How to change each of these, and the options not listed here, is in [How the Pipeline Works](../docs/vignettes/concepts.md#feature-filters) and [Customizing a Run](../docs/vignettes/customize.md).

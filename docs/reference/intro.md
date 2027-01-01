# Reference Overview

This section documents the `CartLoader` CLI. Start with [`run_together`](./run_together.md), the recommended end-to-end workflow. The stage commands it runs are documented for reference: what each stage does, its options, and its output files. You do not run them yourself; `run_together` calls them and sets their options.

For a gentler introduction, read [How the Pipeline Works](../vignettes/concepts.md) first.

## run_together

- [Overview](./run_together.md): `run_together` runs ingest → FICTURE → cell analyses → packaging → images → (optional) annotation and upload, for one sample or many.
    - [Stages, selection & resume](./run_together.md#stages-selection-resume): which command each stage runs, its done flag and output directory.
    - [Not settable from run_together](./run_together.md#not-settable-from-run_together): stage options that `run_together` does not expose.
    - [If you used the older per-platform commands](./run_together.md#if-you-used-the-older-per-platform-commands): where each old action went.
- [Specifying Inputs](./run_together_inputs.md): Single-sample CLI, multi-sample sheet, and full JSON config.
- [Image Modalities](./run_together_images.md): Declaring morphology and histology images to package.
- [Platforms (Overview & Status)](./supported_platforms.md): Every technology and how it is run; the built-in platform profiles and their status.
    - [How Each Platform Is Configured](./platform_profiles.md): every key of every profile side by side, each platform's run written as a generic config, the ingest presets, and how to write your own profile.
    - [10x Xenium](./platforms/xenium.md), [10x Visium HD](./platforms/visium_hd.md), [CosMx SMI](./platforms/cosmx_smi.md), [MERSCOPE](./platforms/merscope.md), [Illumina StrataMap](./platforms/illumina.md), [BGI Stereo-seq](./platforms/stereoseq.md), [Seq-Scope](./platforms/seqscope.md), [Generic](./platforms/generic.md): Expected inputs and example commands per platform.
    - [10x Atera](./platforms/atera.md) (`--platform 10x_atera`): a newer profile; its page says what is untested.

## Stage Commands

`run_together` uses the multi-sample commands even for a single sample, so its outputs follow their layout. Each heading below names the `run_together` stage that runs the commands under it.

### SGE Preparation (stage `ingest`)

- [SGE Format Conversion](./sge_convert.md): `sge_convert` standardizes raw platform outputs into the unified SGE format, with optional visualization (`run_together` does not use its density filtering).
- [CosMx Reformatting](./reformat_cosmx.md): `reformat_cosmx` turns a CosMx SMI flat-file export into transcript, cell, and boundary inputs.
- `reformat_atera` does the same for a 10x Atera bundle (no page yet; `cartloader reformat_atera --help`).

### Analysis (stages `ficture-hex` and `ficture-cells`)

- [Multi-Sample FICTURE Analysis](./run_ficture2_multi.md): `run_ficture2_multi` trains joint factors across samples and decodes each sample.
- [Multi-Sample Cell Analysis](./run_ficture2_multi_cells.md): `run_ficture2_multi_cells` decodes cell analyses with the joint model.
- [Feature Customization](./feature_customization.md): Filtering features by list, substring, regex, or type at each stage.

### Packaging (stages `cartload` and `images`)

- [Asset Packaging](./run_cartload2.md): `run_cartload2` packages SGE and FICTURE outputs into PMTiles and a `catalog.yaml`.
- [Multi-Sample Asset Packaging](./run_cartload2_multi.md): `run_cartload2_multi` packages each sample of a joint run plus a shared `multi-catalog.yaml`.
- [Background Image Import](./import_image.md): `import_image` converts an image into a georeferenced PMTiles layer and registers it in the catalog.
- [Image PMTiles Y-Flip](./image_pmtiles_flip_y.md): `image_pmtiles_flip_y` negates the y coordinate of a raster PMTiles, for prebuilt image layers given with `flip_y=true`.
- [Cell Analysis Import](./import_cell.md): `import_xenium_cell` and `import_visiumhd_cell` import platform cell analyses as PMTiles layers.
- [Square Analysis Import](./import_square.md): `import_visiumhd_square` imports Visium HD square-bin analyses as PMTiles layers.

### AI Annotation (stage `anno`)

- [Annotate CartLoad Folder](./anno_cartload_folder.md): `anno_cartload_folder` AI-annotates every factor in a catalog and records the alias files.
- [Annotate Factors with an LLM](./annotate_factors_with_llm.md): `annotate_factors_with_llm` labels all factors of a model in one LLM call and writes an interactive report.

### Companion commands (run before or after `run_together`)

`run_together` does not call these commands; run them yourself before it (to prepare its input) or after it (to publish its output).

- [SGE Stitching](./sge_stitch.md): `sge_stitch` stitches two or more SGE tiles into one; its stitched transcript TSV can be given to `run_together --in-transcript`.
- [SGE Reorientation](./sge_orientate.md): `sge_orientate` rotates and flips an SGE.
- [AWS Upload](./upload_aws.md): `upload_aws` uploads catalog-listed files to any S3 path (`run_together --s3-upload` uploads to a fixed layout).
- [Update a Deployed Dataset](./update_deployed.md): `update_deployed` changes an output that is already on S3, such as making its AI labels again.
- [Zenodo Upload](./upload_zenodo.md): `upload_zenodo` uploads a packaged directory to a new or existing Zenodo deposition.

!!! info "Related guides"
    - After a run: [Understanding Your Results](../vignettes/results.md), [Share and Publish](../vignettes/publish.md).
    - Changing settings: [Customizing a Run](../vignettes/customize.md).
    - A failed run: [Troubleshooting](../faq/troubleshooting.md).

# Known Gaps

This page lists the questions these pages cannot answer yet, in one place. Each entry says what is known, what is not, and what to do in the meantime. Other pages link here instead of repeating the same note.

"Not known" below means that it could not be confirmed from the `cartloader` code, its help text or a test run when these pages were written. It does not mean that the feature is missing.

If you have an answer to one of these, or need one, please [open an issue](https://github.com/seqscope/cartloader/issues).

---
## Analysis choices

| Question | What is known | Not known |
|---|---|---|
| Which `--width` and `--n-factor` suit my tissue or platform? | The defaults are the same on every platform: 12 µm hexagons and three models with 12, 24 and 48 factors. [Choosing `--width` and `--n-factor`](../vignettes/concepts.md#choosing-width-and-n-factor) gives general advice that follows from what the two settings mean. | No measured, per-platform or per-tissue recommendation. |
| When should I change single-molecule mode? | By default it is on for the pixel decode and off for the cell decode, on every platform; `--always-single-molecule` and `--never-single-molecule` change that ([Single-molecule mode](../vignettes/concepts.md#single-molecule)). | Advice on when to change the defaults. |
| How do I change a `FICTURE` or packaging option that `run_together` does not expose? | The options are listed under [What you can and cannot set](../vignettes/customize.md#settable). The cell analyses are open through `extra_flags`. | A supported way to set the others. |
| Can I project a model onto data from a different gene panel? | Projection (`--project-models`) is described in [Customizing a Run](../vignettes/customize.md#project) for data with the same genes. | What happens to genes that are in only one of the two panels. |
| How many samples can a joint run hold, and how are batch effects handled? | A joint run trains one model on all samples together ([Multiple Samples](../vignettes/pipelines/run_together_multi.md)). | A tested upper limit on the number of samples, and any advice on batch effects. |

---
## Viewing and publishing

| Question | What is known | Not known |
|---|---|---|
| How do I open my own uploaded dataset in CartoScope? | The address form of the maintainers' example datasets, shown in [Share and Publish](../vignettes/publish.md#open-your-data-in-cartoscope). | Whether that form opens a dataset in your own bucket, and what access (public read, CORS) the bucket needs. |
| How do I open a joint run (`multi-catalog.yaml`) or a Zenodo deposit in CartoScope? | What is uploaded and where ([Share and Publish](../vignettes/publish.md)). | The address to open either one. |
| Can I preview a packaged directory on my own computer before uploading? | The packaged directory is `catalog.yaml` plus the PMTiles it lists. | Whether CartoScope, or another viewer, can open it from a local path. |

For these, see the [CartoScope documentation](https://seqscope.github.io/cartoscope3o/) or ask the maintainers.

---
## AI annotation

| Question | What is known | Not known |
|---|---|---|
| What does `--anno` or `--anno-deep` cost? | The number of requests a run makes ([Share and Publish](../vignettes/publish.md#ai-annotation-optional)). | The cost in money: it has not been measured and depends on the provider and model. |
| Which provider and model should I use? | The providers and how to set a key ([Share and Publish](../vignettes/publish.md#ai-annotation-optional)). | A recommendation for users outside the University of Michigan. |

---
## Runtime, memory and disk

| Question | What is known | Not known |
|---|---|---|
| How long does a run take, and how much memory and disk does it need? | Only the Docker quick start's kidney example has figures ([Quick Start with Docker](../vignettes/quickstart/run_in_docker.md)). The memory target of the pixel decode and how it scales with `-j` are in the [`--max-ram-gb` table](../reference/run_together.md#memory-target-max-ram-gb). | Measured runtime, peak memory and output size for the full-size examples (the Xenium lung run, the Visium HD mouse brain run, the five-section MERFISH run). |
| How do I run on an HPC cluster with a job scheduler, or on a cloud machine? | `run_together` runs on one machine and parallelizes with `-j` and `--threads` ([How to speed up runs](./speed_up_runs.md)). | A guide for job schedulers or cloud machines. |

---
## Images

| Question | What is known | Not known |
|---|---|---|
| How do I add or re-orient an image after a run has finished? | Repeating the command does nothing; deleting `mk/images.<id>.done` reruns the whole images stage, which appends every image line to `catalog.yaml` a second time ([Background Images](../vignettes/images.md#preview-and-check)). `--restart` rebuilds everything cleanly. | A tested procedure short of `--restart`, and whether CartoScope accepts a catalog in which an image is listed twice. |
| Does a Visium HD `.btf` H&E work on a full-size image? | A `.btf` (or `.tf8`) file is accepted under its own name; a small BigTIFF test file named `.btf` was converted to PMTiles ([Visium HD](../reference/platforms/visium_hd.md#accepted-file-names)). | A run on a full-size 10x image. |
| How do I add a Visium HD H&E when only `tissue_hires_image.png` or `tissue_lowres_image.png` was deposited? | The sample's `hne` field places an image at `microns_per_pixel` µm per pixel, which is right only for the full-resolution image ([Visium HD](../reference/platforms/visium_hd.md#which-image-is-the-he)). | A tested way to place a downsized copy, for example through `--image` with its own pixel size. |
| Does the published Docker image contain `jq`? | The Visium HD H&E step and the Xenium/Atera H&E step call `jq`. The repository `Dockerfile` installs it. When `jq` is not on the `PATH` and the images stage needs it, `run_together` prints `WARNING: jq is not on PATH; the H&E step reads its pixel size with jq and will fail. Install jq (apt-get install jq / brew install jq).` while planning. | Whether the published image was built from a `Dockerfile` that installs it. Check with `docker run --rm --entrypoint which hyunminkang/cartloader:latest jq`. |
| Does the Xenium post-run H&E recipe (alignment file) work end to end? | The recipe in [Background Images](../vignettes/images.md#xenium-he-with-an-alignment-file) was checked with `--dry-run`. | A full run on the downloaded image, and a picture of the result. |
| Which CosMx file can serve as a background image? | The CosMx profile finds no image; `--image` accepts one ([CosMx SMI](../reference/platforms/cosmx_smi.md#images)). | Which export file to use, and the pixel size and offset that place it. |
| Which MERSCOPE z-plane should I import? | Each mosaic file is one plane, and exactly the file you name is imported ([MERSCOPE](../reference/platforms/merscope.md)). | Advice on which plane to choose. |
| Is there a result picture made with the current defaults? | The reference pictures in the guides were made with an earlier version and earlier settings (18 µm, 24 factors); each says so. | Pictures and CartoScope links made with the current defaults. |

---
## Platforms

Grouped by platform, one row per open question or known problem. "Not known or not working" includes problems in the code that the pages work around; they are listed so that you are not surprised by them.

| Platform | What is known | Not known or not working |
|---|---|---|
| 10x Xenium | Files are placed by the pixel size in their OME metadata ([Xenium](../reference/platforms/xenium.md#expected-input)). | Whether an image re-saved without OME metadata works. |
| 10x Visium HD | The 2 µm counts are read only as the three MEX files of `filtered_feature_bc_matrix/` ([Visium HD](../reference/platforms/visium_hd.md#if-your-data-is-not-in-the-standard-layout)). | A tested way to run a deposit that has only `filtered_feature_bc_matrix.h5`, an `.h5ad` or an R object. |
| 10x Atera | The conversion step was run on 10x's tiny public sample; everything else was checked with `--dry-run` ([Atera](../reference/platforms/atera.md)). | A complete run, the H&E image, joint runs and larger bundles. |
| 10x Atera | The conversion needs `zarr>=3`, which needs Python 3.11 or newer ([installation](../installation.md)). Without it, planning prints `WARNING: the 10x_atera ingest needs zarr>=3 (Python >= 3.11), which is not installed here; install it with pip install 'cartloader[atera]' before running.` The repository `Dockerfile` installs only the `[ai]` extra, on an Ubuntu 22.04 base whose system Python is 3.10. | The Docker image is not expected to run Atera ingest as built; this was inferred from the `Dockerfile` and not tested in the image. Install locally for Atera ([Atera guide](../vignettes/subregion_tutorials/atera.md)). |
| 10x Atera | In a joint run (`--samples` with several regions) the dry run plans no step that records the Azimuth display names or cell-type labels. | The Azimuth layers of a joint run are expected to show cluster numbers only; inferred from the dry run, not seen in a finished run. |
| 10x Atera | The profile always plans the three Azimuth cell analyses; the dry run does not check whether the bundle contains them. | What happens on a bundle without Azimuth annotations. The [Atera guide](../vignettes/subregion_tutorials/atera.md#cells-a-bundle-without-azimuth-annotations) gives a config that removes them. |
| 10x Atera | `reformat_atera` writes an Azimuth full-hierarchy cluster file, but no cell analysis of the profile uses it. | Whether it should become a layer. |
| CosMx SMI | The conversion uses 0.12028 µm per pixel; the starter tutorial's dataset states 120 nm ([Pixel size](../reference/platforms/cosmx_smi.md#pixel-size)). | Which value applies to a given instrument. |
| CosMx SMI | The `cosmx_smi` ingest preset of `sge_convert` reads `x_global_px`, `y_global_px` and `target`, and applies no pixel-to-µm scale. The CosMx profile does not use this preset (it runs `reformat_cosmx`). | A test of the preset on real data ([How Each Platform Is Configured](../reference/platform_profiles.md#cosmx_smi)). |
| MERSCOPE | The accepted files and columns ([MERSCOPE](../reference/platforms/merscope.md#expected-input)). | A worked example with cells and images on a full folder; which software versions write a `cell_metadata.csv` whose first column has an empty header (the profile's default) rather than a named one, and whether current software writes `cell_boundaries.csv` with one row per vertex. |
| Stereo-seq | The file suffixes the profile looks for, and that SAW must have `convert gef2gem` ([Stereo-seq](../reference/platforms/stereoseq.md#expected-input)). | Which SAW versions write which files and where; whether a GEM with a bin size above 1 works, and in what unit its `x`, `y` are (the Stereo-seq profile and the GEM recipe use `--units-per-um 2`, the 0.5 µm grid of a bin1 GEM). |
| Stereo-seq | The repository `Dockerfile` does not install SAW. | The Docker route of the [Stereo-seq guide](../vignettes/subregion_tutorials/stereoseq.md#full-run) mounts your own SAW binary (`--saw`); this was not tested. |
| Seq-Scope | The MEX files and the raw TSV columns that are read ([Seq-Scope](../reference/platforms/seqscope.md#expected-input)). | Where the MEX sits in a NovaScope output tree, and which NovaScope step writes the raw TSV. |
| Illumina StrataMap | The MEX files and the optional boundary file ([Illumina StrataMap](../reference/platforms/illumina.md#expected-input)). | Whether StrataMap delivers a registered H&E, and under what name. No real StrataMap file was used for the [guide](../vignettes/subregion_tutorials/illumina.md). |
| Nova-ST | The `nova_st` preset (columns `x`, `y`, `geneID`, `MIDCount`; lines starting with `#` skipped, except that a header line written as `#geneID ...` is used as the header) is the only format evidence ([Nova-ST guide](../vignettes/subregion_tutorials/novast.md)). | The coordinate unit, whether `geneID` holds gene symbols or Ensembl IDs, and the file name. |
| Open-ST, Salus-STS, STARmap PLUS, seqFISH+, Singular G4X | Each runs as a molecule table through `--platform generic`; the guides are fill-in templates checked with `--dry-run` and `--only ingest` on invented tables. | Everything about the vendor files: names, columns, delimiter, coordinate unit; for seqFISH+, whether coordinates are global or per field of view; for G4X, whether the images share the transcript origin. No example dataset. |
| Generic | `xy.png`, the ingest preview, is drawn by `spatula draw-xy`. | On a table of only a few rows (three in the test) it crashed; larger tables worked. Probably a tiny-input edge case. |
| CODEX | Not supported: `run_together` needs a transcript source for every sample, and CODEX is protein imaging ([Supported Platforms](../reference/supported_platforms.md#technologies)). | Any route; an image can be attached only to a sample that has transcripts. |

# CartLoader

**CartLoader turns the raw output of a spatial transcriptomics instrument into map layers that the [CartoScope](https://seqscope.github.io/cartoscope3o/) viewer can display.**
One command, [`cartloader run_together`](./reference/run_together.md), converts the molecules, finds spatial factors with FICTURE, analyzes the cells, adds the background images and packages everything as web map tiles.
It works for one sample or many. Eight platforms have a built-in profile (10x Xenium, 10x Atera, 10x Visium HD, CosMx SMI, MERSCOPE, Stereo-seq, Seq-Scope, Illumina StrataMap), and any other platform that gives a table of molecule positions (Pixel-seq, Nova-ST, Open-ST, Salus-STS, STARmap PLUS, seqFISH+, Singular G4X, ...) runs through the generic profile. Every one of them has a [platform guide](./vignettes/intro.md#platform-guides).

## Where do I start?

| You have | Go to |
|---|---|
| Nothing installed yet; you want to see it work | [Get Started](./vignettes/quickstart/intro.md) |
| One sample of your own | The [guide for your platform](./vignettes/intro.md#platform-guides), then the [Single Sample guide](./vignettes/pipelines/run_together.md) |
| A platform you cannot find in the list | [Supported Platforms](./reference/supported_platforms.md#platforms-at-a-glance): one row per technology, with how it is run |
| Files that may not match what the pipeline expects (a GEO download, renamed files) | The **Expected Input** section of [your platform's page](./reference/supported_platforms.md) |
| A question about a default (why this column, this unit, this cell analysis) | [How Each Platform Is Configured](./reference/platform_profiles.md): every platform profile, key by key |
| Several samples to compare | [Multiple Samples guide](./vignettes/pipelines/run_together_multi.md) |
| A finished run | [Understanding Your Results](./vignettes/results.md), then [Share and Publish](./vignettes/publish.md) |
| A run that failed | [Troubleshooting](./faq/troubleshooting.md) |
| A question these pages do not answer | [Known Gaps](./faq/known_gaps.md) lists what is not documented yet |

To try it with no installation, run the prebuilt Docker image on the small dataset shipped inside it:

```bash
# Runs the whole pipeline on the small Seq-Scope dataset shipped inside the image.
# Needs Docker only; results appear in ./out/seqscope_hippo on your machine.
docker run --rm -v $(pwd)/out:/out hyunminkang/cartloader:latest \
  run_together --platform seqscope \
    --in-transcript /app/data/sge/transcripts.unsorted.tsv.gz \
    --out-dir /out/seqscope_hippo --id seqscope_hippo --width 18 --n-factor 6,12
```

The [Docker quick start](./vignettes/quickstart/run_in_docker.md) explains every option of this command and what it writes.

---

## A Scalable, Harmonized, and Cloud-friendly Ecosystem

Spatial transcriptomics (ST) technologies have revolutionized our ability to map molecular features with remarkable resolution—down to cellular and subcellular levels. The rapid development of sequencing-based platforms (e.g., [Seq-Scope](https://www.nature.com/articles/s41596-024-01065-0), [Stereo-seq](https://www.bgi.com/global/service/spatial-transcriptome-stereo-seq), [Pixel-seq](https://www.cell.com/cell/fulltext/S0092-8674(22)01367-8), [10x Visium HD](https://www.10xgenomics.com/platforms/visium)) and imaging-based platforms (e.g., [10x Xenium](https://www.10xgenomics.com/platforms/xenium), [Vizgen MERSCOPE](https://vizgen.com/merscope-ultra/), [CosMx SMI](https://nanostring.com/products/cosmx-spatial-molecular-imager)) has led to an explosion in the production of ST datasets across diverse tissues and species.

However, the rapid diversification of spatial transcriptomics platforms has led to heterogeneous data formats, inconsistent metadata schemas, and platform-specific analysis pipelines. Moreover, existing tools often lack the scalability to visualize gigapixel-scale data without downsampling.

To address this challenge, we introduce a scalable, harmonized, and cloud-friendly CartoScope ecosystem for spatial omics data across platforms.

## Ecosystem Overview

The CartoScope ecosystem takes raw submicron-resolution spatial transcriptomics (µST) data to interactive exploration in four steps, with an AI agent working across the last two:

![The CartoScope ecosystem, left to right. Raw µST Data: imaging platforms (Xenium, MERFISH, Atera, CosMx SMI, STARmap+, SeqFISH+, Singular G4X, CODEX) and sequencing platforms (Seq-Scope, Visium HD, Stereo-seq, Pixel-seq, Open-ST, Nova-ST, Salus-STS, StrataMap), optionally with histology and cell segmentation. CartLoader: a harmonized µST pipeline with pixel-level analysis enabled by FICTURE2; segmentation-independent, cross-technology harmonization, scalable processing. CartoStore: an AWS Open Data Registry for µST with 400+ datasets, 16+ technologies and 30+ tissue types, plus external sources of harmonized data in CORS-compatible repositories (AWS, Google Cloud, Zenodo). CartoScope: interactive exploration, analysis and sharing. Below them, CartoAgent: an AI agent for executable spatial analysis that works with CartoStore and CartoScope.](./images/cartoscope_ecosystem.png)

| Component | Role |
|---|---|
| **Raw µST Data** | The output of diverse spatial technologies, imaging-based and sequencing-based, optionally with histology images and cell segmentation. |
| **CartLoader** (this site) | The harmonized µST pipeline. It converts each platform's output to one format and runs pixel-level analysis with FICTURE2: segmentation-independent, harmonized across technologies, and scalable. |
| **CartoStore** | The AWS Open Data Registry for µST, holding datasets processed by CartLoader. Harmonized data in other CORS-compatible repositories (AWS, Google Cloud, Zenodo) can be used as external sources. |
| **CartoScope** | The web application for interactive exploration, analysis and sharing. |
| **CartoAgent** | An AI agent for executable spatial analysis. It works with CartoStore data and CartoScope sessions. |

Together, they provide a unified solution for working with raw pixel-level spatial omics data — whether from our repository or your own lab — without sacrificing resolution or reproducibility.

## Core Module Details

=== "**Raw µST Data**"

    The input of the ecosystem: the files an instrument or its vendor software delivers for one tissue section, optionally with histology images and cell segmentation. CartLoader reads them with `cartloader run_together`. How each technology in the figure is run:

    | Technology | Imaging or sequencing | How `run_together` runs it | Guide |
    |---|---|---|---|
    | 10x Xenium | imaging | dedicated profile, `--platform 10x_xenium` | [Xenium](./vignettes/subregion_tutorials/xenium.md) |
    | MERFISH (Vizgen MERSCOPE) | imaging | dedicated profile, `--platform merfish` | [MERSCOPE](./vignettes/subregion_tutorials/merscope.md) |
    | 10x Atera | imaging | dedicated profile, `--platform 10x_atera` | [Atera](./vignettes/subregion_tutorials/atera.md) |
    | CosMx SMI | imaging | dedicated profile, `--platform cosmx_smi` | [CosMx SMI](./vignettes/subregion_tutorials/cosmxsmi.md) |
    | STARmap+ (STARmap PLUS) | imaging | molecule table through `--platform generic` | [STARmap PLUS](./vignettes/subregion_tutorials/starmap.md) |
    | SeqFISH+ | imaging | molecule table through `--platform generic` | [seqFISH+](./vignettes/subregion_tutorials/seqfish.md) |
    | Singular G4X | imaging | molecule table through `--platform generic` | [Singular G4X](./vignettes/subregion_tutorials/g4x.md) |
    | CODEX | imaging (protein) | **not supported** by `run_together`: every sample needs a transcript table | none |
    | Seq-Scope | sequencing | dedicated profile, `--platform seqscope` | [Seq-Scope](./vignettes/subregion_tutorials/seqscope.md) |
    | 10x Visium HD | sequencing | dedicated profile, `--platform 10x_visium_hd` | [Visium HD](./vignettes/subregion_tutorials/visiumhd.md) |
    | Stereo-seq | sequencing | dedicated profile, `--platform stereoseq` | [Stereo-seq](./vignettes/subregion_tutorials/stereoseq.md) |
    | Pixel-seq | sequencing | `--platform generic` with the `pixel_seq` ingest preset | [Pixel-seq](./vignettes/subregion_tutorials/pixelseq.md) |
    | Open-ST | sequencing | molecule table through `--platform generic` | [Open-ST](./vignettes/subregion_tutorials/openst.md) |
    | Nova-ST | sequencing | `--platform generic` with the `nova_st` ingest preset | [Nova-ST](./vignettes/subregion_tutorials/novast.md) |
    | Salus-STS | sequencing | molecule table through `--platform generic` | [Salus-STS](./vignettes/subregion_tutorials/salus.md) |
    | StrataMap (Illumina) | sequencing | dedicated profile, `--platform illumina` | [Illumina StrataMap](./vignettes/subregion_tutorials/illumina.md) |

    Only some of these guides run a public example dataset. The others use placeholder paths and say at the top what was and was not tested: those with a dedicated profile assume the platform's standard output, and the generic-table guides are fill-in templates for a molecule table you describe yourself. [Supported Platforms](./reference/supported_platforms.md) has the full table, and [How Each Platform Is Configured](./reference/platform_profiles.md) shows how every default of every profile is set.

=== "[**`CartLoader`**](https://seqscope.github.io/cartloader)"

    **CartLoader** is the harmonized µST pipeline of the ecosystem: the backend that prepares data for CartoStore and CartoScope. Its pixel-level analysis is enabled by [FICTURE2](https://pmc.ncbi.nlm.nih.gov/articles/PMC13734110/), implemented in [`punkst`](https://github.com/Yichen-Si/punkst) ([What is FICTURE?](./faq/ficture.md)).

    - **Segmentation-independent**: spatial factors are inferred from the molecules themselves, so no cell outlines are needed. Cell segmentation, when you have it, adds cell layers.
    - **Cross-technology harmonization**: every platform's output is converted to one molecule format and one set of output layers.
    - **Scalable processing**: one resumable command for one sample or for many samples with a joint model.

    !!! abstract "Table of Contents"
        The current document includes:

        - [**Get Started**](./vignettes/quickstart/intro.md): [install](./installation.md) `CartLoader` or use Docker, run two examples, and read [How the Pipeline Works](./vignettes/concepts.md).
        - [**Guides**](./vignettes/intro.md): `run_together` for a [single sample](./vignettes/pipelines/run_together.md) and for [multiple samples](./vignettes/pipelines/run_together_multi.md), a [full Visium HD run](./vignettes/pipelines/visiumhd.md), [understanding your results](./vignettes/results.md), [sharing and publishing](./vignettes/publish.md), [background images](./vignettes/images.md), [customizing a run](./vignettes/customize.md), and a [guide for each platform](./vignettes/intro.md#platform-guides).
        - [**Reference**](./reference/intro.md): `run_together` options, the platform pages, [how each platform profile is configured](./reference/platform_profiles.md), and the stage commands it runs.
        - [**FAQ**](./faq/intro.md): common questions, [troubleshooting](./faq/troubleshooting.md) and [known gaps](./faq/known_gaps.md).

    !!! info "Key Features"

        - **One-Command Pipeline**: [`run_together`](./reference/run_together.md) runs conversion, FICTURE, cell analyses, image import, packaging, and optional publishing and AI annotation as one resumable Makefile, for one sample or a joint multi-sample model.
        - **Cross-Platform Format Conversion**: Converts raw SGE data from diverse ST platforms (public or your own) into a unified format, enabling consistent downstream processing.
        - **Spatial Factor Inference**: Applies [FICTURE2](https://pmc.ncbi.nlm.nih.gov/articles/PMC13734110/) (implemented in [`punkst`](https://github.com/Yichen-Si/punkst); the successor of [FICTURE](https://www.nature.com/articles/s41592-024-02415-2)) to infer spatial factors directly from pixel-level data, capturing biological patterns without requiring cell segmentation.
        - **Multi-Modal Alignment**: Aligns and overlays histology images with SGE data so all layers share a common coordinate system for pixel-accurate comparisons.
        - **Cloud-Friendly Outputs**: Produces compact, geospatially-indexed data formats suitable for web visualization and cloud storage.
        - **Batch Integration**: Trains one joint FICTURE model across samples, so factors are directly comparable and reveal shared or differential features across tissues.
        - **Modular and Reproducible Workflow**: Orchestrates all steps through a Makefile-based system to ensure scalability, transparency, and reproducibility.

    

=== "[**`CartoStore`**](https://github.com/seqscope/cartostore)"

    **CartoStore** is the AWS Open Data Registry for µST: the data repository that hosts datasets processed by CartLoader and makes them accessible to CartoScope. Visit the [CartoStore Repository](https://github.com/seqscope/cartostore) to access public datasets.

    !!! info "Key Features"

        - **400+ datasets**, ready for interactive exploration with their FICTURE analysis results, morphology images and cell analysis results.
        - **16+ technologies** and **30+ tissue types**.
        - **Continuously growing**: new datasets are added as they are processed.
        - **External sources**: harmonized µST data kept in other CORS-compatible repositories (AWS, Google Cloud, Zenodo) can be used alongside the registry.


=== "[**`CartoScope`**](https://seqscope.github.io/cartoscope3o/)"

    **CartoScope** is the web application of the ecosystem, for interactive exploration, analysis and sharing of spatial omics data without programming. Visit the [CartoScope Documentation](https://seqscope.github.io/cartoscope3o/) for more details.

    These pages cover producing and uploading a dataset with CartLoader. How to load your own upload into CartoScope is a CartoScope question that this site does not answer yet; see [Share and Publish](./vignettes/publish.md#open-your-data-in-cartoscope).

    !!! info "Explore"

        - Multi-resolution visualization, from the molecular to the organ scale.
        - Genes, programs (spatial factors) and cell types as map layers, together with aligned morphology images (H&E, DAPI, fluorescence).

    !!! info "Analyze"

        - ROI analysis and statistics: define regions of interest interactively and extract their spatial features.
        - Cross-dataset comparison.
        - Conditional, co-expression and program-level queries.

    !!! info "Share"

        - Export figures and data.
        - Web-based sharing and bookmarks: save a workspace (layers, styling, ROIs) and share it by a link.


=== "**CartoAgent**"

    **CartoAgent** is an AI agent for executable spatial analysis. It works on top of CartoStore and CartoScope. This site does not document it; the list below repeats what the ecosystem figure states.

    !!! info "Operate"

        - Access CartoStore data and CartoScope state.
        - Execute reproducible spatial workflows.
        - Create ROIs, aliases and analysis sessions.

    !!! info "Analyze & Verify"

        - Factor annotation and adversarial verification.
        - Tissue/domain and conditional spatial analysis.
        - Cell-level visual verification.

    !!! info "Close the Loop"

        - Human-gated semantic adjudication.
        - Write verified results back to CartoScope.

---

## Citations

!!! info "Citations"

    If you use CartoScope in your research, please cite:

    * CartoScope: [10.5281/zenodo.18739064](https://doi.org/10.5281/zenodo.18739064)
    * FICTURE2: Si Y, Lee C, Cheng W, et al. Molecule-resolved inference reveals the spatial organization of transcriptional programs. *bioRxiv* (2026). [doi:10.64898/2026.10.29.762960](https://doi.org/10.64898/2026.10.29.762960) ([full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13734110/))
    * FICTURE: Si Y, Lee C, Hwang Y, et al. FICTURE: scalable segmentation-free analysis of submicron-resolution spatial transcriptomics. *Nature Methods* (2024). [doi.org/10.1038/s41592-024-02415-2](https://www.nature.com/articles/s41592-024-02415-2)

    CartLoader runs FICTURE2 through [`punkst`](https://github.com/Yichen-Si/punkst). See [What is FICTURE?](./faq/ficture.md).

--- 

## Contact Us

{% include-markdown "../includes/contact-us.md" %}
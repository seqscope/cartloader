# CartLoader

## Overview

`CartLoader` is a scalable, harmonized, and cloud-friendly pipeline for spatial omics data.

Spatial transcriptomics (ST) technologies have revolutionized our ability to map molecular features with remarkable resolution—down to cellular and subcellular levels.  While the rapid development of sequencing-based platforms (e.g., Seq-Scope, Stereo-seq, Pixel-seq, 10x Visium HD) and imaging-based platforms (e.g., 10x Xenium, Vizgen MERSCOPE, CosMx SMI) has led to an explosion in the production of ST datasets across diverse tissues and species, this platform diversity has also introduced heterogeneous data formats and metadata schemas, which further obstruct efforts toward standardized data ingestion, cross-platform format conversion, and reproducible analytical workflows.

**`CartLoader`** is a harmonized, scalable pipeline for high-resolution spatial omics data processing and analysis with retaining the original resolution.

`CartLoader` is one part of the CartoScope ecosystem:

![The CartoScope ecosystem: raw µST data from imaging and sequencing platforms, CartLoader, CartoStore, CartoScope, and CartoAgent](./docs/images/cartoscope_ecosystem.png)

- **Raw µST data**: the output of diverse imaging-based and sequencing-based spatial technologies, optionally with histology and cell segmentation.
- **CartLoader** (this repository): the harmonized µST pipeline, with pixel-level analysis enabled by [FICTURE2](https://pmc.ncbi.nlm.nih.gov/articles/PMC13734110/) ([`punkst`](https://github.com/Yichen-Si/punkst)); segmentation-independent, harmonized across technologies, scalable.
- **[CartoStore](https://github.com/seqscope/cartostore)**: the AWS Open Data Registry for µST; harmonized data in other CORS-compatible repositories (AWS, Google Cloud, Zenodo) can serve as external sources.
- **[CartoScope](https://seqscope.github.io/cartoscope3o/)**: interactive exploration, analysis and sharing in the browser.
- **CartoAgent**: an AI agent for executable spatial analysis on CartoStore data and CartoScope sessions.

## Quick Start

`cartloader run_together` takes a sample from raw platform output to deployable CartoScope assets (SGE conversion, FICTURE spatial factors, cell analyses, background images, and PMTiles packaging) in one resumable command. Try it with the prebuilt Docker image and its bundled starter dataset:

```bash
# Runs the whole pipeline on the small Seq-Scope dataset shipped inside the image (needs Docker only).
docker run --rm -v $(pwd)/out:/out hyunminkang/cartloader:latest \
  run_together --platform seqscope \
    --in-transcript /app/data/sge/transcripts.unsorted.tsv.gz \
    --out-dir /out/seqscope_hippo --id seqscope_hippo --width 18 --n-factor 6,12
```

The packaged result is written to `out/seqscope_hippo/cartl/seqscope_hippo/`. See [Get Started](https://seqscope.github.io/cartloader/vignettes/quickstart/intro/) for the full walkthrough, including a local installation.

## Installation

Installation instructions are in the [Installation Guide](./docs/installation.md) ([online](https://seqscope.github.io/cartloader/installation/)).

## Documentation

The full documentation, including guides for each platform and the `run_together` reference, is at **https://seqscope.github.io/cartloader/**.

- [Get Started](https://seqscope.github.io/cartloader/vignettes/quickstart/intro/): Docker and local quick starts, and how the pipeline works.
- [Guides](https://seqscope.github.io/cartloader/vignettes/intro/): single sample, multiple samples, a full Visium HD run, understanding results, publishing, background images, customizing a run, and a guide for every platform (imaging, sequencing and generic).
- [Reference](https://seqscope.github.io/cartloader/reference/intro/): every `run_together` option, the platform profiles and how each default is set, and the stage commands.
- [FAQ](https://seqscope.github.io/cartloader/faq/intro/) and [Troubleshooting](https://seqscope.github.io/cartloader/faq/troubleshooting/).

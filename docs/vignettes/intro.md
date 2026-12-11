# Guides

These guides show how to process spatial transcriptomics data with [`run_together`](../reference/run_together.md), the recommended way to run `CartLoader`: one command per run that takes raw platform output to deployable CartoScope assets.

New to `CartLoader`? Start with [Get Started](./quickstart/intro.md), and read [How the Pipeline Works](./concepts.md) for the stages of a run and the terms these guides use (factor, hexagon width, model, catalog).

## Which guide do I need?

| You want to | Read |
|---|---|
| Process one sample from start to finish | [Single Sample](./pipelines/run_together.md) |
| Process several samples with one shared model, or several independent samples in one command (`--out-root`) | [Multiple Samples](./pipelines/run_together_multi.md) |
| Run a full Visium HD sample with its H&E image, cells and square bins | [Visium HD Full Run](./pipelines/visiumhd.md) |
| Know what each output file is and which to open first | [Understanding Your Results](./results.md) |
| Upload a result to your own AWS S3 bucket, deposit it on Zenodo, or label the factors with AI | [Share and Publish](./publish.md) |
| Add an H&E or DAPI image behind the data | [Background Images](./images.md) |
| Change a setting, add a model to a finished run, or rerun one stage | [Customizing a Run](./customize.md) |
| Run your platform's data, starting with a small example where one exists | [Platform Guides](#platform-guides) |
| See how your platform's defaults are set | [How Each Platform Is Configured](../reference/platform_profiles.md) |
| Check whether your files match what the pipeline expects | The Expected Input section of [your platform's page](../reference/supported_platforms.md) |

!!! question
    - [Which page should I read for my platform?](../faq/choose_platform.md)
    - Something failed? See [Troubleshooting](../faq/troubleshooting.md).

## run_together Guides

<div class="grid cards generic" markdown>

-   <figure markdown="span">
    ![Single sample](../images/pipeline_vignettes/xenium_human_lung_cancer_v1.2.t18_f24_p18_a6.png){ width="100%" }
    <figcaption class="figure-caption-vigintro-large">**Single Sample**: one command from raw output to CartoScope assets</figcaption>
    </figure>

    [Read](./pipelines/run_together.md){ .md-button .md-button--primary .button-tight-small }

-   <figure markdown="span">
    ![Multiple samples](../images/multisample_vigenettes/multi-sample_results.png){ width="100%" }
    <figcaption class="figure-caption-vigintro-large">**Multiple Samples**: one shared model across samples</figcaption>
    </figure>

    [Read](./pipelines/run_together_multi.md){ .md-button .md-button--primary .button-tight-small }

-   <figure markdown="span">
    ![Visium HD full run](../images/pipeline_vignettes/visiumhd_3prime_mouse_brain.t18_f24_p18_a6.png){ width="100%" }
    <figcaption class="figure-caption-vigintro-large">**Visium HD Full Run**: transcripts, H&E, cells and square bins</figcaption>
    </figure>

    [Read](./pipelines/visiumhd.md){ .md-button .md-button--primary .button-tight-small }

</div>

The figures on this page were produced with an earlier version of the pipeline and earlier settings; they show the kind of result a run gives, not the output of the current commands.

## After a Run

- [**Understanding Your Results**](./results.md): the output directories, the files to open first, and how to read a factor table.
- [**Share and Publish**](./publish.md): AWS S3, Zenodo, optional AI annotation of factors, and what is known about opening your own data in CartoScope.
- [**Background Images**](./images.md): add or change H&E and DAPI layers, and fix their orientation.
- [**Customizing a Run**](./customize.md): recipes for changing settings, and a table of what can and cannot be set from `run_together`.

!!! info "Need more control?"
    Everything in these guides is done with one `run_together` command, through its flags or a `--config` file. [Customizing a Run](./customize.md) lists the recipes and states plainly which stage settings are not settable from `run_together`. To combine separately converted samples into one coordinate space before a run, see [`sge_stitch`](../reference/sge_stitch.md) (sample stitching) and [Why multi-sample?](../faq/why_multi-sample.md).

## Platform Guides { #platform-guides }

There is one guide for every platform that `run_together` can run. Each one covers what the run does, the inputs, the configuration, the `run_together` command option by option, how to check the run, the outputs, how to view and publish them, and the common variations.

The guides are of two kinds:

- **With example data.** The guide downloads a small public dataset and runs it. Most of these then show a full run on the platform's standard output.
- **Without example data.** No public example is hosted for the platform, so the guide assumes you have data in the platform's standard form and uses placeholder paths. Its commands were checked with `--dry-run` on mock files, and a warning at the top of the guide says what was and was not tested.

!!! tip
    For consistency, the example datasets use mouse hippocampus when available. Each one is a small region cut out of a public dataset, not the instrument's full output folder. The Visium HD and Seq-Scope guides start from count-matrix files in the platform's own format. Most others start from one cropped table named `input.tsv.gz` (comma-separated in some guides despite its name); the Stereo-seq one is an older text GEM, and it, Pixel-seq and CosMx SMI are run through the generic profile. For a full output folder, see the "Full Run" section of the guide and the **Expected Input** section of the platform's page under Reference.

How each platform's defaults are set, key by key, is in [How Each Platform Is Configured](../reference/platform_profiles.md). [Supported Platforms](../reference/supported_platforms.md#technologies) lists every technology with its route.

### Imaging-based Platforms

| Guide | How it is run | Example data |
|---|---|---|
| [10x Xenium](./subregion_tutorials/xenium.md) | dedicated profile `10x_xenium` | yes |
| [Vizgen MERSCOPE (MERFISH)](./subregion_tutorials/merscope.md) | dedicated profile `merfish` | yes |
| [10x Atera](./subregion_tutorials/atera.md) | dedicated profile `10x_atera` | no |
| [CosMx SMI](./subregion_tutorials/cosmxsmi.md) | dedicated profile `cosmx_smi` | yes |
| [STARmap PLUS](./subregion_tutorials/starmap.md) | generic profile, molecule table | no |
| [seqFISH+](./subregion_tutorials/seqfish.md) | generic profile, molecule table | no |
| [Singular G4X](./subregion_tutorials/g4x.md) | generic profile, molecule table | no |

CODEX and other protein-only imaging are **not supported** by `run_together`: every sample needs a table of transcripts.

<div class="grid cards generic" markdown>

-   <figure markdown="span">
    ![Xenium](../images/starter_vignettes/xenium.t12_f12_p12_a6.png){ width="100%" }
    <figcaption class="figure-caption-vigintro-large">**10x Xenium** Guide</figcaption>
    </figure>

    [Read](./subregion_tutorials/xenium.md){ .md-button .md-button--primary .button-tight-small }

-   <figure markdown="span">
    ![MERSCOPE](../images/starter_vignettes/merscope.t12_f12_p12_a6.png){ width="100%" }
    <figcaption class="figure-caption-vigintro-large">**Vizgen MERSCOPE** Guide</figcaption>
    </figure>

    [Read](./subregion_tutorials/merscope.md){ .md-button .md-button--primary .button-tight-small }

-   <figure markdown="span">
    ![CosMx](../images/starter_vignettes/cosmxsmi.t12_f12_p12_a6.png){ width="100%" }
    <figcaption class="figure-caption-vigintro-large">**CosMx SMI** Guide</figcaption>
    </figure>

    [Read](./subregion_tutorials/cosmxsmi.md){ .md-button .md-button--primary .button-tight-small }

-   <figure markdown="span">
    ![STARmap](../images/starter_vignettes/starmap.t24_f12_p24_a6.png){ width="100%" }
    <figcaption class="figure-caption-vigintro-large">**STARmap PLUS** Guide (image from an earlier run; no example data)</figcaption>
    </figure>

    [Read](./subregion_tutorials/starmap.md){ .md-button .md-button--primary .button-tight-small }

</div>

### Sequencing-based Platforms

| Guide | How it is run | Example data |
|---|---|---|
| [Seq-Scope](./subregion_tutorials/seqscope.md) | dedicated profile `seqscope` | yes |
| [10x Visium HD](./subregion_tutorials/visiumhd.md) | dedicated profile `10x_visium_hd` | yes |
| [Stereo-seq](./subregion_tutorials/stereoseq.md) | dedicated profile `stereoseq` (the example: a text GEM through the generic profile) | yes |
| [Pixel-seq](./subregion_tutorials/pixelseq.md) | generic profile with the `pixel_seq` ingest preset | yes |
| [Open-ST](./subregion_tutorials/openst.md) | generic profile, molecule table | no |
| [Nova-ST](./subregion_tutorials/novast.md) | generic profile with the `nova_st` ingest preset | no |
| [Salus-STS](./subregion_tutorials/salus.md) | generic profile, molecule table | no |
| [Illumina StrataMap](./subregion_tutorials/illumina.md) | dedicated profile `illumina` | no |

<div class="grid cards generic" markdown>

-   <figure markdown="span">
    ![Visium HD](../images/starter_vignettes/visiumhd.t18_f12_p18_a6.png){ width="100%" }
    <figcaption class="figure-caption-vigintro-large">**10x Visium HD** Guide</figcaption>
    </figure>

    [Read](./subregion_tutorials/visiumhd.md){ .md-button .md-button--primary .button-tight-small }

-   <figure markdown="span">
    ![Stereo-seq](../images/starter_vignettes/stereoseq.t18_f12_p18_a6.png){ width="100%" }
    <figcaption class="figure-caption-vigintro-large">**Stereo-seq** Guide</figcaption>
    </figure>

    [Read](./subregion_tutorials/stereoseq.md){ .md-button .md-button--primary .button-tight-small }

-   <figure markdown="span">
    ![Seq-Scope](../images/starter_vignettes/seqscope.t18_f12_p18_a6.png){ width="100%" }
    <figcaption class="figure-caption-vigintro-large">**Seq-Scope** Guide</figcaption>
    </figure>

    [Read](./subregion_tutorials/seqscope.md){ .md-button .md-button--primary .button-tight-small }

-   <figure markdown="span">
    ![Pixel-seq](../images/starter_vignettes/pixelseq.t18_f12_p18_a6.png){ width="100%" }
    <figcaption class="figure-caption-vigintro-large">**Pixel-seq** Guide</figcaption>
    </figure>

    [Read](./subregion_tutorials/pixelseq.md){ .md-button .md-button--primary .button-tight-small }

-   <figure markdown="span">
    ![Open-ST](../images/starter_vignettes/openst.t18_f12_P18_a6.png){ width="100%" }
    <figcaption class="figure-caption-vigintro-large">**Open-ST** Guide (image from an earlier run; no example data)</figcaption>
    </figure>

    [Read](./subregion_tutorials/openst.md){ .md-button .md-button--primary .button-tight-small }

-   <figure markdown="span">
    ![Salus-STS](../images/starter_vignettes/salus.t18_f12_p18_a6.png){ width="100%" }
    <figcaption class="figure-caption-vigintro-large">**Salus-STS** Guide (image from an earlier run; no example data)</figcaption>
    </figure>

    [Read](./subregion_tutorials/salus.md){ .md-button .md-button--primary .button-tight-small }

</div>

### Any Other Platform

<div class="grid cards generic" markdown>

-   <figure markdown="span">
    ![Generic](../images/starter_vignettes/xenium.t12_f12_p12_a6.png){ width="100%" }
    <figcaption class="figure-caption-vigintro-large">**Generic** Guide: any transcript table (shown: the Xenium starter table, which this guide reuses)</figcaption>
    </figure>

    [Read](./subregion_tutorials/generic.md){ .md-button .md-button--primary .button-tight-small }

</div>

The example files are small. For the files, columns and units `run_together` expects from a real output of each platform, see the **Expected Input** section of its platform page; [Supported Platforms](../reference/supported_platforms.md) is the index. For every `run_together` option, see the [Reference](../reference/intro.md).

# Get Started

The recommended way to run `CartLoader` is [`run_together`](../../reference/run_together.md): a single command that takes a sample from raw platform output to deployable [CartoScope](https://seqscope.github.io/cartoscope3o/) assets: SGE conversion, `FICTURE` spatial factors, cell analyses, background images, and PMTiles packaging. It plans every step as one resumable Makefile, so rerunning the same command after an interruption picks up where it stopped.

Both quick starts below run two examples:

1. **A small mouse hippocampus dataset (Seq-Scope)**, finishes in minutes. In Docker it needs no download at all.
2. **A Xenium human kidney section (GSE264334)**, which exercises the whole pipeline, including cell segmentation imports and the DAPI image.

New to the vocabulary (stage, factor, hexagon width, model, catalog)? [How the Pipeline Works](../concepts.md) explains each stage of a run and defines every term.

## Choose how to run

Docker needs no installation of `CartLoader`. To run locally, [install](../../installation.md) `CartLoader` and its tools first.

<div class="grid cards forref two-up quickstart" markdown>

-   <ul>
      <li>
        <h3> 🚀 Run with Docker</h3>
        <p>Run <code>cartloader</code> inside the prebuilt image <code>hyunminkang/cartloader</code>.</p>
        <ul>
          <li>✅ No installation required</li>
          <li>📦 All tools and dependencies included</li>
          <li>🧪 Starter dataset preloaded</li>
        </ul>
        <p>
    </ul>
    [Read](./run_in_docker.md){ .md-button .md-button--primary .button-tight-small }

-   <ul>
      <li>
        <h3> 🔧 Run Locally</h3>
        <p>Install <code>cartloader</code> and its tools on your system.</p>
        <ul>
          <li>💻 Use the latest code from GitHub</li>
          <li>⚙️ Full flexibility</li>
          <li>📂 Easy to customize and develop</li>
        </ul>
        <p>
      </li>
    </ul>
    [Read](./run_locally.md){ .md-button .md-button--primary .button-tight-small }

</div>

!!! question "Not sure which to choose?"
    See [Docker or local?](../../faq/choose_run_mode.md). In short: use Docker to try `CartLoader` or to run a released version reproducibly; install locally to follow the latest code or modify it.

The same two examples are also available as ready-made shell scripts: see [Example Scripts](./example_scripts.md).

## After the quick start

| Next step | Where |
|---|---|
| Understand what the run did and what the terms mean | [How the Pipeline Works](../concepts.md) |
| Find and read the output files | [Understanding Your Results](../results.md) |
| One sample of your own | The [guide for your platform](../intro.md#platform-guides), then the [Single Sample guide](../pipelines/run_together.md); the Expected Input section of your [platform page](../../reference/supported_platforms.md) lists the files it reads; [Specifying Inputs](../../reference/run_together_inputs.md) covers every way to describe a sample |
| Several samples | [Multiple Samples guide](../pipelines/run_together_multi.md): one shared model across samples, or independent samples with `--out-root` |
| Upload to AWS S3 or Zenodo, AI annotation, and what is known about opening your data in CartoScope | [Share and Publish](../publish.md) |
| Add an H&E or DAPI image | [Background Images](../images.md) |
| Change settings or rerun part of a run | [Customizing a Run](../customize.md) |
| A run failed | [Troubleshooting](../../faq/troubleshooting.md) |

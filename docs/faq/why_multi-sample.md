# Why use Multi‑Sample FICTURE Analysis?

When you have two or more samples, the main question is whether they should **share one set of factors**. A factor is a spatial gene-expression program learned by FICTURE; a model is a set of factors. If each sample gets its own model, factor 7 in one sample has nothing to do with factor 7 in another, and comparing samples means matching factors by hand afterwards.

## Four ways to handle several samples

Three of them are forms of `run_together`: a **joint model** (`--samples` with `--out-dir`), **independent models** (`--samples` with `--out-root`), and **projection** of an existing model (`--project-models`). The table that compares them, with commands, the sheet format and a worked example, is in the Multiple Samples guide: [Choose how the samples relate](../vignettes/pipelines/run_together_multi.md#1-choose-how-the-samples-relate).

The fourth is to **stitch the samples into one mosaic** with [`sge_stitch`](../reference/sge_stitch.md) and give the stitched transcript file to `run_together --in-transcript`. Use it for pieces that must share one coordinate frame, for example adjacent tiles of one large section. One model is trained on the mosaic.

## What to expect from a joint model

- **Comparable factors.** The model learns one set of factors across the cohort, shares one colour per factor, and returns a pixel decode per sample, so the same factor can be compared directly between samples.
- **One training run.** The model is fitted once for the cohort; each sample is then decoded against it. There is no post-hoc matching of factors between separate runs.
- **Separate outputs.** Each sample is still packaged in its own self-contained folder, linked by a `multi-catalog.yaml`, so samples can be viewed together or shared one at a time.

## Limits to know before choosing

- **One platform per run.** `--platform` applies to every sample in the sheet, so one joint model cannot mix data from different platforms.
- **Genes missing from a sample.** By default a gene must be detected in every sample to enter the joint model (`--min-ct-per-feature-prepare 1`). With different gene panels, the model uses only the shared genes; pass `--min-ct-per-feature-prepare 0` to keep every gene. Genes left out of the model remain in the data and the browser.
- **Adding samples later retrains.** Adding a row to a finished joint run retrains the model on all samples, so factor numbers and colours can change. To keep the earlier factors fixed, project them onto the new samples instead.
- **Stitching costs more.** A stitched mosaic is one very large input. Plan for more memory, disk and I/O than for a joint run over the same samples, and expect it to be slower to build and train on.

## Recommendation

- Use a **joint model** for most cohorts of related samples.
- Use **`--out-root`** for samples that should not influence each other.
- Use **projection** when the factors already exist and must not change.
- Use **stitching** only when a single shared coordinate frame is required.

See also:

- [Multiple Samples guide](../vignettes/pipelines/run_together_multi.md)
- [How the Pipeline Works](../vignettes/concepts.md)
- [Specifying Inputs: the sample sheet](../reference/run_together_inputs.md)

!!! info "Related guides"
    - Reading a joint result: [Understanding Your Results](../vignettes/results.md).
    - Sharing it: [Share and Publish](../vignettes/publish.md).
    - A failed sample: [Troubleshooting](./troubleshooting.md).

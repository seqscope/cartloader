# Update a Deployed Dataset (`update_deployed`)

## Overview

`update_deployed` changes an output that is **already on S3**, in place. It reads the catalog from S3, so it needs neither the original run directory nor the original `run_together` command.

Action flags choose what to change:

| Flag | What it changes |
|---|---|
| `--anno` or `--anno-deep` | Makes the AI labels of the factor models again |
| [`--image`](#adding-or-replacing-images) | Adds or replaces background images (H&E, DAPI, ...), given as ready PMTiles files |

`--image` can be combined with `--anno` or `--anno-deep` in one command.

What is replaced is first copied to a local directory (`backup/` in `--out-dir`). Official labels (the `alias` key of a model, and the file it names) are never changed.

!!! tip "Not deployed yet, or still have the run directory?"
    To redo the annotation of a local run, use [`run_together --redo-anno`](./run_together.md#redoing-the-annotation-redo-anno).

---
## Requirements

- The `aws` command-line tool, with a profile that can list, read and write the S3 folder.
- For `--anno` and `--anno-deep`: an API key for the LLM provider and, for a local installation, the optional `[ai]` packages (see [Share and Publish](../vignettes/publish.md#set-up-the-provider-and-its-key)).

---
## Example

```bash
export ANTHROPIC_API_KEY=<your key>

# See what would change: no LLM request, no upload
cartloader update_deployed \
  --s3-dir s3://your-bucket/cartloader/batch=2026_12/my-study \
  --anno-deep --tissue "kidney" --organism human \
  --profile my-profile --dry-run

# Make the labels and review them in kidney_labels/: no upload
cartloader update_deployed \
  --s3-dir s3://your-bucket/cartloader/batch=2026_12/my-study \
  --anno-deep --tissue "kidney" --organism human \
  --profile my-profile --out-dir kidney_labels --skip-upload

# Upload the reviewed labels: no LLM request
cartloader update_deployed \
  --s3-dir s3://your-bucket/cartloader/batch=2026_12/my-study \
  --profile my-profile --out-dir kidney_labels --upload-only
```

To make and upload the labels in one go, run the second command without `--skip-upload`.

To update only some models, add for example `--model-ids t12-f24 t12-f48`. An ID that is not in the catalog stops the command, which then lists the IDs that are.

---
## What `--s3-dir` can be

| Folder | Holds | What is updated |
|---|---|---|
| One dataset | `catalog.yaml` | That dataset |
| A joint run | `multi-catalog.yaml` | The shared files and every sample, together |
| One sample of a joint run | `catalog.yaml` | Images of that sample; its labels only with `--force-single-sample` |

**Joint runs.** A model of the joint run is annotated once, and the same labels go to the joint catalog and to every sample. With `--anno-deep`, the LLM also sees in which samples (and tissues) each factor is found and its top genes within each sample. For samples of different tissues, give a `--sample-sheet` with `id` and `tissue` columns. Models that exist only in the samples' own catalogs, such as `xeniumranger`, are annotated separately in each sample.

**One sample of a joint run.** The samples of a joint run share their labels, so annotating one of them alone is an error. `--force-single-sample` allows it: the sample is then annotated from its own data, and its labels differ from those of the other samples. The flag is not needed for models that are not shared, such as `--model-ids xeniumranger`.

Older joint runs have no `multi-catalog.yaml`. Their samples can only be annotated one at a time, with `--force-single-sample`.

---
## Which models are annotated

Every model in the catalog, unless `--model-ids` names some:

| The model has | Result |
|---|---|
| AI labels (`alias_ai`) | They are replaced |
| No labels | AI labels are added |
| Official labels (`alias`) | AI labels are added or replaced; the official ones stay as they are |

Labels are written to `<model>-alias-ai.tsv`, and `alias_ai` in the catalog names that file. A catalog is uploaded only when it has to change.

---
## Spatial evidence

`--spatial` with `--anno-deep` also tells the LLM which factors lie next to each other and how clustered each one is ([details](./annotate_factors_with_llm.md#spatial-evidence)). It needs the hexagon or cell file of every model and sample, but downloads only the lowest zoom level that still has every hexagon or cell, often about 10 MB instead of 100 MB each. These downloads stay in `input/`, so that a repeated command does not fetch them again; after the run, `input/` can be deleted.

To compare the labels with and without it, use two output directories:

```bash
cartloader update_deployed \
  --s3-dir s3://your-bucket/cartloader/batch=2026_12/my-study \
  --anno-deep --tissue "kidney" --organism human \
  --profile my-profile --skip-upload --out-dir kidney_genes

cartloader update_deployed \
  --s3-dir s3://your-bucket/cartloader/batch=2026_12/my-study \
  --anno-deep --tissue "kidney" --organism human --spatial \
  --profile my-profile --skip-upload --out-dir kidney_spatial

# Factors whose label differs: factor, label without, label with --spatial
paste kidney_genes/new/t12-f48-alias-ai.tsv kidney_spatial/new/t12-f48-alias-ai.tsv | awk -F'\t' '$2 != $4 {print $1, $2, $4}'
```

Two runs of the LLM differ somewhat even with the same evidence, so not every difference comes from `--spatial`.

---
## Adding or replacing images

`--image` takes one or more `id:file` values. The file must already be a PMTiles file that is aligned to the dataset, for example one made by [`import_image`](./import_image.md); no conversion is done.

```bash
# Replace the H&E and add a CD45 stain (leave out --dry-run to do it)
cartloader update_deployed \
  --s3-dir s3://your-bucket/cartloader/batch=2026_12/my-sample \
  --image hne:/path/hne_v2.pmtiles cd45:/path/cd45.pmtiles \
  --profile my-profile --out-dir my_sample_update --dry-run

# Joint run: start each value with the sample, as it is named in multi-catalog.yaml
cartloader update_deployed \
  --s3-dir s3://your-bucket/cartloader/batch=2026_12/my-study \
  --image s1:hne:/path/s1_hne.pmtiles s2:hne:/path/s2_hne.pmtiles \
  --profile my-profile --out-dir my_study_update
```

- **Add or replace.** If the catalog has an image with this id, it is replaced; otherwise the image is added. The plan, also printed by `--dry-run`, says which. Ids are case-sensitive: `hne` does not replace `HnE`, and a warning points that out.
- **File name on S3.** Always `<id>.pmtiles`. If the catalog named another file, such as `hne.pharaoh.pmtiles`, it now names `<id>.pmtiles`, and the old file stays on S3, unused. The command stops if `<id>.pmtiles` belongs to something else in the catalog.
- **Backup.** The old image file is downloaded to `backup/` first. Image files can be many GB; with `--skip-image-backup` they are not downloaded, and an overwritten image cannot be put back. Catalogs are always backed up.
- **Checks.** The command stops if a file is not a PMTiles file (version 3) of image tiles, or is incomplete. It warns if the image does not overlap the transcript background (`sge`) at all; it cannot tell whether an image that does overlap is well aligned.
- **`sge`**, the background made from the transcripts, cannot be replaced.
- **With `--skip-upload`**, image files are checked but not copied to `--out-dir`: leave them where they are until `--upload-only`. The old images are then downloaded just before the upload. `--upload-only --image hne` (or `s1:hne`) uploads only that image.

An image belongs to one sample, so `--s3-dir` can also be a single sample of a joint run, without `--force-single-sample`.

!!! note "Keep the run directory in step"
    The change is made on S3 only. Uploading the original run directory again would put its old catalog back.

---
## What happens in a run

1. The catalogs are read from S3, and the plan is printed. `--dry-run` stops here.
2. Every file that will be replaced is copied to `<out-dir>/backup/<date_time>/`, with the same layout as on S3. Old images come last, just before the upload.
3. The labels are made in `<out-dir>/new/`. `--skip-upload` stops here.
4. The label and image files are uploaded, then the catalogs.

Nothing is uploaded unless every annotation succeeded, or if the files involved changed on S3 in the meantime. Large images take time, so each file is checked once more just before it is replaced: if someone changed it meanwhile, it is left alone and the command stops. Repeating the command then works from the new state.

**What is in `--out-dir`.** Everything stays there after the upload, so use one directory per dataset:

| Path | Holds |
|---|---|
| `label_changes.tsv` | The old and new label of every factor |
| `new/` | The new label files. With `--anno-deep`, an HTML report and a table with confidence and alternatives are next to each one; these are not uploaded |
| `backup/<date_time>/` | The files on S3 that the run replaces, as they were before it |
| `previous/<date_time>/` | Labels and reports of earlier runs in this directory that newer ones took the place of |
| `logs/`, `input/`, `state.json` | Logs, downloads, and what the next run needs to continue |

**Reviewing before the upload.** Run with `--skip-upload`, look at `label_changes.tsv` and the files in `new/`, and edit the label files if needed. Then run with `--upload-only` and the same `--out-dir`. It uploads the labels and images that wait for an upload and never asks the LLM, so it needs no API key and no annotation options. It stops if the data of a model changed on S3 after its labels were made. To upload only some of what waits, name the models with `--model-ids` and the images with `--image ID`; what is not named stays. The command that a `--skip-upload` run prints does this, so it uploads what that run prepared and nothing else. To upload labels a second time, for example after another edit, also name the models.

**After a failure**, repeat the same command. Labels that were already made are used, as long as the annotation settings and the data on S3 are the same; with other settings, new labels are made and the earlier ones are moved to `previous/`. If the upload stopped partway, files that are already on S3 are not sent again, and the backup of the new run has the files as they were before the first attempt. Once labels have been uploaded, running the command again makes new ones.

**Putting the old files back.** The command ends by printing the `aws s3 cp --recursive` command that restores the backup. If the backup holds a catalog, restoring it also undoes any later change to that catalog.

---
## Parameters

**Key parameters:**

- `--s3-dir` (str, required): The deployed folder, `s3://…`.
- `--out-dir` (str): Local directory for the new files, the backup of the replaced ones, reports and logs. Required, except with `--dry-run`.

**Actions (one is required):**

- `--anno` (flag): Annotate with `annotate_bulk_de_with_ai`, one LLM request per factor.
- `--anno-deep` (flag): Annotate with [`annotate_factors_with_llm`](./annotate_factors_with_llm.md), all factors of a model together.
- `--image` (list of str): Images to add or replace, as `id:file`, or `sample:id:file` for a joint run. With `--upload-only`: images to upload, as `id` or `sample:id`.
- `--upload-only` (flag): Upload the labels and images that an earlier `--skip-upload` run prepared, without asking the LLM. Annotation options other than `--model-ids` are ignored. Cannot be combined with `--anno` or `--anno-deep`.

**Images:**

- `--skip-image-backup` (flag): Do not download the old image files before they are replaced.

**Annotation:**

- `--model-ids` (list of str): Models to annotate (default: all), or whose labels to upload with `--upload-only` (default: all that were not uploaded yet, unless only images are named).
- `--organism` (str, required): Organism/species.
- `--tissue` (str): Tissue. Required, unless `--sample-sheet` gives one for every sample.
- `--sample-sheet` (str): `--anno-deep` on a joint run: TSV with `id` and `tissue` columns. Samples without a tissue use `--tissue`.
- `--anno-api-type` (str): `claude`, `openai`, `google` or `umgpt` (default: `umgpt`; `claude` with `--anno-deep`).
- `--anno-model` (str): LLM model. The default depends on `--anno-api-type`: `claude-opus-5-6` for `claude` and `umgpt`, `gpt-6.2-sol` for `openai`, `gemini-4-neon` for `google`.
- `--anno-effort` (str): `--anno-deep` reasoning effort: `low`, `medium`, `high`, `xhigh` or `max` (default: `high`).
- `--spatial` (flag): `--anno-deep`: add [where the factors lie](#spatial-evidence) to the evidence.
- `--anno-threads` (int): LLM requests at the same time (default: `10`).
- `--force-single-sample` (flag): Update one sample of a joint run on its own.

**AWS:**

- `--aws` (str): Path to the `aws` tool (default: `aws`).
- `--profile` (str): AWS profile for downloads and uploads (default: the `aws` tool's own default).

**Run options:**

- `--dry-run` (flag): Print the plan only.
- `--skip-upload` (flag): Stop before the upload.

!!! info "Related guides"
    - Providers, API keys and the two annotators: [Share and Publish](../vignettes/publish.md#ai-annotation-optional).

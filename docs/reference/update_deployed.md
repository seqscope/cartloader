# Update a Deployed Dataset (`update_deployed`)

## Overview

`update_deployed` changes an output that is **already on S3**, in place. It reads the catalog from S3, so it needs neither the original run directory nor the original `run_together` command.

Action flags choose what to change. One action is available: making the AI labels of the factor models again (`--anno` or `--anno-deep`).

What is replaced is first copied to a local `--backup-dir`. Official labels (the `alias` key of a model, and the file it names) are never changed.

!!! tip "Not deployed yet, or still have the run directory?"
    To redo the annotation of a local run, use [`run_together --redo-anno`](./run_together.md#redoing-the-annotation-redo-anno).

---
## Requirements

- The `aws` command-line tool, with a profile that can list, read and write the S3 folder.
- An API key for the LLM provider and, for a local installation, the optional `[ai]` packages (see [Share and Publish](../vignettes/publish.md#set-up-the-provider-and-its-key)).

---
## Example

```bash
export ANTHROPIC_API_KEY=<your key>

# See what would change: no LLM request, no upload
cartloader update_deployed \
  --s3-dir s3://your-bucket/cartloader/batch=2026_12/my-study \
  --anno-deep --tissue "kidney" --organism human \
  --profile my-profile --dry-run

# Do it
cartloader update_deployed \
  --s3-dir s3://your-bucket/cartloader/batch=2026_12/my-study \
  --anno-deep --tissue "kidney" --organism human \
  --profile my-profile --backup-dir backup
```

To update only some models, add for example `--model-ids t12-f24 t12-f48`. An ID that is not in the catalog stops the command, which then lists the IDs that are.

---
## What `--s3-dir` can be

| Folder | Holds | What is updated |
|---|---|---|
| One dataset | `catalog.yaml` | That dataset |
| A joint run | `multi-catalog.yaml` | The shared files and every sample, together |
| One sample of a joint run | `catalog.yaml` | Nothing, unless `--force-single-sample` is given |

**Joint runs.** A model of the joint run is annotated once, and the same labels go to the joint catalog and to every sample. With `--anno-deep`, the LLM also sees in which samples (and tissues) each factor is found and its top genes within each sample. For samples of different tissues, give a `--sample-sheet` with `id` and `tissue` columns. Models that exist only in the samples' own catalogs, such as `xeniumranger`, are annotated separately in each sample.

**One sample of a joint run.** The samples of a joint run share their labels, so updating one of them alone is an error. `--force-single-sample` allows it: the sample is then annotated from its own data, and its labels differ from those of the other samples. The flag is not needed for models that are not shared, such as `--model-ids xeniumranger`.

Older joint runs have no `multi-catalog.yaml`. Their samples can only be updated one at a time, with `--force-single-sample`.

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
## What happens in a run

1. The catalogs are read from S3, and the plan is printed. `--dry-run` stops here.
2. Every file that will be replaced is copied to `<backup-dir>/<dataset>/<date_time>/`, with the same layout as on S3.
3. The labels are made in `--work-dir`. `--skip-upload` stops here.
4. The label files are uploaded, then the catalogs.

Nothing is uploaded unless every annotation succeeded, or if the files involved changed on S3 in the meantime.

**Reviewing before the upload.** Run with `--skip-upload` and look at the work directory (default: `./<dataset>.update_deployed`):

- `label_changes.tsv`: the old and new label of every factor;
- `new/`: the new label files, which you may edit. With `--anno-deep`, an HTML report and a table with confidence and alternatives are next to each one. They are not uploaded.

Then repeat the same command without `--skip-upload`. It uploads those labels without asking the LLM again.

**After a failure**, repeat the same command. Labels that were already made are used, as long as the annotation settings and the data on S3 are the same; with other settings, new labels are made and the earlier ones are moved to `replaced/` in the work directory. If the upload stopped partway, the backup of the first attempt is kept, because only it holds the old files. Once labels have been uploaded, running the command again makes new ones.

**Putting the old files back.** The command ends by printing the `aws s3 cp --recursive` command that restores the backup. If the backup holds a catalog, restoring it also undoes any later change to that catalog.

---
## Parameters

**Key parameters:**

- `--s3-dir` (str, required): The deployed folder, `s3://…`.
- `--backup-dir` (str): Local directory for the copies of replaced files. Required, except with `--dry-run`.
- `--work-dir` (str): Local directory for downloads, new files, reports and logs (default: `./<dataset>.update_deployed`).

**Actions (one is required):**

- `--anno` (flag): Annotate with `annotate_bulk_de_with_ai`, one LLM request per factor.
- `--anno-deep` (flag): Annotate with [`annotate_factors_with_llm`](./annotate_factors_with_llm.md), all factors of a model together.

**Annotation:**

- `--model-ids` (list of str): Models to annotate (default: all).
- `--organism` (str, required): Organism/species.
- `--tissue` (str): Tissue. Required, unless `--sample-sheet` gives one for every sample.
- `--sample-sheet` (str): `--anno-deep` on a joint run: TSV with `id` and `tissue` columns. Samples without a tissue use `--tissue`.
- `--anno-api-type` (str): `claude`, `openai`, `google` or `umgpt` (default: `umgpt`; `claude` with `--anno-deep`).
- `--anno-model` (str): LLM model (default: `claude-opus-4-7`; `claude-opus-5-5` with `--anno-deep`). Required when `--anno-api-type` is not the default.
- `--anno-effort` (str): `--anno-deep` reasoning effort: `low`, `medium`, `high`, `xhigh` or `max` (default: `high`).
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

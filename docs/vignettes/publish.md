# Share and Publish

A finished `run_together` run leaves one **packaged directory** per sample, `cartl/<catalog id>/`. It holds everything the CartoScope viewer reads: the map tiles (`*.pmtiles`), the factor tables, and a `catalog.yaml` that lists them. Publishing means copying that directory somewhere other people can reach it.

This page covers:

1. [what you are publishing](#what-you-are-publishing);
2. [uploading to your own AWS S3 bucket](#upload-to-aws-s3) (`--s3-upload`);
3. [what is known about opening your data in CartoScope](#open-your-data-in-cartoscope);
4. [depositing on Zenodo](#deposit-on-zenodo) (`upload_zenodo`, run after `run_together`);
5. [optional AI labels for the factors](#ai-annotation-optional) (`--anno`, `--anno-deep`);
6. a [checklist](#before-you-publish) to go through before you start.

!!! warning "This page does not explain how to view your own data in CartoScope"
    The CartLoader repository shows how the maintainers' example datasets are opened, but not whether the same works for your own bucket. What is known is in [Open your data in CartoScope](#open-your-data-in-cartoscope); the open questions are listed under [Known Gaps](../faq/known_gaps.md#viewing-and-publishing).

Annotation and S3 upload are stages of `run_together`. Both are off unless you ask for them, and both are set on the command line only (there is no `--config` block for them). When you want both, give them in the same command: the upload waits for the annotation.

---

## What you are publishing

| Run | Packaged directory, `cartl/<catalog id>/` | Also at the `cartl/` root |
|---|---|---|
| One sample, `--out-dir OUT/name` | `OUT/name/cartl/name-<id>/` (or `cartl/<id>/` when `name` equals the sample ID) | nothing |
| Joint run (two or more samples sharing `--out-dir OUT/name`) | `OUT/name/cartl/name-<id>/` for each sample | `multi-catalog.yaml` and the shared factor files it lists |
| `--out-root ROOT` (one independent run per sample) | `ROOT/<id>/cartl/<id>/` for each sample | nothing |

Only the files named in `catalog.yaml` are published. The packaged directory also contains Makefiles, done flags and intermediate tables; these stay on your machine.

The name of the packaged directory is the **catalog id**. It becomes the folder name on S3 and the dataset ID in the catalog, and it comes from `--out-dir` and `--id` as the table shows.

Each packaged sample directory is self-contained: a sample from a joint run carries its own copy of the shared model files, so one sample can be shared on its own.

See [Understanding Your Results](./results.md) for what each file is.

---

## Upload to AWS S3

The `upload` stage copies every packaged sample directory to an S3 bucket with `aws s3 sync`. S3 (Amazon Simple Storage Service) is file storage addressed as `s3://<bucket>/<path>`.

### Before the first upload

- You need a bucket you can write to, and the `aws` command-line tool configured with credentials for it (`aws configure`). Test with `aws s3 ls s3://your-bucket/`.
- **Always pass `--s3-prefix` with your own bucket.** The default, `s3://cartostore/data`, is the maintainers' bucket; without write access to it the run stops with `AccessDenied` at the very last stage.

### Where the files go

```
<s3-prefix>/batch=<batch>/<collection>/<catalog id>/
```

| Part | Set with | Default | What it is |
|---|---|---|---|
| `<s3-prefix>` | `--s3-prefix` | `s3://cartostore/data` (the maintainers' bucket) | Your bucket and any folder inside it, e.g. `s3://your-bucket/cartloader`. |
| `<batch>` | `--batch` | the current year and month, `YYYY_MM` | A dated folder that groups uploads. |
| `<collection>` | `--collection` | see below | A folder that groups related samples, for example one study. |
| `<catalog id>` | not settable here | the name of the packaged directory under `cartl/` | One folder per sample, holding `catalog.yaml` and the files it lists. |

The default collection depends on the kind of run:

| Run | Default `--collection` |
|---|---|
| One sample, `--out-dir /work/projA/lung` | the **parent** folder name: `projA` |
| Joint run, `--out-dir /work/projA/cohort` | the out-dir name: `cohort` |
| `--out-root /work/projA` | the out-root name: `projA` |

For example, a one-sample run with `--out-dir /work/projA/lung` and `--s3-prefix s3://your-bucket/cartloader`, run in December 2026, uploads `cartl/lung-rep1/` to:

```
s3://your-bucket/cartloader/batch=2026_12/projA/lung-rep1/
```

!!! warning "The batch changes every month"
    `--batch` defaults to the month in which the command runs. If you upload in one month and repeat the upload in a later month (for example after annotating), the files go to a **new** folder and the earlier upload is left as it was. To update an earlier upload, pass its batch explicitly, e.g. `--batch 2026_12`. If you publish regularly, set `--batch` yourself every time.

### Example

Repeat the command of your finished run and add the upload options. Completed stages are skipped, so only the upload runs.

=== "Locally"

    ```bash
    cartloader run_together \
      <the options of your run> \
      --s3-upload \
      --s3-prefix s3://your-bucket/cartloader \
      --collection my-study \
      --batch 2026_12
    ```

=== "Docker"

    ```bash
    docker run --rm -v ${work_dir}:/data \
      -v ${HOME}/.aws:/root/.aws:ro \
      hyunminkang/cartloader:latest \
      run_together \
      <the options of your run> \
      --s3-upload \
      --s3-prefix s3://your-bucket/cartloader \
      --collection my-study \
      --batch 2026_12
    ```

    The container cannot see your AWS credentials unless you mount them: `-v ${HOME}/.aws:/root/.aws:ro` makes your `~/.aws` folder readable (not writable) inside it. The `aws` tool itself is part of the image.

| Option | Required | Meaning |
|---|---|---|
| `--s3-upload` | yes | Turn on the upload stage. |
| `--s3-prefix` | for your own bucket | Destination bucket and folder. |
| `--collection` | no | Collection folder name (defaults above). |
| `--batch` | no | Batch folder name (default: current `YYYY_MM`). |
| `--aws-profile` | no | Named profile of the `aws` tool to use (default: `default`). |
| `--aws` | no | Path to the `aws` program, if it is not on your `PATH` (default: `aws`). |

`--anno` or `--anno-deep` can be given in the same command; the upload then waits for the annotation, because the annotation edits `catalog.yaml`.

### What the upload does

- Only the files listed in `catalog.yaml`, and the catalog itself, are sent.
- If a listed file is missing locally, the stage stops before sending anything.
- A file is sent only when it is missing on S3, has a different size, or is newer locally. Repeating an upload sends just what changed.
- Nothing is ever deleted on S3.
- In a joint run, each sample directory is uploaded, and then `multi-catalog.yaml` with the shared factor files goes to the collection folder above them (`<s3-prefix>/batch=<batch>/<collection>/`), so the collection is complete on S3.
- A finished upload is recorded in `mk/upload.<id>.done` (and `mk/upload.multi-catalog.done`); a later identical command skips it.

If the upload fails, see [AWS Upload Failures](../faq/aws_upload_failures.md).

### Sharing one sample of a joint run

`--s3-upload` on a joint run always uploads every sample. To put a single sample somewhere else, upload its packaged directory with [`upload_aws`](../reference/upload_aws.md), which takes any destination:

```bash
cartloader upload_aws \
  --in-dir /work/projA/cohort/cartl/cohort-sampleA \
  --s3-dir s3://your-bucket/shared/cohort-sampleA
```

`--in-dir` is the packaged directory of that sample and `--s3-dir` is the exact S3 folder that will hold its `catalog.yaml`. Use `upload_aws` in the same way whenever you want a layout other than `batch=/collection/`.

---

## Open your data in CartoScope

CartoScope reads a packaged directory directly from web storage; it does not need the data to be imported anywhere.

What the CartLoader repository shows: the maintainers' example datasets are opened with addresses of the form

```
https://v3o-main.carto-scope.org/dataset?uri=s3%2Fcartostore%2Fdata%2Fbatch%3D2026_02%2F<collection>%2F<catalog id>
```

where the part after `uri=` is the S3 location of the packaged directory (`s3/<bucket>/<path>`, with `/` written as `%2F` and `=` as `%3D`). This mirrors the upload destination described [above](#where-the-files-go).

Whether the same address form opens a dataset in your own bucket, what access the bucket needs, how a joint run or a Zenodo deposit is opened, and whether a local preview exists cannot be determined from the CartLoader repository (see [Known Gaps](../faq/known_gaps.md#viewing-and-publishing)). Ask the maintainers or see the [CartoScope documentation](https://seqscope.github.io/cartoscope3o/).

---

## Deposit on Zenodo

**When to use it.** Zenodo gives a citable, permanent copy of one sample. It costs a repackaging step (the file limit below) and one deposition per sample, and it does not carry the joint catalog of a joint run. For sharing a working result, S3 is the simpler route.

[Zenodo](https://zenodo.org) is a public archive that gives a deposit a DOI (a permanent, citable identifier). `run_together` has no Zenodo stage: after the run has finished, you upload a packaged directory with the separate command [`upload_zenodo`](../reference/upload_zenodo.md).

You need a Zenodo access token saved in a text file; [Zenodo Setup](../faq/zenodo_setup.md) explains how to get one.

### The 100-file limit

`upload_zenodo` stops if the deposit would hold more than 100 files. A default run does not fit:

- The molecules are split into **gene bins**: files `genes_bin1.pmtiles`, `genes_bin2.pmtiles`, …, each holding a group of genes. Every built-in platform profile asks for up to 500 bins.
- A small Xenium test run made for this documentation (454 genes, one model, two cell analyses) packaged 454 gene-bin files plus `genes_all.pmtiles`, and 494 files in total (493 listed in `catalog.yaml`, plus `catalog.yaml` itself).

So the gene bins must be reduced before a Zenodo deposit. Count what a packaged directory would upload with:

```bash
cd /path/to/out/cartl/<catalog id>
grep -E "\." catalog.yaml | awk '{print $NF}' | sort -u | wc -l    # add 1 for catalog.yaml itself
```

### Step 1: repackage with fewer gene bins

Repeat the command of your finished run with a smaller `--bin-count`, restarting only the packaging stage, and then run it once more without `--restart --only cartload` so the later stages (images, annotation) are applied to the new package:

```bash
# 1. rebuild the package with at most 50 gene-bin files
cartloader run_together \
  <the options of your run> \
  --bin-count 50 \
  --restart --only cartload

# 2. bring the later stages up to date
cartloader run_together \
  <the options of your run> \
  --bin-count 50
```

| Option | Meaning |
|---|---|
| `--bin-count 50` | Split the genes into at most 50 bin files instead of 500. Each file then holds more genes. |
| `--restart --only cartload` | Rebuild the packaging stage only; the analysis in `fic/` is not repeated. |

Then count again. For the same test run, 50 bin files in place of 454 bring the count from 494 to 90. A run with more models, cell analyses or images lists more files: the one FICTURE model of the test run accounts for 11 of them. If the count is still above 100, repeat with a smaller `--bin-count` (for example `20`).

Things to know:

- The package is rebuilt in place. The old `genes_bin51.pmtiles` and higher stay on disk but are no longer listed in `catalog.yaml`, so they are not uploaded.
- An earlier S3 upload is not touched. If you later run `--s3-upload` again, the re-packaged version is sent.
- If the run was annotated, step 2 runs the annotation stage again.
- The same two steps work for a joint run; `--bin-count` then applies to every sample.

### Step 2: upload

=== "Locally"

    ```bash
    zenodo_token=/path/to/zenodo_token.txt    # file holding your Zenodo access token

    cartloader upload_zenodo \
      --in-dir /path/to/out/cartl/<catalog id> \
      --upload-method catalog \
      --zenodo-token ${zenodo_token} \
      --title "Your Title" \
      --creators "Lastname, Firstname" \
      --description "This is an example description"
    ```

=== "Docker"

    ```bash
    zenodo_token=/path/to/zenodo_token.txt    # file holding your Zenodo access token (on your machine)

    docker run --rm -v ${work_dir}:/data \
      -v ${zenodo_token}:/root/zenodo_token:ro \
      hyunminkang/cartloader:latest \
      upload_zenodo \
      --in-dir /data/out/cartl/<catalog id> \
      --upload-method catalog \
      --zenodo-token /root/zenodo_token \
      --title "Your Title" \
      --creators "Lastname, Firstname" \
      --description "This is an example description"
    ```

    The token file is mounted read-only into the container, and `--zenodo-token` and `--in-dir` are paths inside the container.

| Parameter | Required | Type | Description |
|---|---|---|---|
| `--in-dir` | required | string | The packaged directory (the one containing `catalog.yaml`) |
| `--zenodo-token` | required | string | Path to the file holding your Zenodo access token |
| `--upload-method` | | string | Which files to upload: `all` (every file directly in `--in-dir`, including Makefiles, done flags and old gene bins; the default), `catalog` (the files listed in `catalog.yaml`), or `files` (the names given with `--files`). Use `catalog`. |
| `--catalog-yaml` | | string | Catalog to read with `--upload-method catalog` (default: `<in-dir>/catalog.yaml`) |
| `--zenodo-deposition-id` | | string | Existing deposition to upload into (default: create a new one) |
| `--title` | required <sup>1</sup> | string | Title of the deposition |
| `--creators` | required <sup>1</sup> | list of str | Creators in "Lastname, Firstname" format, each quoted |
| `--description` | | string | Description of the deposition |

<sub><sup>1</sup>: Required when creating a new deposition, or when the existing one lacks it.</sub>

The command creates a **draft** and prints its deposition ID. Review the draft on the Zenodo website and publish it there. (`--publish` publishes directly; a published Zenodo record cannot be deleted.)

!!! warning "`--dry-run` is not a harmless preview"
    `upload_zenodo --dry-run` sends no files, but it still creates the draft deposition and writes its metadata. Use the count above to check the file limit.

### Joint runs

`upload_zenodo` handles one packaged directory at a time and has no option for `multi-catalog.yaml`. Files are stored on Zenodo under their bare names, and every sample has a file called `catalog.yaml`, so two samples cannot share a deposition. Deposit each sample directory as its own deposition; each one is self-contained. Depositing a whole joint run as one linked collection is not supported.

---

## AI annotation (optional)

By default, factors are shown by number. The `anno` stage asks a large language model (LLM) to propose a short biological label for each factor, from its top genes. The labels are written as **alias files** (`<model>-alias-ai.tsv`) into the packaged directory and recorded in `catalog.yaml` under the key `alias_ai`, so they are published with the rest.

AI labels are suggestions. Check them against the marker genes before you rely on them.

### Choose an annotator

| | `--anno` | `--anno-deep` |
|---|---|---|
| How it asks | One request per factor, from that factor's differential-expression table | One request per model: all its factors are named together, with deeper reasoning |
| What it writes | `<model>-alias-ai.tsv` | `<model>-alias-ai.tsv`, plus `<model>-alias-ai.annotations.tsv` (label, confidence, alternatives, evidence), an HTML report `<model>-alias-ai.html`, and a folder `<model>-alias-ai.llm/` with the saved requests and responses |
| Must be given | `--tissue` and `--organism` | `--organism`; and `--tissue` unless every sample has a `tissue` value in the sample sheet or config |
| Default provider (`--anno-api-type`) | `umgpt` | `claude` |
| Other options | `--anno-threads` (default `10`) | `--anno-threads` (default `10`), `--anno-effort` (`low`, `medium`, `high`, `xhigh`, `max`; default `high`), `--spatial` ([where the factors lie](../reference/annotate_factors_with_llm.md#spatial-evidence)) |

`--anno-deep` implies `--anno`; give one or the other.

Every entry under `assets.factors` in the catalog is annotated: each FICTURE model and each cell analysis. With `--anno`, a run with the default 12, 24 and 48 factors therefore sends 84 requests for the three models, plus one per cluster of each cell analysis. With `--anno-deep` the same run sends one request per model and per cell analysis. An entry that already has labels (an `alias` you supplied, or an earlier `alias_ai`) is skipped.

In a joint run the shared factors are annotated once, at the `cartl/` root, and the labels are copied into every sample.

Each request is billed by the provider you choose. No cost figure is given here (see [Known Gaps](../faq/known_gaps.md#ai-annotation)); to get an estimate, start with a run that has few factors.

### Set up the provider and its key

`--anno-api-type` selects the provider. The API key is read from an environment variable; `run_together` does not check that it is set, so a missing key only fails when the `anno` stage starts, after all the analysis.

| `--anno-api-type` | Provider | Environment variable | Default model (`--anno-model`) |
|---|---|---|---|
| `claude` | Anthropic | `ANTHROPIC_API_KEY` | `claude-opus-5-6` |
| `openai` | OpenAI | `OPENAI_API_KEY` | `gpt-6.2-sol` |
| `google` | Google Gemini | `GEMINI_API_KEY` | `gemini-4-neon` |
| `umgpt` | U-M GPT Toolkit, a University of Michigan gateway (`https://api.toolkit.umgpt.umich.edu/v1`) | `UMGPT_API_KEY` | `claude-opus-5-6` |

Two things to know before the first run:

- **`--anno` defaults to `umgpt`**, which only works with a University of Michigan key. Anyone else must pass `--anno-api-type` (`claude`, `openai` or `google`).
- **`claude-opus-5-6`, the default for `claude`, needs 30-day data retention** on the Anthropic side. If your organization has a zero-data-retention agreement, pass `--anno-model claude-opus-5-5`.

A local installation needs the optional `[ai]` packages (see [Installation](../installation.md)). The Docker image `hyunminkang/cartloader` already includes them.

### Example

=== "Locally"

    ```bash
    export ANTHROPIC_API_KEY=<your key>

    cartloader run_together \
      <the options of your run> \
      --anno \
      --anno-api-type claude \
      --tissue "kidney" \
      --organism mouse
    ```

=== "Docker"

    ```bash
    export ANTHROPIC_API_KEY=<your key>

    docker run --rm -v ${work_dir}:/data \
      -e ANTHROPIC_API_KEY \
      hyunminkang/cartloader:latest \
      run_together \
      <the options of your run> \
      --anno \
      --anno-api-type claude \
      --tissue "kidney" \
      --organism mouse
    ```

    `-e ANTHROPIC_API_KEY` passes the variable from your shell into the container. Use the variable of your provider.

| Option | Meaning |
|---|---|
| `--anno` | Turn on the per-factor annotator. Use `--anno-deep` instead for the one-request-per-model annotator. |
| `--anno-api-type claude` | Use Anthropic; the key is read from `ANTHROPIC_API_KEY`. |
| `--tissue`, `--organism` | Free text given to the model as context, for example `"kidney"` and `mouse`. Quote values with spaces. |

Run this on a finished run with the same options as before: completed stages are skipped and only the annotation runs. Add `--dry-run` first to see the command without sending anything.

The stage command [`anno_cartload_folder`](../reference/anno_cartload_folder.md) has its own defaults when you run it yourself; the defaults in the table above are the ones `run_together` passes to it.

For samples from different tissues in one joint run, use `--anno-deep` and add a `tissue` column to the sample sheet; `--tissue` then only fills in for samples without one. Plain `--anno` labels every sample with the one `--tissue`.

### Annotating again

Repeating the command does nothing once a run is annotated. To replace the AI labels (another provider or model, or a switch between `--anno` and `--anno-deep`), repeat the command with the new annotation options and add `--redo-anno --only anno,upload`. Labels you supplied yourself are kept. The [`run_together` reference](../reference/run_together.md) describes `--redo-anno` in full.

If the output is already on S3, [`update_deployed`](../reference/update_deployed.md) can make its labels again, and add or replace background images, without the run directory. It keeps a local copy of what it replaces.

---

## Before you publish

1. **The run finished.** `cartl/<catalog id>/catalog.yaml` exists, and repeating the command with `--dry-run` shows nothing left to do. See [Understanding Your Results](./results.md).
2. **You looked at the results** and they are the ones you want to share: publishing does not check quality.
3. **The names are final.** The catalog id becomes the folder name on S3 and the dataset ID in the catalog (see the table [at the top](#what-you-are-publishing)).
4. **Annotation, if wanted, is set up**: provider chosen with `--anno-api-type`, its key exported (and passed with `-e` in Docker), `--tissue` and `--organism` given.
5. **For S3**: `aws s3 ls s3://your-bucket/` works; `--s3-prefix` points at your bucket; you have decided `--collection` and `--batch`.
6. **For Zenodo**: the token file exists, and the file count is 100 or fewer.
7. **Dry-run first.** Add `--dry-run` to the `run_together` command to read the exact annotation and upload commands, including the destination, before anything is sent.

---

## See also

- [`run_together` reference](../reference/run_together.md): every publishing option
- [AI annotation stage](../reference/anno_cartload_folder.md) · [`upload_aws`](../reference/upload_aws.md) · [`upload_zenodo`](../reference/upload_zenodo.md)
- FAQ: [AWS Upload Failures](../faq/aws_upload_failures.md) · [Zenodo Setup](../faq/zenodo_setup.md) · [Troubleshooting](../faq/troubleshooting.md)

!!! info "Related guides"
    - The terms used here (catalog, collection, batch): [How the Pipeline Works](./concepts.md).
    - Adding an image before publishing: [Background Images](./images.md).
    - Rebuilding the package with fewer gene bins and other reruns: [Customizing a Run](./customize.md).

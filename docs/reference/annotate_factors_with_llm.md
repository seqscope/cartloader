# Annotate Factors with an LLM (`annotate_factors_with_llm`)

!!! tip "Usually run for you"
    [`run_together --anno-deep`](./run_together.md#publishing) runs this command through [`anno_cartload_folder --deep`](./anno_cartload_folder.md), once per factor model, and records the result in the catalog. This page documents what the stage does, its options, and its outputs.

## Overview

`annotate_factors_with_llm` labels the latent factors of a cartloader run (cell types or transcriptional programs) with a generative LLM that sees **all factors at once**, so it can contrast factors and answer `Unresolved` when the evidence is weak. For each factor it returns a best-guess label, kind (cell type or program), compartment, confidence, key genes, rationale, and alternative interpretations when the markers support more than one reading. It writes an alias TSV in the same format as `annotate_bulk_de_with_ai` (a drop-in for the catalog's `alias_ai` key), a per-factor annotation table, and a self-contained interactive HTML report.

Evidence per factor, computed from its **decoded counts** (the pixel pseudobulk; the sum over samples in a multi-sample run), or from the factor model when there is no pseudobulk:

- marker genes: 2 × `--top-n` genes ranked by expression × log enrichment, which favors genes that are both well expressed and enriched;
- specific genes: the `--top-n` most enriched further genes among those with enough counts;
- co-expressed genes: `--top-n` further genes that are enriched in the factor's pixels although the factor model does not assign them to it. They are an independent check (see [Unresolved factors](#unresolved-factors));
- abundance (share of counts), DE support (number of enriched genes), and per-gene specificity;
- multi-sample: which samples and tissues hold the factor, and its top genes within each sample.

All factors are sent in one call by default; a call whose answer exceeds the output budget is split in halves automatically.

---
## Unresolved factors

A factor is named when several of its genes belong to the same cell type, structure, or program, even if other genes do not fit. Two identities that are each supported by several genes are named as a mixture. `Unresolved` is used when no such group of genes exists; one well-known marker among unrelated genes is not enough.

A factor model of a sparse dataset assigns most low-expressed genes to a single factor each, so a factor that holds almost no molecules can still list a famous marker gene at the top. If the factor were that cell type, the cell type's other genes would be enriched in the same pixels. That is what the co-expressed genes show.

**Marker check.** For every label, the LLM also lists 10 typical markers from general knowledge. The command then looks in the decoded counts. A label is supported when at least 3 of its typical markers are among the factor's listed genes, or when the markers that the LLM was not shown are at least 2x enriched. A low-confidence label that is not supported is set to `Unresolved`; the label stays in the alternatives, and the rationale says why. A label with higher confidence is kept, with a warning in the log. The result is in the `marker_check` column. `--no-marker-check` keeps all labels. The check needs the decoded counts and the factor model.

Many `Unresolved` factors usually mean that the model has more factors than the data supports. The log and the report (**Run details**) list the factors that each hold less than 0.01% of the decoded counts. If there are many, use a model with fewer factors.

---
## Spatial evidence (`--spatial`) {#spatial-evidence}

By default the LLM sees genes and abundance, not where a factor lies. With `--spatial` it also gets, for every factor:

- **Neighbors**: up to 5 factors that are over-represented around the places richest in the factor, with their enrichment, the number of samples in which that holds (at least half), and how many factors have the same neighbor. A neighbor that many factors have is usually a diffuse factor and says little, so the most particular neighbors come first.
- **Clustering**: how much more often these places lie next to each other than by chance. Compact structures and layers are high; scattered cells and noise are lowest.

The LLM is told that genes decide the label: location may favor one of the readings that the genes allow, or change the confidence, but a factor is not named after its neighbors. The values are in the `neighbors` and `clustering` columns of the `.annotations.tsv` file and in the report.

| Model | File read (from `pmtiles` in `catalog.yaml`) | Places of a factor |
|---|---|---|
| Factor model | Hexagons (`hex`, `hex_coarse`), with the probability of every factor | The 1% of hexagons richest in it |
| Cell clusters | Cells (`cells`), one cluster each | Its cells; neighbors are the 10 nearest cells within 50 µm |
| Visium HD square-bin clusters | Square bins (`boundaries`), one cluster each | Its bins |

Of each file, only the lowest zoom level that still holds every hexagon or cell is read.

A model without such a file is annotated without spatial evidence, with a warning. Images (H&E, DAPI) are not used. In factors with very few molecules, location is mostly noise too, so do not expect `--spatial` to resolve them.

## Requirements

- Packaged factor files, addressed by a prefix (see [Inputs](#inputs)): a model matrix (`-model.tsv`) and/or a DE table (`-bulk-de.tsv` or `-de.tsv`; computed from the model when absent).
- An API key in the environment for `--api-type`: `ANTHROPIC_API_KEY` (or `ANTHROPIC_AUTH_TOKEN`) for `claude`, `OPENAI_API_KEY` for `openai`, `GEMINI_API_KEY` for `google`, `UMGPT_API_KEY` for `umgpt`. Not needed with `--dry-run` or `--report-only`.
- For `--api-type claude`: the `anthropic` Python package, version 0.77.0 or later.

---
## Inputs

Point `--prefix` at a factor prefix of a packaged directory:

| Run | Example prefix | Files read |
|---|---|---|
| Single sample | `cartl/<sample>/t18-f192` | `<prefix>-bulk-de.tsv`, `<prefix>-model.tsv`, `<prefix>-pixel-pseudobulk.tsv.gz` (if present) |
| Multi-sample root | `cartl/t12-f192` | `<prefix>-de.tsv`, `<prefix>-model.tsv`, and each sample's `<multi_id>-<sample>/t12-f192-pixel-pseudobulk.tsv.gz` |

`<prefix>-rgb.tsv`, when present, gives each factor its CartoScope color in the report. For the factor model, `-model.tsv`, `-model.tsv.gz`, or `-pseudobulk.tsv.gz` is used, whichever exists first.

Samples of a multi-sample run are found through `multi-catalog.yaml` next to the prefix or, without it, from sibling sub-directories holding a pseudobulk for the prefix. A run with a single sample is annotated as single-sample. The tissue of every sample is `--tissue`, or the `tissue` column of `--sample-sheet` (e.g., the `run_together` sample sheet, matched by `id`) for pan-tissue runs. A single-sample dataset requires `--tissue`.

---
## Example Usage

```bash
# Single sample
cartloader annotate_factors_with_llm \
  --prefix cartl/sample-rep1/t18-f192 \
  --organism mouse --tissue "whole mouse pup" \
  --api-type claude

# Multi-sample root with per-sample tissues
cartloader annotate_factors_with_llm \
  --prefix cartl/t12-f192 \
  --organism human --sample-sheet samples.tsv \
  --api-type claude

# Preview the prompts and an evidence-only report without calling the LLM
cartloader annotate_factors_with_llm \
  --prefix cartl/sample-rep1/t18-f192 \
  --organism mouse --tissue "whole mouse pup" \
  --api-type claude --dry-run
```

---
## Candidate labels

Candidate labels are optional suggestions sent with the prompt (or a closed list with `--closed`).

- `--candidates auto` generates one list per tissue with the same provider (reasoning effort `--candidate-effort`, default `low`), caches it under `--candidate-cache-dir`, and saves the merged list as `<stem>.candidates.json`. Uncached lists are generated with an LLM call even under `--dry-run`; `--report-only` reuses the saved `<stem>.candidates.json`.
- `--candidates FILE [FILE ...]` uses JSON lists made by `generate_candidate_labels_with_llm`; multiple files are merged by label.

`generate_candidate_labels_with_llm` makes one LLM call per tissue context (no marker genes are sent), so a list can be reused for every dataset from that tissue:

```bash
cartloader generate_candidate_labels_with_llm \
  --organism human --tissue "lung cancer" "lymph node" \
  --api-type claude --out candidates.json
```

Its options: `--organism`, `--tissue` (one or more), `--out`, `--api-type` (all required); `--mode` (default `either`), `--cache-dir` (default `./jevanno_cache`), `--no-generate` (use cached lists only), `--min-candidates` / `--max-candidates` (default `80` / `200`), `--model-name`, `--effort` (default `low`), `--max-output-tokens` (default `64000`), `--threads` (default `8`), plus `--no-fallbacks`, `--api-base-url`, `--request-timeout`, `--verbose`. Lists are cached per model and effort, and a cached list made at the same or higher effort is reused.

---
## Parameters

### Input/Output Parameters

- `--prefix` (str): Factor prefix (see [Inputs](#inputs)).
- `--model` (str): Factor model matrix TSV, gene × factor (default: from `--prefix`).
- `--de` (str): Bulk DE TSV (default: from `--prefix`). Used only without a factor model, or with `--primary-rank` / `--secondary-rank`.
- `--pseudobulk` (str): Single sample: counts decoded to each factor, gene × factor (default: `<prefix>-pixel-pseudobulk.tsv.gz` if present).
- `--rgb` (str): Factor color table (default: `<prefix>-rgb.tsv` if present).
- `--out` (str): Output alias TSV (default: `<prefix>-alias-ai.tsv`); companion files share its stem. Required without `--prefix`.
- `--organism` (str, required): e.g., `human`, `mouse`.
- `--tissue` (str): Tissue context for all samples (unless the sample sheet gives one per sample).
- `--sample-sheet` (alias `--samples`) (str): Multi-sample TSV with `id` and optional `tissue` (and `pseudobulk`) columns.
- `--candidates` (list of str): Candidate label JSON file(s), or `auto`.
- `--api-type` (str, required): `claude`, `openai`, `umgpt`, or `google`.

??? note "Auxiliary Parameters"

    **Annotation**:

    - `--mode` (str): `cell_type`, `program`, or `either` (default: `either`).
    - `--closed` (flag): Restrict labels to the candidates (requires `--candidates`).
    - `--single-sample` (flag): Treat the prefix as single-sample even if sample directories are found (cannot be combined with `--sample-sheet`).
    - `--multi-catalog` (str): Multi-sample catalog next to the prefix (default: `multi-catalog.yaml`).
    - `--candidate-cache-dir` (str): Cache for `--candidates auto` (default: `~/.cache/cartloader/llm_candidates`).
    - `--candidate-effort` (str): Effort for `--candidates auto` (default: `low`).

    **Evidence**:

    - `--top-n` (int): `N`: 2`N` marker genes, `N` specific genes, and `N` co-expressed genes per factor (default: `10`).
    - `--primary-rank` / `--secondary-rank` (str): Rank marker genes by these columns of the DE table instead, `N` genes each, interleaved (e.g. `Chi2` and `FoldChange`).
    - `--min-marker-gene-count` (int): Factors with fewer marker genes are left `Unresolved` without an API call (default: `5`).
    - `--no-specificity` (flag): Omit per-gene specificity.
    - `--spatial` (flag): Add [where the factors lie](#spatial-evidence) to the evidence. Needs `--prefix`, and the Python packages `pmtiles` and `mapbox-vector-tile` (part of `[ai]`).
    - `--no-marker-check` (flag): Keep low-confidence labels that the [marker check](#unresolved-factors) does not support.
    - `--no-sample-markers` (flag): Multi-sample: omit per-sample marker genes.

    **LLM**:

    - `--model-name` (str): LLM model (defaults: `claude-opus-5-6` for `claude`, `gpt-6.2-sol` for `openai`, `claude-opus-5-6` for `umgpt`, `gemini-4-neon` for `google`).
    - `--effort` (str): Reasoning effort: `low`, `medium`, `high`, `xhigh`, `max` (default: `high`).
    - `--max-factors-per-call` (int): Factors per call; `0` sends all factors in one call (default: `0`).
    - `--max-output-tokens` (int): Output budget per call (defaults: `128000` for `claude`/`openai`, `64000` for `umgpt`/`google`).
    - `--threads` (int): Parallel LLM calls when there are several (default: `4`).
    - `--request-timeout` (int): Seconds (default: `1800`); `--max-retries` (int): Retries (default: `3`).
    - `--api-base-url` (str): Base URL for `openai`/`umgpt` (e.g., a proxy).
    - `--no-fallbacks` (flag): `claude`: disable server-side refusal fallbacks.

    **Run and Report**:

    - `--dry-run` (flag): Write the prompts to `<stem>.llm/` and an evidence-only report, without calling the LLM (no TSVs are written).
    - `--report-only` (flag): Rebuild the report and TSVs from responses saved in `<stem>.llm/` without calling the LLM.
    - `--no-reuse` (flag): Do not reuse responses saved in `<stem>.llm/` (they are reused by default).
    - `--html` (str): Report path (default: `<stem>.html`); `--no-html` (flag) skips the report.
    - `--dotplot-genes` (str): Genes embedded in the report's dotplots: `markers` (default) or `all` (larger file).
    - `--title` (str): Report title (default: dataset and prefix name).
    - `--verbose` (flag): Verbose logging.

---
## Output

With the default stem `<prefix>-alias-ai`:

- `<stem>.tsv`: Alias TSV (`index`, `alias`); duplicate aliases get `_1`, `_2`, … suffixes and unresolved factors are `Unresolved`.
- `<stem>.annotations.tsv`: One row per factor with `status` (`assigned`, `ambiguous`, `unfitted`), alias, label, kind, compartment, confidence, key genes, alternatives, rationale, `marker_check`, and evidence columns.
- `<stem>.html`: Self-contained report with an overview, the factor table, interactive dotplots, and run details.
- `<stem>.llm/`: Requests and responses of every LLM call (reused on re-runs unless `--no-reuse`).
- `<stem>.candidates.json`: The merged candidate list (with `--candidates auto`).

!!! info "Related guides"
    - Setting up a provider and API key from `run_together` (`--anno-deep`): [Share and Publish](../vignettes/publish.md).

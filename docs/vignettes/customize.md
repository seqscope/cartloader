# Customizing a Run

A first run of `cartloader run_together` uses the defaults of your platform. This page collects recipes for the changes people ask for most often after that first run: more models, a gene list, a reference model, different cell clusters, or a rebuilt package. Every recipe gives the exact command or config file. Each one was checked with `--dry-run` against the current code.

If you have not run the pipeline yet, start with the [Single Sample guide](./pipelines/run_together.md). For what each stage does, see [How the Pipeline Works](./concepts.md).

**In the examples:** `IN` is your input directory (for Xenium, the unpacked Xenium output bundle) and `OUT` is the output directory of the run you are changing. Most examples use `--platform 10x_xenium`. Where another platform behaves differently, the recipe says so. With Docker, pass the same arguments inside the `hyunminkang/cartloader` container, and mount the directory that holds your config file as well (see [Run in Docker](./quickstart/run_in_docker.md)). Use absolute paths inside config files.

---

## Words used on this page

The terms are defined in [How the Pipeline Works](./concepts.md#quick-reference). Four are used in every recipe:

- **Model name:** `t<width>_f<factors>`, for example `t12_f24` (hexagons 12 µm wide, 24 factors).
- **Config file:** a JSON file given with `--config`. Its blocks are merged into the platform profile for this run.
- **Done flag:** an empty file in `OUT/mk/` that marks a finished stage, for example `OUT/mk/ficture.done`.
- **Packaged directory:** `OUT/cartl/<catalog id>/`, where the catalog id is `<out-dir name>-<sample id>`, shortened to the sample id when the last part of `--out-dir` is the sample id itself.

---

## Three tools you will use

### 1. Where a setting goes

There are three places to change a setting. Use the first one that has it.

| Place | Example | Use for |
|---|---|---|
| A command-line flag | `--n-factor 12,24,48,96` | The common options: widths, factor counts, feature filters, count thresholds, packaging limits, threads. Listed by `cartloader run_together --help`. |
| A `--config` block | `{ "cell_analyses": [ ... ] }` | Several models, reference models, cell-analysis settings. The keys are listed in the [inputs reference](../reference/run_together_inputs.md). |
| `extra_flags` | `"extra_flags": ["--leiden-resolution 0.5"]` | An option of a stage command that has no flag or key. It exists only for ingest, for each cell analysis, and for single-channel images (see [Pass a raw option](#extra-flags)). |

A command-line flag wins over a config value, which wins over the profile. One exception: `resources.threads` and `resources.n_jobs` in a config win over `--threads` and `-j`.

To see what the profile itself sets for your platform, key by key, and the same run written with `--platform generic`, read [How Each Platform Is Configured](../reference/platform_profiles.md).

### 2. Preview with `--dry-run`

Add `--dry-run` to any command. `run_together` then writes its Makefile (`OUT/run_together.mk`) and prints the stage commands it would run, without running them. Use it to check that a change reaches the stage you meant. A stage that is already finished prints no command; when every stage is finished, the only output is make's `Nothing to be done for 'all'`.

Every run, dry or not, also writes `OUT/run_together.resolved.json`: the full settings after profile, config and flags were merged.

### 3. How a finished run reacts to a change { #finished-run }

Each finished stage leaves a done flag in `OUT/mk/`. A done flag does not record the settings that made it. So **rerunning a finished run with a changed setting does nothing** until you remove the done flag of the stage that the setting affects. Remove only that one flag: the stages after it then rerun on their own, because each stage waits for the done flag of the one before it.

The stage names (for `--only` and `--skip`), the done flag of each stage, the command it runs and the directory it writes to are in one table: [The pipeline at a glance](./concepts.md#at-a-glance). The flags you will remove most often:

| To redo | Remove |
|---|---|
| The factor models (`ficture-hex`) and everything after | `OUT/mk/ficture.done` |
| The cell analyses (`ficture-cells`) and everything after | `OUT/mk/cells.done` |
| Packaging (`cartload`) and everything after | `OUT/mk/cartload.<sample id>.done` (joint run: `OUT/mk/cartload.done`) |

Two more rules matter for the recipes:

- **Inside a stage, finished steps are kept.** Each stage command keeps its own list of steps and skips the ones whose outputs exist and are newer than their inputs. Removing `ficture.done` therefore trains only the models that are missing; it does not retrain the others. A step does rerun when something it reads has changed: adding a sample to a joint run changes the pooled hexagons, so every joint model is trained again.
- **`--restart` rebuilds everything it runs.** It reruns every selected stage, and the stage commands redo all of their own steps too. Without `--only`, that means the whole pipeline from ingest. With `--only`, only the stages named.

See also [How do I resume a run?](../faq/restart_or_resume.md).

---

## Recipe: add a model to a finished run { #add-a-model }

You ran the Xenium defaults (width 12 µm, models with 12, 24 and 48 factors) and want a 96-factor model as well.

```bash
rm OUT/mk/ficture.done
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT \
    --n-factor 12,24,48,96
```

- `rm OUT/mk/ficture.done`: marks the model stage as not done, so it runs again.
- `--n-factor 12,24,48,96`: the factor counts of this run. Models `t12_f12`, `t12_f24` and `t12_f48` already exist and are skipped; only `t12_f96` is trained and decoded.

Ingest is not repeated. The new model is trained and decoded, and packaging reruns, so the new package lists all four models. **The cell layers do not change:** the cell stage is entered again, but its results already exist, so its steps are skipped and the cells stay on the model they were made with (`t12_f48`).

To move the cell analyses to the new largest model as well, rebuild the cell stage and then rerun normally to repackage:

```bash
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT \
    --n-factor 12,24,48,96 --restart --only ficture-cells
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT \
    --n-factor 12,24,48,96
```

To keep the cells on a particular model in every future run, name it with `model_id` (see [Point a cell analysis at a model](#model-id)).

??? note "What `--dry-run` prints for the first command"
    From a finished test run (here `OUT` was named `my_run`). The lines are shortened with `...`; the parts that changed are the new factor count and the model the cell commands name.

    ```text
    Wrote master Makefile: my_run/run_together.mk
    cartloader run_ficture2_multi --in-list my_run/tsv/in_list.tsv --out-dir my_run/fic --width 12 ... --n-factor 12,24,48,96 ...
    touch my_run/mk/ficture.done
    cartloader run_ficture2_multi_cells --all --out-prefix cartloader ... --pretrained-model my_run/fic/t12_f96.model.tsv ...
    cartloader run_ficture2_multi_cells --all --out-prefix xeniumranger ... --pretrained-model my_run/fic/t12_f96.model.tsv ...
    touch my_run/mk/cells.done
    mkdir -p my_run/cartl/my_run-rep1
    cartloader run_cartload2 --fic-dir my_run/fic/samples/rep1 --out-dir my_run/cartl/my_run-rep1 --id my_run-rep1 ...
    touch my_run/mk/cartload.rep1.done
    To execute the pipeline, run the following command:
    make -f my_run/run_together.mk
    ```

    These are the stage commands `run_together` will run for you; they are printed so you can check the plan. Do not run them yourself: remove `--dry-run` and run the same `run_together` command. The cell commands name `t12_f96`, but as said above they skip their finished steps.

Models already in `OUT/fic/` stay in the package even if you leave their factor count out of `--n-factor`. A rerun adds models; it does not remove them. To drop a model, start a new `--out-dir`.

---

## Recipe: change hexagon widths and factor counts { #widths-and-factors }

`--width` and `--n-factor` take comma-separated lists, and every combination is trained.

```bash
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT \
    --width 12,18 --n-factor 12,24
```

This trains four models: `t12_f12`, `t12_f24`, `t18_f12`, `t18_f24`. Either flag alone keeps the profile value for the other. The default on every platform is `--width 12 --n-factor 12,24,48`.

The cell analyses use the model with the most factors. When two widths tie, as here, they use the first width listed (`t12_f24`).

**Different factor counts per width.** A config file can add a second training entry next to the profile's. Each entry is trained by its own `run_ficture2_multi` call:

```json
{ "ficture": [
    { "id": "wide", "mode": "train", "width": "24", "n_factor": "12" }
] }
```

```bash
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT --config wide.json
```

This keeps the default `t12_f12`, `t12_f24`, `t12_f48` and adds `t24_f12`. An entry with a new `id` is added; an entry that reuses an `id` (the profile's training entry is `denovo`) changes that entry.

**On a finished run**, remove `OUT/mk/ficture.done` first, as in [Add a model](#add-a-model). A width above about 43 µm (44 or more) is a special case: it raises the automatic tile size from 500 µm (to 600 µm for widths 44 to 51), which re-tiles the data, and the models made from the old tiles are then retrained or left out of step with the new ones. For such a change, start a new `--out-dir`.

Which width and factor counts to start with: [Choosing `--width` and `--n-factor`](./concepts.md#choosing-width-and-n-factor).

---

## Recipe: train on a gene list, or change the feature filters { #feature-filters }

There are two separate kinds of gene filter. Pick the one that matches what you want.

| You want | Use | Effect |
|---|---|---|
| Models built from chosen genes only, with every gene still in the data and the browser | **model filters**: `--include-feature-list`, `--exclude-feature-list`, `--exclude-feature-regex` | Only the factor models change. Counts, cell pseudobulk and DE keep every gene. |
| A gene removed from the dataset entirely | **ingest filters**: `--ingest-include-feature-list`, `--ingest-exclude-feature-list`, `--ingest-include-feature-regex`, `--ingest-exclude-feature-regex` | The gene is gone from the converted data, the packaged tiles and every analysis. |

A list file is plain text with one gene name per line.

**Train on a gene list** (for example, highly variable genes):

```bash
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT \
    --include-feature-list /work/hvg.txt
```

The default model filter `--exclude-feature-regex "^(Gm[0-9]|MT-|mt-|Rps|Rpl)"` still applies on top of the list. Pass `--exclude-feature-regex ''` to turn it off. The genes each model was trained on are written to `OUT/fic/multi.selected_features.tsv`.

!!! tip "Small gene sets and count thresholds"
    Hexagons are kept or dropped by `--min-ct-per-unit-hexagon` (default 50), counted over all genes. The model is then fitted on the restricted genes only, so many hexagons may carry few counts of them. If too few hexagons are left for training, lower `--min-ct-per-unit-train`, which is counted over the genes the model uses.

**Remove a gene from the dataset.** The default ingest filter removes technical probes: `^(Unassigned|Neg|BLANK|Blank|Intergenic|Deprecated|System|NCS-|NCP-)`. To remove more, extend that pattern rather than replacing it:

```bash
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT \
    --ingest-exclude-feature-regex '^(Unassigned|Neg|BLANK|Blank|Intergenic|Deprecated|System|NCS-|NCP-|MALAT1$)'
```

- On Visium HD, Seq-Scope (MEX input) and Illumina, an exclude **list** cannot be combined with the exclude **regex**: the ingest step stops with an error when it runs (the dry run does not catch it). Extend the regex as above instead, or pass `--ingest-exclude-feature-regex ''` with a list that also names the technical probes.
- Ingest filters have no effect on a sample given as an already-converted transcript (`--in-transcript`); `run_together` warns when that happens.

**On a finished run**, a changed filter changes every model, and models keep their names (`t12_f24` stays `t12_f24`). Start a new `--out-dir` so that the old and new results do not mix.

---

## Recipe: project a reference model { #project }

**Projecting** a model means using factors that were learned before, on another dataset, instead of learning new ones. Use it to put several datasets on the same factors.

**Reuse every model of an earlier run:**

```bash
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT \
    --project-models /work/reference_run
```

- `--project-models`: the output directory of an earlier `run_together` run, or its `fic/` directory. Give several, separated by commas. Every model listed in that directory's manifest (`ficture.multi.params.json`, or `ficture.params.json` in older outputs) is projected, keeping its name.
- No training runs. Ingest, the pixel decode, cell analyses and packaging run as usual.
- Each model is decoded at its training width unless you add `--width`.
- `--project-models` cannot be combined with `--n-factor`. The run stops at planning time (also with `--dry-run`) if a model file is missing or two directories hold a model of the same name.

**Reuse only some models.** Leave out `--project-models` and replace the model list in a config file. Each entry has `"mode": "project"`, the path to the `.model.tsv` file, and its width and factor count (the factor count is not read from the file):

```json
{ "ficture": { "replace": [
    { "id": "t12_f24", "mode": "project",
      "model": "/work/reference_run/fic/t12_f24.model.tsv",
      "width": 12, "n_factor": 24 }
] } }
```

```bash
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT --config ref.json
```

`replace` discards the profile's training entry, so only `t12_f24` is projected. The `id` becomes the model's name in `OUT/fic/` and in the browser.

**Project a reference and also train new models.** Use a plain list instead of `replace`; the entry is added next to the default training:

```json
{ "ficture": [
    { "id": "ref24", "mode": "project",
      "model": "/work/reference_run/fic/t12_f24.model.tsv",
      "width": 12, "n_factor": 24 }
] }
```

The cell analyses still use the model with the most factors (`t12_f48` here); point them at the reference with `model_id` if you prefer.

A projection entry can also carry `alias`, a file of factor labels that is copied beside the factor and recorded in the catalog (see the [inputs reference](../reference/run_together_inputs.md)).

Projecting across different gene panels is not covered here: what happens to genes that are in only one of the two is listed under [Known Gaps](../faq/known_gaps.md#analysis-choices). Check with the maintainers first.

---

## Recipes for cell analyses { #cell-analyses }

A **cell analysis** clusters segmented cells using one factor model. Its settings live in the `cell_analyses` block of a config file, one entry per analysis, keyed by `id`. An entry with an existing id changes only the keys you give; the rest come from the profile.

The analyses each platform runs, and the inputs (`uses`) they need:

| Platform | Analysis id | What it is | Profile entry (copy it when you restate an analysis) |
|---|---|---|---|
| `10x_xenium` | `cartloader` | Cells clustered by CartLoader (Leiden) | `{ "id": "cartloader", "uses": ["boundaries", "xy"] }` |
| `10x_xenium` | `xeniumranger` | Xenium Ranger's own clusters | `{ "id": "xeniumranger", "uses": ["clusters", "boundaries", "xy"], "multi_import": "import_xenium_cell" }` |
| `10x_atera` | `cartloader` | Cells clustered by CartLoader (Leiden) | `{ "id": "cartloader", "uses": ["boundaries", "xy"] }` |
| `10x_atera` | `graphclust`, `azimuth-broad`, `azimuth-coarse`, `azimuth-fine` | Cluster sets shipped in the Atera bundle | see `assets/run_together_profiles/10x_atera.json` |
| `10x_visium_hd` | `cartloader` | Space Ranger cells clustered by CartLoader | `{ "id": "cartloader", "uses": ["mex"], "optional_uses": ["boundaries"], "require_all": true }` |
| `cosmx_smi` | `cartloader` | Cells clustered by CartLoader | `{ "id": "cartloader", "uses": ["boundaries", "xy"] }` |
| `merfish` | `cartloader` | Cells clustered by CartLoader | `{ "id": "cartloader", "any_uses": ["boundaries", "mex", "tx_cell_id"], "optional_uses": ["xy"] }` |
| `stereoseq` | `cartloader` | Cell bins clustered by CartLoader | `{ "id": "cartloader", "uses": ["cell_tsv"] }` |
| `illumina` | `cartloader` | Cells clustered by CartLoader | `{ "id": "cartloader", "uses": ["boundaries"], "optional_uses": ["xy"] }` |
| `generic` | `cartloader` | Cells from a cell-id column or a MEX | `{ "id": "cartloader", "generic_cell": true, "optional_uses": ["xy", "boundaries"] }` |
| `seqscope` | none | No cell analysis | |

On Visium HD, the 8 µm and 16 µm squares and the Space Ranger cell layer are imports done in the `images` stage, not cell analyses, so these recipes do not change them.

!!! warning "Joint runs and imported clusters"
    On a joint run of several samples, `xeniumranger` (Xenium) and the Atera cluster sets are imported sample by sample instead of being analysed jointly. The import does not read `model_id`, `extra_flags`, `name`, `alias` or `lists`; `run_together` warns and ignores them. Put such settings on `cartloader`.

### Change the Leiden resolution { #leiden }

The `cartloader` analysis groups cells with **Leiden** clustering at resolution 1.0. A lower resolution gives fewer, larger clusters; a higher one gives more, smaller clusters. The resolution has no flag or key, so pass it with `extra_flags`:

```json
{ "cell_analyses": [
    { "id": "cartloader", "extra_flags": ["--leiden-resolution 0.5"] }
] }
```

```bash
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT --config leiden.json
```

With `--dry-run`, the `run_ficture2_multi_cells --all --out-prefix cartloader …` line ends in `--leiden-resolution 0.5`. The `xeniumranger` analysis uses Xenium Ranger's clusters, so a resolution does not apply to it.

**On a finished run**, choose one of two ways:

- **Replace the clusters.** Rebuild the cell stage, then rerun normally to repackage:

    ```bash
    cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT \
        --config leiden.json --restart --only ficture-cells
    cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT \
        --config leiden.json
    ```

    `--restart --only ficture-cells` redoes every cell analysis of the run, not only `cartloader`.

- **Keep both.** Add a second analysis under a new id. Restate its inputs from the table above:

    ```json
    { "cell_analyses": [
        { "id": "leiden05", "name": "Leiden 0.5", "uses": ["boundaries", "xy"],
          "extra_flags": ["--leiden-resolution 0.5"] }
    ] }
    ```

    ```bash
    rm OUT/mk/cells.done
    cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT --config leiden05.json
    ```

    Only `leiden05` is computed; the finished analyses are skipped. Packaging reruns and adds a layer shown as "Leiden 0.5". `name` sets the label shown in the browser; the id still names the files.

Other options of the cell stage that can be passed the same way, in the same `extra_flags` list:

| Option | Default | What it changes |
|---|---|---|
| `--leiden-resolution` | `1.0` | Leiden clustering resolution |
| `--tsne` | off | Also compute t-SNE maps (only UMAP is used downstream) |
| `--seed` | `1` | Random seed |
| `--anchor-resolution` | `6` | Anchor resolution of the cell-cluster pixel decode |
| `--decode-pixel-res` | `0.5` | Pixel size (µm) of that decode when single-molecule mode is off (it is off for cells by default) |
| `--cmap-file` | `assets/default_color_map.tsv` | Colour table for the clusters |
| `--de-max-pval`, `--de-min-fold`, `--de-min-ct-per-feature` | `1e-3`, `1.5`, `20` | Thresholds of the cluster DE tables |

`--train-epoch` has no effect in the cell stage of `run_together`: the cell analyses project an existing model and train none. Count thresholds have keys of their own: `min_ct_per_unit_cell` (default 50; a cell with fewer counts is dropped; not applied to cells read from a MEX) and `min_ct_per_feature_cell_sample` (default 0). Set them per analysis, for every analysis in `cell_defaults`, or with `--min-ct-per-unit-cell` and `--min-ct-per-feature-cell-sample`.

### Point a cell analysis at a specific model { #model-id }

By default a cell analysis uses the model with the most factors. `model_id` names another model of the same run:

```json
{ "cell_analyses": [
    { "id": "cartloader",   "model_id": "t12_f24" },
    { "id": "xeniumranger", "model_id": "t12_f24" }
] }
```

```bash
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT --config cells_f24.json
```

The model must be one this run trains or projects. Otherwise the run stops at planning time, for example:

```text
ERROR: cell analysis 'cartloader': model_id 't12_f24' is not a model of this run (models: t12_f12).
```

On a finished run, apply it with `--restart --only ficture-cells` followed by a normal rerun, as for the Leiden resolution.

### Turn off one cell analysis { #turn-off }

There is no on/off switch. Replace the list of analyses with the ones you want to keep, restating each one in full (copy it from the platform table above). For Xenium without the Xenium Ranger clusters:

```json
{ "cell_analyses": { "replace": [
    { "id": "cartloader", "uses": ["boundaries", "xy"] }
] } }
```

```bash
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT --config no_xr.json
```

To run no cell analysis at all, use `{ "cell_analyses": { "replace": [] } }`. `--no-ficture` also removes every cell analysis, together with the factor models.

On a finished run, the layer is dropped from the package only when packaging is rebuilt (see [Rebuild one stage](#rebuild)).

### Add the per-cell fit (`--cell-fit`) { #cell-fit }

`--cell-fit` also fits every cell against the average expression profile of each cluster and records which cluster fits it best. The outputs are new `<analysis id>.cellfit.*` tables in `OUT/fic/`, and, in the packaged cell layers, the best-fitting cluster and its weight (`maxK`, `maxP`) next to the assigned cluster (`topK`, unchanged), plus the weight of every cluster on the cell points.

```bash
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT --cell-fit
```

On a finished run, the same command with `--cell-fit` added builds only the fit (`OUT/mk/cellfit.done`) and rebuilds only the cell PMTiles that show it (`OUT/mk/cartload.<id>.cellfit.done`). Nothing needs to be removed first. A run with no cell analysis prints a warning that `--cell-fit` has no effect.

---

## Recipe: rerun or rebuild one stage { #rebuild }

**Run some stages only.** `--only` and `--skip` take the stage names of the [stage table](./concepts.md#at-a-glance):

```bash
# convert and fit models, nothing after
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT --only ingest,ficture-hex

# everything except the background images
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT --skip images
```

Stages left out are taken as done: a selected stage runs on what an earlier run left in `OUT`. The older names `ficture` and `cells` still work for `ficture-hex` and `ficture-cells`.

**Rebuild the package only.** Use this after changing a packaging setting on a finished run:

```bash
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT \
    --max-point-tile-bytes 6000000 --restart --only cartload
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT \
    --max-point-tile-bytes 6000000
```

The first command rebuilds `OUT/cartl/<catalog id>/` from the existing models and cell analyses. The second command (no `--restart`) brings the later stages up to date: `images`, and annotation and upload if you use them.

!!! warning "Check `catalog.yaml` after rebuilding a package that has images"
    Packaging updates an existing `catalog.yaml` in place, so the image lines already in it are kept. The `images` stage then runs again and adds its lines a second time, so each image is listed twice at the end of the catalog. Open `OUT/cartl/<catalog id>/catalog.yaml` and delete the repeated lines. This was checked on the catalog writer alone, not on a full run (see [Known Gaps](../faq/known_gaps.md#images)).

**Rebuild the cell analyses only:** `--restart --only ficture-cells`, then the same command without `--restart` to repackage.

### Packaging settings

| Setting | Flag | Config key | Default |
|---|---|---|---|
| Maximum size of one molecule tile, in bytes | `--max-point-tile-bytes` | `cartload.max_point_tile_bytes` | `3000000` |
| Maximum molecules in one tile | `--max-point-feature-counts` | `cartload.max_point_feature_counts` | `300000` |
| Number of gene bins the molecule tiles are split into | `--bin-count` | `cartload.bin_count` | `500` in every profile |
| Program that builds the molecule tiles | `--pmtiles-pmpoint`, `--pmtiles-tippecanoe`, `--pmtiles-ficture2` | `cartload.pmtiles` | `pmpoint` |
| Tile format of the molecule tiles | `--tile-format MVT` or `MLT` | `cartload.tile_format` | `MVT` (MLT needs pmpoint or ficture2) |

The two tile limits apply to the molecule layers only. When a tile is over a limit, molecules are dropped from it, so higher values keep more molecules visible when zoomed out, at the cost of larger tiles. With `pmpoint` and `ficture2` only the zoomed-out levels are thinned and every molecule is kept at full zoom; `tippecanoe` applies the limits at every zoom level. The same keys in a config file:

```json
{ "cartload": { "max_point_tile_bytes": 6000000, "max_point_feature_counts": 600000 } }
```

---

## Pass a raw option with `extra_flags` { #extra-flags }

`extra_flags` is a list of options added, as written, to the end of one stage command. Write each option together with its value as one string, as the built-in profiles do (`"--leiden-resolution 0.5"`). The entries are joined with spaces, so `["--leiden-resolution", "0.5"]` gives the same command. It exists in three places only:

| Where | Added to | Example |
|---|---|---|
| `ingest.extra_flags` | the ingest command: `sge_convert`, or `reformat_cosmx` (CosMx) or `reformat_atera` (Atera) | `{ "ingest": { "extra_flags": ["--sge-visual", "--min-phred-score 30"] } }` |
| `extra_flags` in a `cell_analyses` entry | that analysis's `run_ficture2_multi_cells` call | `["--leiden-resolution 0.5"]` |
| `extra_flags` in a single-channel image entry of the `images` block | that image's `import_image` call | see [Background Images](./images.md) |

The ingest example raises the Xenium quality-score cutoff from its default of 20 to 30 (`sge_convert --min-phred-score`).

!!! warning "A list replaces the profile's list"
    Some profiles already set `ingest.extra_flags`: `["--sge-visual"]` on Xenium and Illumina; `["--sge-visual", "--scale-xy 2.0"]` on Visium HD; `["--units-per-um 1000", "--icols-mtx 2", "--sge-visual"]` on Seq-Scope; `["--csv-comment"]` on Stereo-seq. A list in your config replaces the profile's, so restate the flags you want to keep, as the Xenium example does with `--sge-visual` (which draws `OUT/tsv/<id>/xy.png`). Check `OUT/run_together.resolved.json` for the list a run used.

The model stage (`ficture-hex`) and the packaging stage (`cartload`) have no `extra_flags`. They receive only the options listed in the table below.

---

## What you can and cannot set from `run_together` { #settable }

"Not settable" means `run_together` has no flag, key or `extra_flags` for it: the stage always uses the default shown. No supported way around this is documented (see [Known Gaps](../faq/known_gaps.md#analysis-choices)); if you need one of these settings, open an issue.

| Setting | Settable? | How |
|---|---|---|
| Hexagon width, factor counts | yes | `--width`, `--n-factor`; `ficture` entries `width`, `n_factor` |
| Starting model of the training (random or molecule co-occurrence) | yes | `--cooc-init`; `cooc_init` in a `ficture` entry or `ficture_defaults` ([details](../reference/run_together_inputs.md#cooc-init)) |
| Reference models | yes | `--project-models`; `ficture` entries with `"mode": "project"` |
| Model gene filters | yes | `--include-feature-list`, `--exclude-feature-list`, `--exclude-feature-regex` (one set per run, not per model) |
| Ingest gene filters | yes | `--ingest-*-feature-list`, `--ingest-*-feature-regex` |
| Count thresholds for hexagons and training | yes | `--min-ct-per-unit-hexagon` (50), `--min-ct-per-unit-train`, `--min-ct-per-feature-hexagon` (20), `--min-ct-per-feature-prepare` (1); the first three also per model, in `ficture` entries or `ficture_defaults` |
| Single-molecule mode of the pixel decode | yes | `--always-single-molecule`, `--never-single-molecule` (default: on for the models, off for cells) |
| Plotting scale of the factor images | yes | `decode_scale` in a `ficture` entry or `ficture_defaults` |
| Tile size, tile buffer | yes | `--tile-size`, `--tile-buffer` |
| Hexagon counts as 10x MEX | yes | `--segment-10x`, `--segment-width-10x` |
| Which model a cell analysis uses | yes | `model_id` |
| Leiden resolution, t-SNE, seed, anchor resolution, colour table and DE thresholds **of a cell analysis** | yes | `extra_flags` in its `cell_analyses` entry |
| Cell count thresholds | yes | `--min-ct-per-unit-cell`, `--min-ct-per-feature-cell-sample`; `cell_defaults` or per analysis |
| Display name and labels of a layer | yes | `name` and `alias` on a cell analysis; `alias` on a projected model |
| Your own cell clusters | yes | `metadata` or `lists` on a cell analysis (see the [inputs reference](../reference/run_together_inputs.md)) |
| Molecule tile limits, gene bins, tile program and format | yes | see [Packaging settings](#packaging-settings) |
| Ingest options without a flag | yes | `ingest.extra_flags` |
| Threads, parallel jobs, memory target | yes | `--threads`, `-j`, `--max-ram-gb`; `resources` block |
| Random seed **of the factor models** | **no** | always `1` |
| Training passes (epochs) | **no** | always `2` for the models; always 2 in the cell stage |
| Minibatch size of model training | **no** | always `500` |
| Anchor resolution **of the model pixel decode** | **no** | always `6` |
| Pixel size of the model decode | **no** | `0.5` µm, used only with `--never-single-molecule` |
| Colour table **of the factor models** | **no** | always `assets/default_color_map.tsv` |
| DE thresholds **of the factor models** | **no** | always p ≤ `1e-3`, fold ≥ `1.5`, count ≥ `20` |
| Skipping the model UMAPs | **no** | UMAPs are always made |
| Density filtering of molecules (`sge_convert --filter-by-density`) | **no** | It can be passed in `ingest.extra_flags`, but it writes a separate filtered file that the later stages do not read. To keep only the molecules inside a region, use `--geojson` instead. |
| Catalog title and description | **no** | `run_cartload2 --title` / `--desc` are not passed; the catalog id is `<out-dir name>-<id>` (or `<id>` when the two are the same) |
| Zoom levels and polygon tile limits of the package | **no** | `run_cartload2` defaults |

---

## See also

- [How the Pipeline Works](./concepts.md): what each stage does.
- [Understanding Your Results](./results.md): what every output file is.
- [How do I change the settings of one stage?](../faq/choose_interface.md) and [How do I resume a run?](../faq/restart_or_resume.md)
- [`run_together` reference](../reference/run_together.md) and [inputs reference](../reference/run_together_inputs.md): every flag and config key.
- [Troubleshooting](../faq/troubleshooting.md)

!!! info "Related guides"
    - When the result is as you want it: [Share and Publish](./publish.md).

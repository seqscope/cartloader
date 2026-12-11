# How do I customize one stage of the pipeline?

Use [`run_together`](../reference/run_together.md) for every run: one command runs the whole pipeline for any supported platform, one sample or many. It plans the work as a fixed sequence of **stages** in one Makefile. To work on a single stage:

1. select it with `--only` or `--skip`,
2. look at the exact command it runs with `--dry-run`,
3. change its settings with a `run_together` flag, a `--config` file, or `extra_flags`.

For ready-made examples (add a model, train on a gene list, project a reference model, change the Leiden resolution, rebuild the package), see [Customizing a Run](../vignettes/customize.md).

## Run or skip stages (`--only`, `--skip`)

`--only` and `--skip` take a comma-separated list of stage names: `ingest`, `ficture-hex`, `ficture-cells`, `cartload`, `images`, `anno`, `upload`. What each stage runs, and its done flag, is in the [stage table](../vignettes/concepts.md#at-a-glance).

```bash
# Convert and fit models only
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT --only ingest,ficture-hex

# Everything except the image layers
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT --skip images
```

Stages left out are taken as done: a selected stage runs on the outputs an earlier run left in `OUT`. The older names `ficture` and `cells` are still accepted for `ficture-hex` and `ficture-cells`.

A stage that already finished is skipped, because its done flag in `OUT/mk/` exists. The done flags do not record settings, so a changed setting does not by itself rerun a finished stage; see [How a finished run reacts to a change](../vignettes/customize.md#finished-run).

## See the exact commands (`--dry-run`)

`--dry-run` writes the Makefile and prints its commands without running them. The Makefile is `run_together.mk` in `--out-dir` (in `--out-root` for an `--out-root` run). Each stage appears as one or more `cartloader <stage command>` calls with every option filled in, so this is the quickest way to see which option of a stage command a `run_together` setting turns into. A stage that is already finished prints no command. Planning still writes the list files under `OUT/tsv/`. A sample of the output is shown in [Customizing a Run](../vignettes/customize.md#add-a-model).

Every run also writes `run_together.resolved.json`, the fully assembled configuration (profile + command line + config) that the Makefile was planned from.

## Change a stage's settings

Try these in order:

1. **A `run_together` flag.** The common stage options have one (`--width`, `--n-factor`, `--units-per-um`, `--bin-count`, `--max-ram-gb`, …). See the command-line parameters in the [`run_together` reference](../reference/run_together.md), or `cartloader run_together --help`.
2. **A `--config` block.** A JSON file whose blocks are merged into the platform profile: `ingest`, `ficture` / `ficture_defaults`, `cell_analyses` / `cell_defaults`, `cartload`, `images`, `resources`, and others. The keys each block accepts are listed under the full config (JSON) in the [inputs reference](../reference/run_together_inputs.md). An unrecognized key in `ingest`, `cartload`, `resources` or `image_defaults` stops the run instead of being ignored.
3. **`extra_flags`, for options with no flag or key.** Raw options appended, as written, to one stage command. They exist only in three places:
    - `ingest.extra_flags`: appended to the ingest command (`sge_convert`, or the platform's reformat command).
    - `extra_flags` on a `cell_analyses` entry: appended to that analysis's `run_ficture2_multi_cells` call (for example `--leiden-resolution 0.5`).
    - `extra_flags` on a `single`-kind image entry in the config: appended to its `import_image` call (see [Image Modalities](../reference/run_together_images.md)).

For example, a comma-separated transcript file needs an ingest option that has no `run_together` flag:

```json
{ "ingest": { "extra_flags": ["--csv-delim ,"] } }
```

!!! warning "Lists are replaced, not merged"
    A profile may already set `ingest.extra_flags` (for example `--sge-visual` on 10x Xenium, or `--units-per-um 1000` on Seq-Scope). A list in your config replaces the profile's list, so restate the profile's flags you want to keep. `run_together.resolved.json` shows the list a run used.

### Options that `run_together` cannot set

The `ficture` and `cartload` blocks have no `extra_flags`: `run_ficture2_multi` and `run_cartload2` receive only the options that `run_together` sets from its flags and config keys. An option of those commands that has neither is **not settable from `run_together`**; the stage always uses its default. This includes the random seed, the number of training epochs, the minibatch size, the anchor resolution and colour table of the factor models, and the catalog title and description. The complete list, with what *can* be set, is the table [What you can and cannot set from `run_together`](../vignettes/customize.md#settable). No supported way around this is documented yet ([Known Gaps](./known_gaps.md#analysis-choices)); open an issue if you need one of them.

## Use your own platform profile (`--platform-json`)

`--platform-json my_profile.json` deep-merges an external JSON profile over the built-in profile named by `--platform`, before the command line and `--config` are applied. It takes the same keys as the built-in profiles (the JSON files in `assets/run_together_profiles/` of the repository), so it is a way to keep your own defaults for a platform in one file. Dict values are merged; a list (such as `ingest.extra_flags` or `ficture`) replaces the built-in one. `--platform` must still name a built-in profile, and the file is not checked for unknown keys. A `--config` can carry the same blocks for a single run, with key validation. See [Supported Platforms](../reference/supported_platforms.md) for an example that selects a different `sge_convert` input preset.

## Stage command reference

Each stage command has its own page, with what it does, its options, and its output files: [Reference → Stage commands](../reference/intro.md). Those pages describe what `run_together` runs for you; the options are set through `run_together` as described above.

See also: [Customizing a Run](../vignettes/customize.md) · [How do I resume a run, or rerun everything from scratch?](./restart_or_resume.md) · [Run with Docker or locally?](./choose_run_mode.md)

!!! info "Related guides"
    - What each stage does: [How the Pipeline Works](../vignettes/concepts.md).
    - A run that failed: [Troubleshooting](./troubleshooting.md).

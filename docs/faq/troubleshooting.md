# Troubleshooting

This page helps when a `run_together` run stops with an error, or finishes but the result looks wrong. Each entry gives the **symptom** (what you see), the **cause**, and the **fix**.

Start with [Find what failed](#find-what-failed): it shows how to read the end of a failed run and which stage stopped. Then look up the message below.

Terms used on this page:

- **Stage.** One step of the pipeline: `ingest`, `ficture-hex`, `ficture-cells`, `cartload`, `images`, `anno` and `upload`. See [How the Pipeline Works](../vignettes/concepts.md).
- **Done flag.** An empty file that a stage writes in `<out-dir>/mk/` when it finishes, for example `mk/sge.<id>.done`. A missing flag means the stage has not finished.
- **Makefile.** The plan of commands that `run_together` writes and then runs with `make`. The main one is `<out-dir>/run_together.mk`. Most stages write a Makefile of their own as well.

In the examples, `OUT` stands for your `--out-dir`, `<id>` for the sample id, and `OUT/cartl/<catalog id>/` for the packaged directory of a sample.

---

## Find what failed { #find-what-failed }

### Keep a copy of the output

`run_together` prints everything to the terminal and writes no separate log file. To keep a copy, send the output to a file as well:

```bash
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT 2>&1 | tee run_together.log
```

- `2>&1` sends the error messages to the same place as the normal output.
- `| tee run_together.log` shows the output on screen and also writes it to `run_together.log`.

With Docker, put the same `2>&1 | tee run_together.log` after the whole `docker run ...` command.

### Read the end of a failed run

A failed run ends like the example below. It is real output from a run on a comma-separated table that was read as tab-separated, shortened where marked `...` and with the output directory shown as `OUT`:

```text
cartloader sge_format_generic --input 'raw.csv.gz' --out-dir 'OUT/tsv/rep1' ... --csv-colname-x x --csv-colname-y y ...
Traceback (most recent call last):
  ...
AssertionError: Missing input column(s) (x) in the header of the input file: ['x,y,geneName,count'].
make[1]: *** [OUT/tsv/rep1/sge_convert.done] Error 1
ERROR: 'make -f OUT/tsv/rep1/sge_convert.mk  -j 1' failed (exit status 2). The failing command and its own error message are printed above this line (make reports it as 'make: *** [<target>] Error N').
If that recipe ended with 'Error 137' or 'Killed', it ran out of memory (or hit a job limit). After fixing the cause, rerun the same command to resume from the failed step.
make: *** [OUT/mk/sge.rep1.done] Error 1
ERROR: 'make -f OUT/run_together.mk  -j 1' failed (exit status 2). The failing command and its own error message are printed above this line (make reports it as 'make: *** [<target>] Error N').
If that recipe ended with 'Error 137' or 'Killed', it ran out of memory (or hit a job limit). After fixing the cause, rerun the same command to resume from the failed step.
```

Read it from the bottom up:

| Line | What it tells you |
|---|---|
| `make: *** [OUT/mk/sge.rep1.done] Error 1` | The **stage** that failed, named by the done flag it did not write. Here `sge.rep1.done` is the ingest of sample `rep1`. |
| `ERROR: 'make -f OUT/tsv/rep1/sge_convert.mk  -j 1' failed ...` | The stage's own **Makefile**. Open it to see every command of that stage. Each Makefile that fails prints its own `ERROR:` line, so a stage that runs a Makefile of its own adds a second pair of lines. |
| `make[1]: *** [...] Error 1` | The **step** inside the stage that failed. |
| The lines above, such as `AssertionError: ...` or a line starting with `ERROR:` | The **actual error**. Look this message up on this page. The command that printed it is shown just above it. |

!!! note "The out-of-memory line is a hint, not a diagnosis"
    `If that recipe ended with 'Error 137' or 'Killed', it ran out of memory ...` is printed after every ordinary failure. It applies only when the failing step itself ended with `Error 137` or `Killed`; in the example above the cause is a wrong delimiter. When `make` itself was stopped by a signal, the second line reads `make itself was killed by a signal (e.g. out of memory or a job scheduler limit).` instead. See [Out of memory](#out-of-memory) for the signs of a real memory problem.

When several jobs run at once (`-j` above 1), the output of other jobs can appear between the error and the last lines. Search the log for `Error`, `ERROR:` and `Traceback` to find the first failure:

```bash
grep -n -E "ERROR:|Error|Traceback|Killed" run_together.log | head
```

### See which stages finished

```bash
ls OUT/mk/
```

The done flag of each stage is listed in the [stage table](../vignettes/concepts.md#at-a-glance): `sge.<id>.done` (ingest), `ficture.done` (`ficture-hex`), `cells.done` (`ficture-cells`), `cartload.<id>.done` or `cartload.done` (packaging), `images.<id>.done`, and, when you asked for them, the `anno` and `upload` flags.

The first stage without a flag is the one that failed or did not start.

### The Makefile of each stage

Each stage command writes its own Makefile and runs it. These are the files to open when you want to see the exact commands of a stage:

| Stage | Makefile |
|---|---|
| `ingest` | `OUT/tsv/<id>/sge_convert.mk` (Xenium, Visium HD, MERSCOPE, generic and other platforms whose ingest runs `sge_convert`) |
| `ficture-hex` | `OUT/fic/run_ficture2_multi.mk` |
| `ficture-cells` | `OUT/fic/run_ficture2_multi_cells.<analysis>.mk`, one per cell analysis (for example `...cartloader.mk`, `...xeniumranger.mk`) |
| `cartload` | `OUT/cartl/<catalog id>/run_cartload2.mk`, with `genes.mk` and `sge-mono.mk` next to it; on a joint run also `OUT/cartl/run_cartload2_multi.mk` |
| `images`, `anno`, `upload` | no Makefile of their own; their commands are in `OUT/run_together.mk` |

Inside a stage, finished steps also leave their own flags (for example `OUT/tsv/<id>/sge_convert.done`), so a rerun of a failed stage skips the steps that already finished.

### Check before you run

`--dry-run` writes the Makefiles and prints the planned commands without running them. All the checks in [Errors before anything runs](#errors-before-anything-runs) happen during planning, so a dry run catches them in seconds:

```bash
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT --dry-run
```

### Rerun after fixing the problem

Fix the cause, then run **the same command again**. Stages that finished are skipped and the run continues from the stage that failed. See [How do I resume a run?](./restart_or_resume.md).

If your fix changes a setting of a stage that **already finished**, the rerun will not repeat that stage, because done flags do not record settings. Then:

- Delete the done flag of the earliest stage the change affects, and only that one. The later stages rerun by themselves.
- If the change alters files that already exist (for example the scale or a filter at ingest), use `--restart` or a new `--out-dir` instead: inside a stage, steps whose outputs already exist are kept.

See [How a finished run reacts to a change](../vignettes/customize.md#finished-run).

---

## Errors before anything runs { #errors-before-anything-runs }

These messages start with `ERROR:` and appear before any command runs. Nothing is written except, at most, a few empty folders in the output directory.

### "sample(s) have no transcript source" { #no-transcript-source }

**Symptom.**

```text
ERROR: 1 sample(s) have no transcript source:
  rep1: none of transcripts.csv.gz, transcripts.parquet, transcripts/transcripts.parquet found in /data/xenium_outs
Each sample needs one of:
  - a 'transcript' column (alias 'tsv'; --in-transcript for one sample): an already-converted TSV (X, Y, gene, count[, cell_id]) that skips ingest
  - a 'raw_transcript' column (--raw-transcript): a raw transcript CSV to ingest
  - the platform's raw input via 'in_dir' (--in-dir)
```

The second line says what was looked for and where. Other forms of that line:

| Second line | Meaning |
|---|---|
| `none of transcripts.csv.gz, ... found in <dir>` | `--in-dir` exists, but the transcript file the platform expects is not directly inside it. |
| `missing under <dir>: binned_outputs/square_002um/...` | (Visium HD) the Space Ranger files are missing, usually because `binned_outputs` is still packed. |
| `in_dir is not a directory: <dir>` | The path does not exist. With Docker, this usually means a path on your computer was given instead of the path inside the container. |
| `raw_transcript file not found: <file>` | The file given with `--raw-transcript` does not exist. |
| `no 'mex' input: give it as a 'mex' (or 'mex_dir') column of a --samples sheet; this platform does not look for it inside in_dir` | (Illumina StrataMap) the MEX folder must be named in a sample sheet; `--in-dir` is not searched. See [Illumina StrataMap](../reference/platforms/illumina.md#expected-input). |

**Causes and fixes.**

- **`--in-dir` points at the wrong level.** Point it at the folder that holds the files themselves: for Xenium the folder with `transcripts.csv.gz` or `transcripts.parquet`; for Visium HD the Space Ranger `outs/` folder, which holds `binned_outputs/`. The **Expected Input** section of your [platform page](../reference/supported_platforms.md) lists the expected files and what to do when yours are named or laid out differently.
- **Archives not unpacked.** `run_together` does not extract archives. See [Archives not unpacked](#archives-not-unpacked).
- **Docker path.** Inside Docker, every path must be the **container** path, the right-hand side of `-v`. With `-v /home/me/data:/data`, write `--in-dir /data/xenium_outs`, not `--in-dir /home/me/data/xenium_outs`.
- **Your file has a different name.** Give the file directly with `--raw-transcript <file>` instead of `--in-dir`.
- **A misspelled sample-sheet column.** Columns that `run_together` does not know are ignored, and the message then adds `The unrecognized sample-sheet column(s) reported above (...) are ignored, and are the likely cause.` A warning printed earlier suggests the right name, for example `'transcripts' (did you mean 'transcript'?)`. Fix the header of your sample sheet. The recognised columns are listed in [run_together inputs](../reference/run_together_inputs.md).

### Archives not unpacked { #archives-not-unpacked }

`run_together` reads unpacked folders only. It never extracts `.tar.gz` or `.zip` files. Unpack them in place first, for example:

```bash
cd /data/xenium_outs
tar -xzf analysis.tar.gz              # Xenium: creates analysis/ (cell clusters)
```

```bash
cd /data/visiumhd/outs
tar -xzf *_binned_outputs.tar.gz      # Visium HD: creates binned_outputs/
tar -xzf *_segmented_outputs.tar.gz   # Visium HD: creates segmented_outputs/ (cells), if you have it
```

Archive names differ between software versions. List them with `ls *.tar.gz` and check what each one creates with `tar -tzf <file> | head`.

What happens when an archive stays packed:

| Platform and archive | Effect |
|---|---|
| Visium HD `binned_outputs` | The run stops with `missing under <dir>: binned_outputs/square_002um/...` (see above). |
| Visium HD `segmented_outputs` | The run continues without the Space Ranger cell layer, with a `NOTE: no segmented_outputs under in_dir, ...` message. |
| Visium HD `binned_outputs` unpacked, but without `square_008um` or `square_016um` | The run continues without that square-bin layer, with a `NOTE: no binned_outputs/square_008um under in_dir, ...` message. When the folder is there but lacks some of its files, the message is `NOTE: binned_outputs/square_008um is incomplete (missing ...), so the 8 um square-bin layer (spaceranger-sq008) is not imported for sample(s) <id>.` |
| Xenium `analysis.tar.gz` | The run continues without the `xeniumranger` cell layer. On a single sample a `NOTE: the platform's cell analysis 'xeniumranger' is not run: sample(s) <id> do not supply the per-cell input it needs: ...` is printed, ending with `Its in_dir has analysis.tar.gz but no analysis/ folder: extract it there (tar -xzf analysis.tar.gz) to include the Xenium Ranger clusters.` when the archive is there. On a joint run a `NOTE: ... skipping the per-sample import 'xeniumranger' ...; missing input role(s): clusters.` is printed. See [A cell layer is missing](#cell-layer-missing). |

### "unrecognized key(s) in --config" { #unknown-config-key }

**Symptom.**

```text
ERROR: unrecognized top-level key(s) in --config: csv_colnames. Recognized keys: ... (Per-file column overrides like 'csv_colnames' go under 'ingest'.) Pass --allow-unknown-config-keys to ignore unknown keys instead of failing.
```

or `ERROR: unrecognized key(s) in --config 'ingest': ...`, or the same for a sample entry.

**Cause.** A key in your `--config` file is misspelled or sits in the wrong block. `run_together` stops rather than silently ignore it.

**Fix.** Correct the key or move it to the right block (the message lists the recognised keys). The keys are described in [run_together inputs](../reference/run_together_inputs.md). `--allow-unknown-config-keys` turns the error off, but then the misplaced key has no effect.

### "--units-per-um is not supported on platform ..." { #option-not-supported }

**Symptom.**

```text
ERROR: --units-per-um is not supported on platform 'cosmx_smi': its ingest ('reformat_cosmx') writes the transcript TSV without going through sge_convert. Drop the flag, or rescale the transcript yourself and supply it with --in-transcript.
```

Similar messages exist for `--jitter-xy` and for `--colname-transcript-*` on `cosmx_smi` and `10x_atera`, and for `--raw-transcript` on `stereoseq`.

**Cause.** Those platforms have their own ingest, which does not take that option.

**Fix.** Drop the option. For units, see [How do I define scaling?](./define_units_per_um.md).

### "no file matching ... for --meta" (CosMx) { #cosmx-file-pattern }

**Symptom.**

```text
ERROR: cosmx_smi ingest: no file matching '*metadata*.csv.gz' for --meta in /data/cosmx.
       Files present: run_tx_file.csv.gz
       Override the glob via the config 'ingest.inputs' block (e.g. {"ingest": {"inputs": {"--meta": "*your_suffix.csv.gz"}}}).
```

A related message, `pattern '...' matched multiple files`, means more than one file fits.

**Cause.** The CosMx ingest looks for three files in `--in-dir` by name pattern: `*tx_file.csv.gz` (transcripts), `*metadata*.csv.gz` (cell metadata) and `*polygons.csv.gz` (cell outlines). One is missing, named differently, or present twice.

**Fix.** Put exactly one file of each kind in the folder, or change the pattern in a config file as the message shows:

```json
{ "ingest": { "inputs": { "--meta": "*my_metadata_file.csv.gz" } } }
```

### "no built-in profile for platform ..." { #unknown-platform }

**Symptom.**

```text
ERROR: no built-in profile for platform 'xenium'. Available: 10x_atera, 10x_visium_hd, 10x_xenium, cosmx_smi, generic, illumina, merfish, seqscope, stereoseq. Use one of these with --platform; to change its settings, add --platform-json <file> or --config <file>.
```

**Fix.** Use one of the listed names with `--platform`. For a platform that is not listed, start from `generic` ([My platform is not supported](./unsupported_platform.md)).

### "ingest.sge_platform '...' is not a sge_convert platform" { #unknown-sge-platform }

**Symptom.**

```text
ERROR: ingest.sge_platform '10x_xenum' is not a sge_convert platform; choose one of: 10x_visium_hd, seqscope, illumina, 10x_xenium, bgi_stereoseq, cosmx_smi, vizgen_merscope, pixel_seq, nova_st, generic.
```

**Cause.** The ingest preset named with `ingest.sge_platform` in your `--config` or `--platform-json` is misspelled.

**Fix.** Use one of the listed names. The presets are described in [How Each Platform Is Configured](../reference/platform_profiles.md#ingest-presets-of-sge_convert).

### "... -feature-list and ... -feature-regex cannot be combined" { #feature-filter-combination }

**Symptom.**

```text
ERROR: --ingest-exclude-feature-list and --ingest-exclude-feature-regex cannot be combined on platform '10x_visium_hd' (spatula convert-sge takes one exclude filter). Use one, or merge them into one list with 'cartloader feature_select'.
```

**Cause.** On the platforms whose ingest reads a MEX folder (`10x_visium_hd`, `illumina`, and Seq-Scope MEX input) ingest takes one include filter and one exclude filter. A list alone is fine: it replaces the default exclude regex, with `NOTE: the default ingest exclude regex is not applied on <platform>: ...`.

**Fix.** Give either the list or the regex, or merge them into one list with [`cartloader feature_select`](../reference/feature_customization.md).

### "H&E image not found" { #hne-not-found }

**Symptom.** `ERROR: sample rep1: H&E image not found: /data/rep1_tissue_image.btf (the sample's 'hne' column/key).`

**Cause.** The `hne` path in the sample sheet or config does not exist. This is checked only when the `images` stage is part of the run. With Docker, it is often a path on your computer instead of the path inside the container.

**Fix.** Correct the path; give it as an absolute path.

### "--only: unknown stage(s)" { #unknown-stage }

**Symptom.** `ERROR: --only: unknown stage(s) fictur. Stages: ingest, ficture-hex, ficture-cells, cartload, images, anno, upload.`

**Fix.** Use one of the listed stage names with `--only` or `--skip`. The older names `ficture` and `cells` are still accepted for `ficture-hex` and `ficture-cells`.

### "--anno requires --tissue and --organism" { #anno-needs-tissue }

**Symptom.** `ERROR: --anno requires --tissue and --organism (no defaults).` (or `ERROR: --anno-deep requires --organism (no default).`)

**Fix.** Add `--tissue "<tissue>"` and `--organism <organism>`. See [AI annotation](../vignettes/publish.md#ai-annotation-optional).

### Warnings while planning { #planning-warnings }

These lines start with `WARNING:` or `NOTE:` and do not stop the run. The ones most often worth acting on:

| Message | What to do |
|---|---|
| `WARNING: jq is not on PATH; the H&E step reads its pixel size with jq and will fail. Install jq (apt-get install jq / brew install jq).` | Install `jq` before running; otherwise the H&E step of the `images` stage fails after everything else has finished. |
| `WARNING: the 10x_atera ingest needs zarr>=3 (Python >= 3.11), which is not installed here; install it with pip install 'cartloader[atera]' before running.` | Install the `atera` extra ([Installation](../installation.md)). |
| `WARNING: --config ingest.extra_flags replaces the platform profile's list, so these profile flags are no longer passed: ...` | Add the named flags to your list if you still want them. |
| `NOTE: the platform's cell analysis '<id>' is not run: ...` | A cell layer of the profile is left out because an input is missing; see [A cell layer is missing](#cell-layer-missing). |
| `WARNING: 'make -n' reported an error (see above); the Makefile may not run as planned.` | Printed by `--dry-run` when `make` cannot resolve the plan, for example because an input file is missing. Read the `make` message above it. |

---

## Errors during the run { #errors-during-the-run }

### "Missing input column(s) ... in the header of the input file" { #missing-input-column }

The ingest stage could not find a column it was told to read. Look at the list at the end of the message: it is the header as ingest read it.

**Case 1: the header is one long item.**

```text
AssertionError: Missing input column(s) (x) in the header of the input file: ['x,y,geneName,count'].
```

**Cause.** The file is comma-separated but was read as tab-separated, so the whole header became one column. Tab is the default delimiter for `--platform generic`.

**Fix.** Name the delimiter in a config file and add `--config <file>` to the command:

```json
{ "ingest": { "extra_flags": ["--csv-delim ,"] } }
```

**Case 2: the header is split correctly, but a name differs.**

```text
AssertionError: Missing input column(s) (gene) in the header of the input file: ['x', 'y', 'geneName', 'count'].
```

**Cause.** The run was told the gene column is `gene`, but the file calls it `geneName`.

**Fix.** Name the columns as they are in your file:

```bash
cartloader run_together --platform generic \
    --raw-transcript /data/my_table.csv.gz \
    --colname-transcript-x x --colname-transcript-y y \
    --colname-transcript-feature geneName --colname-transcript-count count \
    --config delim.json --out-dir OUT
```

| Option | Names the column for |
|---|---|
| `--colname-transcript-x`, `--colname-transcript-y` | X and Y coordinates |
| `--colname-transcript-feature` | gene name |
| `--colname-transcript-count` | count; leave it out when each row is one molecule |
| `--config delim.json` | the config file above, here holding `--csv-delim ,` |

More parsing options are listed in [My platform is not supported](./unsupported_platform.md).

**Case 3: older Xenium output without `nucleus_distance`.**

```text
AssertionError: Missing input column(s) (nucleus_distance) in the header of the input file: [...]
```

**Cause.** The `10x_xenium` profile carries four extra transcript columns through ingest: `cell_id`, `z_location`, `overlaps_nucleus` and `nucleus_distance`. Older versions of the Xenium software do not write `nucleus_distance`.

**Fix.** List only the columns your file has, in a config file:

```json
{ "ingest": { "csv_colnames_others": ["cell_id", "z_location", "overlaps_nucleus"] } }
```

`ingest.csv_colnames_others` replaces the profile's list. Add `--config <file>` to the command and run it again: ingest did not finish, so it runs again with the new list.

### "Missing expected columns: {'transcript_counts'}" (Xenium joint run) { #xenium-transcript-counts }

**Symptom.** On a joint run of several Xenium samples, the `images` stage stops (flag `images.<id>.done` missing) with:

```text
ValueError: Missing expected columns: {'transcript_counts'}
```

**Cause.** On a joint run the Xenium Ranger cell layer (`xeniumranger`) is imported per sample, from `cells.csv.gz`, which must have the columns `cell_id`, `x_centroid`, `y_centroid` and `transcript_counts`. A cells file without one of them, for example one rewritten by other software, stops this import. A single-sample run builds this layer differently and does not read `transcript_counts`.

**Fix.** The column names of this import are not settable from `run_together`. To finish the run without the `xeniumranger` layer, keep only the `cartloader` cell analysis in a config file:

```json
{ "cell_analyses": { "replace": [ { "id": "cartloader", "uses": ["boundaries", "xy"] } ] } }
```

Add `--config <file>` and run the same command again.

### Out of memory { #out-of-memory }

**Symptom.** A step stops, often during the pixel decode (`ficture-hex`), the cell analyses (`ficture-cells`), packaging (`cartload`) or image conversion (`images`). Typical signs are a line with `Killed` or `Error 137` just above the `make: *** [...]` line of the failing step, `make itself was killed by a signal (e.g. out of memory or a job scheduler limit).` at the end, the machine becoming very slow before the failure, or, in Docker, the container stopping. The closing `If that recipe ended with 'Error 137' or 'Killed', ...` line is printed after every failure, so on its own it is not a sign (see [Read the end of a failed run](#find-what-failed)).

**Cause.** Several memory-hungry jobs ran at the same time, or one job needed more memory than the machine (or Docker) allows.

**Fix**, in this order:

1. **Lower `-j`.** `-j` (`--n-jobs`) is the number of jobs that run at the same time. Each job needs its own memory, so `-j 1` uses the least. `--threads` adds speed within a job at a much smaller memory cost.
2. **Set `--max-ram-gb`.** It gives each memory-hungry job a memory target in GB. Without it, each pixel decode job aims at 64 GB. It applies to each job, so keep `-j` × `--max-ram-gb` below the memory you have, with room to spare. Which jobs use it is listed in the [`run_together` reference](../reference/run_together.md#memory-target-max-ram-gb). For example, on a 32 GB machine:

    ```bash
    cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT -j 1 --threads 8 --max-ram-gb 24
    ```

3. **With Docker Desktop (macOS, Windows),** give Docker more memory. Docker Desktop lets containers use only the memory set under Settings > Resources, which is often much less than the computer has. A step that goes over it is stopped.
4. Then run the same command again. Finished stages are skipped.

No measured memory figure for a full dataset is available ([Known Gaps](./known_gaps.md#runtime-memory-and-disk)).

### Disk full { #disk-full }

**Symptom.** `No space left on device`, or a step fails while writing a file.

**Cause.** The output directory holds the intermediate files of every stage as well as the final result. The temporary files of the FICTURE and packaging stages are also written inside it, in `OUT/fic/tmp/` and `OUT/cartl/<catalog id>/tmp/`.

**Fix.**

- Put `--out-dir` on a disk with plenty of free space. The location of the temporary folders is not settable from `run_together`; they always follow `--out-dir`.
- The R scripts of the cell analyses use the system temporary folder. If that disk is small, point the `TMPDIR` environment variable at a larger disk before running, for example `export TMPDIR=/big/disk/tmp`.
- With Docker Desktop, Docker's own disk space is limited too (Settings > Resources).
- Free space, then run the same command again.

Which files you can delete once a run has finished is described in [Understanding Your Results](../vignettes/results.md).

The only disk figure on this site is the quick start's: about 8 GB of outputs for the kidney example (see [Run with Docker](../vignettes/quickstart/run_in_docker.md) and [Known Gaps](./known_gaps.md#runtime-memory-and-disk)).

### A corrupt or unreadable image { #corrupt-image }

**Symptom.** The `images` stage fails while reading an OME-TIFF (for example a Xenium `morphology_focus` file).

**Fix.** Add `--skip-image-errors` and run the same command again. An image that cannot be read is then skipped with a warning and left out of the catalog, and the rest of the run finishes. To add the image later, replace the file with a good copy, delete `OUT/mk/images.<id>.done`, and run the same command again. The `anno` and `upload` stages, if you used them, rerun on their own.

### Errors after updating CartLoader { #after-update }

**Symptom.** After updating, a step fails with a missing-package error (for example `requires the 'imagecodecs' package`), an "unknown option" or "unrecognized arguments" error, a usage message, or `Cannot find executable '...'`.

**Cause.** The pipeline expects the Python packages and tool versions of the repository you have. After `git pull`, the installed packages or the compiled tools under `submodules/` are out of date.

**Fix (local installation).** Reinstall the Python dependencies and rebuild the tools, from the repository folder:

```bash
uv pip install -e ".[ai]"                 # or: python -m pip install -e ".[ai]"
git submodule update --init --recursive
cd submodules && bash build.sh
```

**Fix (Docker).** Pull the image again, so that all tools match: `docker pull hyunminkang/cartloader:latest`. For results you can reproduce, use a dated tag instead (see [Run with Docker](../vignettes/quickstart/run_in_docker.md)).

### "Unknown command" { #unknown-command }

**Symptom.**

```text
Unknown command: foo
Available commands:
	anno_cartload_folder
	...
```

`cartloader` then stops with exit status 2.

**Cause.** The command name is misspelled, or it comes from an older version of CartLoader and no longer exists.

**Fix.** Use a name from the list. To run the pipeline, use `cartloader run_together`. Dashes and underscores are interchangeable in command names (`run-together` works too).

---

## The run finished, but something looks wrong { #looks-wrong }

### A cell layer is missing { #cell-layer-missing }

- **Xenium: no `xeniumranger` layer.** That layer needs `analysis/clustering/gene_expression_graphclust/clusters.csv`, which is inside `analysis.tar.gz`. Unpack it ([Archives not unpacked](#archives-not-unpacked)). Near the start of the output, `NOTE: the platform's cell analysis 'xeniumranger' is not run: ...` tells you the layer was skipped. Because the cell-analysis stage has already finished, delete `OUT/mk/cells.done` before you rerun; the later stages then rerun on their own (see [How a finished run reacts to a change](../vignettes/customize.md#finished-run)).
- **Visium HD: no `spaceranger` cells or square-bin layers.** Look for the `NOTE: no segmented_outputs under in_dir`, `NOTE: no binned_outputs/square_008um under in_dir` or `NOTE: binned_outputs/square_008um is incomplete (missing ...)` messages near the start of the output, and unpack or add the missing folder or files. These layers are made in the `images` stage, so delete `OUT/mk/images.<id>.done` before you rerun; later stages rerun on their own.
- **A `WARNING: no cell-level analysis is planned ...` message.** A cell analysis needs inputs your sample does not have. The message names the sample and what is missing.
- **`--no-ficture`** runs no factor analysis, and so no cell analyses either.

### A setting had no effect { #setting-no-effect }

- **You changed a setting and reran a finished run.** Done flags do not record settings, so finished stages are not repeated. See [How a finished run reacts to a change](../vignettes/customize.md#finished-run).
- **`-j` or `--threads` seems ignored.** If your config file has a `resources` block with `n_jobs` or `threads`, it wins, and a warning says so: `WARNING: -j/--n-jobs 4 does not reach the pipeline's commands: 'resources.n_jobs' (1) of --config / the platform profile takes precedence there.` Remove the key from the config to use the flag.
- **A `WARNING: nothing on platform '...' reads the '...' input` message.** You gave an input that this platform does not use, often because `--platform` is wrong.
- **A flag of the profile disappeared after you set `ingest.extra_flags`.** A list in `--config` replaces the profile's list, and the dropped flags are named: `WARNING: --config ingest.extra_flags replaces the platform profile's list, so these profile flags are no longer passed: <flags>. Repeat any you still want in your list.` Add them to your list.

### The tissue is the wrong size or in the wrong place { #wrong-scale }

If the tissue looks too small or too large by a constant factor, the coordinate unit is wrong. See [How do I define scaling?](./define_units_per_um.md). For a background image that does not line up with the molecules, see [Background Images](../vignettes/images.md) and [How do I check background image orientation?](./background_image_orientation.md).

### Upload or publishing problems { #upload }

See [Why did my AWS upload fail?](./aws_upload_failures.md) and [Share and Publish](../vignettes/publish.md).

---

## Docker-specific problems { #docker }

- **Paths.** Every path in the command must be the path **inside** the container (the right-hand side of `-v`). A path on your computer gives `in_dir is not a directory` or `file not found`.
- **Files owned by root (Linux).** The container runs as root, so on Linux the files it writes belong to root. Change the owner afterwards: `sudo chown -R $(id -u):$(id -g) OUT`.
- **Memory.** See step 3 of [Out of memory](#out-of-memory).
- **Credentials for upload.** Mount them read-only, for example `-v ${HOME}/.aws:/root/.aws:ro`. See [Why did my AWS upload fail?](./aws_upload_failures.md).

---

## Still stuck? { #still-stuck }

{% include-markdown "../../includes/contact-us.md" %}

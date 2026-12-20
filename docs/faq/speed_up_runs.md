# How can I speed up runs safely?

`run_together` has two controls for speed and one for memory:

| Option | What it sets | Default |
|---|---|---|
| `-j` / `--n-jobs` | how many jobs run at the same time (pipeline-level parallelism: samples, stages, gene bins) | `1` |
| `--threads` | how many threads each job uses (tool-level parallelism) | `4` |
| `--max-ram-gb` | a memory target in GB for each memory-hungry job (see below) | see below |

The first two multiply: `-j 4 --threads 4` can keep about 16 cores busy.

## Memory: `--max-ram-gb`

`--max-ram-gb` is a best-effort target in decimal GB, not a hard limit. It applies to each job separately, so with `-j N` up to N such jobs may run at once. Keep `-j` × `--max-ram-gb` below the memory of the machine, with room to spare.

Without it, each pixel decode job aims at 64 GB, which is more than many laptops have; packaging and image conversion have no target at all. On a smaller machine, set `--max-ram-gb` below its memory. The jobs it reaches, and what each does without it, are listed in the [`run_together` reference](../reference/run_together.md#memory-target-max-ram-gb).

The same value can be set in a config file as `{"resources": {"max_ram_gb": 24}}`. The command-line flag wins over the config.

## Tuning guide

- Start with `-j` × `--threads` close to the number of CPU cores.
- Increase gradually while watching memory and disk activity (for example with `top` or `htop`).
- If the machine becomes unstable (heavy swapping, stalled disk), or a step is killed, reduce `-j` first. See [Out of memory](./troubleshooting.md#out-of-memory) on the Troubleshooting page.
- Use higher `--threads` when the work is dominated by a few compute-heavy steps (FICTURE training and decoding), and higher `-j` when there are many small steps (packaging many gene bins, many samples).

## Rules of thumb

- On a multi-sample run, `-j` runs samples and stages in parallel; per-sample packaging in a joint run also uses `-j`.
- Fewer gene bins (`--bin-count`) make packaging faster, at the cost of coarser grouping in the molecule (point) layers. Every profile packages 500 bins by default.
- Each extra model (every combination of `--width` and `--n-factor`) is trained, decoded and packaged separately, so fewer models make a run faster. See [How the Pipeline Works](../vignettes/concepts.md).
- Shared servers and HPC login nodes: be conservative and follow local policy. This site has no guide for job schedulers or cloud machines ([Known Gaps](./known_gaps.md#runtime-memory-and-disk)).
- In a joint run, packaging runs up to `-j` samples at a time and each sample runs up to `-j` jobs of its own, so the packaging stage can start more jobs than `-j` (see [`run_cartload2_multi`](../reference/run_cartload2_multi.md)).
- With Docker Desktop (macOS, Windows), the container can use only the CPUs and memory set under Settings > Resources. Set `-j`, `--threads` and `--max-ram-gb` within those limits, not the computer's.

The only measured runtime on this site is the Docker quick start's kidney example; see [Known Gaps](./known_gaps.md#runtime-memory-and-disk).

## If a setting seems to be ignored

If your `--config` file (or a custom platform profile) has a `resources` block with `n_jobs` or `threads`, that value wins over `-j` and `--threads`, and `run_together` prints a warning such as:

```text
WARNING: -j/--n-jobs 4 does not reach the pipeline's commands: 'resources.n_jobs' (1) of --config / the platform profile takes precedence there. Remove it from the config to use the flag.
```

Remove the key from the config to use the command-line flag. `--max-ram-gb` is the exception: the flag wins over `resources.max_ram_gb`.

## Examples

```bash
# A workstation with 16 cores and plenty of memory
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT -j 4 --threads 4

# A laptop with 8 cores and 32 GB of memory: one job at a time, a lower memory target
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT -j 1 --threads 8 --max-ram-gb 24
```

| Option | Meaning here |
|---|---|
| `--platform 10x_xenium` | use the Xenium profile |
| `--in-dir IN` | the Xenium output folder |
| `--out-dir OUT` | where all results go |
| `-j 4 --threads 4` | four jobs at once, four threads each |
| `-j 1 --threads 8 --max-ram-gb 24` | one job at a time with eight threads, each memory-hungry job aiming at 24 GB |

See also:

- [Troubleshooting](./troubleshooting.md)
- [`run_together` reference](../reference/run_together.md)
- [Asset Packaging reference](../reference/run_cartload2.md)

!!! info "Related guides"
    - Rerunning only part of a run: [Customizing a Run](../vignettes/customize.md).

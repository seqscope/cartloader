# How do I resume a run, or rerun everything from scratch?

`run_together` plans its work as one Makefile (`run_together.mk` in `--out-dir`, or in `--out-root`), so:

- **Resume:** rerun the same command. Steps whose outputs already exist are skipped, so an interrupted or failed run continues from where it stopped.
- **Rerun everything:** add `--restart`, which rebuilds every step (`make -B`). The rebuild reaches inside each stage command too, so nothing already made is reused. Without `--only`, that means the whole pipeline from ingest.
- **Rerun some stages:** combine `--restart` with `--only`. Only the stages named are rebuilt.
- **Preview:** add `--dry-run` to write the Makefile and print the planned commands without executing them.

## Examples

```bash
# Resume after an interruption: the same command again
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT --id my_sample

# Run or skip particular stages (stages outside the selection are taken as done)
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT --id my_sample --only ingest,ficture-hex
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT --id my_sample --skip images

# Rebuild the package only, then rerun normally to redo the steps after it (images, annotation, upload)
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT --id my_sample --restart --only cartload
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT --id my_sample

# Rebuild everything
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT --id my_sample --restart
```

## After changing a setting

Completed stages are tracked by done flags in `OUT/mk/` (the [stage table](../vignettes/concepts.md#at-a-glance) lists the flag of each stage). The flags do not record settings. Changing a setting such as `--n-factor` or `--width` and rerunning the same command on a finished run therefore does nothing: `--dry-run` reports `Nothing to be done`.

To apply a change, remove the done flag of the **earliest** stage it affects, and only that one, and rerun. The later stages then rerun by themselves, because each one waits for the stage before it. For example, to add a 96-factor model to a run made with the defaults:

```bash
rm OUT/mk/ficture.done
cartloader run_together --platform 10x_xenium --in-dir IN --out-dir OUT --n-factor 12,24,48,96
```

Ingest is not repeated, and only the new model is trained: inside a stage, steps whose outputs already exist and whose inputs have not changed are kept. That has one consequence to know about: the cell analyses keep the results they already have, even if the largest model changed. [Customizing a Run](../vignettes/customize.md#add-a-model) explains how to move them to the new model, and gives recipes for other changes (widths, gene lists, reference models, Leiden resolution, packaging limits).

Some changes are better made in a new `--out-dir`: a new feature filter or gene list (every model changes but keeps its name), and a width above about 43 µm, that is 44 or more (the automatic tile size then rises above its default of 500 µm, so the data is re-tiled).

See also:

- [Customizing a Run](../vignettes/customize.md)
- [How do I customize one stage of the pipeline?](./choose_interface.md)
- [`run_together` reference](../reference/run_together.md): stages, selection and resume
- [Troubleshooting](./troubleshooting.md)

!!! info "Related guides"
    - What the stages are: [How the Pipeline Works](../vignettes/concepts.md).

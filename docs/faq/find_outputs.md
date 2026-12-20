# Where are outputs written, and which files should I keep?

Everything goes under `--out-dir`: `tsv/` (the converted molecules), `fic/` (the factor models and cell analyses), `mk/` (the done flags) and `cartl/<catalog id>/` (the packaged directory, the part you share). The catalog id is `<out-dir name>-<id>`, or just `<id>` when the two names are the same.

[Understanding Your Results](../vignettes/results.md) is the full answer. The short version:

| Question | Answer | Details |
|---|---|---|
| Where is everything? | The layout of `--out-dir`, for one sample, a joint run and `--out-root` | [Where everything is](../vignettes/results.md#where-everything-is) |
| Which file do I open first? | `tsv/<id>/xy.png`, then `fic/<model>.factor.info.html`, then `fic/samples/<id>/<id>.<model>_pixel.png` | [What to open first](../vignettes/results.md#what-to-open-first) |
| Which files record what was done? | `run_together.resolved.json` (every setting), `fic/ficture.multi.params.json` (models and decodes), `cartl/<catalog id>/catalog.yaml` (layers) | [The directories, file by file](../vignettes/results.md#the-directories-file-by-file) |
| What must I keep? | `cartl/` and `run_together.resolved.json` | [What to keep and what you can delete](../vignettes/results.md#what-to-keep-and-what-you-can-delete) |
| What can I delete? | `fic/tmp/`, `cartl/<catalog id>/tmp/`; `tsv/` and `fic/` only when you will not change the analysis again | same section |

Never delete a file that `catalog.yaml` names.

!!! info "Related guides"
    - What each stage writes and why: [How the Pipeline Works](../vignettes/concepts.md).
    - A done flag is missing: [Troubleshooting](./troubleshooting.md).

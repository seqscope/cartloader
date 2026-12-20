!!! success "Check your run"
    1. **It finished.** The command returned to the prompt without printing `ERROR: 'make -f ...' failed (exit status N)`, and `echo $?` right after it prints `0`.
    2. **Every stage is done.** `ls <out-dir>/mk/` lists `cartload.<id>.done` (one sample) or `cartload.done` (a joint run of several samples), plus a done flag for each earlier stage.
    3. **The result is there.** `<out-dir>/cartl/<catalog id>/catalog.yaml` exists. `<catalog id>` is `<out-dir name>-<id>`, or just `<id>` when the two names are the same. `cartl/` is the directory you share or upload.
    4. **It looks right.** Open `tsv/<id>/xy.png` (Xenium, Visium HD, Seq-Scope and Illumina runs draw it) to see your tissue, `fic/<model>.factor.info.html` in a web browser to see the factors and their top genes, and `fic/samples/<id>/<id>.<model>_pixel.png` to see the factors on the tissue. `<model>` is a name like `t12_f24`: hexagon width 12 µm, 24 factors.
    5. **What every file is:** see [Understanding Your Results](../docs/vignettes/results.md).

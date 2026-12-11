The starter data is one table, `input.tsv.gz`, with the columns of a CosMx SMI transcript file (the `*_tx_file.csv.gz` of an AtoMx flat-file export). It is comma-separated despite its name, with one row per molecule:

```text
"fov","cell_ID","x_global_px","y_global_px","x_local_px","y_local_px","z","target","CellComp"
64,0,-473043,7954.533,4015.3,4246.2,1,"Gfap","None"
64,0,-473022.9,7902.723,4035.48,4194.39,1,"Fth1","None"
64,0,-473132,7836.476,3926.34,4128.143,1,"Ptn","None"
```

What every column means, its unit, and the other two files of a full export (cell metadata and cell polygons) are described in [Expected Input](../docs/reference/platforms/cosmx_smi.md#expected-input) on the CosMx SMI platform page.

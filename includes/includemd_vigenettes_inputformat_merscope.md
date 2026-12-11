The starter data is one table, `input.tsv.gz`, with the columns of a MERSCOPE transcript file (`detected_transcripts.csv`), one row per molecule:

```text
,barcode_id,global_x,global_y,global_z,x,y,fov,gene
0,22,56.930107,3851.851,5.0,147.80061,1711.9067,0,Adgre1
1,22,183.60107,3874.0085,5.0,1320.6799,1917.0692,0,Adgre1
2,22,59.750736,3666.5576,5.0,132.66754,1844.2372,1,Adgre1
```

What every column means, its unit, and the cell and image files of a full MERSCOPE output are described in [Expected Input](../docs/reference/platforms/merscope.md#expected-input) on the MERSCOPE platform page.

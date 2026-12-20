The starter file `input.tsv.gz` is a Xenium transcript table (`transcripts.csv.gz`) cropped to a small region. Despite its name it is comma-separated, with a header row and one row per detected molecule; coordinates are in µm.

<!--section1-start-->

```text
"transcript_id","cell_id","overlaps_nucleus","feature_name","x_location","y_location","z_location","qv"
281827164036151,133793,1,"Sox10",2350.0232,4153.6846,16.592316,40.0
281827164036152,133793,1,"Sox10",2350.2585,4154.5225,17.237207,10.514394
281827164036164,151216,0,"Sox10",2350.5874,4277.699,14.285685,40.0
```

<!--section1-end-->

It has no `nucleus_distance` column, which newer Xenium outputs add. What each column means and which ones `run_together` reads is described once, on the platform page: [Xenium: File contents](../docs/reference/platforms/xenium.md#file-contents).

The starter file `input.tsv.gz` is one tab-separated text GEM file at bin 1, cut from a MOSTA section. It is not a full SAW output:

```text
geneID	        x	    y	    MIDCounts
0610005C13Rik	6632	9074	1
0610005C13Rik	8651	8935	1
0610005C13Rik	7228	12814	2
```

Each row is one gene at one DNB position on the chip. `geneID` holds the gene symbol, `x` and `y` are in 0.5 µm units, and `MIDCounts` is the UMI count.

!!! note "Column names differ between SAW versions"
    This MOSTA file names its columns `geneID` (holding gene symbols) and `MIDCounts`. GEM files from current SAW versions use `geneName` and `ExonCount`, start with `#` comment lines, and carry more columns. The full format of a SAW output (`.gef` files, GEM columns, registered images) and how to rearrange a GEO or Zenodo deposit are described under [Expected Input on the Stereo-seq platform page](../docs/reference/platforms/stereoseq.md#expected-input).

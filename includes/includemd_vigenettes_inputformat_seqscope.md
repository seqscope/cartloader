The starter `raw/` directory holds the three files of a Seq-Scope SGE in MEX format, cut down to the hippocampus:

```text
raw/barcodes.tsv.gz   # one line per spatial barcode; columns 6 and 7 are X and Y in nanometers
AAAACAAAAACCTTCTTCGGACACTGGTCT	1	20	1	1	295288	1422349	0,1,0,0,0

raw/features.tsv.gz   # one line per gene: gene id, gene symbol, ...
ENSMUSG00000100764	Gm29155	1	1,1,1,0,0

raw/matrix.mtx.gz     # Matrix Market: gene line, barcode line, then five counts
%%MatrixMarket matrix coordinate integer general
%
33989 2928173 5404336
2487 1 0 1 0 0 0
```

The five counts in each matrix entry are "Gene", "GeneFull", "Spliced", "Unspliced" and "Ambiguous". "Gene" counts only uniquely, confidently mapped transcripts. "GeneFull" counts every transcript assigned to the gene, including ambiguous ones.

Which column of each file is read, the units, the rules a re-made file must follow (for example, the matrix sorted by barcode), and how to rearrange a GEO or Zenodo deposit are described under [Expected Input on the Seq-Scope platform page](../docs/reference/platforms/seqscope.md#expected-input).

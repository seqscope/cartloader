
The starter file `input.tsv.gz` is a gzip-compressed, tab-separated Pixel-Seq table with a header row; each row is one molecule (one UMI) with its gel-image position (`xcoord`, `ycoord`, in pixels of 0.325 µm), its read alignment and its gene (`geneName`, with the Ensembl ID in `geneID`). The first lines, aligned with spaces here for display:

```text
FOVx  FOVy  xcoord     ycoord     UMIs     SpatialBarcode            MapStrand  Chrom  Start      STARmapping        Counts  geneID              geneName  bioType                 intronRatio
017   005   26691.5    5786.5     TAACGAA  AAGGTTCATACCTACGACTGTTAA  16         1      24613729   150M               1       ENSMUSG00000101111  Gm28437   unprocessed_pseudogene  0.00
016   007   27590.25   4639.0815  TAATATA  AATGGCGCATTTTGCTGTTTAGGC  16         2      39001628   138M2341N12M       1       ENSMUSG00000062997  Rpl35     protein_coding          0.00
018   006   25099.945  5621.8335  AGTTGTA  CTGCATATGTGTCACCTAGGTAGC  16         1      24615767   150M               1       ENSMUSG00000101249  Gm29216   unprocessed_pseudogene  0.00
```

The table contract every such file must meet (required columns, delimiter, units, optional count and cell-ID columns) is described once, in [Generic → Expected Input](../docs/reference/platforms/generic.md#expected-input), and the `pixel_seq` preset in [Generic → Presets for other platforms](../docs/reference/platforms/generic.md#presets-for-other-platforms).

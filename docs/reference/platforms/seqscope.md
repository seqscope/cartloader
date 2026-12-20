# Platform: Seq-Scope (`--platform seqscope`)

Built-in profile for Seq-Scope. The usual input is a **MEX triple** (`barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz`) in the Seq-Scope dialect. The barcode file carries the spatial coordinates, and the feature file and matrix carry **five count columns per entry** instead of one. A raw per-molecule TSV can be ingested instead with `--raw-transcript`.

Seq-Scope has **no cell segmentation**, so the run is pixel-level throughout: ingest → FICTURE → packaging (+ histology). No cell analysis stage is planned or expected.

## Expected Input

### What run_together assumes

The profile assumes the **spatial gene expression (SGE) MEX directory written by the [NovaScope](https://seqscope.github.io/NovaScope/) pipeline**, the processing pipeline of the current Illumina NovaSeq 6000-based Seq-Scope protocol. The directory holds the three files under their standard names, gzipped, with coordinates in **nanometers**. It must be unpacked: extract any `.tar` first. **`--in-dir` is the MEX directory itself**, not its parent. The profile does not search subfolders. Where the MEX sits inside a NovaScope output tree is not stated here ([Known Gaps](../../faq/known_gaps.md#platforms)). The alternative input, a raw per-molecule TSV, is given with **`--raw-transcript <file>`** instead of `--in-dir`. Histology has no standard file name, so it is always given with `--image`.

### Standard layout

```
/data/seqscope/liver1/mex/              # = --in-dir
├── barcodes.tsv.gz                     # required: spatial barcodes + X/Y in nm
├── features.tsv.gz                     # required: gene id + symbol
├── matrix.mtx.gz                       # required: 5 counts per (gene, barcode)
└── ...                                 # any other file: ignored

/data/seqscope/liver1/HE.tif            # optional, anywhere: --image type=hne,source=...
/data/seqscope/liver1/<DATAID>.sge_match_sbcd.png   # optional: --image type=sbcd,source=...
```

| Path | Status | Used for | If missing |
|---|---|---|---|
| `<in-dir>/barcodes.tsv.gz` | required | `ingest`: X and Y of every barcode | The dry run passes. `ingest` then fails with `AssertionError: Input file --mex_bcd does not exist: <in-dir>/barcodes.tsv.gz` |
| `<in-dir>/features.tsv.gz` | required | `ingest`: gene names | Same, with `--mex_ftr` |
| `<in-dir>/matrix.mtx.gz` | required | `ingest`: counts. This becomes the pixel-level transcript behind the molecule layers, the SGE overview and every FICTURE factor layer. | Same, with `--mex_mtx` |
| `<in-dir>` itself | required unless `--raw-transcript` | `ingest` | Planning stops: `rep1: in_dir is not a directory: ...` |
| H&E TIF (`--image type=hne`) | optional | `images`: `hne.pmtiles` | No histology layer |
| `*.sge_match_sbcd.png` (`--image type=sbcd`) | optional | `images`: `sbcd.pmtiles` | No barcode-image layer |

!!! warning "The dry run does not open the MEX files"
    Planning checks only that `--in-dir` is a directory. A wrong folder (e.g. the parent of the MEX) or a missing file shows up only when `ingest` runs. Before a long run, list the directory, or run `--only ingest` first.

### File contents

All three MEX files are read by `spatula convert-sge`. They are gzipped, tab-separated (the matrix is space-separated), with no header line. Sample rows below are from the [starter data](../../vignettes/subregion_tutorials/seqscope.md).

**`barcodes.tsv.gz`**: one line per spatial barcode.

```text
AAAACAAAAACCTTCTTCGGACACTGGTCT	1	20	1	1	295288	1422349	0,1,0,0,0
AAAACAAAAATCCTGTTATACATGCCATGG	2	45	1	1	1745544	1110720	2,2,1,0,1
AAAACAAAACACGGGAAAAAACTATAGGTG	3	58	1	1	887244	250820	7,7,5,0,1
```

| Column | Meaning | Unit | Used for |
|---|---|---|---|
| 1 | spatial barcode | n/a | barcode id (`--icol-bcd-barcode 1`) |
| 6 | X | nm | X (`--icol-bcd-x 6`), divided by 1000 → µm |
| 7 | Y | nm | Y (`--icol-bcd-y 7`), divided by 1000 → µm |
| 2–5, 8 | barcode index, STARsolo index, lane, tile, five per-barcode totals | n/a | ignored |

The matrix refers to barcodes by **line number**. Column 2 is ignored, which was checked by renumbering it: the output did not change.

**`features.tsv.gz`**: one line per gene.

```text
ENSMUSG00000100764	Gm29155	1	1,1,1,0,0
ENSMUSG00000100635	Gm29157	2	0,0,0,0,0
ENSMUSG00000100480	Gm29156	3	0,0,0,0,0
```

| Column | Meaning | Used for |
|---|---|---|
| 1 | gene id | must be unique (`Feature ID ... is not unique` otherwise). Written to the feature list. |
| 2 | gene symbol | the gene name in every layer. A duplicated symbol gets a `_v1`, `_v2` suffix. |
| 3–4 | gene index, five per-gene totals | ignored |

**`matrix.mtx.gz`**: Matrix Market coordinate format.

```text
%%MatrixMarket matrix coordinate integer general
%
33989 2928173 5404336
2487 1 0 1 0 0 0
5104 2 1 1 0 0 1
```

Lines starting with `%` are the header, followed by `genes barcodes entries`. Each entry is the gene line number, the barcode line number, then **five counts**: `Gene`, `GeneFull`, `Spliced`, `Unspliced`, `Ambiguous` (the raw TSV calls them `gn gt spl unspl ambig`). "Gene" counts only uniquely, confidently mapped transcripts. "GeneFull" counts all transcripts assigned to the gene, including ambiguous ones. The profile counts **column 2, GeneFull** (`--icols-mtx 2`) and writes it as `count`. Entries whose selected count is 0 are skipped. Two rules matter for re-made files:

- Entries must be **sorted by barcode number**. An unsorted matrix stops `ingest` with `Cannot find the barcode 1 in the barcode file`.
- Every entry must have the same number of count columns. A matrix with **one** count column needs `--icols-mtx 1`. With the profile's `2`, `ingest` finishes without error but writes an **empty** transcript. Both behaviors were checked by running `sge_convert` on small hand-made MEX files.

**Raw per-molecule TSV** (`--raw-transcript`): gzipped or plain, tab-separated, with one header line that starts with `#`. Illustrative rows (synthetic):

```text
#lane	tile	X	Y	gene_id	gene	gn	gt	spl	unspl	ambig
1	2104	1745544	1110720	ENSMUSG00000100764	Gm29155	1	1	1	0	0
0	0	0	0	ENSMUSG00000051951	Xkr4	0	1	0	1	0
```

| Column | Unit | Used for |
|---|---|---|
| `X`, `Y` | nm | X, Y, divided by 1000 → µm |
| `gene` | n/a | gene name |
| `gn` | count | the count by default. Add `--colname-transcript-count gt` to count GeneFull as the MEX route does. Rows with a zero count are dropped. |
| `lane`, `tile`, `X`, `Y` | n/a | must all be > 0: a read that failed to map carries 0 and is dropped (the second row above). |
| `gene_id`, `gt`, `spl`, `unspl`, `ambig` | n/a | ignored unless named as the count |

Which NovaScope step writes this TSV is not stated here ([Known Gaps](../../faq/known_gaps.md#platforms)).

**Coordinates and filtering.** Both routes divide X and Y by 1000 (`--units-per-um 1000`, nm → µm). On the MEX route, records placed at exactly (0, 0) (reads that failed to map to a spatial position) are removed after conversion by `sge_drop_mismatches`. Ingest drops genes matching `^(Unassigned|Neg|BLANK|Blank|Intergenic|Deprecated|System|NCS-|NCP-)`. Model fitting also leaves out `^(Gm[0-9]|MT-|mt-|Rps|Rpl)`.

**H&E TIF**: expected to be **already georeferenced**, i.e. it carries a geotransform in the transcript's µm frame (see [Images](#images)). **`*.sge_match_sbcd.png`**: the spatial-barcode image from `spatula draw-3way`, at 1 µm/pixel from the origin.

### If your data is not in the standard layout

Prefer the remedies in this order: (a) restore the standard names, (b) name the files through `ingest.extra_flags`, (c) fall back to the generic profile.

| What you received | Remedy |
|---|---|
| The three files renamed, e.g. `GSM8000001_liver1_barcodes.tsv.gz`, in one flat folder with other samples | (a) A folder per sample with symlinks under the standard names, or (b) `--mex-bcd/--mex-ftr/--mex-mtx` in `extra_flags` (below). |
| A `.tar.gz` of the MEX folder | `tar -xzf` it and point `--in-dir` at the folder holding the three files. |
| Uncompressed `barcodes.tsv`, `features.tsv`, `matrix.mtx` | `gzip` them, or name them with `--mex-*` as in (b). Uncompressed files read fine when named. |
| Coordinates in other barcode columns | Add `--icol-bcd-x N`, `--icol-bcd-y N` to `extra_flags`. |
| Coordinates in µm, not nm | Add `--units-per-um 1`; it replaces the profile's `--units-per-um 1000` (see [below](#coordinates-and-count-columns)). |
| A matrix with one count column (a 10x-style MEX whose barcode file still has X/Y) | Set `--icols-mtx 1` in `extra_flags`. With the default `2`, the transcript comes out empty. |
| A matrix not sorted by barcode | Re-sort it (below). |
| A barcode file **without** coordinates (only barcode strings) | Not usable as a MEX. You need the coordinates, either as barcode columns or as a molecule table. |
| A per-molecule table with other column names, or without `lane`/`tile` | (c) The [generic profile](../../vignettes/subregion_tutorials/generic.md) (below). On this profile, `ingest` fails with `Missing input column(s) (lane)`. |
| Only a cell-by-gene or hexagon-by-gene matrix with no per-barcode coordinates | **Cannot be used.** A table of bin centers (X, Y, gene, count) can go through the generic profile, but its resolution is the bin size. |

**(a) Restore the standard layout** for one sample of a flat GEO deposit:

```bash
mkdir -p /data/liver1/mex && cd /data/liver1/mex
for f in barcodes.tsv.gz features.tsv.gz matrix.mtx.gz; do
  ln -s /data/GSE000000/GSM8000001_liver1_$f $f
done
# a packed folder instead: mkdir -p /data/liver1 && tar -xzf GSM8000001_liver1_mex.tar.gz -C /data/liver1

cartloader run_together --platform seqscope --in-dir /data/liver1/mex --out-dir OUT
```

**(b) Name the files** without moving them. `extra_flags` replaces the profile's list as a whole, so restate the profile's three flags first:

```bash
cat > liver1.json <<'EOF'
{ "ingest": { "extra_flags": ["--units-per-um 1000", "--icols-mtx 2", "--sge-visual",
    "--mex-bcd GSM8000001_liver1_barcodes.tsv.gz",
    "--mex-ftr GSM8000001_liver1_features.tsv.gz",
    "--mex-mtx GSM8000001_liver1_matrix.mtx.gz"] } }
EOF
cartloader run_together --platform seqscope --in-dir /data/GSE000000 --config liver1.json \
    --id liver1 --out-dir OUT
```

Checked with `--dry-run` on a rearranged copy of the test MEX. The planned ingest ends `--in-mex /data/GSE000000 --units-per-um 1000 --icols-mtx 2 --sge-visual --mex-bcd GSM8000001_liver1_barcodes.tsv.gz --mex-ftr ... --mex-mtx ...`. The names are relative to `--in-dir`. A config applies to the whole run, so for several samples in one folder, use (a).

**Re-sorting a matrix** by barcode, then gene, keeping the header (checked with `sge_convert` on a hand-made unsorted matrix):

```bash
( zcat matrix.mtx.gz | grep '^%'
  zcat matrix.mtx.gz | grep -v '^%' | head -n 1
  zcat matrix.mtx.gz | grep -v '^%' | tail -n +2 | sort -k2,2n -k1,1n ) | gzip > matrix.sorted.mtx.gz
```

**(c) Only a molecule table with other columns.** Use the generic profile, naming the columns and the unit:

```bash
cartloader run_together --platform generic --raw-transcript /data/liver1_molecules.tsv.gz \
    --colname-transcript-x x_nm --colname-transcript-y y_nm \
    --colname-transcript-feature gene_name --colname-transcript-count gt \
    --units-per-um 1000 --id liver1 --out-dir OUT
```

Compared with this profile, you lose two things. One is the filter that drops failed reads (`lane`, `tile`, `X` or `Y` of 0), so remove those rows first. The other is `xy.png`; add `--config` with `{"ingest": {"extra_flags": ["--sge-visual"]}}` to get it back. Seq-Scope has no cell layers anyway, and images are added with `--image` as usual.

### Check before you run

```bash
ls /data/liver1/mex          # the three files, under the names the profile expects
cartloader run_together --platform seqscope --in-dir /data/liver1/mex --out-dir OUT --dry-run
```

| Input | Line that confirms it |
|---|---|
| MEX directory | `cartloader sge_convert --platform seqscope ... --in-mex /data/liver1/mex --units-per-um 1000 --icols-mtx 2 --sge-visual` |
| Raw TSV instead | `cartloader sge_convert --platform seqscope ... --in-csv /data/liver1/molecules.tsv.gz ... --units-per-um 1000 ...` (no `--in-mex`; a `--in-dir` given as well is ignored) |
| H&E | `cartloader image_png2pmtiles --in-img ... --georeference --georef-detect gtiff` |
| sbcd image | `cartloader image_png2pmtiles --in-img ...sge_match_sbcd.png ... --georef-plain --um-per-pixel 1 --nodata 0` |

In `OUT/run_together.resolved.json`, the sample shows `"in_dir": "/data/liver1/mex"` (or `"raw_transcript": ...`) and `"roles": {}`. `ingest.extra_flags` lists the three profile flags plus any you added.

Then run `--only ingest` and inspect `OUT/tsv/<id>/`:

- `xy.png`: every molecule at 1 µm/pixel, so its size in pixels is the tissue size in µm.
- `coordinate_minmax.tsv`: the extent in µm.
- `transcripts.unsorted.tsv.gz`: header `X Y gene count`. It should have more than a header line, since an empty file means the wrong `--icols-mtx`.
- `feature.clean.tsv.gz`: columns `gene gene_id count`.

---
## Profile defaults

How these defaults are set: [How Each Platform Is Configured](../platform_profiles.md#seqscope) prints this profile in full, explains every key, compares it with the other platforms, and shows the same run written as a generic config.

Ingest uses `--units-per-um 1000` (nm → µm), `--icols-mtx 2` (GeneFull) and `--sge-visual`. FICTURE uses `width=12`, `n_factor=12,24,48`, single-molecule mode. Packaging uses `--pmtiles-pmpoint --bin-count 500`. Images default to `georeferenced=true`.

---
## Hosting without FICTURE

Seq-Scope datasets are often published without factor analysis. Add `--no-ficture` to any of the commands in [Running it](#running-it):

```bash
cartloader run_together --platform seqscope --in-dir /data/mex --out-dir OUT --no-ficture \
    --image type=hne,source=/data/HE.tif
```

Only FICTURE's tiling step runs. The packaged output carries the transcript points, the SGE raster basemap and the histology, with no factor layers. Nothing about this is Seq-Scope specific: it works on every platform. See [FICTURE mode](../run_together_inputs.md#ficture-mode-de-novo-vs-projection).

### Hexagon-binned 10x MEX files

To also get the hexagon-binned counts as **10x MEX** directories (for Seurat/Scanpy-style downstream analysis), add `--segment-10x`, optionally with the widths to export:

```bash
cartloader run_together --platform seqscope --in-dir /data/mex --out-dir OUT --no-ficture \
    --segment-10x --segment-width-10x 12,24
```

For a wide hexagon (`--width` above 43), the tiling size is raised automatically to punkst's minimum of 20× the hexagon side length (e.g. 1200 µm for `--width 100`). punkst recommends 50–100×, so pass a larger `--tile-size` (config: `"tile_size"`) if needed. Each sample and width yields `OUT/fic/samples/<id>/<id>.hex_<width>.mex/`, containing `barcodes.tsv.gz` (hexagon centers as `x:y`, µm), `features.tsv.gz` and `matrix.mtx.gz`. These are converted from the same hexagon files FICTURE trains on (after `--min-ct-per-unit-hexagon`, default `50`), so they match the factor analysis exactly. Without `--segment-width-10x`, every `--width` is exported. This also works together with a full FICTURE run. Config equivalent: `"segment_10x": true` or `{ "widths": "12,24" }`.

---
## Coordinates and count columns

The profile's settings live in `ingest.extra_flags`, which come last on the `sge_convert` command line. The scale is the exception: when `--units-per-um` (or `ingest.units_per_um`) is given, the profile's `--units-per-um 1000` is left out and only your value is passed (the dry run shows a single `--units-per-um`). To change one of the other flags, replace the list in a `--config`, restating every flag you want to keep; the profile flags you leave out are named in a `WARNING: --config ingest.extra_flags replaces the platform profile's list, so these profile flags are no longer passed: ...`:

```json
{ "ingest": { "extra_flags": ["--units-per-um 1000", "--icols-mtx 2", "--icol-bcd-x 5", "--icol-bcd-y 6", "--sge-visual"] } }
```

To quantify on a different count column, e.g. the "Gene" count, set `--icols-mtx 1` the same way. On the raw-TSV route `--icols-mtx` does not apply. Choose the column with `--colname-transcript-count` instead (default `gn`).

---
## Images

Seq-Scope histology is typically an **H&E TIF that has already been georeferenced**: it carries its own geotransform, aligned to the transcript frame, but usually no CRS. The profile therefore sets `image_defaults.georeferenced = true`. The corner coordinates are kept as they are, only the CRS is assigned (`image_png2pmtiles ... --georeference --georef-detect gtiff`), and no bounds are synthesized, so `um_per_pixel` / `georef_plain` do not apply. If a particular image is **not** already georeferenced, opt it out per image and state its scale instead:

```bash
--image type=hne,source=/data/HE_plain.tif,georeferenced=false,georef_plain=true,um_per_pixel=0.5
```

### Spatial-barcode image (`type=sbcd`)

The `*.sge_match_sbcd.png` produced by `spatula draw-3way` shows, per 1 µm pixel, three kinds of barcode, each channel brightening additively with the count:

- blue: the 1st-seq spatial barcodes;
- green: the 2nd-seq barcodes matched to them;
- red: the barcodes aligned to genes.

It is stored as a **palette-indexed** PNG at the same scale and origin as the transcript coordinates, so it needs no registration:

```bash
--image type=sbcd,source=/data/DATAID.sge_match_sbcd.png
```

The `sbcd` type supplies its defaults: `georeferenced=false`, `georef_plain=true`, `um_per_pixel=1` and `nodata=0`. The PNG is georeferenced to `0,0,<width>,<height>` µm, the palette is expanded to RGB, and black (no-barcode) pixels are written transparent. Any of these can be overridden on the same `--image` value, e.g. `nodata=none` to keep the black background opaque.

Single-channel modalities (e.g. `type=dapi`) are colorized through `import_image` on the usual path and are not covered by `georeferenced`. Give them a scale with `um_per_pixel`.

---

## Running it

```bash
cartloader run_together --platform seqscope \
    --in-dir /data/seqscope/sample1/mex \
    --out-dir OUT \
    --image type=hne,source=/data/seqscope/sample1/HE.tif
```

The sample id defaults to `rep1` (override it with `--id`). The result is packaged in `cartl/<out-dir name>-<id>/` (here `OUT/cartl/OUT-rep1/`), shortened to `cartl/<id>/` when the last part of `--out-dir` is the id itself.

From the raw per-molecule TSV instead:

```bash
cartloader run_together --platform seqscope \
    --raw-transcript /data/seqscope/sample1/molecules.tsv.gz \
    --colname-transcript-count gt \
    --out-dir OUT
```

- **What each option means, on a small MEX directory**: the [Seq-Scope starter tutorial](../../vignettes/subregion_tutorials/seqscope.md).
- **What the run produces**: [Understanding Your Results](../../vignettes/results.md). **Uploading it**: [Share and Publish](../../vignettes/publish.md). **Other changes**: [Customizing a Run](../../vignettes/customize.md).

### Several samples (sample sheet)

Each row's `in_dir` is that sample's MEX directory (or give a `raw_transcript` column). Images come from a separate `--images` TSV keyed by `sample`. Both files are tab-separated with a header row. The columns below are aligned with spaces only for display.

`samples.tsv`

```
id     in_dir
liver1 /data/seqscope/liver1/mex
liver2 /data/seqscope/liver2/mex
```

To restrict a sample to a region of interest, add a `geojson` column (polygons in µm, i.e. after the nm → µm conversion). `NA` or `.` leaves that sample unfiltered. See [Polygon filtering](../run_together_inputs.md#polygon-filtering).

```
id     in_dir                     geojson
liver1 /data/seqscope/liver1/mex  /data/seqscope/liver1/roi.geojson
liver2 /data/seqscope/liver2/mex  NA
```

`images.tsv`

```
sample type source
liver1 hne  /data/seqscope/liver1/HE.tif
liver2 hne  /data/seqscope/liver2/HE.tif
```

```bash
cartloader run_together --platform seqscope \
    --samples samples.tsv --images images.tsv --out-dir OUT -j 8
```

See [Multiple Samples with run_together](../../vignettes/pipelines/run_together_multi.md).

---

## See also

- [Specifying Inputs](../run_together_inputs.md) · [Image Modalities](../run_together_images.md) · [Overview](../run_together.md)
- [Seq-Scope starter tutorial](../../vignettes/subregion_tutorials/seqscope.md): a hippocampus crop of a standard MEX directory.

!!! info "Related guides"
    - What each stage does: [How the Pipeline Works](../../vignettes/concepts.md).
    - After the run: [Understanding Your Results](../../vignettes/results.md), [Share and Publish](../../vignettes/publish.md).
    - Changing defaults: [Customizing a Run](../../vignettes/customize.md).
    - A failed run: [Troubleshooting](../../faq/troubleshooting.md).

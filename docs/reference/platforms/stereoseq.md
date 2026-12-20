# Platform: BGI Stereo-seq (`--platform stereoseq`)

Built-in profile for BGI Stereo-seq data processed by BGI's SAW pipeline. Unlike every other platform, the inputs are **binary GEF files that only SAW can read**, so this profile runs the SAW binary (`--saw`) to expand them into text GEM files before the ordinary ingest runs. The GEMs are intermediate files that are deleted after use.

Because a SAW sample is a set of files sharing a **name prefix**, not a fixed directory layout, this platform is addressed with `--in-prefix` instead of `--in-dir`.

A few terms used below:

- **DNB** (DNA nanoball): one capture spot on the Stereo-seq chip. Spots sit on a grid with a center-to-center distance of 0.5 µm, so chip coordinates are in units of 0.5 µm.
- **GEF**: SAW's binary file of spatial counts (`.tissue.gef`, `.cellbin.gef`).
- **GEM**: SAW's text export of the same counts, one row per gene and position, tab-separated (see [File contents](#file-contents)).
- **bin1 GEM**: a GEM at bin size 1, i.e. one row per gene and single DNB, not summed over larger square bins. It is the per-position table that ingest reads.
- **Cell-bin GEM**: a GEM whose rows also carry the `CellID` of SAW's cell segmentation.
- **SGE** (spatial gene expression): CartLoader's own molecule table (`X`, `Y`, `gene`, `count`, in µm) that ingest writes; see [How the Pipeline Works](../../vignettes/concepts.md).

## Expected Input

### What run_together assumes

The profile assumes the **standard SAW output for one chip**: a `<chip>.tissue.gef` (all spatially resolved molecules), optionally a `<chip>.cellbin.gef` (cell segmentation) and the registered stain images (`_HE_regist.tif`, `_ssDNA_regist.tif`, `_DAPI_regist.tif`). The files must be **unpacked**: decompress any `.gz` and extract any `.tar` first. The profile finds a file only when its name ends exactly in one of the suffixes below. You point at the files with **`--in-prefix <folder>/<chip>`**, the shared path and name stem (not the folder alone), and at the SAW program with **`--saw <path to saw>`**. The SAW binary must have the `convert gef2gem` subcommand, because that is the command the profile runs. Which SAW versions write which files, and where each file sits inside a SAW output folder, is not stated here ([Known Gaps](../../faq/known_gaps.md#platforms)). Point `--in-prefix` at wherever the files are.

### Standard layout

```
/data/C04687E314/                       # any folder; only the shared prefix matters
├── C04687E314.tissue.gef               # required: every molecule, 0.5 µm grid
├── C04687E314.cellbin.gef              # optional: cell segmentation
├── C04687E314_HE_regist.tif            # optional: registered H&E (RGB)
├── C04687E314_ssDNA_regist.tif         # optional: registered ssDNA (single channel)
├── C04687E314_DAPI_regist.tif          # optional: registered DAPI (single channel)
└── ...                                 # any other file: ignored
```

```bash
--in-prefix /data/C04687E314/C04687E314 --saw /path/to/saw
```

| Path (`<p>` = `--in-prefix`) | Status | Used for | If missing |
|---|---|---|---|
| `<p>.tissue.gef` | required | `ingest`: SAW makes a bin1 GEM, which `sge_convert` reads. This becomes the pixel-level transcript behind the molecule layers (`genes_*.pmtiles`), the SGE overview and every FICTURE factor layer. | Planning stops: `rep1: no .tissue.gef input (give in_prefix or a 'gef' column)` |
| `<p>.cellbin.gef` | optional | `ingest`: SAW makes a cell-bin GEM, which `convert_stereoseq_cellbin` turns into `tsv/<id>/cellbin.tsv`. `ficture-cells` then builds the cell-cluster layers from it. | Planning warns `no cell-level analysis is planned (cell analysis 'cartloader' skipped) ... cell_tsv (converted from <in_prefix>.cellbin.gef ...)`, and the run continues at the pixel level. |
| `<p>_HE_regist.tif` | optional | `images`: `hne.pmtiles` | Skipped with no message |
| `<p>_ssDNA_regist.tif` | optional | `images`: `ssdna.pmtiles` | Skipped with no message |
| `<p>_DAPI_regist.tif` | optional | `images`: `dapi.pmtiles` | Skipped with no message |
| SAW binary (`--saw`) | required whenever a GEF is converted | `ingest` | Planning stops: `converting the .gef inputs for sample 'rep1' needs the SAW binary; provide it via --saw <path to saw>.` |
| anything else | ignored | n/a | n/a |

Each behavior in the last column was checked with `--dry-run` on a copy of the test inputs with that file removed. A wrong prefix, or a directory passed as `--in-prefix` or `--in-dir`, stops in the same way as a missing `tissue.gef`. The error message also suggests `in_dir`, which this platform does not read. Use `in_prefix`, a `gef` column, or a pre-converted `transcript`.

### File contents

**`.tissue.gef`, `.cellbin.gef`**: binary files. CartLoader never reads them itself. It runs:

```bash
saw convert gef2gem --bin-size 1 --gef <p>.tissue.gef --gem tsv/<id>/bin1.gem
saw convert gef2gem --cellbin-gef <p>.cellbin.gef --gef <p>.tissue.gef --cellbin-gem tsv/<id>/cellbin.gem
```

and reads the resulting **text GEM** files. A GEM is tab-separated. It starts with `#Key=Value` comment lines, followed by one header line:

| GEM column | Meaning | Unit | Used for |
|---|---|---|---|
| `geneName` | gene symbol | n/a | the gene (feature) name in every layer |
| `x`, `y` | DNB position on the chip | 0.5 µm (divided by `units_per_um = 2`) | X, Y in µm |
| `ExonCount` | exonic MIDs (UMIs) at this position | count | the molecule count. Rows with `ExonCount` 0 are dropped. |
| `CellID` | cell the MIDs were assigned to (cell-bin GEM only) | n/a | `cell_id` in `cellbin.tsv`. `0` is kept but treated as "no cell" (the cell stage ignores `UNASSIGNED`, `NA`, `0` and `-1`). |
| `geneID` | Ensembl gene id | n/a | ignored by default |
| `MIDCount` | all MIDs at this position | count | ignored by default (see [Counts and gene names](#counts-and-gene-names)) |
| `#OffsetX`, `#OffsetY` | coordinate origin (comment lines) | n/a | not applied. A non-zero value stops the cell-bin conversion (see [Coordinates](#coordinates)). |

Columns are selected **by name**, so their order does not matter. The bin1 GEM's columns are `geneID geneName x y MIDCount ExonCount`, and the cell-bin GEM adds `CellID` (taken from the code comments of `convert_stereoseq_cellbin`; the preamble lines vary). Illustrative rows (synthetic):

```text
#OffsetX=0
#OffsetY=0
geneID	geneName	x	y	MIDCount	ExonCount	CellID
ENSMUSG00000051951	Xkr4	6632	9074	2	1	17
ENSMUSG00000025900	Rp1	6640	9080	1	0	17
```

Here the second row is dropped (`ExonCount` 0). The first becomes `X=3316.00 Y=4537.00 gene=Xkr4 count=1 cell_id=17` in `cellbin.tsv`.

Naming rules the code relies on:

- Gene symbols (`geneName`) must be the same in both GEMs. The cell-bin conversion fails the run if fewer than 50% of the pixel-level genes appear in the cell-bin GEM.
- Ingest drops features whose names match `^(Unassigned|Neg|BLANK|Blank|Intergenic|Deprecated|System|NCS-|NCP-)` (`--ingest-exclude-feature-regex`). Model fitting also leaves out `^(Gm[0-9]|MT-|mt-|Rps|Rpl)` (`--exclude-feature-regex`). Both regexes are written for gene symbols.

**`*_regist.tif`**: plain (non-OME) TIFFs registered to the chip, at **0.5 µm per pixel**, with no pixel-size metadata. The profile states the scale: `--um-per-pixel 0.5 --georef-plain` for the RGB H&E, and `--px-per-um-x 2 --px-per-um-y 2` for ssDNA and DAPI. Some SAW exports write a 16-bit H&E, which needs a rescale range (see [Images](#images)).

### If your data is not in the standard layout

Deposits on GEO, Zenodo or from a collaborator often differ from a fresh SAW output. Prefer the remedies in this order: (a) restore the standard names, (b) name each file explicitly, (c) fall back to the generic profile.

| What you received | Remedy |
|---|---|
| Files renamed with a sample prefix, e.g. `GSM7000001_C01.tissue.gef` | Nothing to do if the suffixes are intact. The prefix can be any string: `--in-prefix /data/GSE.../GSM7000001_C01`. |
| Suffixes changed, e.g. `GSM7000001_C01_HE.tif` instead of `_HE_regist.tif` | (a) Symlink to the standard names (below), or (b) give the file with `--image` / `--images`. |
| `.gef.gz`, or a `.tar.gz` of the folder | Decompress or extract first. A `.tissue.gef.gz` does not match the `.tissue.gef` suffix, so it is not found. |
| Files in different folders, or not sharing a prefix | (b) A sample sheet with `gef` and `cellbin_gef` columns, plus an `--images` TSV (below). |
| No `cellbin.gef` | Run as is. The result is pixel-level only, with no cell layers. |
| Only a text **bin1 GEM** (`.gem` / `.gem.gz`), no GEF | (c) The [generic profile](../../vignettes/subregion_tutorials/generic.md) with the `bgi_stereoseq` ingest preset and `--csv-comment` (below). You lose the cell layers. Images can still be added with `--image`. Do not give the GEM to `--platform stereoseq --in-transcript`: that option takes an already-converted table, and a GEM there passes the dry run but is not converted. |
| A bin1 GEM **and** a cell-bin GEM, no GEF | Convert the cell-bin GEM once, then give both as `transcript` + `cell_tsv` (below). |
| GEM columns named differently (e.g. older files with `geneID` holding symbols and `MIDCounts`) | Rename with `--colname-transcript-feature`, `--colname-transcript-count` (and `-x`/`-y`). On this platform they apply to both GEMs. |
| Only a cell-by-gene matrix, an `.h5ad`, or binned counts without per-position coordinates | **Cannot be used**: there is no reader for these, and FICTURE needs coordinates for every molecule. |
| A GEM at a bin size above 1 (e.g. bin50) | Not tested, and the unit of its `x`, `y` is not established here: the recipes on this page assume the 0.5 µm grid of a bin1 GEM (`--units-per-um 2`). Check the extent in `tsv/<id>/coordinate_minmax.tsv` after `--only ingest` against the tissue size before going on ([Known Gaps](../../faq/known_gaps.md#platforms)). |

**(a) Restore the standard layout** (a GEO deposit in one flat folder):

```bash
mkdir -p /data/C01 && cd /data/C01
gunzip -c /data/GSE000000/GSM7000001_C01.tissue.gef.gz  > C01.tissue.gef
gunzip -c /data/GSE000000/GSM7000001_C01.cellbin.gef.gz > C01.cellbin.gef
ln -s /data/GSE000000/GSM7000001_C01_HE.tif    C01_HE_regist.tif
ln -s /data/GSE000000/GSM7000001_C01_ssDNA.tif C01_ssDNA_regist.tif
# a packed folder instead: tar -xzf GSM7000001_C01.tar.gz -C /data/C01

cartloader run_together --platform stereoseq --saw /path/to/saw \
    --in-prefix /data/C01/C01 --out-dir OUT
```

**(b) Name each file** (no renaming). `samples.tsv` and `images.tsv` are tab-separated, aligned here with spaces for display:

```
id    gef                                        cellbin_gef
C01   /data/GSE000000/GSM7000001_C01.tissue.gef  /data/GSE000000/GSM7000001_C01.cellbin.gef
```

```
sample  type   source                                   um_per_pixel  georef_plain
C01     hne    /data/GSE000000/GSM7000001_C01_HE.tif    0.5           true
C01     ssdna  /data/GSE000000/GSM7000001_C01_ssDNA.tif 0.5
```

```bash
cartloader run_together --platform stereoseq --saw /path/to/saw \
    --samples samples.tsv --images images.tsv --out-dir OUT
```

Both (a) and (b) were checked with `--dry-run` on a rearranged copy of the test inputs. Each plans both SAW conversions, `convert_stereoseq_cellbin`, the cell stage, `image_png2pmtiles ... --georef-plain --um-per-pixel 0.5` for the H&E and `import_image ... --px-per-um-x 2 --px-per-um-y 2` for the ssDNA. An explicit H&E needs `georef_plain=true` and `um_per_pixel` (the profile adds them only to an auto-detected one). Without them the dry run still passes, but the image step has no bounds to place the image. A single-channel image (ssDNA, DAPI) inherits 0.5 µm/pixel from the profile.

**(c) Only a text bin1 GEM.** Use the generic profile with the Stereo-seq ingest preset. The preset reads `geneName`, `x`, `y` and `ExonCount`; `units_per_um` 2 divides the coordinates by 2, and `--csv-comment` skips the `#` lines at the top of a current GEM (without it, ingest stops with `Missing input column(s) (x) in the header of the input file: ['FileFormat=GEMv0.1']`):

```bash
cat > gem.json <<'EOF'
{ "ingest": { "sge_platform": "bgi_stereoseq", "units_per_um": 2, "extra_flags": ["--csv-comment", "--sge-visual"] } }
EOF
cartloader run_together --platform generic --config gem.json \
    --raw-transcript /data/GSE000000/GSM7000001_C01.gem.gz --id C01 --out-dir OUT \
    --image "type=hne,source=/data/GSE000000/GSM7000001_C01_HE.tif,georef_plain=true,um_per_pixel=0.5"
```

**A bin1 GEM plus a cell-bin GEM.** `run_together` reads a cell-bin GEM only when it has made that GEM itself from a `.cellbin.gef` with SAW; no profile, sheet column or option takes a text cell-bin GEM. The `cell_tsv` role takes the converted table instead, so this case needs **one file conversion before `run_together`**, with the same converter the Stereo-seq profile runs internally:

```bash
# one-off file conversion, run once before run_together (not a pipeline stage)
cartloader convert_stereoseq_cellbin --in-gem GSM7000001_C01.cellbin.gem.gz --out C01.cellbin.tsv
```

Then run `run_together` twice. First ingest the bin1 GEM with run (c), adding `--only ingest`. It writes `OUT/tsv/C01/transcripts.unsorted.tsv.gz`. Then give both files to the Stereo-seq profile, either as `transcript` and `cell_tsv` sheet columns or for one sample like this:

```bash
printf 'C01\t/data/C01.cellbin.tsv\n' > cells.list
cartloader run_together --platform stereoseq --id C01 --out-dir OUT2 \
    --in-transcript OUT/tsv/C01/transcripts.unsorted.tsv.gz --list-cell-tsv cells.list
```

`--saw` is not needed on this route. Both GEMs must use the same gene naming, and `convert_stereoseq_cellbin` stops on a non-zero `#OffsetX`/`#OffsetY`. The column formats of `transcript` and `cell_tsv` are under [Skipping SAW](#skipping-saw-supplying-pre-processed-inputs).

### Check before you run

```bash
cartloader run_together --platform stereoseq --saw /path/to/saw \
    --in-prefix /data/C01/C01 --out-dir OUT --dry-run
```

In the printed commands, look for each input:

| Input | Line that confirms it |
|---|---|
| `tissue.gef` | `saw convert gef2gem --bin-size 1 --gef /data/C01/C01.tissue.gef --gem OUT/tsv/rep1/bin1.gem` |
| `cellbin.gef` | `saw convert gef2gem --cellbin-gef /data/C01/C01.cellbin.gef ...` and `cartloader convert_stereoseq_cellbin ...`. If these are absent, the planning warning above was printed. |
| H&E | `cartloader image_png2pmtiles --in-img /data/C01/C01_HE_regist.tif ... --georef-plain --um-per-pixel 0.5` |
| ssDNA / DAPI | `cartloader import_image ... --img-id ssdna ... --px-per-um-x 2 --px-per-um-y 2` (`dapi` likewise) |
| Columns and units | `sge_convert --platform bgi_stereoseq ... --csv-colname-feature-name geneName --csv-colname-count ExonCount --units-per-um 2.0 --csv-comment` |

`OUT/run_together.resolved.json` records what was found. Under `samples[].roles` you see `"gef": ".../C01.tissue.gef"`, `"cellbin_gef": ".../C01.cellbin.gef"` and `"cell_tsv": ".../tsv/rep1/cellbin.tsv"`, and the top-level `"saw"` holds the binary path. Auto-detected images are not listed there; check the commands above instead.

After ingest (add `--only ingest` to stop there), inspect `OUT/tsv/<id>/`:

- `transcripts.unsorted.tsv.gz`: header `X Y gene count`, in µm, with gene symbols.
- `coordinate_minmax.tsv`: the extent in µm, which should match the tissue size.
- `feature.clean.tsv.gz`: the gene list.
- `cellbin.tsv`: `X Y gene count cell_id`.

The profile does not draw `xy.png`. Add `"ingest": {"extra_flags": ["--csv-comment", "--sge-visual"]}` to a `--config` to get one (`extra_flags` replaces the profile's list, so keep `--csv-comment`).

---
## Profile defaults

How these defaults are set: [How Each Platform Is Configured](../platform_profiles.md#stereoseq) prints this profile in full, explains every key, compares it with the other platforms, and shows the same run written as a generic config.

FICTURE `width=12`, `n_factor=12,24,48`, single-molecule mode. Packaging uses `--pmtiles-pmpoint --bin-count 500`. Single-channel histology is read at 0.5 µm/pixel. Ingest passes `--csv-comment` and `--units-per-um 2` and counts `ExonCount` (see [Counts and gene names](#counts-and-gene-names)). The stage table for every platform is in [How the Pipeline Works](../../vignettes/concepts.md#at-a-glance).

---
## Counts and gene names

!!! note "The count column is resolved by name, not position"
    `ExonCount` is the last column of the bin1 GEM but **not** of the cell-bin GEM, where `CellID` follows it. A positional filter (`grep -v -w 0$`) would therefore be wrong on the cell-bin GEM in both directions: it would keep zero-count rows whose `CellID` is non-zero, and discard real counts whose `CellID` is `0`. Both conversions read the header and select the named column.

`geneName` is used rather than `geneID` because symbols are what CartoScope displays and what the feature regexes match. `Gm[0-9]`, `mt-`, `Rps` and `Rpl` match nothing in Ensembl ids, so switching to `geneID` silently disables that filtering. To read other columns (e.g. a protein GEF, whose counts are in `MIDCount`), name them on the command line. They apply to both the bin1 and the cell-bin conversion:

```bash
--colname-transcript-feature geneID --colname-transcript-count MIDCount
```

The config equivalent is `{ "ingest": { "csv_colnames": { "feature": "geneID", "count": "MIDCount" } } }`.

**Which count column.** A current GEM has two count columns: `MIDCount` (all MIDs, i.e. UMIs, at the position) and `ExonCount` (the exonic subset of them). The Stereo-seq profile and the `bgi_stereoseq` ingest preset count `ExonCount`; the code states the choice but gives no further reason. The [Stereo-seq starter tutorial](../../vignettes/subregion_tutorials/stereoseq.md) counts `MIDCounts` only because its older MOSTA file has no `ExonCount` column. To count all MIDs of a current GEM instead, pass `--colname-transcript-count MIDCount`: on a small test GEM the molecule table then carried the `MIDCount` values as counts, and it also kept the rows whose `ExonCount` is 0, which the default drops. The option applies to every sample of the run, and to both the bin1 and the cell-bin GEM.

---
## Coordinates

GEM coordinates are on a **0.5 µm grid**, so ingest passes `--units-per-um 2`. The registered histology is at the same 0.5 µm/pixel and lands in the same frame with no further transform.

The GEM `#OffsetX` / `#OffsetY` headers are **not** applied by either conversion. The cell-bin conversion (`convert_stereoseq_cellbin`) stops on a non-zero offset rather than producing cells shifted relative to the transcripts and histology. The bin1 conversion (`sge_convert`) skips the `#` lines without checking them. `convert_stereoseq_cellbin` has an `--allow-offset` override, but `run_together` cannot pass it. Instead, re-export without the offset, or convert the cell-bin GEM yourself and supply the result as `cell_tsv` (see the GEM route [above](#if-your-data-is-not-in-the-standard-layout)).

---
## Ingest: what SAW is run for

The two `saw convert gef2gem` commands shown in [File contents](#file-contents) write their GEMs under `tsv/<id>/`. Each GEM is deleted as soon as it has been read, because the GEMs are tens of GB of text.

!!! warning "Re-running ingest re-runs SAW"
    The GEMs are removed after ingest, so `--restart` (or deleting `mk/sge.*.done`) runs the SAW conversion again. Use `--skip ingest` to resume from a completed ingest.

---
## Skipping SAW: supplying pre-processed inputs

You can bypass the GEFs (and SAW) and give the pipeline the two files ingest would otherwise produce. This is useful to test alternative filtering, or when the GEMs are already on hand. Give them as **roles** in a `--samples` sheet or a `--config` JSON. For a single sample, use `--in-transcript` plus a [`--list-cell-tsv`](../run_together_inputs.md#supplying-your-own-list-files) file. `--saw` is then not required.

| Role | Replaces | Format |
|------|----------|--------|
| `transcript` (alias `tsv`) | `tissue.gef` → bin1 | **gzipped** TSV with header `X<TAB>Y<TAB>gene<TAB>count`, coordinates in **µm** (already divided by 2). This skips ingest, so no feature filtering or scaling is applied. |
| `cell_tsv` | `cellbin.gef` | TSV with header `X  Y  gene  count  cell_id` (µm, columns read by name): exactly what `convert_stereoseq_cellbin` writes. |

```
id    transcript                 cell_tsv
C1    /data/C1.tx.tsv.gz         /data/C1.cells.tsv
```

```bash
cartloader run_together --platform stereoseq --samples samples.tsv --out-dir OUT
```

Giving a `transcript` skips **all** ingest for that sample, including the cell-bin conversion. Pair it with an explicit `cell_tsv` if you want cell analysis: a `cellbin_gef` is ignored once `transcript` is present, and the run prints the "no cell-level analysis" warning. Mixing is fine: one sheet can hold some samples from GEFs (with `--saw`) and others from pre-processed roles.

---
## Cell-level analysis

Stereo-seq is the one platform where cell identity **cannot be attached to the pixel-level transcript**, because the cell-bin GEM's rows cannot be mapped back onto the bin1 GEM. Instead of a `cell_id` column on the transcript, the cell-bin GEM becomes a standalone `cellbin.tsv` (`X, Y, gene, count, cell_id`). The cells stage passes it to `run_ficture2_multi_cells --tsv-list`. Cells are clustered from that file, and the clusters are projected back onto **all** bin1 pixels by the pixel decode. Cell centroids come from the same step, so no separate cell-metadata file is needed. There are no cell polygons, so no cell boundaries are rendered.

!!! danger "Feature naming must match between the two GEMs"
    The cell clusters are projected onto a model trained from the bin1 features. If the two GEMs name genes differently (`geneID` vs `geneName`), the projection would yield near-empty cells. The converter therefore checks its features against the pixel run's feature file and fails the run if fewer than 50% overlap. The `--colname-transcript-*` options set the columns for both GEMs together.

---
## Images

The profile handles the three standard suffixes automatically. Declare anything else explicitly:

```bash
--image type=hne,source=/data/odd_name_HE.tif,um_per_pixel=0.5,georef_plain=true
```

Override the scale per image with `um_per_pixel` when a TIF is at a different resolution (e.g. `um_per_pixel=1.0` for a 2× downsampled export).

The profile's `image_defaults.um_per_pixel = 0.5` applies only to **single-channel** images (ssDNA, DAPI). An H&E (`rgb`) given with `--image` / `--images` must state `georef_plain=true` and `um_per_pixel` itself. A sample-sheet `hne` column cannot carry these fields, so use `--image` or `--images` for a renamed H&E.

!!! warning "16-bit H&E TIFs need a rescale range"
    Some SAW versions export the registered H&E as **16-bit** RGB (e.g. the V1.2 `*_HE_regist.tif`). `geotiff2pmtiles` rejects 16-bit input without an explicit value range, so the pipeline fails at the tiling step. Look for the `geotiff2pmtiles` message above the closing `ERROR: 'make -f ...' failed` lines; the out-of-memory hint printed after them does not apply here. Supply a linear rescale, given as `rescale_min` + `rescale_max` on a `--image` value. An `--images` TSV or config can use `rescale_range` directly.

    ```bash
    --image "type=hne,source=/data/HE_regist.tif,um_per_pixel=0.5,georef_plain=true,rescale=linear,rescale_min=0,rescale_max=65535"
    ```

    `0,65535` maps the full 16-bit range. If the H&E then looks washed out, read the true per-band range with `gdalinfo -stats` and pass that instead. An 8-bit H&E (e.g. the V1.3 eyeball demo) needs none of this.

---
## Running it

```bash
cartloader run_together --platform stereoseq \
    --saw /path/to/saw \
    --in-prefix /data/C04687E314/C04687E314 \
    --out-dir OUT
```

With `--out-dir`, the lone sample's id defaults to `rep1`, and the result is packaged in `cartl/<out-dir name>-<id>/` (here `OUT/cartl/OUT-rep1/`), shortened to `cartl/<id>/` when the last part of `--out-dir` is the id itself. Override the id with `--id`. With `--out-root`, or for a joint run's samples without an `id`, the id defaults to the prefix basename (`C04687E314`).

- **A small text GEM run through the generic profile**: the [Stereo-seq starter tutorial](../../vignettes/subregion_tutorials/stereoseq.md).
- **What the run produces**: [Understanding Your Results](../../vignettes/results.md). **Uploading it**: [Share and Publish](../../vignettes/publish.md). **Other changes**: [Customizing a Run](../../vignettes/customize.md).

### Several samples (sample sheet)

The sheet is a tab-separated file with a header row. The columns below are aligned with spaces only for display.

```
id            in_prefix                            cellbin_gef
C04687E314    /data/C04687E314/C04687E314
Y40320NA      /data/chipB/Y40320NA                 /data/alt/Y40320NA.cellbin.gef
```

```bash
cartloader run_together --platform stereoseq --saw /path/to/saw \
    --samples samples.tsv --out-dir OUT -j 8
```

An explicit column (`gef`, `cellbin_gef`) always wins over the file found from `in_prefix`. See [Multiple Samples with run_together](../../vignettes/pipelines/run_together_multi.md).

---
## See also

- [Specifying Inputs](../run_together_inputs.md) · [Image Modalities](../run_together_images.md) · [Overview](../run_together.md)
- [Stereo-seq starter tutorial](../../vignettes/subregion_tutorials/stereoseq.md): a cropped text GEM run through the generic profile.

!!! info "Related guides"
    - What each stage does: [How the Pipeline Works](../../vignettes/concepts.md).
    - After the run: [Understanding Your Results](../../vignettes/results.md), [Share and Publish](../../vignettes/publish.md).
    - Changing defaults: [Customizing a Run](../../vignettes/customize.md).
    - A failed run: [Troubleshooting](../../faq/troubleshooting.md).

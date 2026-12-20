# Seq-Scope Starter Tutorial

This tutorial runs the full `CartLoader` analysis on a small piece of [Seq-Scope](https://www.nature.com/articles/s41596-024-01065-0) data, from the raw count matrix to a packaged dataset in the format CartoScope reads, with a single [`run_together`](../../reference/run_together.md) command.

The example spatial gene expression (SGE) data comes from the *mouse hippocampus*, extracted by spatial masking from a Seq-Scope coronal brain slice.

The page has two parts. The quick starter runs this cropped MEX directory. The [full run](#full-run) at the end gives the complete command for a whole section as NovaScope writes it, with the H&E and the spatial-barcode image, and for the raw per-molecule TSV.

New to the terms used here (SGE, factor, hexagon, decoding, catalog)? Read [How the Pipeline Works](../concepts.md) first; this page explains each term briefly where it is first used.

---

## What This Run Does

One `run_together` command runs these stages in order and skips, on a rerun, the ones that already finished. Each stage is explained in [How the Pipeline Works](../concepts.md#at-a-glance).

- **`ingest`**: reads the three Seq-Scope matrix files, takes each barcode's X and Y from `barcodes.tsv.gz`, counts the matrix's second count column ("GeneFull"), divides the coordinates by 1000 to turn nanometers into µm, drops control features, and draws `xy.png`, a picture of every molecule position.
- **`ficture-hex`**: finds spatial factors with FICTURE. It trains one model per hexagon width and factor count (here `t18_f6` and `t18_f12`), decodes every molecule with each model, and draws a UMAP.
- **`ficture-cells`**: not part of a Seq-Scope run. Seq-Scope has no cell segmentation.
- **`cartload`**: packages the molecules and the results as PMTiles files with a `catalog.yaml`, the form CartoScope reads.
- **`images`**: not run here, because the starter has no histology. Add an H&E with `--image` (see the [full run](#full-run)).
- **`upload`**: only when you ask for it with `--s3-upload` (see [Viewing](#viewing) below).

This starter uses a small example file. The files, columns and units that the profile expects from a Seq-Scope run are listed on the platform page: [Seq-Scope: Expected Input](../../reference/platforms/seqscope.md#expected-input).

Some stage settings cannot be changed from `run_together`, for example the number of training epochs, the random seed and the color map of the factor models. The full list is in [Customizing a Run](../customize.md#settable).

---

## Inputs

### Download

Download the example data, hosted on Zenodo ([10.5281/zenodo.17953582](https://doi.org/10.5281/zenodo.17953582)), into a work directory:

```bash
work_dir=/path/to/work/directory        # replace with your work directory
mkdir -p ${work_dir} && cd ${work_dir}
wget https://zenodo.org/records/17953582/files/seqscope_starter.raw.tar.gz
# or, without wget: curl -L -O https://zenodo.org/records/17953582/files/seqscope_starter.raw.tar.gz
tar -zxvf seqscope_starter.raw.tar.gz   # creates raw/ with barcodes.tsv.gz, features.tsv.gz, matrix.mtx.gz
```

### Input Format

{%
  include-markdown "../../../includes/includemd_vigenettes_inputformat_seqscope.md"
%}

Together these three files are a **MEX** directory (the Matrix Market exchange format also used by 10x Genomics), in the Seq-Scope dialect: the barcode file carries the spatial coordinates (columns 6 and 7), and the feature file and matrix carry five count columns per entry instead of one. The starter `raw/` directory is a MEX like the one a full Seq-Scope run produces, cut down to the hippocampus.

### Coordinate Units and Count Column

FICTURE and CartoScope work in micrometers. The latest [Seq-Scope](https://www.nature.com/articles/s41596-024-01065-0), sequenced on an Illumina NovaSeq 6000, processes its data with the [`NovaScope`](https://seqscope.github.io/NovaScope/) pipeline, which writes coordinates in nanometers (nm): one coordinate unit is 1 nm, and 1000 nm make 1 µm. The [Seq-Scope profile](../../reference/platforms/seqscope.md) therefore passes `--units-per-um 1000` to the ingest stage itself, so you do not give `--units-per-um` (see [How do I define scaling?](../../faq/define_units_per_um.md)).

Of the five count columns, the profile counts the second, "GeneFull" (`--icols-mtx 2`, the column number counted from 1). The first, "Gene", counts only uniquely and confidently mapped transcripts; see the matrix description above.

A **profile** is the set of defaults `run_together` uses for one platform: where it looks for files, which columns it reads, and which models it trains.

---

## Configuration

No config file is needed: the Seq-Scope profile already sets the units, the count column and the `xy.png` image.

To change one of those settings, replace the profile's `ingest.extra_flags` list in a config file. A list in a config replaces the profile's list as a whole, so restate every flag you want to keep. For example, to count the "Gene" column instead of "GeneFull":

```bash
cat > seqscope_gene.json <<'EOF'
{ "ingest": { "extra_flags": ["--units-per-um 1000", "--icols-mtx 1", "--sge-visual"] } }
EOF
```

Add `--config seqscope_gene.json` to the command below to use it. A flag of the profile that your list leaves out is named in a `WARNING: --config ingest.extra_flags replaces the platform profile's list, ...`. The scale is easier to change: `--units-per-um` on the command line replaces the profile's `--units-per-um 1000`.

{%
  include-markdown "../../../includes/includemd_vigenettes_run_together_defaults.md"
%}

---

## Command

Run the pipeline, either with a local [installation](../../installation.md) (activate the environment where `CartLoader` is installed first) or with the [Docker image](../quickstart/run_in_docker.md):

=== "Locally"

    ```bash
    cartloader run_together \
      --platform seqscope \
      --in-dir ./raw \
      --out-dir ./out/seqscope_hippo \
      --id seqscope_hippo \
      --width 18 \
      --n-factor 6,12 \
      --threads 4 -j 4
    ```

=== "Docker"

    ```bash
    docker run --rm -v ${work_dir}:/data hyunminkang/cartloader:latest \
      run_together \
      --platform seqscope \
      --in-dir /data/raw \
      --out-dir /data/out/seqscope_hippo \
      --id seqscope_hippo \
      --width 18 \
      --n-factor 6,12 \
      --threads 4 -j 4
    ```

| Option | Stage | Meaning |
|---|---|---|
| `--platform seqscope` | all | Use the [Seq-Scope profile](../../reference/platforms/seqscope.md): MEX input, nanometer coordinates, the "GeneFull" count, `xy.png`. |
| `--in-dir ./raw` | `ingest` | The MEX directory itself, holding `barcodes.tsv.gz`, `features.tsv.gz` and `matrix.mtx.gz`. |
| `--out-dir ./out/seqscope_hippo` | all | Where every output goes. |
| `--id seqscope_hippo` | `cartload` | The sample ID, used to name the packaged directory and the catalog. Avoid spaces. Because it equals the `--out-dir` basename, the packaged directory is `cartl/seqscope_hippo/`. |
| `--width 18` | `ficture-hex` | Hexagon width in µm used to train the factor models (profile default: `12`). Comma-separate several widths to train one set of models per width. |
| `--n-factor 6,12` | `ficture-hex` | Number of factors per model; one model per width and factor count, here two models named `t18_f6` and `t18_f12` (profile default: `12,24,48`). |
| `--threads 4` | all | Threads used by each job (default: `4`). |
| `-j 4` | all | Number of jobs run in parallel (default: `1`). |

This starter uses one width and two small factor counts on a small region, so it trains fewer and smaller models than the profile default. These are the starter's settings, not a recommendation. For your own data start from the profile defaults; see [Choosing `--width` and `--n-factor`](../concepts.md#choosing-width-and-n-factor).

Add `--dry-run` to print every stage command without running anything. When the run is interrupted, run the same command again: finished stages are skipped.

---

## Check Your Run

{%
  include-markdown "../../../includes/includemd_vigenettes_check_run.md"
%}

For this dataset, open `out/seqscope_hippo/tsv/seqscope_hippo/xy.png` first. It shows every molecule position at 1 µm per pixel, so its width and height in pixels are the size of the region in µm. You should see the outline of the hippocampus. An image that is far too small or far too large for the region means the units are wrong. To check only this step before running FICTURE, add `--only ingest` to the command, look at the image, then run the command again without `--only`.

---

## Outputs

Everything is written under `--out-dir`: `tsv/` (the converted molecules), `fic/` (the factor results), `mk/` (the done flags) and `cartl/` (the packaged directory). [Understanding Your Results](../results.md#where-everything-is) shows the full layout.

The result to deploy is `out/seqscope_hippo/cartl/seqscope_hippo/`: a `catalog.yaml` and the files it lists. Because this run has no cells and no images, it holds these layers:

| Layer in CartoScope | Files in `cartl/seqscope_hippo/` |
|---|---|
| SGE overview (all molecules as a gray image, dark and light versions) | `sge-mono-dark.pmtiles`, `sge-mono-light.pmtiles` |
| Molecules, searchable by gene | `genes_all.pmtiles` and `genes_bin*.pmtiles` (genes split into up to `--bin-count` files, default 500) |
| Factors on hexagons, one per model | `t18-f6.pmtiles`, `t18-f12.pmtiles` |
| Decoded factor image, one per model | `t18-f6-pixel-pixel-raster.pmtiles`, `t18-f12-pixel-pixel-raster.pmtiles` |
| Factor UMAP, one per model | `t18-f6-umap.pmtiles`, `t18-f12-umap.pmtiles` |
| Factor tables (top genes, colors, differential expression) | `t18-f*-info.tsv`, `t18-f*-rgb.tsv`, `t18-f*-bulk-de.tsv`, `t18-f*-model.tsv` |

??? note "Files to open in `fic/` (model `t18_f12` shown)"

    ```
    fic/t18_f12.factor.info.html                             # table of factors: top genes, abundance
    fic/t18_f12.umap.png                                     # UMAP of the hexagons, colored by factor
    fic/t18_f12.umap.single.prob.png                         # one UMAP panel per factor
    fic/samples/seqscope_hippo/seqscope_hippo.t18_f12_pixel.png               # decoded factor image of the tissue
    fic/samples/seqscope_hippo/seqscope_hippo.t18_f12_pixel.factor.info.html  # factor table after decoding
    ```

See [Understanding Your Results](../results.md) for what each file means and how to read a factor table.

---

## Viewing

{%
  include-markdown "../../../includes/includemd_vigenettes_output_seqscope.md"
%}

## Publishing

{%
  include-markdown "../../../includes/includemd_vigenettes_publish.md"
%}


---

## Full Run on Standard Seq-Scope Output { #full-run }

The starter above is a hippocampus crop of a Seq-Scope MEX directory. This section is the run for a whole section as the current, NovaSeq-based Seq-Scope protocol delivers it: the **spatial gene expression (SGE) MEX directory written by [NovaScope](https://seqscope.github.io/NovaScope/)**, with an optional H&E and the spatial-barcode image, run with `--platform seqscope`. A second route reads NovaScope's raw per-molecule TSV instead of the MEX. No full section is hosted with these tutorials. The commands below were checked with `--dry-run` on small mock files with the standard names (not on a full NovaScope output); the Seq-Scope row of [Known Gaps](../../faq/known_gaps.md#platforms) still applies.

### Expected Directory

The files and columns the profile reads are listed on the platform page: [Seq-Scope: Expected Input](../../reference/platforms/seqscope.md#expected-input).

```text
${work_dir}/seqscope/sample1/
├── mex/                              <- --in-dir: the MEX directory itself, not its parent
│   ├── barcodes.tsv.gz               spatial barcodes, X and Y in nm (columns 6 and 7)
│   ├── features.tsv.gz               gene id and symbol
│   └── matrix.mtx.gz                 five counts per gene and barcode
├── HE.tif                            optional: an H&E that is already georeferenced
└── sample1.sge_match_sbcd.png        optional: the spatial-barcode image (<DATAID>.sge_match_sbcd.png)
```

Where the MEX directory sits inside a NovaScope output tree is not stated here; copy or link it, or point `--in-dir` at it wherever it is. The H&E and the barcode image have no standard name, so they are always named with `--image`. Renamed or uncompressed MEX files, coordinates in µm, or a one-column matrix are covered under [If your data is not in the standard layout](../../reference/platforms/seqscope.md#if-your-data-is-not-in-the-standard-layout).

### Command for the Full Run

=== "Locally"

    ```bash
    cartloader run_together \
      --platform seqscope \
      --in-dir ./seqscope/sample1/mex \
      --image type=hne,source=./seqscope/sample1/HE.tif \
      --image type=sbcd,source=./seqscope/sample1/sample1.sge_match_sbcd.png \
      --out-dir ./out/sample1 \
      --id sample1 \
      --threads 8 -j 8
    ```

=== "Docker"

    ```bash
    docker run --rm -v ${work_dir}:/data hyunminkang/cartloader:latest \
      run_together \
      --platform seqscope \
      --in-dir /data/seqscope/sample1/mex \
      --image type=hne,source=/data/seqscope/sample1/HE.tif \
      --image type=sbcd,source=/data/seqscope/sample1/sample1.sge_match_sbcd.png \
      --out-dir /data/out/sample1 \
      --id sample1 \
      --threads 8 -j 8
    ```

Replace `sample1.sge_match_sbcd.png` with the name of your barcode image (the barcode image is named `<DATAID>.sge_match_sbcd.png`), and leave out either `--image` line if you do not have that image. The run trains three models, `t12_f12`, `t12_f24` and `t12_f48`, and packages the result in `out/sample1/cartl/sample1/`.

| Option | Value here | Why this value, and where it comes from |
|---|---|---|
| `--platform` | `seqscope` | Selects the Seq-Scope profile (`assets/run_together_profiles/seqscope.json`). Ingest runs `sge_convert` with the `seqscope` preset and passes `--in-dir` as `--in-mex` (`ingest.in_dir_flag`). |
| (units) | `--units-per-um 1000` | Set in the profile's `ingest.extra_flags`: NovaScope writes coordinates in nanometers. To change the scale, give `--units-per-um`; it replaces this value ([Coordinates and count columns](../../reference/platforms/seqscope.md#coordinates-and-count-columns)). |
| (count column) | `--icols-mtx 2` | Also in `ingest.extra_flags`: the second of the five counts, "GeneFull", which counts every transcript assigned to the gene. `--icols-mtx 1` would count "Gene", the uniquely and confidently mapped ones. |
| (`xy.png`) | `--sge-visual` | Also in `ingest.extra_flags`: ingest draws the molecule picture. |
| `--in-dir` | the MEX directory | Planning checks only that it is a directory; the three files are opened when ingest runs. |
| `--image type=hne` | `HE.tif` | The profile treats images as already georeferenced (`image_defaults.georeferenced: true`): the corner coordinates stored in the TIF are kept, and only a coordinate system is assigned. For an H&E without a geotransform, add `georeferenced=false,georef_plain=true,um_per_pixel=<µm per pixel>` ([Images](../../reference/platforms/seqscope.md#images)). |
| `--image type=sbcd` | the barcode image | The `sbcd` image type places the picture at 1 µm per pixel from the origin, the scale and origin of the transcript coordinates, and makes black pixels transparent. |
| `--out-dir`, `--id` | `./out/sample1`, `sample1` | The id names `tsv/sample1/` and, because it equals the last part of `--out-dir`, the packaged directory `cartl/sample1/`. Default id: `rep1`. |
| `--threads`, `-j` | `8`, `8` | A whole section is much larger than the starter. Up to `-j` × `--threads` cores are used; set them for your machine (defaults `4` and `1`). |
| `--width`, `--n-factor` | not given: `12` and `12,24,48` | The defaults of every profile. See [Choosing `--width` and `--n-factor`](../concepts.md#choosing-width-and-n-factor). |
| `--min-ct-per-unit-hexagon` | not given: `50` | The global default; the Seq-Scope profile does not change it. |

### Cells and Images from a Standard Output

| Layer | Made from | How it is found and used |
|---|---|---|
| Molecules and factor models | the MEX directory | `--in-dir`; `sge_convert` writes `tsv/sample1/transcripts.unsorted.tsv.gz` (`X`, `Y` in µm, `gene`, `count`) and `xy.png`. Records at exactly (0, 0), reads that did not map to a position, are removed. |
| Cells | none | Seq-Scope has no cell segmentation. The profile has no cell analysis (`cell_analyses: []`), so no cell stage is planned and no warning is printed. |
| H&E | `HE.tif` | Only because it is named with `--image`; written as `hne.pmtiles`. |
| Barcode image | `sample1.sge_match_sbcd.png` | Only because it is named with `--image`; written as `sbcd.pmtiles`. |

`cartl/sample1/` then holds the molecule layers, the three factor models and the two image layers. To publish the molecules and images without factors, add `--no-ficture` ([Hosting without FICTURE](../../reference/platforms/seqscope.md#hosting-without-ficture)).

### From the Raw Per-molecule TSV

The profile also accepts a raw per-molecule table instead of the MEX directory: tab-separated, with the header `#lane tile X Y gene_id gene gn gt spl unspl ambig` and X, Y in nanometers. Give it with `--raw-transcript` in place of `--in-dir`:

```bash
cartloader run_together \
  --platform seqscope \
  --raw-transcript ./seqscope/sample1/molecules.tsv.gz \
  --colname-transcript-count gt \
  --out-dir ./out/sample1_tsv \
  --id sample1 \
  --threads 8 -j 8
```

The profile's units (1000 per µm) and `xy.png` apply on this route too; `--icols-mtx` has no effect here. The count column defaults to `gn` ("Gene"), so `--colname-transcript-count gt` counts "GeneFull", the same column as the MEX route. Rows whose `lane`, `tile`, `X` or `Y` is 0 (reads that failed to map) are dropped. `molecules.tsv.gz` stands for your file: which NovaScope step writes this table, and under what name, is not stated here ([Known Gaps](../../faq/known_gaps.md#platforms)). Add the same `--image` options as above for the images.

### Several Sections

A tab-separated sample sheet with one MEX directory per row (or a `raw_transcript` column for the TSV route), and an image sheet keyed by `sample`:

```text
id       in_dir
sample1  /data/seqscope/sample1/mex
sample2  /data/seqscope/sample2/mex
```

```text
sample   type  source
sample1  hne   /data/seqscope/sample1/HE.tif
sample1  sbcd  /data/seqscope/sample1/sample1.sge_match_sbcd.png
sample2  hne   /data/seqscope/sample2/HE.tif
sample2  sbcd  /data/seqscope/sample2/sample2.sge_match_sbcd.png
```

```bash
cartloader run_together \
  --platform seqscope \
  --samples seqscope_samples.tsv \
  --images seqscope_images.tsv \
  --out-dir ./out/seqscope_joint \
  --threads 8 -j 8
```

Both sheets are tab-separated with a header (aligned with spaces here for display). Give absolute paths; the example shows them as seen inside the Docker container (`/data` is the mounted work directory). One shared model is trained on all sections, and each gets its own packaged directory (`cartl/seqscope_joint-sample1/`, ...) next to `multi-catalog.yaml`. A `geojson` column restricts a section to a region ([Several samples](../../reference/platforms/seqscope.md#several-samples-sample-sheet)).

### Checks

1. Before anything else, `ls ./seqscope/sample1/mex` must list the three files: the dry run does not open them, so a wrong folder (for example the parent of the MEX) shows up only when ingest runs.
2. Add `--dry-run`. The ingest line must read `sge_convert --platform seqscope ... --in-mex <your MEX directory> --units-per-um 1000 --icols-mtx 2 --sge-visual` (raw route: `--in-csv <your TSV> --csv-colname-count gt ...`). The H&E line is `image_png2pmtiles ... --georeference --georef-detect gtiff`; the barcode line ends `--georef-plain --um-per-pixel 1 --nodata 0`.
3. Run with `--only ingest`, then open `tsv/sample1/xy.png` (1 µm per pixel, so its size in pixels is the section size in µm) and check that `transcripts.unsorted.tsv.gz` has more than a header line: an empty table means the matrix has a different number of count columns ([File contents](../../reference/platforms/seqscope.md#file-contents)).
4. Run the command again without `--only` and go through [Check your run](#check-your-run) above, with `sample1` as the id. In CartoScope, the H&E and the barcode image should line up with the molecules.

---

## Next Steps

- [Understanding Your Results](../results.md): what each output file is and what to open first.
- [Customizing a Run](../customize.md): changing filters, models and packaging.
- [Seq-Scope platform page](../../reference/platforms/seqscope.md): the profile's defaults, the raw-TSV route, multi-sample runs, and histology images.
- [Multiple samples](../pipelines/run_together_multi.md): a joint model over several samples.
- [Troubleshooting](../../faq/troubleshooting.md): when a run fails.
- How these defaults are set: every key of the Seq-Scope profile, what it does and why, and the same run written as a generic config, in [How Each Platform Is Configured](../../reference/platform_profiles.md#seqscope).

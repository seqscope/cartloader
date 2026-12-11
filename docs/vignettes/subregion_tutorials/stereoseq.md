# Stereo-seq Starter Tutorial

This tutorial runs the full `CartLoader` analysis on a small piece of [Stereo-seq](https://www.bgi.com/global/service/spatial-transcriptome-stereo-seq) data, from the raw table of molecule counts to a packaged dataset in the format CartoScope reads, with a single [`run_together`](../../reference/run_together.md) command.

The input data represents the mouse hippocampus. For demonstration purposes, we selected an adult mouse brain coronal section from the official release and extracted only the hippocampus region. The full-section data comes from the [MOSTA](https://db.cngb.org/stomics/mosta/download/) project.

New to the terms used here (SGE, factor, hexagon, decoding, catalog)? Read [How the Pipeline Works](../concepts.md) first; this page explains each term briefly where it is first used.

The page has two parts. The quick starter runs one cropped text GEM file with the generic profile. The [full run](#full-run) at the end gives the complete command for a whole SAW output (`.gef` files and registered stain images) with the Stereo-seq profile, `--platform stereoseq`, and the command for a text GEM written by a current SAW version, which the starter command does not fit ([A text GEM instead of GEF files](#a-text-gem-instead-of-gef-files)).

---

## What This Run Does

One `run_together` command runs these stages in order and skips, on a rerun, the ones that already finished. Each stage is explained in [How the Pipeline Works](../concepts.md#at-a-glance).

- **`ingest`**: reads the X, Y, gene and count columns of the Stereo-seq table, divides the coordinates by 2 to put them in µm, drops control features, and writes CartLoader's standard molecule table (the **SGE**, spatial gene expression: one row per position and gene with `X`, `Y`, `gene`, `count`). With the config below it also draws `xy.png`, a picture of every molecule position.
- **`ficture-hex`**: finds spatial factors with FICTURE. It trains one model per hexagon width and factor count (here `t18_f6` and `t18_f12`), decodes every molecule with each model, and draws a UMAP.
- **`ficture-cells`**: not run. This table has no cell IDs, so the analysis stays at the pixel level.
- **`cartload`**: packages the molecules and the results as PMTiles files with a `catalog.yaml`, the form CartoScope reads.
- **`upload`**: only when you ask for it with `--s3-upload` (see [Viewing](#viewing) below).

This starter uses a small example file. The files, columns and units that the profile expects from a full SAW output are listed on the platform page: [Stereo-seq: Expected Input](../../reference/platforms/stereoseq.md#expected-input).

Some stage settings cannot be changed from `run_together`, for example the number of training epochs, the random seed and the color map of the factor models. The full list is in [Customizing a Run](../customize.md#settable).

---

## Inputs

### Download

Download the example data, hosted on Zenodo ([10.5281/zenodo.17953582](https://doi.org/10.5281/zenodo.17953582)), into a work directory:

```bash
work_dir=/path/to/work/directory        # replace with your work directory
mkdir -p ${work_dir} && cd ${work_dir}
wget https://zenodo.org/records/17953582/files/stereoseq_starter.raw.tar.gz
# or, without wget: curl -L -O https://zenodo.org/records/17953582/files/stereoseq_starter.raw.tar.gz
tar --strip-components=1 -zxvf stereoseq_starter.raw.tar.gz   # extracts input.tsv.gz
```

### Input Format

{%
  include-markdown "../../../includes/includemd_vigenettes_inputformat_stereoseq.md"
%}

The starter file is a single text GEM file, not the SAW output of a full run. The [Stereo-seq profile](../../reference/platforms/stereoseq.md) (`--platform stereoseq`) reads SAW `.gef` files and needs the SAW program to unpack them, so a text GEM file like this one goes through the [generic profile](../../reference/platforms/generic.md) (`--platform generic`) instead. A **profile** is the set of defaults `run_together` uses for one platform: where it looks for files, which columns it reads, and which models it trains.

### Coordinate Units

FICTURE and CartoScope work in micrometers, so the ingest stage must know how many coordinate units make one µm (`--units-per-um`).

The coordinates in this file are DNB positions on the capture chip. According to the [Stereo-seq paper](https://doi.org/10.1016/j.cell.2022.04.003), spots are about 220 nm in diameter with a center-to-center distance of about 500 nm. One coordinate unit is therefore 0.5 µm, and `--units-per-um 2` converts the coordinates to µm. See [How do I define scaling?](../../faq/define_units_per_um.md) for other platforms.

---

## Configuration

The generic profile does not draw the `xy.png` check image. Turn it on with a one-line config file in the work directory, so you can confirm the coordinates came out right before you look at the factors:

```bash
cat > stereoseq_starter.json <<'EOF'
{ "ingest": { "extra_flags": ["--sge-visual"] } }
EOF
```

`ingest.extra_flags` is a list of extra options passed unchanged to the ingest stage (`sge_convert`); `--sge-visual` writes `tsv/<id>/xy.png`. The config is optional: leave out `--config` below and the run is the same apart from the missing image.

{%
  include-markdown "../../../includes/includemd_vigenettes_run_together_defaults.md"
%}

---

## Command

Run the pipeline, either with a local [installation](../../installation.md) (activate the environment where `CartLoader` is installed first) or with the [Docker image](../quickstart/run_in_docker.md):

=== "Locally"

    ```bash
    cartloader run_together \
      --platform generic \
      --raw-transcript ./input.tsv.gz \
      --config stereoseq_starter.json \
      --colname-transcript-x x \
      --colname-transcript-y y \
      --colname-transcript-feature geneID \
      --colname-transcript-count MIDCounts \
      --units-per-um 2 \
      --out-dir ./out/stereoseq_hippo \
      --id stereoseq_hippo \
      --width 18 \
      --n-factor 6,12 \
      --threads 4 -j 4
    ```

=== "Docker"

    ```bash
    docker run --rm -v ${work_dir}:/data hyunminkang/cartloader:latest \
      run_together \
      --platform generic \
      --raw-transcript /data/input.tsv.gz \
      --config /data/stereoseq_starter.json \
      --colname-transcript-x x \
      --colname-transcript-y y \
      --colname-transcript-feature geneID \
      --colname-transcript-count MIDCounts \
      --units-per-um 2 \
      --out-dir /data/out/stereoseq_hippo \
      --id stereoseq_hippo \
      --width 18 \
      --n-factor 6,12 \
      --threads 4 -j 4
    ```

| Option | Stage | Meaning |
|---|---|---|
| `--platform generic` | all | Use the [generic profile](../../reference/platforms/generic.md) for a plain transcript table. |
| `--raw-transcript ./input.tsv.gz` | `ingest` | The GEM file (SAW's text table of counts per gene and chip position) to convert to the SGE. |
| `--config stereoseq_starter.json` | `ingest` | The config file written above; turns on `xy.png`. |
| `--colname-transcript-x x`, `--colname-transcript-y y` | `ingest` | The coordinate columns. |
| `--colname-transcript-feature geneID` | `ingest` | The gene column. In this MOSTA file `geneID` holds gene symbols (e.g. `0610005C13Rik`), which is what the feature filters and CartoScope expect. |
| `--colname-transcript-count MIDCounts` | `ingest` | The count column: the number of UMIs (MIDs) for this gene at this spot. Without it, every row would count as one molecule. This older file has no `ExonCount` column, which the `bgi_stereoseq` preset and the Stereo-seq profile count instead (the exonic subset of the MIDs). |
| `--units-per-um 2` | `ingest` | Coordinate units per µm (see [Coordinate units](#coordinate-units)). |
| `--out-dir ./out/stereoseq_hippo` | all | Where every output goes. |
| `--id stereoseq_hippo` | `cartload` | The sample ID, used to name the packaged directory and the catalog. Avoid spaces. Because it equals the `--out-dir` basename, the packaged directory is `cartl/stereoseq_hippo/`. |
| `--width 18` | `ficture-hex` | Hexagon width in µm used to train the factor models (profile default: `12`). Comma-separate several widths to train one set of models per width. |
| `--n-factor 6,12` | `ficture-hex` | Number of factors per model; one model per width and factor count, here two models named `t18_f6` and `t18_f12` (profile default: `12,24,48`). |
| `--threads 4` | all | Threads used by each job (default: `4`). |
| `-j 4` | all | Number of jobs run in parallel (default: `1`). |

This starter uses one width and two small factor counts on a small region, so it trains fewer and smaller models than the profile default. These are the starter's settings, not a recommendation. For your own data start from the profile defaults; see [Choosing `--width` and `--n-factor`](../concepts.md#choosing-width-and-n-factor).

Add `--dry-run` to print every stage command without running anything. When the run is interrupted, run the same command again: finished stages are skipped.

!!! note "Expected warning"
    The run starts with `WARNING: no cell-level analysis is planned (cell analysis 'cartloader' skipped)`. That is expected: the generic profile can analyze cells, but this table has no cell-ID column, so the run stays at the pixel level.

---

## Check Your Run

{%
  include-markdown "../../../includes/includemd_vigenettes_check_run.md"
%}

For this dataset, open `out/stereoseq_hippo/tsv/stereoseq_hippo/xy.png` first. It shows every molecule position at 1 µm per pixel, so its width and height in pixels are the size of the tissue region in µm. You should see the outline of the hippocampus. An image that is far too small or far too large for the region means `--units-per-um` is wrong. To check only this step before running FICTURE, add `--only ingest` to the command, look at the image, then run the command again without `--only`.

---

## Outputs

Everything is written under `--out-dir`: `tsv/` (the converted molecules), `fic/` (the factor results), `mk/` (the done flags) and `cartl/` (the packaged directory). [Understanding Your Results](../results.md#where-everything-is) shows the full layout.

The result to deploy is `out/stereoseq_hippo/cartl/stereoseq_hippo/`: a `catalog.yaml` and the files it lists. Because this run has no cells and no images, it holds these layers:

| Layer in CartoScope | Files in `cartl/stereoseq_hippo/` |
|---|---|
| SGE overview (all molecules as a gray image, dark and light versions) | `sge-mono-dark.pmtiles`, `sge-mono-light.pmtiles` |
| Molecules, searchable by gene | `genes_all.pmtiles` and `genes_bin*.pmtiles` (genes split into up to `--bin-count` files, default 500) |
| Factors on hexagons, one per model | `t18-f6.pmtiles`, `t18-f12.pmtiles` |
| Decoded factor image, one per model | `t18-f6-pixel-pixel-raster.pmtiles`, `t18-f12-pixel-pixel-raster.pmtiles` |
| Factor UMAP, one per model | `t18-f6-umap.pmtiles`, `t18-f12-umap.pmtiles` |
| Factor tables (top genes, colors, differential expression) | `t18-f*-info.tsv`, `t18-f*-rgb.tsv`, `t18-f*-bulk-de.tsv`, `t18-f*-model.tsv` |

??? note "Files to open in `fic/` (model `t18_f12` shown)"

    ```
    fic/t18_f12.factor.info.html                               # table of factors: top genes, abundance
    fic/t18_f12.umap.png                                       # UMAP of the hexagons, colored by factor
    fic/t18_f12.umap.single.prob.png                           # one UMAP panel per factor
    fic/samples/stereoseq_hippo/stereoseq_hippo.t18_f12_pixel.png               # decoded factor image of the tissue
    fic/samples/stereoseq_hippo/stereoseq_hippo.t18_f12_pixel.factor.info.html  # factor table after decoding
    ```

See [Understanding Your Results](../results.md) for what each file means and how to read a factor table.

---

## Viewing

{%
  include-markdown "../../../includes/includemd_vigenettes_output_stereoseq.md"
%}

## Publishing

{%
  include-markdown "../../../includes/includemd_vigenettes_publish.md"
%}


---

## Full Run on Standard Stereo-seq Output { #full-run }

The starter above is one older text GEM run with the generic profile. This section is the run for the output most Stereo-seq users have: the **SAW output of one chip**, with its binary `.gef` files and registered stain images, run with the dedicated profile, `--platform stereoseq`. No full SAW output is hosted with these tutorials. The commands below were checked with `--dry-run` on empty mock files with the standard suffixes and a stand-in `saw` program (not on real GEF files); the Stereo-seq row of [Known Gaps](../../faq/known_gaps.md#platforms) still applies.

### Expected Directory

The files of one chip share a name prefix. The suffixes, columns and units the profile relies on are listed on the platform page: [Stereo-seq: Expected Input](../../reference/platforms/stereoseq.md#expected-input).

```text
${work_dir}/stereoseq/C01/            any folder; only the shared prefix matters
├── C01.tissue.gef                    required: every molecule, on the 0.5 µm DNB grid
├── C01.cellbin.gef                   optional: SAW's cell segmentation
├── C01_HE_regist.tif                 optional: registered H&E (RGB)
├── C01_ssDNA_regist.tif              optional: registered ssDNA stain
├── C01_DAPI_regist.tif               optional: registered DAPI stain
└── any other file                    ignored
```

`C01` stands for your chip name. The files must be unpacked (a `.tissue.gef.gz` is not found). You also need a SAW version that has the `convert gef2gem` subcommand, because only SAW can read a GEF. Which SAW versions write which files, and where they sit in a SAW output folder, is not stated here; point `--in-prefix` at wherever your files are.

### Command for the Full Run

=== "Locally"

    ```bash
    cartloader run_together \
      --platform stereoseq \
      --in-prefix ./stereoseq/C01/C01 \
      --saw /path/to/saw \
      --out-dir ./out/C01 \
      --id C01 \
      --threads 8 -j 8
    ```

=== "Docker"

    ```bash
    docker run --rm -v ${work_dir}:/data -v /path/to/saw_folder:/saw \
      hyunminkang/cartloader:latest \
      run_together \
      --platform stereoseq \
      --in-prefix /data/stereoseq/C01/C01 \
      --saw /saw/saw \
      --out-dir /data/out/C01 \
      --id C01 \
      --threads 8 -j 8
    ```

    The repository `Dockerfile` does not install SAW, so the second `-v` mounts the folder that holds your `saw` program, and `--saw` gives its path inside the container. Whether a given SAW build runs inside the CartLoader image has not been verified.

No config file is needed. The run trains three models, `t12_f12`, `t12_f24` and `t12_f48`, and packages the result in `out/C01/cartl/C01/`.

| Option | Value here | Why this value, and where it comes from |
|---|---|---|
| `--platform` | `stereoseq` | Selects the Stereo-seq profile (`assets/run_together_profiles/stereoseq.json`). Its ingest (`ingest.method: stereoseq`) first runs `saw convert gef2gem --bin-size 1` to expand the `.tissue.gef` into a text bin1 GEM, then `sge_convert` with the `bgi_stereoseq` preset. The GEM is deleted after it has been read. |
| (columns) | `geneName`, `ExonCount` | Set by the profile (`ingest.csv_colnames`): gene symbols, which CartoScope displays and the gene filters match, and the exonic MID count; rows with `ExonCount` 0 are dropped. To count all MIDs instead, add `--colname-transcript-count MIDCount` ([Counts and gene names](../../reference/platforms/stereoseq.md#counts-and-gene-names)). |
| (units) | `units_per_um` 2 | Set by the profile (`ingest.units_per_um`): DNB spots are 0.5 µm apart, so 2 coordinate units make 1 µm. |
| (comment lines) | `--csv-comment` | Set by the profile (`ingest.extra_flags`): a SAW GEM starts with `#` lines, which this skips. |
| `--in-prefix` | `./stereoseq/C01/C01` | The shared path and name stem, not the folder. The profile adds the suffixes `.tissue.gef`, `.cellbin.gef` (`roles.gef`, `roles.cellbin_gef`) and `_HE_regist.tif`, `_ssDNA_regist.tif`, `_DAPI_regist.tif` (`images`). There is no `--raw-transcript` on this platform. |
| `--saw` | the SAW program | Required whenever a GEF is converted; without it planning stops with `converting the .gef inputs for sample ... needs the SAW binary`. |
| `--out-dir`, `--id` | `./out/C01`, `C01` | The id names `tsv/C01/` and, because it equals the last part of `--out-dir`, the packaged directory `cartl/C01/`. Default id: `rep1`. |
| `--threads`, `-j` | `8`, `8` | A whole chip is much larger than the starter. Up to `-j` × `--threads` cores are used; set them for your machine (defaults `4` and `1`). |
| `--width`, `--n-factor` | not given: `12` and `12,24,48` | The defaults of every profile. See [Choosing `--width` and `--n-factor`](../concepts.md#choosing-width-and-n-factor). |
| `--min-ct-per-unit-hexagon` | not given: `50` | The global default; the Stereo-seq profile does not change it. |

### Cells and Images from a Standard SAW Output

| Layer | Made from | How it is found and used |
|---|---|---|
| Molecules and factor models | `C01.tissue.gef` | `<prefix>.tissue.gef`; SAW makes the bin1 GEM, `sge_convert` writes `tsv/C01/transcripts.unsorted.tsv.gz` (`X`, `Y` in µm, `gene`, `count`). |
| `cartloader` cells: cell points, cell-based pixel image, UMAP | `C01.cellbin.gef` | `<prefix>.cellbin.gef`; SAW makes a cell-bin GEM, `convert_stereoseq_cellbin` turns it into `tsv/C01/cellbin.tsv` (`X Y gene count cell_id`), the sample's `cell_tsv`, which the cell stage reads (`--tsv-list`). Cell centers come from the same step. There are **no cell outlines** on this platform. The conversion fails the run if fewer than half of the pixel-level genes appear in the cell-bin GEM, and stops on a non-zero `#OffsetX`/`#OffsetY`. Without the file: `WARNING: no cell-level analysis is planned`, and the run stays at the pixel level. |
| H&E | `C01_HE_regist.tif` | Suffix `_HE_regist.tif`; placed at 0.5 µm per pixel from the origin (`--georef-plain --um-per-pixel 0.5`); written as `hne.pmtiles`. A 16-bit H&E needs a rescale range ([Images](../../reference/platforms/stereoseq.md#images)). |
| ssDNA | `C01_ssDNA_regist.tif` | Suffix `_ssDNA_regist.tif`; 2 pixels per µm (`image_defaults.um_per_pixel` 0.5), colored `F0F0F0`; `ssdna.pmtiles`. |
| DAPI | `C01_DAPI_regist.tif` | Suffix `_DAPI_regist.tif`; 2 pixels per µm, colored `0F73E6`; `dapi.pmtiles`. |

A missing optional image is skipped with no message. `cartl/C01/` then holds the molecule layers, the three factor models, the `cartloader-*` cell files (without `cartloader-boundaries.pmtiles`), and one image layer per stain found.

### Several Chips

A tab-separated sheet with one prefix per row:

```text
id   in_prefix
C01  /data/stereoseq/C01/C01
C02  /data/stereoseq/C02/C02
```

```bash
cartloader run_together \
  --platform stereoseq \
  --samples stereoseq_samples.tsv \
  --saw /path/to/saw \
  --out-dir ./out/stereoseq_joint \
  --threads 8 -j 8
```

Give absolute paths; the example shows them as seen inside the Docker container (`/data` is the mounted work directory). Each chip is converted on its own, one shared model is trained on all of them, and each chip gets its own packaged directory (`cartl/stereoseq_joint-C01/`, ...) next to `multi-catalog.yaml`, with its own images. A `gef` or `cellbin_gef` column overrides the file found from `in_prefix` ([Several samples](../../reference/platforms/stereoseq.md#several-samples-sample-sheet)).

### A Text GEM Instead of GEF Files

A GEM written by a current SAW version (`#` comment lines, then the columns `geneID geneName x y MIDCount ExonCount`) needs no SAW program. It runs with the generic profile and the `bgi_stereoseq` ingest preset, which reads the same columns as the Stereo-seq profile:

```bash
cat > gem.json <<'EOF'
{ "ingest": { "sge_platform": "bgi_stereoseq", "units_per_um": 2, "extra_flags": ["--csv-comment", "--sge-visual"] } }
EOF
cartloader run_together --platform generic --config gem.json \
  --raw-transcript ./stereoseq/C01.gem.gz --id C01 --out-dir ./out/C01_gem
```

`--csv-comment` skips the `#` lines; without it ingest stops with `Missing input column(s) (x) in the header of the input file: ['FileFormat=GEMv0.1']`. The starter command does not fit such a file, because the starter is an older GEM with other column names. This route has no cell layers; images can be added with `--image` ([Stereo-seq platform page](../../reference/platforms/stereoseq.md#if-your-data-is-not-in-the-standard-layout)).

### Checks

1. Add `--dry-run` to the command first. Look for `saw convert gef2gem --bin-size 1 --gef .../C01.tissue.gef`, then `sge_convert --platform bgi_stereoseq ... --csv-colname-feature-name geneName --csv-colname-count ExonCount --units-per-um 2.0 --csv-comment`.
2. With a `.cellbin.gef`: `saw convert gef2gem --cellbin-gef ...`, `convert_stereoseq_cellbin ...`, and a `run_ficture2_multi_cells` line with `--tsv-list`. With images: `image_png2pmtiles --in-img .../C01_HE_regist.tif ... --georef-plain --um-per-pixel 0.5` and one `import_image ... --px-per-um-x 2 --px-per-um-y 2` line per stain.
3. Run with `--only ingest`, then compare `tsv/C01/coordinate_minmax.tsv` (the extent in µm) with the size of the tissue. This profile draws no `xy.png`; to get one, add `--config` with `{ "ingest": { "extra_flags": ["--csv-comment", "--sge-visual"] } }` (the list replaces the profile's, so keep `--csv-comment`).
4. Resume with the same command, without `--only`. Do not add `--restart` after ingest has finished: the GEMs are deleted after use, so a restart runs SAW again.
5. Go through [Check your run](#check-your-run) above, with `C01` as the id.

---

## Next Steps

- [Understanding Your Results](../results.md): what each output file is and what to open first.
- [Customizing a Run](../customize.md): changing filters, models and packaging.
- [Stereo-seq platform page](../../reference/platforms/stereoseq.md): running a full SAW output (`.gef` files) with `--platform stereoseq`.
- [Multiple samples](../pipelines/run_together_multi.md): a joint model over several samples.
- [Troubleshooting](../../faq/troubleshooting.md): when a run fails.
- How these defaults are set: every key of the Stereo-seq profile, what it does and why, and the same run written as a generic config, in [How Each Platform Is Configured](../../reference/platform_profiles.md#stereoseq).

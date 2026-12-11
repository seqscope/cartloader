# Pixel-seq Starter Tutorial

This tutorial runs the full `CartLoader` analysis on a small piece of [Pixel-seq](https://doi.org/10.1016/j.cell.2022.10.021) data, from the raw table of molecules to a packaged dataset in the format CartoScope reads, with a single [`run_together`](../../reference/run_together.md) command.

Since the Pixel-seq publication provides spatial gene expression (SGE) data only from the mouse olfactory bulb and parabrachial nucleus, neither of which includes the hippocampus used by the other starter tutorials, this tutorial uses a subregion of the olfactory bulb.

The page has two parts. The quick starter runs this cropped table. The [full run](#full-run) at the end gives the complete command for a whole section in the same table format, with the `pixel_seq` ingest preset, and for several sections together.

New to the terms used here (SGE, factor, hexagon, decoding, catalog)? Read [How the Pipeline Works](../concepts.md) first; this page explains each term briefly where it is first used.

---

## What This Run Does

One `run_together` command runs these stages in order and skips, on a rerun, the ones that already finished. Each stage is explained in [How the Pipeline Works](../concepts.md#at-a-glance).

- **`ingest`**: reads the X, Y and gene columns of the Pixel-seq table, counts each row as one molecule, divides the coordinates by 3.076923 to put them in µm, drops control features, and writes CartLoader's standard molecule table. With the config below it also draws `xy.png`, a picture of every molecule position.
- **`ficture-hex`**: finds spatial factors with FICTURE. It trains one model per hexagon width and factor count (here `t18_f6` and `t18_f12`), decodes every molecule with each model, and draws a UMAP.
- **`ficture-cells`**: not run. This table has no cell IDs, so the analysis stays at the pixel level.
- **`cartload`**: packages the molecules and the results as PMTiles files with a `catalog.yaml`, the form CartoScope reads.
- **`upload`**: only when you ask for it with `--s3-upload` (see [Viewing](#viewing) below).

Pixel-seq has no profile of its own. The table layout the generic profile expects is on the platform page: [Generic: Expected Input](../../reference/platforms/generic.md#expected-input).

Some stage settings cannot be changed from `run_together`, for example the number of training epochs, the random seed and the color map of the factor models. The full list is in [Customizing a Run](../customize.md#settable).

---

## Inputs

### Download

Download the example data, hosted on Zenodo ([10.5281/zenodo.17953582](https://doi.org/10.5281/zenodo.17953582)), into a work directory:

```bash
work_dir=/path/to/work/directory        # replace with your work directory
mkdir -p ${work_dir} && cd ${work_dir}
wget https://zenodo.org/records/17953582/files/pixelseq_starter.raw.tar.gz
# or, without wget: curl -L -O https://zenodo.org/records/17953582/files/pixelseq_starter.raw.tar.gz
tar --strip-components=1 -zxvf pixelseq_starter.raw.tar.gz   # extracts input.tsv.gz
```

### Input Format

{%
  include-markdown "../../../includes/includemd_vigenettes_inputformat_pixelseq.md"
%}

Only three columns matter to `CartLoader`: `xcoord`, `ycoord` (the position) and `geneName` (the gene symbol, which the feature filters and CartoScope expect). Each row is one molecule, identified by its UMI. The `Counts` column counts how often that UMI and gene were observed, which is not a molecule count, so no count column is named and every row counts as one.

Pixel-seq has no dedicated `run_together` profile, so the tab-separated file goes through the [generic profile](../../reference/platforms/generic.md) (`--platform generic`). A **profile** is the set of defaults `run_together` uses for one platform: where it looks for files, which columns it reads, and which models it trains.

### Coordinate Units

FICTURE and CartoScope work in micrometers, so the ingest stage must know how many coordinate units make one µm (`--units-per-um`).

The coordinates are pixels of the gel image. The [Pixel-seq publication](https://doi.org/10.1016/j.cell.2022.10.021) says:

> "Because polonies have varied sizes and shapes, to maximize the feature resolution we developed a base-calling pipeline to determine the major barcode species in each pixel (0.325 × 0.325 µm²) of gel images to construct a spatial barcode map".

One pixel is 0.325 µm, so there are 1/0.325 = 3.076923 coordinate units per µm (see [How do I define scaling?](../../faq/define_units_per_um.md)).

---

## Configuration

The generic profile does not draw the `xy.png` check image. Turn it on with a one-line config file in the work directory, so you can confirm the coordinates came out right before you look at the factors:

```bash
cat > pixelseq_starter.json <<'EOF'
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
      --config pixelseq_starter.json \
      --colname-transcript-x xcoord \
      --colname-transcript-y ycoord \
      --colname-transcript-feature geneName \
      --units-per-um 3.076923 \
      --out-dir ./out/pixelseq_hippo \
      --id pixelseq_hippo \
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
      --config /data/pixelseq_starter.json \
      --colname-transcript-x xcoord \
      --colname-transcript-y ycoord \
      --colname-transcript-feature geneName \
      --units-per-um 3.076923 \
      --out-dir /data/out/pixelseq_hippo \
      --id pixelseq_hippo \
      --width 18 \
      --n-factor 6,12 \
      --threads 4 -j 4
    ```

| Option | Stage | Meaning |
|---|---|---|
| `--platform generic` | all | Use the [generic profile](../../reference/platforms/generic.md) for a plain transcript table. |
| `--raw-transcript ./input.tsv.gz` | `ingest` | The transcript table to convert to SGE. Tab is the default delimiter, so this file needs no delimiter setting. |
| `--config pixelseq_starter.json` | `ingest` | The config file written above; turns on `xy.png`. |
| `--colname-transcript-x xcoord`, `--colname-transcript-y ycoord` | `ingest` | The coordinate columns. |
| `--colname-transcript-feature geneName` | `ingest` | The gene column (gene symbols, not the Ensembl IDs in `geneID`). |
| (no `--colname-transcript-count`) | `ingest` | Every row counts as one molecule. |
| `--units-per-um 3.076923` | `ingest` | Coordinate units per µm (see [Coordinate units](#coordinate-units)). |
| `--out-dir ./out/pixelseq_hippo` | all | Where every output goes. |
| `--id pixelseq_hippo` | `cartload` | The sample ID, used to name the packaged directory and the catalog. Avoid spaces. Because it equals the `--out-dir` basename, the packaged directory is `cartl/pixelseq_hippo/`. |
| `--width 18` | `ficture-hex` | Hexagon width in µm used to train the factor models (profile default: `12`). Comma-separate several widths to train one set of models per width. |
| `--n-factor 6,12` | `ficture-hex` | Number of factors per model; one model per width and factor count, here two models named `t18_f6` and `t18_f12` (profile default: `12,24,48`). |
| `--threads 4` | all | Threads used by each job (default: `4`). |
| `-j 4` | all | Number of jobs run in parallel (default: `1`). |

This starter uses one width and two small factor counts on a small region, so it trains fewer and smaller models than the profile default. These are the starter's settings, not a recommendation. For your own data start from the profile defaults; see [Choosing `--width` and `--n-factor`](../concepts.md#choosing-width-and-n-factor).

Add `--dry-run` to print every stage command without running anything. When the run is interrupted, run the same command again: finished stages are skipped.

!!! note "Expected warning"
    The run starts with `WARNING: no cell-level analysis is planned (cell analysis 'cartloader' skipped)`. That is expected: the generic profile can analyze cells, but this table has no cell-ID column, so the run stays at the pixel level.

!!! tip "Using the Pixel-seq ingest preset instead"
    `sge_convert` has a `pixel_seq` preset whose default columns are `xcoord`, `ycoord` and `geneName`, with no count column and tab as the delimiter. Select it with the config key `ingest.sge_platform` and put the scale there too:

    ```json
    { "ingest": { "sge_platform": "pixel_seq", "units_per_um": 3.076923, "extra_flags": ["--sge-visual"] } }
    ```

    With this config, keep `--platform generic` and drop the three `--colname-transcript-*` options and `--units-per-um` from the command. The other presets are listed in the [Generic tutorial](./generic.md#ingest-presets).

---

## Check Your Run

{%
  include-markdown "../../../includes/includemd_vigenettes_check_run.md"
%}

For this dataset, open `out/pixelseq_hippo/tsv/pixelseq_hippo/xy.png` first. It shows every molecule position at 1 µm per pixel, so its width and height in pixels are the size of the region in µm. You should see the shape of the olfactory bulb subregion. An image that is far too small or far too large for the region means `--units-per-um` is wrong. To check only this step before running FICTURE, add `--only ingest` to the command, look at the image, then run the command again without `--only`.

---

## Outputs

Everything is written under `--out-dir`: `tsv/` (the converted molecules), `fic/` (the factor results), `mk/` (the done flags) and `cartl/` (the packaged directory). [Understanding Your Results](../results.md#where-everything-is) shows the full layout.

The result to deploy is `out/pixelseq_hippo/cartl/pixelseq_hippo/`: a `catalog.yaml` and the files it lists. Because this run has no cells and no images, it holds these layers:

| Layer in CartoScope | Files in `cartl/pixelseq_hippo/` |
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
    fic/samples/pixelseq_hippo/pixelseq_hippo.t18_f12_pixel.png               # decoded factor image of the tissue
    fic/samples/pixelseq_hippo/pixelseq_hippo.t18_f12_pixel.factor.info.html  # factor table after decoding
    ```

See [Understanding Your Results](../results.md) for what each file means and how to read a factor table.

---

## Viewing

{%
  include-markdown "../../../includes/includemd_vigenettes_output_pixelseq.md"
%}

## Publishing

{%
  include-markdown "../../../includes/includemd_vigenettes_publish.md"
%}


---

## Full Run on Standard Pixel-seq Output { #full-run }

The starter above is a crop of one Pixel-seq section. This section is the run for a **whole section in the same per-UMI table format**: the 15 tab-separated columns shown in [Input Format](#input-format), one row per UMI, one file per section. Pixel-seq has no dedicated profile, so the run uses the generic profile with `sge_convert`'s `pixel_seq` ingest preset. No full section is hosted with these tutorials. The column layout is known from the starter crop; the name and size of a full-section file are not, so `section1.tsv.gz` below stands for your file. The commands were checked with `--dry-run` on small mock tables with the starter's header, and the ingest stage was run on one of them.

### Expected Input

One table per section, gzip-compressed or plain, tab-separated, with the header line of the starter file. The generic profile's table rules are on the platform page: [Generic: Expected Input](../../reference/platforms/generic.md#expected-input).

```text
${work_dir}/pixelseq/
├── section1.tsv.gz       header: FOVx FOVy xcoord ycoord UMIs SpatialBarcode MapStrand Chrom Start STARmapping Counts geneID geneName bioType intronRatio
└── section2.tsv.gz       (a second section, for the multi-sample run below)
```

Only `xcoord`, `ycoord` (gel-image pixels, 0.325 µm each) and `geneName` (gene symbols) are read; every row counts as one molecule.

### Configuration for the Full Run

The preset and the scale go in a config file, so the command needs no column options:

```bash
cat > pixelseq.json <<'EOF'
{ "ingest": { "sge_platform": "pixel_seq", "units_per_um": 3.076923, "extra_flags": ["--sge-visual"] } }
EOF
```

### Command for the Full Run

=== "Locally"

    ```bash
    cartloader run_together \
      --platform generic \
      --raw-transcript ./pixelseq/section1.tsv.gz \
      --config pixelseq.json \
      --out-dir ./out/section1 \
      --id section1 \
      --threads 8 -j 8
    ```

=== "Docker"

    ```bash
    docker run --rm -v ${work_dir}:/data hyunminkang/cartloader:latest \
      run_together \
      --platform generic \
      --raw-transcript /data/pixelseq/section1.tsv.gz \
      --config /data/pixelseq.json \
      --out-dir /data/out/section1 \
      --id section1 \
      --threads 8 -j 8
    ```

The run trains three models, `t12_f12`, `t12_f24` and `t12_f48`, and packages the result in `out/section1/cartl/section1/`.

| Option or key | Value here | Why this value, and where it comes from |
|---|---|---|
| `--platform` | `generic` | Pixel-seq has no profile of its own. The generic profile (`assets/run_together_profiles/generic.json`) has no `ingest` block, so ingest runs `sge_convert` with the preset named in `ingest.sge_platform`, or with `--platform generic` when none is named. |
| `ingest.sge_platform` | `pixel_seq` | The `sge_convert` preset for this table: columns `xcoord`, `ycoord`, `geneName`, tab-separated, no count column (each row counts 1). The `Counts` column is how often the UMI and gene were observed, not a molecule count, so it is not used. |
| `ingest.units_per_um` | `3.076923` | One gel-image pixel is 0.325 µm ([Coordinate units](#coordinate-units)), so 1 / 0.325 = 3.076923 coordinate units make 1 µm. The preset sets no scale itself. |
| `ingest.extra_flags` | `["--sge-visual"]` | Draws `tsv/section1/xy.png`; the generic profile does not draw it by default. |
| `--raw-transcript` | the section table | The raw table is converted at ingest. (For the transcripts, `--in-dir` on the generic profile looks only for an already converted `transcripts.tsv.gz`.) |
| `--out-dir`, `--id` | `./out/section1`, `section1` | The id names `tsv/section1/` and, because it equals the last part of `--out-dir`, the packaged directory `cartl/section1/`. Default id: `rep1`. |
| `--threads`, `-j` | `8`, `8` | A whole section is much larger than the starter. Up to `-j` × `--threads` cores are used; set them for your machine (defaults `4` and `1`). |
| `--width`, `--n-factor` | not given: `12` and `12,24,48` | The defaults of every profile. The starter's `--width 18 --n-factor 6,12` were chosen for a small crop. See [Choosing `--width` and `--n-factor`](../concepts.md#choosing-width-and-n-factor). |
| `--min-ct-per-unit-hexagon` | not given: `50` | The global default. |

The command-line form of the same settings, as in the starter, is `--colname-transcript-x xcoord --colname-transcript-y ycoord --colname-transcript-feature geneName --units-per-um 3.076923`; use one form or the other.

### Cells and Images

| Layer | Made from | How it is found |
|---|---|---|
| Molecules and factor models | the section table | `--raw-transcript`; written to `tsv/section1/transcripts.unsorted.tsv.gz` (`X`, `Y` in µm, `gene`, `count`). |
| Cells | none | The table has no cell-id column. The run prints `WARNING: no cell-level analysis is planned (cell analysis 'cartloader' skipped)`; that is expected. |
| Images | none | The generic profile detects no image. An image you have can be added with `--image`, with its scale ([Background Images](../images.md)). |

`cartl/section1/` then holds the molecule layers and the three factor models, as in the starter's [Outputs](#outputs) table but with the default models.

### Several Sections

A tab-separated sample sheet with one table per row in a `raw_transcript` column; the same config applies to every section:

```text
id        raw_transcript
section1  /data/pixelseq/section1.tsv.gz
section2  /data/pixelseq/section2.tsv.gz
```

```bash
cartloader run_together \
  --platform generic \
  --samples pixelseq_samples.tsv \
  --config pixelseq.json \
  --out-dir ./out/pixelseq_joint \
  --threads 8 -j 8
```

Give absolute paths; the example shows them as seen inside the Docker container (`/data` is the mounted work directory). Each section is converted on its own, one shared model is trained on all of them, and each section gets its own packaged directory (`cartl/pixelseq_joint-section1/`, ...) next to `multi-catalog.yaml`. See [Multiple Samples](../pipelines/run_together_multi.md).

### Checks

1. Add `--dry-run` first. The ingest line must read `sge_convert --platform pixel_seq ... --in-csv <your table> --units-per-um 3.076923 --sge-visual`. The dry run does not open the table, so wrong column names show up only when ingest runs.
2. Run with `--only ingest`, then open `tsv/section1/xy.png`: at 1 µm per pixel, its size in pixels is the section size in µm, so a picture about three times too large or too small means the scale is wrong. `transcripts.unsorted.tsv.gz` must start with `X Y gene count`, with gene symbols and every count `1`.
3. Run the command again without `--only` and go through [Check your run](#check-your-run) above, with `section1` as the id.

---

## Next Steps

- [Understanding Your Results](../results.md): what each output file is and what to open first.
- [Customizing a Run](../customize.md): changing filters, models and packaging.
- [Generic tutorial](./generic.md): a table with a cell-ID column, a comma delimiter, and the full list of ingest presets.
- [Generic platform page](../../reference/platforms/generic.md): the generic profile's inputs, cell-level analysis, and a full config.
- [Multiple samples](../pipelines/run_together_multi.md): a joint model over several samples.
- [Troubleshooting](../../faq/troubleshooting.md): when a run fails.
- How these defaults are set: the columns and delimiter of each ingest preset, and the generic profile next to every platform profile, in [How Each Platform Is Configured](../../reference/platform_profiles.md#ingest-presets-of-sge_convert).

# Generic Platform Tutorial

Use the [generic profile](../../reference/platforms/generic.md) (`--platform generic`) for any platform without a dedicated profile, or whenever your data is a plain transcript table: one row per molecule (or per spatial bin and gene) with X, Y, gene, and optionally a count and a cell ID.

To show the workflow on real data, this tutorial treats the [Xenium starter](./xenium.md) table, a small region of the adult mouse brain, as if it came from an unknown platform. It has the typical quirks of a table from another tool: comma-separated, its own column names, no count column, and a cell-ID column. (For actual Xenium data, use the [Xenium profile](../../reference/platforms/xenium.md) instead.)

The whole analysis, from the raw table to a packaged dataset in the format CartoScope reads, runs with a single [`run_together`](../../reference/run_together.md) command. New to the terms used here (SGE, factor, hexagon, decoding, catalog)? Read [How the Pipeline Works](../concepts.md) first; this page explains each term briefly where it is first used.

---

## How Generic Relates to the Platform Profiles

`--platform` selects a **profile**, a JSON file in `assets/run_together_profiles/` that holds every platform-specific setting; the pipeline code treats all platforms alike. `generic` is the profile with the fewest settings, and each of the other eight profiles adds settings to the same code. With those settings in a `--config`, `--platform generic` plans the same run as the platform's own profile (checked for all eight: the dry runs wrote identical Makefiles).

| Setting | `generic` (this tutorial) | What the platform profiles set |
|---|---|---|
| Ingest step | `sge_convert` with the `generic` preset (columns `X`, `Y`, `gene`, tab-separated) | Another `sge_convert` preset (`10x_xenium`, `10x_visium_hd`, `vizgen_merscope`, `illumina`, `bgi_stereoseq`, `seqscope`), or a platform-specific step (`reformat_atera`, `reformat_cosmx`, SAW for Stereo-seq) |
| Input | `--raw-transcript` (or an already-ingested `transcripts.tsv.gz`) | The vendor's output folder, with each file found by its standard name |
| Coordinate unit | 1 unit per µm unless `--units-per-um` is given | Stereo-seq 2, Seq-Scope 1000, Visium HD and Illumina read from their files, CosMx converted by `reformat_cosmx` |
| Cell analysis | only with `--colname-cell`, as below, or a cell matrix in every sample | Runs from the platform's cell files (outlines, centroids, clusters, cell matrix) when they are present |
| Images | none (add them with `--image`) | Morphology or H&E images found automatically on Xenium, Atera and Stereo-seq |
| Factor models and packaging | width 12, factors 12,24,48; 500 gene bins | The same on every platform (only CosMx and Visium HD change one setting each) |

This tutorial does by hand, with `--colname-transcript-*` and a small config, what a profile does for a known platform. [How Each Platform Is Configured](../../reference/platform_profiles.md) shows every profile in full, the reason for each setting, the `--platform generic --config ...` command that reproduces each platform, and how to [write your own profile](../../reference/platform_profiles.md#writing-your-own-profile) once you have settled the options for your data.

---

## What This Run Does

One `run_together` command runs these stages in order and skips, on a rerun, the ones that already finished. Each stage is explained in [How the Pipeline Works](../concepts.md#at-a-glance).

- **`ingest`**: reads the comma-separated table with the column mapping below, counts each row as one molecule, keeps the `cell_id` column, drops control features, writes CartLoader's standard molecule table (the **SGE**, spatial gene expression: one row per molecule with `X`, `Y`, `gene`, `count`), and draws `xy.png`, a picture of every molecule position.
- **`ficture-hex`**: finds spatial factors with FICTURE. It trains one model per hexagon width and factor count (here `t12_f6` and `t12_f12`), decodes every molecule with each model, and draws a UMAP.
- **`ficture-cells`**: runs because `--colname-cell` is given. It groups molecules into cells by `cell_id`, describes each cell with the factors of the largest model (here `t12_f12`), clusters the cells (Leiden clustering), and decodes the tissue with the clusters. Molecules whose cell ID is `-1`, `0`, `NA` or `UNASSIGNED` belong to no cell and are left out.
- **`cartload`**: packages the molecules and the results as PMTiles files with a `catalog.yaml`, the form CartoScope reads.
- **`upload`**: only when you ask for it with `--s3-upload` (see [Viewing](#viewing) below).

Every table layout the generic profile accepts is on the platform page: [Generic: Expected Input](../../reference/platforms/generic.md#expected-input).

Without the two cell options, the `ficture-cells` stage is skipped and the run stays at the pixel level. Some stage settings cannot be changed from `run_together`, for example the number of training epochs, the random seed and the color map of the factor models. The full list is in [Customizing a Run](../customize.md#settable).

---

## Inputs

### Download

Download the example data, hosted on Zenodo ([10.5281/zenodo.17953582](https://doi.org/10.5281/zenodo.17953582)), into a work directory:

```bash
work_dir=/path/to/work/directory        # replace with your work directory
mkdir -p ${work_dir} && cd ${work_dir}
wget https://zenodo.org/records/17953582/files/xenium_starter.raw.tar.gz
# or, without wget: curl -L -O https://zenodo.org/records/17953582/files/xenium_starter.raw.tar.gz
tar --strip-components=1 -zxvf xenium_starter.raw.tar.gz   # extracts input.tsv.gz
```

### Input Format

`input.tsv.gz` is comma-separated despite its name. Its first lines:

```
"transcript_id","cell_id","overlaps_nucleus","feature_name","x_location","y_location","z_location","qv"
281827164036151,133793,1,"Sox10",2350.0232,4153.6846,16.592316,40.0
```

### Describe the Table

Tell `run_together` how to read the table:

| What `run_together` needs | In this file | Option |
|---|---|---|
| X and Y coordinates | `x_location`, `y_location` | `--colname-transcript-x`, `--colname-transcript-y` |
| Gene name | `feature_name` | `--colname-transcript-feature` |
| Count | none: each row is one molecule | `--colname-transcript-count` (omitted here) |
| Coordinate unit | micrometers | `--units-per-um 1` (input units per µm) |
| Cell ID (optional) | `cell_id` | `--colname-transcript-cell cell_id` and `--colname-cell cell_id` |
| Delimiter | comma | `ingest.extra_flags` in a config file (see [Configuration](#configuration)); tab is the default |

The other columns (`transcript_id`, `overlaps_nucleus`, `z_location`, `qv`) are not read. In particular, the quality score `qv` is not used for filtering unless you ask for it (see [Other ingest options](#other-ingest-options)).

### Ingest Presets

Instead of naming each column, you can pick an **ingest preset**: a built-in set of column names and delimiter for one platform's transcript table. Select it with the config key `ingest.sge_platform`, keeping `--platform generic`. The `--colname-transcript-*` options, when given, override a preset's columns. The same presets, with the rules each applies, are listed in [Ingest presets of `sge_convert`](../../reference/platform_profiles.md#ingest-presets-of-sge_convert).

| `ingest.sge_platform` | X | Y | Gene | Count | Delimiter |
|---|---|---|---|---|---|
| `generic` (default) | `X` | `Y` | `gene` | none (1 per row) | tab |
| `10x_xenium` | `x_location` | `y_location` | `feature_name` | none (1 per row) | comma |
| `bgi_stereoseq` | `x` | `y` | `geneName` | `ExonCount` | tab; does **not** skip `#` lines: a current SAW GEM starts with them, so add `--csv-comment` to `ingest.extra_flags` (otherwise ingest stops with `Missing input column(s) (x) ... ['FileFormat=GEMv0.1']`) |
| `cosmx_smi` | `x_global_px` | `y_global_px` | `target` | none (1 per row) | comma |
| `vizgen_merscope` | `global_x` | `global_y` | `gene` | none (1 per row) | comma |
| `pixel_seq` | `xcoord` | `ycoord` | `geneName` | none (1 per row) | tab |
| `nova_st` | `x` | `y` | `geneID` | `MIDCount` | tab; skips lines starting with `#` |
| `seqscope` (raw per-molecule TSV) | `X` | `Y` | `gene` | `gn` | tab |

A preset sets columns and delimiter, not the coordinate unit: give `--units-per-um` (or the config key `ingest.units_per_um`) when the coordinates are not in µm. The one exception is `seqscope`, which assumes nanometers (1000 units per µm) when no unit is given. A Stereo-seq GEM is on a 0.5 µm grid, so it needs `units_per_um` 2: the complete config for a current GEM is `{ "ingest": { "sge_platform": "bgi_stereoseq", "units_per_um": 2, "extra_flags": ["--csv-comment", "--sge-visual"] } }` ([Stereo-seq starter](./stereoseq.md)). The `10x_xenium` preset also drops molecules with a quality score `qv` below 20. `sge_convert` has two more presets, `10x_visium_hd` and `illumina`, which read matrix (MEX) inputs rather than a table; use their own profiles (`--platform 10x_visium_hd`, `--platform illumina`) for those. For example, this tutorial's table could be read with:

```json
{ "ingest": { "sge_platform": "10x_xenium", "extra_flags": ["--sge-visual"] } }
```

and no `--colname-transcript-x/-y/-feature` options.

---

## Configuration

The delimiter has no command-line option, so set it in a small config file in the work directory. The same file turns on the `xy.png` check image, which the generic profile does not draw by default:

```bash
cat > generic_starter.json <<'EOF'
{ "ingest": { "extra_flags": ["--csv-delim ,", "--sge-visual"] } }
EOF
```

`ingest.extra_flags` is a list of extra options passed unchanged to the ingest stage (`sge_convert`). Here `--csv-delim ,` says the table is comma-separated, and `--sge-visual` writes `tsv/<id>/xy.png`.

### Other Ingest Options

These `sge_convert` options have no `run_together` flag; add them to `ingest.extra_flags` when your table needs them:

| Option in `ingest.extra_flags` | Use it when |
|---|---|
| `--csv-delim ,` | The table is not tab-separated. |
| `--csv-comment` | The table starts with comment lines beginning with `#`. |
| `--csv-colname-phredscore qv`, `--min-phred-score 20` | You want to drop molecules whose quality score (column `qv` here) is below 20, as the Xenium profile does. |
| `--sge-visual` | You want the `xy.png` check image. |

For example, to read this table and keep only molecules with `qv` of at least 20:

```json
{ "ingest": { "extra_flags": ["--csv-delim ,", "--csv-colname-phredscore qv", "--min-phred-score 20", "--sge-visual"] } }
```

{%
  include-markdown "../../../includes/includemd_vigenettes_run_together_defaults.md"
%}

---

## Command

With `generic_starter.json` in the work directory, run the pipeline, either with a local [installation](../../installation.md) (activate the environment where `CartLoader` is installed first) or with the [Docker image](../quickstart/run_in_docker.md):

=== "Locally"

    ```bash
    cartloader run_together \
      --platform generic \
      --raw-transcript ./input.tsv.gz \
      --config generic_starter.json \
      --colname-transcript-x x_location \
      --colname-transcript-y y_location \
      --colname-transcript-feature feature_name \
      --colname-transcript-cell cell_id \
      --colname-cell cell_id \
      --units-per-um 1 \
      --out-dir ./out/generic_hippo \
      --id generic_hippo \
      --width 12 \
      --n-factor 6,12 \
      --threads 4 -j 4
    ```

=== "Docker"

    ```bash
    docker run --rm -v ${work_dir}:/data hyunminkang/cartloader:latest \
      run_together \
      --platform generic \
      --raw-transcript /data/input.tsv.gz \
      --config /data/generic_starter.json \
      --colname-transcript-x x_location \
      --colname-transcript-y y_location \
      --colname-transcript-feature feature_name \
      --colname-transcript-cell cell_id \
      --colname-cell cell_id \
      --units-per-um 1 \
      --out-dir /data/out/generic_hippo \
      --id generic_hippo \
      --width 12 \
      --n-factor 6,12 \
      --threads 4 -j 4
    ```

| Option | Stage | Meaning |
|---|---|---|
| `--platform generic` | all | Use the [generic profile](../../reference/platforms/generic.md) for a plain transcript table. |
| `--raw-transcript ./input.tsv.gz` | `ingest` | The transcript table to convert to the SGE (CartLoader's molecule table, see [What this run does](#what-this-run-does)). |
| `--config generic_starter.json` | `ingest` | The config file that sets the delimiter and turns on `xy.png`. |
| `--colname-transcript-x x_location`, `--colname-transcript-y y_location` | `ingest` | The coordinate columns. |
| `--colname-transcript-feature feature_name` | `ingest` | The gene column. |
| (no `--colname-transcript-count`) | `ingest` | Every row counts as one molecule. |
| `--colname-transcript-cell cell_id` | `ingest` | The cell-ID column of the raw table; ingest carries it into the SGE as its fifth column. |
| `--colname-cell cell_id` | `ficture-cells` | Turns on the cell analysis, reading cells from that column. |
| `--units-per-um 1` | `ingest` | The coordinates are already in µm. |
| `--out-dir ./out/generic_hippo` | all | Where every output goes. |
| `--id generic_hippo` | `cartload` | The sample ID, used to name the packaged directory and the catalog. Avoid spaces. Because it equals the `--out-dir` basename, the packaged directory is `cartl/generic_hippo/`. |
| `--width 12` | `ficture-hex` | Hexagon width in µm used to train the factor models (the profile default). Comma-separate several widths to train one set of models per width. |
| `--n-factor 6,12` | `ficture-hex` | Number of factors per model; one model per width and factor count, here `t12_f6` and `t12_f12` (profile default: `12,24,48`). The cell analysis uses the model with the most factors. |
| `--threads 4` | all | Threads used by each job (default: `4`). |
| `-j 4` | all | Number of jobs run in parallel (default: `1`). |

This starter uses two small factor counts on a small region, so it trains fewer and smaller models than the profile default. These are the starter's settings, not a recommendation. For your own data start from the profile defaults; see [Choosing `--width` and `--n-factor`](../concepts.md#choosing-width-and-n-factor).

Add `--dry-run` to print every stage command without running anything. When the run is interrupted, run the same command again: finished stages are skipped.

---

## Check Your Run

{%
  include-markdown "../../../includes/includemd_vigenettes_check_run.md"
%}

For this dataset:

- Open `out/generic_hippo/tsv/generic_hippo/xy.png` first. It shows every molecule position at 1 µm per pixel, so its width and height in pixels are the size of the region in µm. You should see the outline of the brain region. An image that is far too small or far too large means `--units-per-um` is wrong; a run that stops in `ingest` usually means a column name or the delimiter is wrong. To check only this step before running FICTURE, add `--only ingest` to the command, look at the image, then run the command again without `--only`.
- Check the first lines of `out/generic_hippo/tsv/generic_hippo/transcripts.unsorted.tsv.gz`: the header should be `X  Y  gene  count  cell_id`, with a count of 1 on every row.
- For the cell analysis, open `out/generic_hippo/fic/cartloader.umap.png` (the cells' UMAP, colored by cluster) and `out/generic_hippo/fic/cartloader.heatmap.pdf` (factors by cluster).

---

## Outputs

Everything is written under `--out-dir`: `tsv/` (the converted molecules), `fic/` (the factor results), `mk/` (the done flags) and `cartl/` (the packaged directory). [Understanding Your Results](../results.md#where-everything-is) shows the full layout.

The result to deploy is `out/generic_hippo/cartl/generic_hippo/`: a `catalog.yaml` and the files it lists. It holds these layers:

| Layer in CartoScope | Files in `cartl/generic_hippo/` |
|---|---|
| SGE overview (all molecules as a gray image, dark and light versions) | `sge-mono-dark.pmtiles`, `sge-mono-light.pmtiles` |
| Molecules, searchable by gene | `genes_all.pmtiles` and `genes_bin*.pmtiles` (genes split into up to `--bin-count` files, default 500) |
| Factors on hexagons, one per model | `t12-f6.pmtiles`, `t12-f12.pmtiles` |
| Decoded factor image, one per model | `t12-f6-pixel-pixel-raster.pmtiles`, `t12-f12-pixel-pixel-raster.pmtiles` |
| Factor UMAP, one per model | `t12-f6-umap.pmtiles`, `t12-f12-umap.pmtiles` |
| Cells, colored by cluster | `cartloader-cells.pmtiles` |
| Tissue decoded with the cell clusters | `cartloader-pixel-raster.pmtiles` |
| Cell UMAP | `cartloader-umap.pmtiles` |
| Factor and cluster tables (top genes, colors, differential expression, heatmap) | `t12-f*-info.tsv`, `t12-f*-rgb.tsv`, `t12-f*-bulk-de.tsv`, `cartloader-info.tsv`, `cartloader-bulk-de.tsv`, `cartloader-heatmap.pdf` |

There is no cell-outline layer: this table gives only a cell ID per molecule. Add outlines with `--in-cell-boundary` (see [Adapting it to your data](#adapting-it-to-your-data)), and the run also packages `cartloader-boundaries.pmtiles`.

??? note "Files to open in `fic/` (model `t12_f12` shown)"

    ```
    fic/t12_f12.factor.info.html                           # table of factors: top genes, abundance
    fic/t12_f12.umap.png                                   # UMAP of the hexagons, colored by factor
    fic/samples/generic_hippo/generic_hippo.t12_f12_pixel.png   # decoded factor image of the tissue
    fic/cartloader.leiden.pseudobulk.factor.info.html      # table of cell clusters: top genes
    fic/cartloader.umap.png                                # UMAP of the cells, colored by cluster
    fic/cartloader.heatmap.pdf                             # factors by cell cluster
    ```

See [Understanding Your Results](../results.md) for what each file means and how to read a factor table.

---

## Viewing

To share the result, upload `out/generic_hippo/cartl/generic_hippo/` as below. A reference result for the same table, run through the Xenium profile, is shown in the [Xenium starter tutorial](./xenium.md).

## Publishing

{%
  include-markdown "../../../includes/includemd_vigenettes_publish.md"
%}


---

## Adapting It to Your Data

- **A tab-separated table** needs no `--csv-delim`: tab is the default delimiter.
- **A count column** (e.g. UMIs per spatial bin): name it with `--colname-transcript-count`. Rows with a count of zero are dropped.
- **Other units**: set `--units-per-um` to the number of coordinate units per micrometer, e.g. `1000` for nanometers (see [How do I define scaling?](../../faq/define_units_per_um.md)).
- **No cell IDs**: omit `--colname-transcript-cell` and `--colname-cell`; you will see a warning that no cell-level analysis is planned.
- **Cell centroids or polygons** from your segmentation can be added with `--in-cell-xy` and `--in-cell-boundary`; see the [generic platform page](../../reference/platforms/generic.md) for their formats, for several samples at once, and for a full config.
- **A table that is already in the SGE layout** (tab-separated, header `X  Y  gene  count`, coordinates in µm): give it with `--in-transcript` instead of `--raw-transcript` to skip the ingest stage.

---

## Next Steps

- [Understanding Your Results](../results.md): what each output file is and what to open first.
- [Customizing a Run](../customize.md): changing filters, models, cell analyses and packaging.
- [Generic platform page](../../reference/platforms/generic.md): the generic profile's inputs, cell-level analysis, multi-sample runs, and a full config.
- [How Each Platform Is Configured](../../reference/platform_profiles.md): every platform profile, key by key, and how to write your own.
- [What if my platform is not supported?](../../faq/unsupported_platform.md)
- [Multiple samples](../pipelines/run_together_multi.md): a joint model over several samples.
- [Troubleshooting](../../faq/troubleshooting.md): when a run fails.

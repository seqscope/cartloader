# CosMx SMI Starter Tutorial

This tutorial runs the whole CartLoader pipeline on NanoString (Bruker) CosMx SMI data with a single [`run_together`](../../reference/run_together.md) command. The input is an adult mouse hippocampus subset, extracted from a coronal brain section.

The page has two parts. The quick starter runs a single cropped transcript table with the generic profile. The [full run](#full-run) at the end gives the complete command for a whole AtoMx flat-file export (transcripts, cell metadata and cell outlines) with the CosMx profile, `--platform cosmx_smi`.

---

## What This Run Does

One `run_together` command runs these stages in order and skips, on a rerun, the ones that already finished. Each stage is explained in [How the Pipeline Works](../concepts.md#at-a-glance).

- **`ingest`**: converts the transcript table to CartLoader's standard molecule table (X and Y in µm, gene, count), turning pixels into µm and dropping control probes. With the config below it also draws `xy.png`, a picture of the molecules.
- **`ficture-hex`**: finds spatial factors with FICTURE. It trains one model per hexagon width and factor count (here `t12_f6` and `t12_f12`), decodes every molecule with each model, and draws a UMAP.
- **`cartload`**: packages the molecules and the results as PMTiles files with a `catalog.yaml`, the form CartoScope reads.
- **`upload`**: only when you ask for it with `--s3-upload` (see [Publishing](#publishing) below).

This starter uses a small example file. The files, columns and units that the profile expects from a full AtoMx export are listed on the platform page: [CosMx SMI: Expected Input](../../reference/platforms/cosmx_smi.md#expected-input).

No cell analysis runs. The table has a `cell_ID` column, but it numbers cells within each field of view, so it does not identify a cell across the slide, and this run does not use it. When it starts, the run prints `WARNING: no cell-level analysis is planned (cell analysis 'cartloader' skipped)`; that is expected.

{%
  include-markdown "../../../includes/includemd_vigenettes_run_together_defaults.md"
%}

---

## Inputs

### Download

Install CartLoader (see [Installation](../../installation.md)) and activate its Python environment, or use the [Docker image](../quickstart/run_in_docker.md) `hyunminkang/cartloader`. Then download the example data, hosted on Zenodo ([10.5281/zenodo.17953582](https://doi.org/10.5281/zenodo.17953582)), into a work directory. Every command on this page runs from it.

=== "curl"

    ```bash
    work_dir=/path/to/work/directory        # replace with your work directory
    mkdir -p ${work_dir} && cd ${work_dir}
    curl -O https://zenodo.org/records/17953582/files/cosmxsmi_starter.raw.tar.gz
    tar --strip-components=1 -zxvf cosmxsmi_starter.raw.tar.gz   # extracts input.tsv.gz
    ```

=== "wget"

    ```bash
    work_dir=/path/to/work/directory        # replace with your work directory
    mkdir -p ${work_dir} && cd ${work_dir}
    wget https://zenodo.org/records/17953582/files/cosmxsmi_starter.raw.tar.gz
    tar --strip-components=1 -zxvf cosmxsmi_starter.raw.tar.gz   # extracts input.tsv.gz
    ```

### Input Format

{%
  include-markdown "../../../includes/includemd_vigenettes_inputformat_cosmxsmi.md"
%}

The file is comma-separated despite its `.tsv.gz` name. Ingest uses three of its columns:

- `x_global_px` and `y_global_px` as the coordinates. They are in pixels of the whole slide, not of one field of view.
- `target` as the gene. Each row is one molecule, so it counts as 1.

The other columns (`fov`, `cell_ID`, the local coordinates, `z`, `CellComp`) are not carried into the molecule table. Control probes are dropped at ingest by the default filter; for example, CosMx negative-control probes have names starting with `NegPrb`.

!!! question "How to define the scaling factor for CosMx SMI"
    `--units-per-um` is the number of coordinate units in one micrometer. According to the README.html provided with the example CosMx dataset, each pixel has an edge length of 120 nm (0.12 µm). So there are 1000 / 120 = 8.333333 pixels per µm, and the command uses `--units-per-um 8.333333`.

    Check the pixel size of your own instrument. The CosMx profile used for full AtoMx exports converts pixels with its own fixed value of 0.12028 µm per pixel (see the [CosMx SMI platform page](../../reference/platforms/cosmx_smi.md)). The two values differ by about 0.2%.

---

## Configuration

The [CosMx SMI profile](../../reference/platforms/cosmx_smi.md) (`--platform cosmx_smi`) expects a full AtoMx export. The starter is a single table, so this tutorial uses the [generic profile](../../reference/platforms/generic.md) (`--platform generic`) and tells it how to read the table.

Write this config file in the work directory before running the command:

```bash
cat > cosmxsmi_starter.json <<'EOF'
{
  "ingest": {
    "sge_platform": "cosmx_smi",
    "extra_flags": ["--sge-visual"]
  }
}
EOF
```

What the two keys do:

- `ingest.sge_platform` picks the input preset of [`sge_convert`](../../reference/sge_convert.md), the program that runs at ingest. A preset sets the default column names and the delimiter. The `cosmx_smi` preset reads a comma-separated table with the columns `x_global_px`, `y_global_px` and `target`.
- `ingest.extra_flags` passes extra options to `sge_convert`. `--sge-visual` makes it draw `xy.png`. The generic profile does not draw it by default.

??? note "Other input presets for `ingest.sge_platform`"
    | Preset | X, Y columns | Gene column | Count column | Delimiter |
    |---|---|---|---|---|
    | `10x_xenium` | `x_location`, `y_location` | `feature_name` | none (1 per row) | comma |
    | `cosmx_smi` | `x_global_px`, `y_global_px` | `target` | none (1 per row) | comma |
    | `vizgen_merscope` | `global_x`, `global_y` | `gene` | none (1 per row) | comma |
    | `bgi_stereoseq` | `x`, `y` | `geneName` | `ExonCount` | tab |
    | `pixel_seq` | `xcoord`, `ycoord` | `geneName` | none (1 per row) | tab |
    | `nova_st` | `x`, `y` | `geneID` | `MIDCount` | tab |
    | `generic` | `X`, `Y` | `gene` | none (1 per row) | tab |

    `10x_visium_hd`, `seqscope` and `illumina` are presets too, but they read matrix files rather than a table. To use other column names, see [Specifying Inputs](../../reference/run_together_inputs.md).

---

## Command

=== "Locally"

    ```bash
    cartloader run_together \
      --platform generic \
      --raw-transcript ./input.tsv.gz \
      --config cosmxsmi_starter.json \
      --units-per-um 8.333333 \
      --out-dir ./out/cosmxsmi_hippo \
      --id cosmxsmi_hippo \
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
      --config /data/cosmxsmi_starter.json \
      --units-per-um 8.333333 \
      --out-dir /data/out/cosmxsmi_hippo \
      --id cosmxsmi_hippo \
      --width 12 \
      --n-factor 6,12 \
      --threads 4 -j 4
    ```

This trains two models, `t12_f6` and `t12_f12`.

| Option | Meaning |
|---|---|
| `--platform generic` | Use the [generic profile](../../reference/platforms/generic.md), for data that is not in a platform's standard layout. |
| `--raw-transcript` | The transcript table, named directly. It is converted at ingest. |
| `--config` | A JSON file with settings that add to or replace the profile's; here, the `cosmx_smi` input preset and `xy.png` (see [Configuration](#configuration)). |
| `--units-per-um` | Coordinate units per µm: `8.333333` (1000 / 120) converts the 120 nm pixels to µm. Default: `1` (already in µm). |
| `--out-dir` | Output directory. Everything the run writes goes under it. |
| `--id` | Sample ID (no spaces). It names `tsv/<id>/`, and with the last part of `--out-dir` the packaged directory: the packaged directory is `cartl/<out-dir name>-<id>/`, shortened to `cartl/<id>/` when the last part of `--out-dir` is the id itself (as here). Default: `rep1`. |
| `--width` | Hexagon width(s) in µm for training the factor models; comma-separated for several. Default: `12`. |
| `--n-factor` | Number(s) of factors; comma-separated for several. One model is trained per width and factor-count combination. Default: `12,24,48`. |
| `--threads` | Threads per job. Default: `4`. |
| `-j` | Number of jobs run at the same time. Default: `1`. Up to `-j` × `--threads` CPU cores are used. |
| `--dry-run` | (optional) Write the Makefile and print every command without running it. |

The starter uses 6 and 12 factors, not the profile default (12, 24 and 48). These are the starter's settings, not a recommendation. For your own data start from the profile defaults; see [Choosing `--width` and `--n-factor`](../concepts.md#choosing-width-and-n-factor).

---

## Check Your Run

{%
  include-markdown "../../../includes/includemd_vigenettes_check_run.md"
%}

For this run, the files of step 4 and a few more are:

- `out/cosmxsmi_hippo/tsv/cosmxsmi_hippo/xy.png`: the molecules drawn at 1 µm per pixel (made because of `--sge-visual` in the config). The hippocampus should be recognizable and about the right size. A tiny or huge picture means `--units-per-um` is wrong.
- `out/cosmxsmi_hippo/fic/samples/cosmxsmi_hippo/cosmxsmi_hippo.t12_f12_pixel.png`: the pixel-decoding image, the tissue colored by the most likely factor at each position.
- `out/cosmxsmi_hippo/fic/t12_f12.factor.info.html`: a table of the factors with their top genes. Open it in a web browser.
- `out/cosmxsmi_hippo/fic/t12_f12.umap.png`: the UMAP of the hexagons, colored by factor.

If a stage failed, see [Troubleshooting](../../faq/troubleshooting.md). To resume after fixing the cause, run the same command again; finished stages are skipped (see [Resume or Restart](../../faq/restart_or_resume.md)).

---

## Outputs

Everything is written under `--out-dir`: `tsv/` (the converted molecules), `fic/` (the factor results), `mk/` (the done flags) and `cartl/` (the packaged directory). [Understanding Your Results](../results.md#where-everything-is) shows the full layout.

The packaged directory is `cartl/cosmxsmi_hippo/` (not `cartl/cosmxsmi_hippo-cosmxsmi_hippo/`) because the last part of `--out-dir` and `--id` are the same.

`cartl/cosmxsmi_hippo/` holds these layers:

| Layer | Main files |
|---|---|
| Molecules, by gene | `genes_all.pmtiles`, `genes_bin*.pmtiles` (one per gene bin) |
| Molecule overview (dark and light basemaps) | `sge-mono-dark.pmtiles`, `sge-mono-light.pmtiles` |
| Factor model, per model (`t12-f6`, `t12-f12`) | `<model>.pmtiles` (hexagons), `<model>-pixel-pixel-raster.pmtiles` (pixel decode), `<model>-umap.pmtiles`, and tables of factor genes and colors |

A full AtoMx export run with the CosMx profile also has `cartloader` cell layers (cells, cell outlines, and a cell-based pixel image); see the [full run](#full-run).

[Understanding Your Results](../results.md) explains what each file is and which to open first.

---

## Viewing

{%
  include-markdown "../../../includes/includemd_vigenettes_output_cosmxsmi.md"
%}

## Publishing

{%
  include-markdown "../../../includes/includemd_vigenettes_publish.md"
%}


---

## Full Run on Standard CosMx SMI Output { #full-run }

The starter above is one cropped table run with the generic profile. This section is the run for the data most CosMx users have: the **flat-file export that AtoMx writes for one slide**, run with the dedicated profile, `--platform cosmx_smi`. No full export is hosted with these tutorials. The commands below were checked with `--dry-run` on small mock exports with the standard file names (not on a real export), and the CosMx row of [Known Gaps](../../faq/known_gaps.md#platforms) still applies.

### Expected Directory

One folder per slide, holding the three gzip-compressed CSV files of the export, unpacked. The file names and columns the profile reads are listed on the platform page: [CosMx SMI: Expected Input](../../reference/platforms/cosmx_smi.md#expected-input).

```text
${work_dir}/cosmx/slide1/                <- --in-dir
├── <slide>_tx_file.csv.gz               transcripts             (found with the pattern *tx_file.csv.gz)
├── <slide>_metadata_file.csv.gz         cell centers            (pattern *metadata*.csv.gz)
├── <slide>-polygons.csv.gz              cell outlines           (pattern *polygons.csv.gz)
└── any other file                       ignored
```

Each pattern must match exactly one file in the folder (not in sub-folders). A folder with two slides' files, uncompressed `.csv` files or renamed columns is handled on the platform page under [If your data is not in the standard layout](../../reference/platforms/cosmx_smi.md#if-your-data-is-not-in-the-standard-layout).

### Command for the Full Run

=== "Locally"

    ```bash
    cartloader run_together \
      --platform cosmx_smi \
      --in-dir ./cosmx/slide1 \
      --out-dir ./out/slide1 \
      --id slide1 \
      --threads 8 -j 8
    ```

=== "Docker"

    ```bash
    docker run --rm -v ${work_dir}:/data hyunminkang/cartloader:latest \
      run_together \
      --platform cosmx_smi \
      --in-dir /data/cosmx/slide1 \
      --out-dir /data/out/slide1 \
      --id slide1 \
      --threads 8 -j 8
    ```

No config file is needed. The run trains three models, `t12_f12`, `t12_f24` and `t12_f48`, and packages the result in `out/slide1/cartl/slide1/`.

| Option | Value here | Why this value, and where it comes from |
|---|---|---|
| `--platform` | `cosmx_smi` | Selects the CosMx profile (`assets/run_together_profiles/cosmx_smi.json`). Its ingest is [`reformat_cosmx`](../../reference/reformat_cosmx.md) instead of `sge_convert`: it reads the three files, joins them by `<fov>_<cell_ID>`, and multiplies every coordinate by 0.12028 µm per pixel (the `--um-per-px` default of `reformat_cosmx`). |
| `--in-dir` | the slide folder | The profile finds the three files in it by the patterns above (profile key `ingest.inputs`). There is no `--raw-transcript` on this platform. |
| `--out-dir`, `--id` | `./out/slide1`, `slide1` | The id names `tsv/slide1/` and, because it equals the last part of `--out-dir`, the packaged directory `cartl/slide1/`. Default id: `rep1`. |
| `--threads`, `-j` | `8`, `8` | A whole slide is much larger than the starter. Up to `-j` × `--threads` cores are used; set them for your machine (defaults `4` and `1`). |
| `--width` | not given: `12` | The default of every profile (`ficture[denovo].width`). |
| `--n-factor` | not given: `12,24,48` | The default of every profile (`ficture[denovo].n_factor`). See [Choosing `--width` and `--n-factor`](../concepts.md#choosing-width-and-n-factor). |
| `--min-ct-per-unit-hexagon` | not given: `100` | The CosMx profile sets `ficture_defaults.min_ct_per_unit_hexagon` to 100; every other profile uses 50. Hexagons with fewer molecules are left out of training. The profile file records no reason for the value; give the option to change it. |
| `--units-per-um` | not allowed | `reformat_cosmx` converts the pixels itself. The flag stops the run with `ERROR: --units-per-um is not supported on platform 'cosmx_smi'`. To use another pixel size (for example 0.12 µm, the value the starter uses), see [Pixel size](../../reference/platforms/cosmx_smi.md#pixel-size). |

### Cells and Images from a Standard Export

| Layer | Made from | How it is found |
|---|---|---|
| Molecules and factor models | `*tx_file.csv.gz` | Converted by `reformat_cosmx` to `tsv/slide1/slide1.transcripts.tsv.gz` (`X`, `Y` in µm, `gene`, `count`, `cell_id`, `Z`, and `CellComp` when the export has it). |
| `cartloader` cells: cell points, outlines, cell-based pixel image, UMAP | the transcripts' `cell_id`, plus `*metadata*.csv.gz` (centers) and `*polygons.csv.gz` (outlines) | `reformat_cosmx` writes `slide1.metadata.csv.gz` and `slide1.polygons.csv.gz`, which become the sample's `xy` and `boundaries` (profile key `ingest.produces`). The one cell analysis, `cartloader`, uses both (`cell_analyses[cartloader].uses`). Cells are clustered and decoded against the model with the most factors (`t12_f48`). |
| Images | none | The profile detects no image (`images: []`). Which export file could serve as one, and how to place it, is not known ([Known Gaps](../../faq/known_gaps.md#images)). |

The export's own cell types are not imported. `cartl/slide1/` then holds the molecule layers, the three factor models, and the `cartloader-*` cell files listed in [Understanding Your Results](../results.md#cartl-the-packaged-result).

### Several Slides

A tab-separated sheet with one export folder per row trains one shared model across the slides:

```text
id      in_dir
slide1  /data/cosmx/slide1
slide2  /data/cosmx/slide2
```

```bash
cartloader run_together \
  --platform cosmx_smi \
  --samples cosmx_samples.tsv \
  --out-dir ./out/cosmx_joint \
  --threads 8 -j 8
```

Give absolute paths in the sheet. The example shows them as seen inside the Docker container (`/data` is the mounted work directory); for a local run, write the full path, for example `${work_dir}/cosmx/slide1` spelled out. Each slide is converted on its own; the factor models, the cell analysis and the packaging are joint (`run_cartload2_multi`), with one packaged directory per slide, `cartl/cosmx_joint-slide1/` and `cartl/cosmx_joint-slide2/`, next to `multi-catalog.yaml`. See [Multiple Samples](../pipelines/run_together_multi.md).

### Checks

1. Add `--dry-run` to the command first. It must print one `reformat_cosmx` line per slide naming one file after each of `--tx`, `--meta` and `--poly`, and the `run_ficture2_multi` line must carry `--min-ct-per-unit-hexagon 100`.
2. The `run_ficture2_multi_cells` line must carry `--list-boundaries` and `--list-xy`. If the planning output says `WARNING: no cell-level analysis is planned`, the cell files were not set up.
3. Run with `--only ingest`, then look at `out/slide1/tsv/slide1/slide1.transcripts.tsv.gz`: coordinates in µm, and `cell_id` values like `1_1` or `UNASSIGNED`. No `xy.png` is drawn on this platform.
4. Run the command again without `--only` and go through the checks of [Check Your Run](#check-your-run) above, with `slide1` as the id. In CartoScope, the cell outlines should sit on the molecules; a shift or a scale mismatch points to the pixel size.

---

## Next Steps

- Every file the CosMx profile reads, and the cell layers: [CosMx SMI platform page](../../reference/platforms/cosmx_smi.md).
- Change the models or the gene filters: [Customizing a Run](../customize.md).
- Other column names and input options: [Specifying Inputs](../../reference/run_together_inputs.md).
- Analyze several sections together: [Multiple Samples](../pipelines/run_together_multi.md).
- How these defaults are set: every key of the CosMx SMI profile, what it does and why, and the same run written as a generic config, in [How Each Platform Is Configured](../../reference/platform_profiles.md#cosmx_smi).

# Platform: CosMx SMI (`--platform cosmx_smi`)

This page explains what `run_together` does with a **NanoString (Bruker) CosMx SMI** flat-file export: which files it reads and in what format, how pixel coordinates become micrometers, how to rearrange data that does not arrive in the standard layout (for example from GEO), and what comes out.

A few terms used below:

- **Flat-file export**: the set of CSV files AtoMx writes for one slide. `run_together` reads three of them: the transcript file, the cell metadata file and the cell polygon file.
- **Global pixel coordinates**: CosMx positions are given in camera pixels across the whole slide (`x_global_px`, `y_global_px`). `run_together` converts them to micrometers (µm).
- **FOV** (field of view): one imaged tile. CosMx numbers cells within each FOV, so a cell is identified by its FOV and its cell number together.
- **Factor**: a spatial gene-expression pattern learned by FICTURE. See [How the Pipeline Works](../../vignettes/concepts.md).

For a small worked example on a transcript table alone, see the [CosMx SMI starter tutorial](../../vignettes/subregion_tutorials/cosmxsmi.md).

---

## Expected Input

### What run_together assumes

`run_together` assumes that each slide is delivered as the standard **AtoMx flat-file export** for one slide: the transcript file (`*_tx_file.csv.gz`), the cell metadata file (`*_metadata_file.csv.gz`) and the cell polygon file (`*-polygons.csv.gz`), gzip-compressed, unpacked (not inside a `.zip` or `.tar.gz`), and together in one folder per slide. That folder is given with **`--in-dir`** (one slide) or as the `in_dir` column of a `--samples` sheet (several slides). There is no per-file flag for the raw CosMx files: `--raw-transcript` is rejected on this platform, and the files are always found by name pattern inside `in_dir`.

### Standard layout

```text
slide1_export/                          <- --in-dir
├── <slide>_tx_file.csv.gz              read: transcripts            (pattern *tx_file.csv.gz)
├── <slide>_metadata_file.csv.gz        read: cell centres           (pattern *metadata*.csv.gz)
├── <slide>-polygons.csv.gz             read: cell outlines          (pattern *polygons.csv.gz)
└── any other file                      ignored (other export tables, images, README, ...)
```

Each pattern is matched with a shell-style glob inside `in_dir` (not in sub-folders) and **must match exactly one file**.

| Path (glob in `in_dir`) | Status | Used for | If missing |
|---|---|---|---|
| `*tx_file.csv.gz` | required | ingest (`reformat_cosmx`) → the transcript table behind every layer: molecules, factors, cells | Stops at planning: `ERROR: cosmx_smi ingest: no file matching '*tx_file.csv.gz' for --tx in <dir>.` followed by the files present |
| `*metadata*.csv.gz` | required | ingest → cell centroids (`xy` role) → the cell point layer of the `cartloader` cell analysis | Stops at planning (same message, for `--meta`) |
| `*polygons.csv.gz` | required | ingest → cell outlines (`boundaries` role) → the cell analysis and the cell outline layer | Stops at planning: `ERROR: cosmx_smi ingest: no file matching '*polygons.csv.gz' for --poly in <dir>.` |
| two files matching one pattern | — | — | Stops at planning: `ERROR: cosmx_smi ingest: pattern '*tx_file.csv.gz' for --tx matched multiple files in <dir>: S1_tx_file.csv.gz, S2_tx_file.csv.gz.` |
| uncompressed `*.csv` | not matched | — | Treated as missing (stops at planning), unless you change the patterns ([below](#if-your-data-is-not-in-the-standard-layout)) |
| everything else | ignored | — | — |

All three files are required; a CosMx run without cell files is done with the generic profile instead ([below](#if-your-data-is-not-in-the-standard-layout)). The rows above were checked with `--dry-run` on a mock export with the file removed, duplicated or decompressed.

### File contents

All three files are comma-separated text with a header line, gzip-compressed (a name ending in `.gz` is read as gzip, anything else as plain text). Lines are split on commas **without CSV quoting rules**: quotes around a value are removed, but a value that itself contains a comma is read wrongly. Columns are found by header name, so their order does not matter. A required column that is missing is not caught at planning; ingest then fails while running with a Python error such as `ValueError: 'z' is not in list`.

**Transcript file** (`*tx_file.csv.gz`), one row per detected molecule:

| Column | Meaning | Unit | Used for |
|---|---|---|---|
| `fov` | FOV number | — | first half of the cell id |
| `cell_ID` | cell number within the FOV; `0` = not in a cell | — | second half of the cell id |
| `x_global_px`, `y_global_px` | position on the slide | pixels | `X`, `Y` (converted to µm) |
| `z` | z-plane index | plane | carried as `Z` (required even though nothing downstream uses it) |
| `target` | gene or probe name | — | `gene` |
| `CellComp` | subcellular compartment (only in some exports) | — | carried as `CellComp` when present; not required |

Ignored: `x_local_px`, `y_local_px` and any other column.

```text
"fov","cell_ID","x_global_px","y_global_px","x_local_px","y_local_px","z","target","CellComp"
1,0,173327.15,15420.6416666667,1927.15,4078.975,0,"Cryab","None"
1,1,171424.2333,15570.7666666667,24.2333,4229.1,2,"Ago2","Cytoplasm"
1,1,171450.68,15570.5366666667,50.68,4228.87,2,"Clu","Cytoplasm"
```

(from a CosMx mouse brain export.)

**Cell metadata file** (`*metadata*.csv.gz`), one row per cell:

| Column | Meaning | Unit | Used for |
|---|---|---|---|
| `fov` | FOV number | — | cell id |
| `cell_ID` | cell number within the FOV (must not be `0`) | — | cell id |
| `CenterX_global_px`, `CenterY_global_px` | cell center on the slide | pixels | cell point `X`, `Y` (converted to µm) |

All other columns (morphology, intensities, ...) are ignored.

```text
fov,cell_ID,CenterX_global_px,CenterY_global_px,...
1,1,171430.5,15565.2,...
```

(illustrative: only the columns read are shown; real files carry many more.)

**Cell polygon file** (`*polygons.csv.gz`), one row per outline vertex, the vertices of one cell on consecutive rows:

| Column | Meaning | Unit | Used for |
|---|---|---|---|
| `fov` | FOV number | — | cell id |
| `cellID` | cell number within the FOV (must not be `0`); note the spelling, without the underscore | — | cell id |
| `x_global_px`, `y_global_px` | vertex position on the slide | pixels | outline `vertex_x`, `vertex_y` (converted to µm) |

All other columns are ignored.

```text
fov,cellID,x_global_px,y_global_px,...
1,1,171420,15560,...
1,1,171440,15560,...
1,1,171440,15580,...
```

(illustrative.)

**Coordinates and units.** Every x and y in the three files is multiplied by the same factor, **0.12028 µm per pixel** (the `--um-per-px` default of `reformat_cosmx`), so molecules, centroids and outlines stay aligned. `--units-per-um` and `--jitter-xy` are rejected on this platform. To use another pixel size, see [Pixel size](#pixel-size).

**Naming rules the code relies on:**

- A cell's id is `<fov>_<cell_ID>`, for example `1_1`; the same rule joins the three files.
- A transcript with `cell_ID` `0` is kept and labeled `UNASSIGNED`. A `cell_ID` (or `cellID`) of `0` in the metadata or polygon file stops ingest with an error.
- Probe names starting with `System` are always dropped. The default ingest filter `^(Unassigned|Neg|BLANK|Blank|Intergenic|Deprecated|System|NCS-|NCP-)` also drops the negative-control probes (named `NegPrb1`, `NegPrb2`, ... in the export above). Change it with `--ingest-exclude-feature-regex`.
- Spaces in gene names become `-`.

### If your data is not in the standard layout

Files downloaded from GEO, Zenodo or a collaborator often differ from the AtoMx layout. Try the remedies in this order: (a) rebuild the standard layout, (b) tell `run_together` the file names, (c) fall back to the transcript table alone.

| How the deposit differs | Remedy |
|---|---|
| Files carry a GSM / sample prefix (`GSM0000001_Lung5_Rep1_tx_file.csv.gz`) | Nothing to do for one slide per folder: the default patterns start with `*`, so the prefix still matches. |
| Several slides flattened into one folder | (a) one folder per slide with symbolic links (below), then a `--samples` sheet; or (b) for one slide, a prefixed pattern in `ingest.inputs` (below). |
| Still packed (`.tar`, `.tar.gz`, `.zip`) | Unpack first: `tar -xzf <file>.tar.gz` or `unzip <file>.zip`. |
| Uncompressed `.csv` | `gzip <slide>_tx_file.csv` (and the other two), or change the patterns: `{"ingest": {"inputs": {"--tx": "*tx_file.csv", "--meta": "*metadata*.csv", "--poly": "*polygons.csv"}}}`. |
| Two files match one pattern (for example `S1_tx_file.csv.gz` and `S2_tx_file.csv.gz` in one folder) | Make the pattern specific: `{"ingest": {"inputs": {"--tx": "S1_tx_file.csv.gz"}}}`, or split the folder as in (a). |
| Renamed columns (for example `gene` instead of `target`) | Pass the `reformat_cosmx` column options through `ingest.extra_flags`: `{"ingest": {"extra_flags": ["--tx-col-gene gene"]}}`. The options are `--tx-col-fov/-cell/-gene/-x/-y/-z/-cellcomp`, `--meta-col-fov/-cell/-x/-y` and `--poly-col-fov/-cell/-x/-y` (see [`reformat_cosmx`](../reformat_cosmx.md)). |
| Metadata or polygon file not deposited | The `cosmx_smi` profile cannot run: all three files are required, and switching one off in `ingest.inputs` still leaves the cell stage expecting that file. Use (c). |
| Only the transcript file | (c) the generic profile, below. |
| Parquet instead of CSV | Not read by `reformat_cosmx`. Convert to CSV yourself with the same column names, then gzip. |
| Only a cell-by-gene expression matrix (no molecule coordinates) | **Cannot be used**: `run_together` needs per-molecule positions. |

**(a) Rebuild one folder per slide.** For a GEO series whose files for two slides sit in one download folder:

```bash
cd /data/geo                     # holds GSM0000001_Lung5_Rep1_tx_file.csv.gz, GSM0000001_Lung5_Rep1-polygons.csv.gz, ...
for g in GSM0000001_Lung5_Rep1 GSM0000002_Lung6_Rep1; do
    mkdir -p cosmx/$g
    ln -s /data/geo/${g}[-_]* cosmx/$g/      # links the slide's _tx_file, _metadata_file and -polygons files
done

printf 'id\tin_dir\nlung5\t/data/geo/cosmx/GSM0000001_Lung5_Rep1\nlung6\t/data/geo/cosmx/GSM0000002_Lung6_Rep1\n' > samples.tsv
cartloader run_together --platform cosmx_smi --samples samples.tsv --out-dir /data/out/cosmx_lung --dry-run
```

The `[-_]` matters: the polygon file is joined to the prefix with `-`, the other two with `_`. Use `mv` instead of `ln -s` if you do not need to keep the original folder.

**(b) Name the files with patterns.** For a single slide in the same flattened folder, without moving anything:

```bash
cat > lung5.json <<'EOF'
{ "ingest": { "inputs": {
    "--tx":   "GSM0000001_*_tx_file.csv.gz",
    "--meta": "GSM0000001_*_metadata_file.csv.gz",
    "--poly": "GSM0000001_*-polygons.csv.gz" } } }
EOF

cartloader run_together --platform cosmx_smi --in-dir /data/geo --id lung5 \
    --out-dir /data/out/lung5 --config lung5.json --dry-run
```

`ingest.inputs` replaces only the patterns you list; the others keep their defaults. The patterns apply to every sample of a run, so for several slides use (a).

Both commands were checked with `--dry-run` on a rearranged copy of the mock export: each printed one `reformat_cosmx` line per slide naming the right three files, for example (paths changed to the ones above)

```text
cartloader reformat_cosmx --tx /data/geo/GSM0000001_Lung5_Rep1_tx_file.csv.gz --meta /data/geo/GSM0000001_Lung5_Rep1_metadata_file.csv.gz --poly /data/geo/GSM0000001_Lung5_Rep1-polygons.csv.gz --out /data/out/lung5/tsv/lung5/lung5 --exclude-feature-regex "^(Unassigned|Neg|BLANK|Blank|Intergenic|Deprecated|System|NCS-|NCP-)"
```

**(c) Transcript file only.** Use the [generic profile](../../vignettes/subregion_tutorials/generic.md) with the CosMx column preset of `sge_convert`, which reads `x_global_px`, `y_global_px` and `target` from a comma-separated table:

```bash
echo '{ "ingest": { "sge_platform": "cosmx_smi" } }' > cosmx_generic.json

cartloader run_together --platform generic \
    --raw-transcript /data/geo/GSM0000001_Lung5_Rep1_tx_file.csv.gz \
    --config cosmx_generic.json --units-per-um 8.314 \
    --id lung5 --out-dir /data/out/lung5_tx
```

`--units-per-um` is pixels per µm: `8.314` is 1 / 0.12028, the value the `cosmx_smi` profile uses; the [starter tutorial](../../vignettes/subregion_tutorials/cosmxsmi.md) uses `8.333333` (120 nm per pixel). What is lost: the cell layer (the planning output says `WARNING: no cell-level analysis is planned`), because CosMx cell numbers are only unique within a FOV and the generic route does not combine them with the FOV. Images are not part of either route by default.

### Check before you run

Add `--dry-run` to the command. It writes `run_together.mk` and `run_together.resolved.json` in `--out-dir` and prints every command without running any.

1. Find the `reformat_cosmx` line. It must name one file each after `--tx`, `--meta` and `--poly`; these are the files that will be read. (The file names appear only here and in `run_together.mk`; `run_together.resolved.json` lists the patterns, not the matches.)
2. In `run_together.resolved.json`, each sample's `roles` must show the two cell files ingest will write:

    ```json
    "roles": {
     "xy": "/data/out/cosmx_slide1/tsv/rep1/rep1.metadata.csv.gz",
     "boundaries": "/data/out/cosmx_slide1/tsv/rep1/rep1.polygons.csv.gz"
    }
    ```

3. The `run_ficture2_multi_cells` line must carry `--list-boundaries` and `--list-xy`.

After the ingest stage has run, look first at `tsv/<id>/<id>.transcripts.tsv.gz` (coordinates should be in µm, and `cell_id` should be `<fov>_<cell>` or `UNASSIGNED`), then `tsv/<id>/<id>.metadata.csv.gz` and `tsv/<id>/<id>.polygons.csv.gz`.

---

## Profile defaults

How these defaults are set: [How Each Platform Is Configured](../platform_profiles.md#cosmx_smi) prints this profile in full, explains every key, compares it with the other platforms, and shows the same run written as a generic config.

What the CosMx profile does in each stage. The stage table for every platform is in [How the Pipeline Works](../../vignettes/concepts.md#at-a-glance).

| Stage | What happens for CosMx | Controlled from run_together by |
|---|---|---|
| **ingest** ([`reformat_cosmx`](../reformat_cosmx.md)) | Reads the three CSV files, converts pixel coordinates to µm and writes a transcript table plus cell centroid and cell polygon files (see [What ingest writes](#what-ingest-writes)). Applies the ingest feature filter. No `xy.png` picture is drawn. | config `ingest.inputs`, `ingest.extra_flags`; `--ingest-exclude-feature-regex` and the other `--ingest-*` filters |
| **ficture-hex** (`run_ficture2_multi`) | Learns factors in hexagons of `--width` µm and decodes them for every molecule. | `--width`, `--n-factor`, `--min-ct-per-unit-hexagon`; config `ficture` |
| **ficture-cells** (`run_ficture2_multi_cells`) | One cell analysis, `cartloader`: cells are clustered from the transcripts assigned to each CosMx cell, decoded against the model with the most factors, and given cell points, cell outlines, a heat map and a UMAP. | config `cell_analyses` |
| **cartload** (`run_cartload2`) | Packages transcripts, factors and the cell layer into PMTiles files and writes `catalog.yaml` (gene points split into 500 files). | `--bin-count`; config `cartload` |
| **images** | None by default (see [Images](#images)). | `--image`, `--images`; config `images` |
| **upload** (opt-in) | Uploads the packaged folder to S3. | `--s3-upload`, `--collection`, `--s3-prefix` |

| Option | Default for CosMx | What it changes |
|---|---|---|
| `--width` | `12` | Hexagon width in µm used to train the factors. |
| `--n-factor` | `12,24,48` | Number of factors; one model per value. |
| `--min-ct-per-unit-hexagon` | `100` | Hexagons with fewer transcripts are not used for training. The CosMx profile uses 100 instead of the usual 50. |
| `--id` | `rep1` | Sample id. |

The CosMx export's own cell types or clusters are not imported. Transcripts already carry a cell number, so no point-in-polygon cell assignment is needed (unlike MERSCOPE).

### What ingest writes

Under `tsv/<id>/` (for example `tsv/rep1/rep1.transcripts.tsv.gz`):

| File | Columns | Used as |
|---|---|---|
| `<id>.transcripts.tsv.gz` | `X`, `Y`, `gene`, `count`, `cell_id`, `Z` (+ `CellComp`) | The transcript table for FICTURE and packaging |
| `<id>.metadata.csv.gz` | `cell_id`, `X`, `Y` | Cell centroids |
| `<id>.polygons.csv.gz` | `cell_id`, `vertex_x`, `vertex_y` | Cell outlines |

All coordinates in these files are in µm. For the example rows above:

```text
X          Y         gene   count  cell_id     Z  CellComp
20847.790  1854.795  Cryab  1      UNASSIGNED  0  None
20618.907  1872.852  Ago2   1      1_1         2  Cytoplasm
```

(tab-separated; aligned here for display.)

---

## Pixel size

`reformat_cosmx` multiplies global pixel coordinates by **0.12028 µm per pixel** (its `--um-per-px` default). The starter tutorial and the [units FAQ](../../faq/define_units_per_um.md) instead use **120 nm** per pixel (`--units-per-um 8.333333`, that is 1000 / 120), the value given in the README of the example dataset. The two differ by about 0.2%, so either is fine for viewing, but distances in µm are slightly different.

Which value is correct for a given CosMx instrument is not established here ([Known Gaps](../../faq/known_gaps.md#platforms)); check the documentation that came with your export. To use a different value, pass it to the ingest step:

```bash
cat > cosmx_px.json <<'EOF'
{ "ingest": { "extra_flags": ["--um-per-px 0.12"] } }
EOF

cartloader run_together --platform cosmx_smi \
    --in-dir /data/cosmx/slide1_export --out-dir /data/out/cosmx_slide1 \
    --config cosmx_px.json
```

The same factor is applied to transcripts, centroids and polygons, so they stay aligned. A finished run does not notice the change by itself, and the files ingest already converted are reused: add `--restart` to rebuild everything, or use a new `--out-dir` (see [How do I resume a run, or rerun everything from scratch?](../../faq/restart_or_resume.md)).

---

## Images

The CosMx profile detects no images. You can add one with `--image` or an `--images` sheet (see [Background Images](../../vignettes/images.md)). Which CosMx image file to use, and the pixel size and offset needed to place it on the µm coordinates, are not covered ([Known Gaps](../../faq/known_gaps.md#images)).

---

## Running it

Point `--in-dir` at the folder that holds the export's CSV files:

```bash
cartloader run_together --platform cosmx_smi \
    --in-dir /data/cosmx/slide1_export --out-dir /data/out/cosmx_slide1 -j 8 --threads 8
```

The result is packaged in `cartl/cosmx_slide1-rep1/` under `--out-dir`: the packaged directory is `cartl/<out-dir name>-<id>/`, shortened to `cartl/<id>/` when the last part of `--out-dir` is the id itself. An export whose transcript file ends in `tx_unique.csv.gz` needs `{ "ingest": { "inputs": { "--tx": "*tx_unique.csv.gz" } } }` in a `--config` file (see the pattern rules [above](#if-your-data-is-not-in-the-standard-layout)).

- **What each option means, on a small dataset**: the [CosMx SMI starter tutorial](../../vignettes/subregion_tutorials/cosmxsmi.md).
- **What the run produces**: [Understanding Your Results](../../vignettes/results.md). **Uploading it**: [Share and Publish](../../vignettes/publish.md).
- **Other changes, or the whole run as one JSON file**: [Customizing a Run](../../vignettes/customize.md) and [Specifying Inputs](../run_together_inputs.md).

### Several slides (sample sheet)

For raw exports, give one `in_dir` per row in a tab-separated sheet with a header. Each slide is reformatted on its own; one shared FICTURE model is then trained across all of them ([Multiple Samples with run_together](../../vignettes/pipelines/run_together_multi.md)).

```
id      in_dir
s1      /data/cosmx/s1
s2      /data/cosmx/s2
```

```bash
cartloader run_together --platform cosmx_smi --samples samples.tsv \
    --out-dir /data/out/cosmx_joint -j 8
```

For slides that were **already reformatted** (for example by an earlier run), point the role columns at the files ingest wrote. Ingest is then skipped for that slide. The columns are the role names `transcript`, `xy` (cell centroids) and `boundaries` (cell polygons); the aliases `tsv`, `cell_xy` and `cell_boundary` are accepted too.

```
id      transcript                                  xy                                        boundaries
s1      /data/out/old/tsv/s1/s1.transcripts.tsv.gz  /data/out/old/tsv/s1/s1.metadata.csv.gz   /data/out/old/tsv/s1/s1.polygons.csv.gz
```

---

## See also

- [`reformat_cosmx`](../reformat_cosmx.md) · [Specifying Inputs](../run_together_inputs.md) · [run_together reference](../run_together.md)
- [Understanding Your Results](../../vignettes/results.md) · [Troubleshooting](../../faq/troubleshooting.md)
- Starter tutorial: [CosMx SMI](../../vignettes/subregion_tutorials/cosmxsmi.md)

!!! info "Related guides"
    - Changing defaults such as widths, factor counts or cell analyses: [Customizing a Run](../../vignettes/customize.md).

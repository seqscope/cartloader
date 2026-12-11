# Platform: 10x Atera (`--platform 10x_atera`)

This page explains what `run_together` expects from a **10x Atera** output bundle, what it reads from each file, what comes out, and how to prepare data that does not arrive in the standard layout.

!!! warning "Newer platform: partly tested"
    Atera support is recent. For this page, the Atera conversion step (`reformat_atera`) was run on 10x's tiny public Atera sample bundle, and every `run_together` behavior below was checked with `--dry-run`. The following have **not** been tested end to end for this page:

    - a complete `run_together` run (all stages) on an Atera bundle;
    - the H&E image (the tiny sample has none);
    - joint (multi-sample) runs, where the 10x cluster sets are imported per sample;
    - bundles other than the tiny sample (large panels, other software versions);
    - the Docker image: the repository `Dockerfile` installs CartLoader with the `[ai]` extra only, and whether `zarr` is in the image has not been checked.

An Atera bundle is close to a Xenium output folder, but it stores transcripts, cells and the cell-feature matrix **only** as `.zarr.zip` files: there is no `transcripts.parquet`, `cells.csv.gz` or `clusters.csv`. The `10x_atera` profile therefore starts with its own conversion step, `reformat_atera`, which writes Xenium-style tables that the rest of the pipeline uses as on Xenium. For a Xenium folder, use [`--platform 10x_xenium`](xenium.md).

Before the first run, install the optional `zarr` dependency (zarr 3, which needs Python 3.11 or newer), otherwise ingest stops with `ERROR: reformat_atera reads the Atera *.zarr.zip files with zarr>=3, which is not installed`. Planning (`--dry-run` included) warns about it first: `WARNING: the 10x_atera ingest needs zarr>=3 (Python >= 3.11), which is not installed here; install it with pip install 'cartloader[atera]' before running.` Install it with:

```bash
pip install 'zarr>=3'        # or, in a CartLoader checkout: pip install -e '.[atera]'
```

---

## Expected Input

### What run_together assumes

`run_together` assumes your data is the **standard Atera output bundle as 10x delivers it** for one region: the folder that holds `transcripts.zarr.zip`, `cells.zarr.zip`, `cell_feature_matrix.zarr.zip`, `experiment.spatial` and the `morphology_2d/` images (10x's tiny sample reports `"analysis_sw_version": "atera-1.0.0.0"` in `experiment.spatial`). If the bundle came as one download archive, unpack that archive, but **leave the `*.zarr.zip` files zipped**: `reformat_atera` reads them in place. You point `run_together` at the folder with **`--in-dir`**; all file names inside it are fixed. Several regions go in a sample sheet (`--samples`) with one `in_dir` per region.

### Standard layout

The tree is the tiny sample bundle (`tiny_atera_dataset_outs.zip`), plus the H&E pair the profile also looks for. The comments say what the profile (`assets/run_together_profiles/10x_atera.json`) does with each file.

```
tiny_atera/                                      # --in-dir points here
├── transcripts.zarr.zip                         # molecules (required)
├── cells.zarr.zip                               # cell centroids and outlines (required)
├── cell_feature_matrix.zarr.zip                 # gene names, clusters, cell types (required)
├── experiment.spatial                           # morphology pixel size, for the H&E
├── morphology_2d/
│   ├── ch0000_dapi.ome.tif                      # image: dapi
│   ├── ch0001_atp1a1_cd45_e-cadherin.ome.tif    # image: boundary
│   ├── ch0002_*.ome.tif (channel names other than `ch0000_dapi` are not verified against real data)                       # image: rna
│   └── ch0003_alphasma_vimentin.ome.tif         # image: protein
├── <name>_he_image.ome.tif                      # image: hne (not in the tiny sample)
├── <name>_he_imagealignment.csv                 # H&E alignment (not in the tiny sample)
├── morphology_3d/ch0000_dapi_3d.ome.tif         # ignored
├── binned_transcripts.zarr.zip                  # ignored
├── csc_cell_feature_matrix.zarr.zip             # ignored
├── diffexp_genes/gene_expression_graphclust.csv # ignored (recomputed)
├── analysis_summary_<...>.html  metrics_summary_<...>.csv   # ignored
├── panel_config.json  qc_images.html            # ignored
└── morphology_fov_locations.json  overview_scan.png  overview_scan_fov_locations.json   # ignored
```

**The `.zarr.zip` files are not checked when the run is planned.** `--dry-run` succeeds on a folder without them; the run fails later, in the ingest stage. Check for them yourself (see [Check before you run](#check-before-you-run)).

| Path | Status | Used for | If it is missing |
|---|---|---|---|
| `transcripts.zarr.zip` | **required** | ingest: the molecule table behind every layer | Ingest fails when it runs: `ERROR: file not found: <in-dir>/transcripts.zarr.zip` (after the cell files have been written) |
| `cells.zarr.zip` | **required** | ingest: cell centroids and outlines for every cell layer | Ingest fails at its start: `ERROR: file not found: <in-dir>/cells.zarr.zip` |
| `cell_feature_matrix.zarr.zip` | **required** | ingest: gene names, cell order, molecule counts per cell, cluster and cell-type labels | Ingest fails at its start: `ERROR: file not found: <in-dir>/cell_feature_matrix.zarr.zip` |
| `morphology_2d/ch0000_*.ome.tif` … `ch0003_*.ome.tif` | optional | images stage: layers `dapi`, `boundary`, `rna`, `protein` | Each missing file is skipped without a message |
| `*_he_image.ome.tif` | optional | images stage: layer `hne` | No `hne` layer, no message |
| `*_he_imagealignment.csv` | optional, needed for the H&E | places the H&E on the morphology image | Planning prints `WARNING: sample <id>: H&E image 'hne' (...) is not imported: no alignment CSV matching '*_he_imagealignment.csv' in its in_dir.` |
| `experiment.spatial` | optional, needed for the H&E | `pixel_size` of the morphology image | Not checked at planning. The H&E command reads it with `jq` when it runs, so the H&E step would fail (inferred from the planned command; not run) |
| everything else in the tree | ignored | | |

The ingest-time failures were reproduced by running `reformat_atera` on copies of the tiny bundle with one file removed; the planning-time behaviors with `--dry-run`.

### File contents

All coordinates in an Atera bundle are in **µm** (`transcripts.zarr.zip` declares `"spatial_units": "micron"`), and `reformat_atera` keeps them in µm. The profile applies no unit conversion, and `--units-per-um` is refused on this platform (`ERROR: --units-per-um is not supported on platform '10x_atera' ...`), as is `--jitter-xy`.

#### What is read from the `.zarr.zip` files

Each `.zarr.zip` is a zipped zarr store. These are the arrays `reformat_atera` reads; everything else in the stores is ignored.

| File | Array or attribute | Content | Used for |
|---|---|---|---|
| `transcripts.zarr.zip` | attribute `gene_names` | feature names, in the order the rows are sorted | gene of each molecule; must equal `var/feature_name` of the cell-feature matrix, else `ERROR: transcripts.zarr.zip gene_names differ from cell_feature_matrix features.` |
| | `grid` attribute `grid_keys` | the spatial tiles (`"0,0"`, ...) | which tiles to read |
| | `grid/<tile>/location` | N × 3 float: x, y, z (µm) | `X`, `Y`, `Z` |
| | `grid/<tile>/gene_offset` | per gene, the [start, end) row range in the tile | gene of each row (rows carry no gene column) |
| | `grid/<tile>/quality_score` | calibrated Q-score | rows below 20 are dropped |
| | `grid/<tile>/cell_id` | N × 2 integers (id prefix, dataset suffix) | `cell_id` |
| | `grid/<tile>/overlaps_nucleus` | 1 inside the nucleus, else 0 | `overlaps_nucleus` |
| `cells.zarr.zip` | `cell_id` | N × 2 integers per cell | cell ids |
| | `cell_summary` (column names in its attributes) | `cell_centroid_x`, `cell_centroid_y`, `cell_area`, `nucleus_area` are read | centroids (µm), areas (µm²) |
| | `polygon_sets/1` (`vertices`, `num_vertices`, `cell_index`) | cell outlines; `polygon_sets/0` (nuclei) is ignored | outline vertices (µm) |
| `cell_feature_matrix.zarr.zip` | `obs/cell_id` | cell ids, row by row | must be in the same order as `cells.zarr.zip`, else `ERROR: cell_feature_matrix obs rows are not in cells.zarr.zip cell order; this Atera bundle layout is not supported yet.` |
| | `obs/transcript_counts` | molecules per cell | `transcript_counts` column of the cell table |
| | `var/feature_name` | feature names | gene list |
| | attributes `clusterings`, `cell_annotations` | the cluster sets and annotation levels the bundle holds | which `obs` columns become cluster files |
| | `obs/<key>` for each of them (e.g. `leiden_res_1.0`, `azimuth_broad`) | categorical labels | one cluster file and one label file per set |

Naming rules:

- **Cell ids** are built as in Xenium: the id prefix is written as 8 hexadecimal digits shifted to the letters a–p, followed by `-<suffix>` (for example `abibnbbc-1`). A molecule outside any cell gets `UNASSIGNED`, which the cell analyses ignore.
- **Control features** are removed by the default ingest filter `^(Unassigned|Neg|BLANK|Blank|Intergenic|Deprecated|System|NCS-|NCP-)`. The tiny sample has `NegControlProbe_*`, `NegControlCodeword_*` and `UnassignedCodeword_*` features (79 of its 132 names); 12 of its 1,023 molecules are removed this way. Change the filter with `--ingest-exclude-feature-regex`.
- **Cluster sets.** The first clustering in the bundle (the graph-based Leiden clustering, `leiden_res_1.0` in the sample) is named `graphclust`; every annotation level keeps its own name (`azimuth_broad`, `azimuth_coarse`, `azimuth_fine`, `azimuth_full_hierarchy`). A set named in the attributes but absent from `obs` is skipped with `WARNING: obs has no '<name>' column; skipping`.

#### What `reformat_atera` writes

The ingest step writes these files to `<out-dir>/tsv/<id>/`, named `<id>` plus a suffix. The rows below are from running it on the tiny sample (sample id `rep1`).

| File | Format | Becomes |
|---|---|---|
| `rep1.transcripts.tsv.gz` | gzipped TSV: `X`, `Y`, `gene`, `count`, `cell_id`, `Z`, `overlaps_nucleus`; coordinates rounded to 2 decimals | the molecule table |
| `rep1.cells.csv.gz` | gzipped CSV: `cell_id`, `x_centroid`, `y_centroid`, `transcript_counts`, `cell_area`, `nucleus_area` | cell points (role `xy`) |
| `rep1.cell_boundaries.csv.gz` | gzipped CSV: `cell_id`, `vertex_x`, `vertex_y` | cell outlines (role `boundaries`) |
| `rep1.clusters.<set>.csv` | CSV `Barcode,Cluster`; cluster numbers start at 1, only clusters that hold cells are numbered | one cell layer per set |
| `rep1.clusters.<set>.alias.tsv` | TSV `index`, `alias`: the label of each cluster (index 0 is cluster 1) | cluster names in the viewer |

```text
# rep1.transcripts.tsv.gz
X	Y	gene	count	cell_id	Z	overlaps_nucleus
2.83	18.31	ATOX1	1	mclfkdaj-1	11.22	0
7.89	10.05	ATOX1	1	UNASSIGNED	9.47	0

# rep1.cells.csv.gz
cell_id,x_centroid,y_centroid,transcript_counts,cell_area,nucleus_area
abibnbbc-1,16.316,8.435,55,26.767,4.985

# rep1.cell_boundaries.csv.gz
cell_id,vertex_x,vertex_y
abibnbbc-1,15.470,5.298

# rep1.clusters.azimuth_coarse.csv
Barcode,Cluster
abibnbbc-1,2
cijfnjdd-1,2

# rep1.clusters.azimuth_coarse.alias.tsv
index	alias
0	B cell
1	Coarse Not Confidently Annotated
```

`rep1.clusters.azimuth_full_hierarchy.csv` is written but no default cell analysis uses it.

#### Images

The four `morphology_2d/chNNNN_<stain>.ome.tif` files are JPEG 2000–compressed OME-TIFFs (CartLoader reads them through `imagecodecs`). Together they form one multi-file OME series, but CartLoader opens each file on its own, so each gives exactly one channel; renaming a file does not break this (checked by converting a renamed copy). Each image is placed using the pixel size in its OME-XML. The stain names in the file names come from the bundle; the profile only uses the `ch0000` … `ch0003` prefixes.

The H&E is placed with the 10x alignment CSV (a 3 × 3 matrix) and the morphology pixel size `pixel_size` from `experiment.spatial` (`0.21192053` in the tiny sample), as for a [post-Xenium H&E](xenium.md#he-image).

### If your data is not in the standard layout

The ingest step reads three fixed file names from `--in-dir` and has **no option to name the files one by one**: `--raw-transcript` and `--colname-transcript-*` are refused on this platform. So the main remedy is to rebuild the standard folder.

| What you received | Remedy |
|---|---|
| Files renamed with a sample prefix (`GSM7654321_transcripts.zarr.zip`, ...) | (a) link them under their standard names |
| The `.zarr.zip` files were unzipped into folders (`transcripts.zarr/`) | zip each store back, see below |
| The whole bundle as one `.zip` or `.tar.gz` | unpack it (`unzip`, `tar -xzf`), but not the `.zarr.zip` files inside |
| Morphology images renamed | (a) link them as `morphology_2d/ch000N_<anything>.ome.tif`, or (b) `--image type=dapi,source=<file>` |
| H&E renamed with a prefix | nothing to do while the names still end in `_he_image.ome.tif` and `_he_imagealignment.csv` |
| One of the three `.zarr.zip` files missing | **cannot be used** with this profile: ingest needs all three |
| Only a molecule table exported as CSV/Parquet | (c) `--platform generic` |
| Only a cell-by-gene matrix, no molecule positions | **cannot be used** |

#### (a) Recreate the standard layout with links

For a GEO-style folder where each file carries the prefix `GSM7654321_` (file names illustrative):

```bash
G=/data/GSE000000; P=GSM7654321; A=/data/atera_${P}
mkdir -p $A/morphology_2d
for f in transcripts cells cell_feature_matrix; do
    ln -s $G/${P}_${f}.zarr.zip $A/${f}.zarr.zip
done
ln -s $G/${P}_ch0000_dapi.ome.tif $A/morphology_2d/ch0000_dapi.ome.tif
# for the H&E, also link experiment.spatial and the *_he_image.ome.tif / *_he_imagealignment.csv pair

cartloader run_together --platform 10x_atera --in-dir $A --out-dir /data/out/${P} --dry-run
```

This was checked on a renamed copy of the tiny sample: the dry run planned `reformat_atera --in-dir /data/atera_GSM7654321 ...` and `--img-id dapi`, and `reformat_atera` itself ran through the links and wrote all files.

If the stores were unzipped, zip each one back from inside its folder, without compression and without a top-level folder (checked on the tiny sample, whose re-zipped stores convert to the same 1,023 molecules):

```bash
cd transcripts.zarr && zip -r -0 ../transcripts.zarr.zip . && cd ..
```

#### (b) Options that do apply on Atera

- Images: `--image type=dapi,source=<file>` (repeat per image) or a sample-sheet `dapi` column names an image anywhere. Checked: with an `--in-dir` holding only the three linked `.zarr.zip` files plus `--image type=dapi,source=/data/GSE000000/GSM7654321_ch0000_dapi.ome.tif`, the dry run planned `import_image ... --in-img /data/GSE000000/GSM7654321_ch0000_dapi.ome.tif ... --img-id dapi`.
- Conversion settings: `ingest.extra_flags` in `--config` passes options to `reformat_atera`, for example a stricter quality cutoff: `{ "ingest": { "extra_flags": ["--min-phred-score 30"] } }` (the dry run then ends the `reformat_atera` line with `--min-phred-score 30`).

#### (c) Only a molecule table survives: use `--platform generic`

If you have the molecules as a table (for example one a collaborator exported, or the `.transcripts.tsv.gz` written by an earlier CartLoader run) but not the bundle, run it through the [generic platform](../../vignettes/subregion_tutorials/generic.md); the [Xenium page](xenium.md#c-only-a-molecule-table-survives-use-platform-generic) has a worked command for a Xenium-style table. You lose the 10x cluster and cell-type layers, the cell outlines unless you supply them, and the images unless you add them with `--image`.

### Check before you run

The dry run does not open the `.zarr.zip` files, so first confirm they are there and are zip files:

```bash
ls -l /data/tiny_atera/*.zarr.zip      # transcripts, cells and cell_feature_matrix must be listed
unzip -l /data/tiny_atera/cells.zarr.zip | head -5
```

Then add `--dry-run` to your command:

```bash
cartloader run_together --platform 10x_atera \
    --in-dir /data/tiny_atera --out-dir /data/out/tiny_atera \
    -j 8 --threads 8 --dry-run
```

On the tiny sample it prints (shortened with `...`):

```text
cartloader reformat_atera --in-dir /data/tiny_atera --out /data/out/tiny_atera/tsv/rep1/rep1 --threads 8 --exclude-feature-regex "^(Unassigned|Neg|BLANK|Blank|Intergenic|Deprecated|System|NCS-|NCP-)"
cartloader run_ficture2_multi_cells --all --out-prefix cartloader ...
cartloader run_ficture2_multi_cells --all --out-prefix graphclust ... --list-cluster ...
cartloader run_ficture2_multi_cells --all --out-prefix azimuth-broad ...
cartloader run_ficture2_multi_cells --all --out-prefix azimuth-coarse ...
cartloader run_ficture2_multi_cells --all --out-prefix azimuth-fine ...
cartloader import_image ... --in-img /data/tiny_atera/morphology_2d/ch0000_dapi.ome.tif ... --img-id dapi ...
```

plus one `import_image` line per remaining channel, and a `cartloader image_xenium_hne2pmtiles` line when the H&E pair is present. In `run_together.resolved.json`, `samples[0].roles` and `samples[0].produced` list the files the ingest step will write (they do not exist yet):

```json
"roles": {
  "xy": "/data/out/tiny_atera/tsv/rep1/rep1.cells.csv.gz",
  "boundaries": "/data/out/tiny_atera/tsv/rep1/rep1.cell_boundaries.csv.gz",
  "clusters": "/data/out/tiny_atera/tsv/rep1/rep1.clusters.graphclust.csv"
},
"produced": {
  "clusters_azimuth_broad": "/data/out/tiny_atera/tsv/rep1/rep1.clusters.azimuth_broad.csv",
  ...
}
```

After the ingest stage has run, check `<out-dir>/tsv/<id>/`: the ingest log lines `Wrote <n> transcripts ... (<n> dropped by Q-score < 20, <n> by feature filtering)` and one `<set>: <n> clusters, <n> cells` line per cluster set, then the first rows of `<id>.transcripts.tsv.gz` and `<id>.cells.csv.gz`. Unlike Xenium, the Atera ingest draws no `xy.png`. If a cluster set is missing (the bundle has no Azimuth annotation, for example), its cell analysis fails when it runs; remove it as shown under [Cell layers](#cell-layers).

---

## Profile defaults

How these defaults are set: [How Each Platform Is Configured](../platform_profiles.md#10x_atera) prints this profile in full, explains every key, compares it with the other platforms, and shows the same run written as a generic config.

The defaults are the same as on every platform: 12 µm hexagons with 12, 24 and 48 factors; packaging with `--pmtiles-pmpoint --bin-count 500`. The stage table for every platform is in [How the Pipeline Works](../../vignettes/concepts.md#at-a-glance).


| Stage | What happens for Atera |
|---|---|
| **ingest** (`reformat_atera`) | Reads the three `.zarr.zip` files and writes the molecule table, cell table, outline table and one cluster file plus label file per cluster set. Drops molecules with Q-score below 20 and control features. Runs `--threads` workers in parallel. |
| **ficture-hex** (`run_ficture2_multi`) | Learns and decodes factors from the molecules, as on every platform. |
| **ficture-cells** (`run_ficture2_multi_cells`) | Five cell analyses against the model with the most factors (see below). |
| **cartload** (`run_cartload2`) | Packages everything; gives the Azimuth layers their display names and cluster labels. |
| **images** (`import_image`, `image_xenium_hne2pmtiles`) | The four `morphology_2d` channels and, if present, the H&E. |

---

## Cell layers

| Layer id | Display name | Clusters from |
|---|---|---|
| `cartloader` | | clustered by CartLoader from the molecules in each cell |
| `graphclust` | | the bundle's first clustering (Leiden) |
| `azimuth-broad` | Azimuth broad | annotation level `azimuth_broad`, with its cell-type labels |
| `azimuth-coarse` | Azimuth coarse | annotation level `azimuth_coarse`, with labels |
| `azimuth-fine` | Azimuth fine | annotation level `azimuth_fine`, with labels |

In a joint run (`--samples` with two or more regions), `cartloader` is decoded jointly and the other four are imported per sample with `import_xenium_cell`, as the `xeniumranger` layer is on Xenium (seen in a dry run; not run end to end). An Atera bundle has no 10x UMAP file, so these per-sample layers are expected to have no UMAP (inferred from the importer's defaults; not tested).

To keep only some layers, replace the list in a `--config` file. For a bundle without Azimuth annotations:

```json
{ "cell_analyses": { "replace": [
  { "id": "cartloader", "uses": ["boundaries", "xy"] },
  { "id": "graphclust", "uses": ["clusters", "boundaries", "xy"], "multi_import": "import_xenium_cell" }
] } }
```

With this config the dry run plans only the `cartloader` and `graphclust` cell analyses.

---

## Running it

```bash
cartloader run_together \
    --platform 10x_atera \
    --in-dir /data/atera_kidney \
    --out-dir /data/out/atera_kidney \
    -j 8 --threads 8
```

The sample id is `rep1` unless you pass `--id`, so the result is packaged in `cartl/atera_kidney-rep1/` under `--out-dir`: the packaged directory is `cartl/<out-dir name>-<id>/`, shortened to `cartl/<id>/` when the last part of `--out-dir` is the id itself.

- **Several regions with one shared model**: a sample sheet with one `id` and `in_dir` per row and `--samples` in place of `--in-dir`; see [Multiple Samples with run_together](../../vignettes/pipelines/run_together_multi.md) and the joint-run note under [Cell layers](#cell-layers).
- **What the run produces**: [Understanding Your Results](../../vignettes/results.md). **Uploading it**: [Share and Publish](../../vignettes/publish.md). **Other changes**: [Customizing a Run](../../vignettes/customize.md).

---

## See also

- [10x Xenium](xenium.md) · [Generic platform](generic.md)
- [Specifying Inputs](../run_together_inputs.md) · [Image Modalities](../run_together_images.md) · [Background Images](../../vignettes/images.md) · [run_together reference](../run_together.md)

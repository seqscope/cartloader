# How Each Platform Is Configured

Every `--platform` name selects a **platform profile**: a small JSON file that records every platform-specific choice `run_together` makes, such as which files to look for, how to read the transcripts, which cell analyses to run and which images to import. The pipeline code has no special case for any platform name. Everything that makes a Xenium run differ from a Visium HD run is in these files.

This page shows those files and explains them:

- [How a profile is applied](#how-a-profile-is-applied): the order in which profile, command line and `--config` are combined, and how to see the result.
- [What a profile can contain](#what-a-profile-can-contain): each key, what it does, and its value on **every** platform, side by side.
- [Each platform as a generic run](#each-platform-as-a-generic-run): each built-in profile in full, why each choice is made, and the `--platform generic` command that plans the identical run.
- [Ingest presets of `sge_convert`](#ingest-presets-of-sge_convert): the column names, units and delimiter behind `ingest.sge_platform`.
- [Writing your own profile](#writing-your-own-profile): a worked example with `--platform-json` and `--config`.

A few terms used below:

- **Profile**: the file `assets/run_together_profiles/<name>.json` in the CartLoader repository. `--platform <name>` loads it.
- **Ingest**: the first stage, which turns the platform's raw files into CartLoader's molecule table (X and Y in µm, gene, count). Most platforms use [`sge_convert`](./sge_convert.md) for it.
- **Preset**: a set of column names and reading rules built into `sge_convert` for one platform (`sge_convert --platform <preset>`). A profile selects one with `ingest.sge_platform`. A preset and a profile are different things: `--platform merfish` is a profile, and `vizgen_merscope` is the preset it uses.
- **Role**: the kind of input a file supplies, such as `xy` (cell centroids) or `boundaries` (cell outlines). See [Specifying Inputs](./run_together_inputs.md).

The tables and JSON blocks on this page were generated from the nine profile files in the working tree on 2026-12-10. If a profile has changed since then, the file is the authority. Run `--dry-run` and read `run_together.resolved.json` to see the values a run actually uses.

---
## How a profile is applied

### The order of the layers

`run_together` builds one configuration from up to four sources. The code (`build_config` in `cartloader/scripts/run_together.py`) applies them in this order:

| Step | Source | How it is merged |
|---|---|---|
| 1 | The built-in profile named by `--platform` | Loaded as is |
| 2 | `--platform-json <file>` (optional) | Deep-merged over step 1: blocks (`ingest`, `roles`, ...) merge key by key; a **list** (`extra_flags`, `images`, `cell_analyses`, ...) replaces the profile's list whole. The file is not checked for unknown keys |
| 3 | `--width`, `--n-factor`, `--no-ficture`, `--project-models` | Rewrite the factor-model entry (`ficture`) |
| 4 | `--config <file>` (optional) | Deep-merged like step 2, except that `ficture`, `cell_analyses` and `images` are merged **by `id`** (same id: merged; new id: added; `{"replace": [...]}`: replaces the list). Unknown keys stop the run |
| 5 | The other command-line flags (`--units-per-um`, `--bin-count`, `--colname-*`, the feature filters, `--min-ct-per-unit-hexagon`, the `--pmtiles-*` flags, ...) | Each flag that is given **wins** over the profile and the config |
| 6 | `ficture_defaults` and `cell_defaults` | Copied into every `ficture` and `cell_analyses` entry that does not set the key itself |

Two exceptions to "the command line wins", each reported with a `WARNING:` when it happens (all checked with `--dry-run`):

- A `ficture` block in `--config` that sets `n_factor` or `width` on the same entry wins over `--n-factor` / `--width`.
- `resources.threads` and `resources.n_jobs` in `--config` (or in a profile) win over `--threads` and `-j` for the stage commands. `--max-ram-gb` does win over `resources.max_ram_gb`.

A flag inside `ingest.extra_flags` is appended after the flags `run_together` writes itself, so it wins over them. The one exception is `--units-per-um`: when `--units-per-um` (or `ingest.units_per_um`) is given, a `--units-per-um` entry in the profile's `extra_flags` (the Seq-Scope profile's `--units-per-um 1000`, [see below](#seqscope)) is dropped, so the value you gave is the one passed. A `--config` that sets `ingest.extra_flags` replaces the profile's list, and the profile flags that drop out are named: `WARNING: --config ingest.extra_flags replaces the platform profile's list, so these profile flags are no longer passed: <flags>. Repeat any you still want in your list.`

`--platform` must always name one of the nine built-in profiles. `--platform-json` and `--config` change a profile; they cannot add a new platform name. The profile `generic` is the usual starting point for data that fits no other profile.

### See the resolved configuration

Every run, including a dry run, writes the merged result to `<out-dir>/run_together.resolved.json` next to the master Makefile `<out-dir>/run_together.mk`:

```bash
cartloader run_together --platform 10x_xenium --in-dir /data/xenium_outs \
    --out-dir OUT --dry-run
# then read OUT/run_together.resolved.json (every key below, with its final value)
# and OUT/run_together.mk (every stage command)
```

With `--out-root` instead of `--out-dir`, both files are written in the `--out-root` directory. Keys whose names begin with `_` are internal and are left out of the file.

---
## What a profile can contain

The tables below list every key that appears in at least one built-in profile, plus the few that a profile or `--config` may add. Each table has one column per platform. `–` means the key is absent from that profile, so the value in the last column applies. The function names in the "Read by" lists are in `cartloader/scripts/run_together.py`.

### Ingest: where the transcripts come from

| Key | Meaning | Read by |
|---|---|---|
| `ingest.method` | Which ingest step runs. `sge_convert` (default); `reformat_atera` or `reformat_cosmx` (a platform-specific `cartloader` command that writes the transcript and the cell files); `stereoseq` (SAW expands the GEF files, then `sge_convert` reads the result) | `cmd_sge_convert`, `cmd_reformat`, `cmds_stereoseq_ingest` |
| `ingest.sge_platform` | The `sge_convert --platform` preset ([table below](#ingest-presets-of-sge_convert)). When absent, the profile name is used, so the `generic` profile runs `sge_convert --platform generic` | `cmd_sge_convert` |
| `ingest.in_dir_flag` | Pass `--in-dir` itself to the ingest command under this flag. Seq-Scope: the folder **is** the matrix folder; Atera: `reformat_atera` reads the bundle | `cmd_sge_convert`, `cmd_reformat` |
| `ingest.raw_input_flag` | The `sge_convert` flag that receives `--raw-transcript` | `cmd_sge_convert` |
| `ingest.autodetect` | Candidate transcript files under `--in-dir`, in order; the first that exists is passed with its flag | `cmd_sge_convert`, `ingest_source_problem` |
| `ingest.inputs` | Fixed input files under `--in-dir`, as flag → path. For `reformat_*` the path is a pattern that must match exactly one file | `cmd_sge_convert`, `cmd_reformat` |
| `ingest.input_roles` | An `sge_convert` flag fed from a sample role instead of `--in-dir` (Illumina: `--in-mex` from the `mex` sheet column) | `cmd_sge_convert` |
| `ingest.produces` | Files a `reformat_*` step writes, as key → file-name suffix. A key that is a role name (`transcript`, `xy`, `boundaries`, `clusters`) fills that role; other keys are outputs a cell analysis can name in `role_from` / `alias_from` | `add_targets` |

<!-- generated by gen_tables.py: ingest_route -->
| Key | `10x_xenium` | `10x_atera` | `10x_visium_hd` | `cosmx_smi` | `merfish` | `illumina` | `stereoseq` | `seqscope` | `generic` | Default when absent |
|---|---|---|---|---|---|---|---|---|---|---|
| `ingest.method` | – | `reformat_atera` | – | `reformat_cosmx` | – | – | `stereoseq` | – | – | `sge_convert` |
| `ingest.sge_platform` | `10x_xenium` | – | `10x_visium_hd` | – | `vizgen_merscope` | `illumina` | `bgi_stereoseq` | `seqscope` | – | the `--platform` name |
| `ingest.in_dir_flag` | – | `--in-dir` | – | – | – | – | – | `--in-mex` | – | none |
| `ingest.raw_input_flag` | – | – | – | – | `--in-csv` | – | – | `--in-csv` | – | `--in-csv` |
| `ingest.autodetect` | `transcripts.csv.gz` → `--in-csv`; `transcripts.parquet` → `--in-parquet`; `transcripts/transcripts.parquet` → `--in-parquet` | – | – | – | `detected_transcripts.csv.gz` → `--in-csv`; `detected_transcripts.csv` → `--in-csv`; `transcripts.csv.gz` → `--in-csv`; `transcripts.csv` → `--in-csv` | – | – | – | – | none |
| `ingest.inputs` | – | – | `--scale-json`: `binned_outputs/square_002um/spatial/scalefactors_json.json`; `--in-mex`: `binned_outputs/square_002um/filtered_feature_bc_matrix/`; `--pos-parquet`: `binned_outputs/square_002um/spatial/tissue_positions.parquet` | `--tx`: `*tx_file.csv.gz`; `--meta`: `*metadata*.csv.gz`; `--poly`: `*polygons.csv.gz` | – | – | – | – | – | none |
| `ingest.input_roles` | – | – | – | – | – | `--in-mex`: `mex` | – | – | – | none |
| `ingest.produces` (keys) | – | `transcript`, `xy`, `boundaries`, `clusters`, `clusters_azimuth_broad`, `alias_azimuth_broad`, `clusters_azimuth_coarse`, `alias_azimuth_coarse`, `clusters_azimuth_fine`, `alias_azimuth_fine`, `clusters_azimuth_full_hierarchy`, `alias_azimuth_full_hierarchy` | – | `transcript`, `xy`, `boundaries` | – | – | – | – | – | none |

### Ingest: how the transcripts are read

| Key | Meaning | Read by |
|---|---|---|
| `ingest.units_per_um` | Coordinate units per µm in the raw input (`--units-per-um`). Only passed when set; otherwise the preset decides (1 for most, 1000 for the Seq-Scope raw TSV, read from the barcodes for Illumina, from `scalefactors_json.json` for Visium HD) | `build_config`, `cmd_sge_convert`, `cmds_stereoseq_ingest` |
| `ingest.csv_colnames` | Column names of the raw table: `x`, `y`, `feature`, `count` (the `--colname-transcript-*` flags write here). They replace the preset's columns | `cmd_sge_convert`, `cmds_stereoseq_ingest` |
| `ingest.csv_colnames_others` | Extra columns carried into the molecule table after X, Y, gene, count. The first is column 5, which the cell analyses read as the cell ID | `cmd_sge_convert` |
| `ingest.csv_colname_cell` | A cell-ID column of the raw table, carried to column 5 (`--colname-transcript-cell` writes here). No profile sets it | `cmd_sge_convert` |
| `ingest.csv_colname_cell_auto` | A cell-ID column to use **when present** and nothing else assigns molecules to cells (no boundaries, matrix or cell-by-gene file). `--colname-transcript-cell none` turns it off | `autodetect_transcript_cell_column` |
| `ingest.assign_cell_id` | After ingest, give each molecule the cell whose outline contains it (`spatula tsv-add-cell-id`), reading the outline columns from `roles.boundaries` | `add_targets`, `cmd_tsv_add_cell_id` |
| `ingest.extra_flags` | Options appended, as written, to the ingest command | `cmd_sge_convert`, `cmd_reformat` |
| `ingest.jitter_xy` | Random offset in µm added to X and Y at ingest (`--jitter-xy`). No profile sets it; refused for `reformat_*` | `build_config`, `cmd_sge_convert` |

<!-- generated by gen_tables.py: ingest_read -->
| Key | `10x_xenium` | `10x_atera` | `10x_visium_hd` | `cosmx_smi` | `merfish` | `illumina` | `stereoseq` | `seqscope` | `generic` | Default when absent |
|---|---|---|---|---|---|---|---|---|---|---|
| `ingest.units_per_um` | – | – | – | – | – | – | `2` | – | – | not passed: the `sge_convert` preset decides |
| `ingest.csv_colnames` | – | – | – | – | – | – | `feature`: `geneName`; `count`: `ExonCount` | – | – | the preset's columns |
| `ingest.csv_colnames_others` | `cell_id`, `z_location`, `overlaps_nucleus`, `nucleus_distance` | – | – | – | – | – | – | – | – | none |
| `ingest.csv_colname_cell_auto` | – | – | – | – | `cell_id` | – | – | – | – | none |
| `ingest.assign_cell_id` | – | – | – | – | `true` | `true` | – | – | – | `false` |
| `ingest.extra_flags` | `--sge-visual` | – | `--sge-visual`, `--scale-xy 2.0` | – | – | `--sge-visual` | `--csv-comment` | `--units-per-um 1000`, `--icols-mtx 2`, `--sge-visual` | – | none |

Other `ingest` keys accepted by `--config`: `gef_suffix` and `feature_file` (used only in Stereo-seq messages and the cell-bin feature check) and `cellxgene_blank_prefix`.

### Roles: which companion files are found, and their columns

A `roles.<role>` entry tells `resolve_sample` where to look for a file of that role when the sample does not name one: `file` is a path under `--in-dir`, `suffix` is appended to `--in-prefix`. The column keys are passed to the commands that read the file: `xy` columns to `run_ficture2_multi_cells` (`cmd_cells`), `boundaries` columns to `spatula tsv-add-cell-id` (`cmd_tsv_add_cell_id`, used only with `ingest.assign_cell_id`). A file named in a sample sheet, a `--config` sample or a single-sample flag (`--in-cell-xy`, ...) always wins over auto-detection.

<!-- generated by gen_tables.py: roles -->
| Key | `10x_xenium` | `10x_atera` | `10x_visium_hd` | `cosmx_smi` | `merfish` | `illumina` | `stereoseq` | `seqscope` | `generic` | Default when absent |
|---|---|---|---|---|---|---|---|---|---|---|
| `roles.transcript` file | – | – | – | – | – | – | – | – | `transcripts.tsv.gz` | not auto-detected |
| `roles.xy` file | `cells.csv.gz` | – | – | – | `cell_metadata.csv` | – | – | – | `cells.csv.gz` | not auto-detected |
| `roles.xy` columns | x=`x_centroid`, y=`y_centroid` | x=`x_centroid`, y=`y_centroid` | – | x=`X`, y=`Y` | cell=`""`, x=`center_x`, y=`center_y` | cell=`cell_id`, x=`X`, y=`Y` | – | – | x=`X`, y=`Y` | x=`X`, y=`Y`; cell from `--colname-cell` |
| `roles.boundaries` file | `cell_boundaries.csv.gz` | – | `segmented_outputs/cell_segmentations.geojson` | – | `cell_boundaries.csv` | – | – | – | `cell_boundaries.csv.gz` | not auto-detected |
| `roles.boundaries` columns | – | – | – | – | cell=`cell_id`, x=`vertex_x`, y=`vertex_y` | cell=`cell_id`, x=`vertex_x`, y=`vertex_y` | – | – | – | cell=`cell_id`, x=`vertex_x`, y=`vertex_y` |
| `roles.clusters` file | `analysis/clustering/gene_expression_graphclust/clusters.csv` | – | – | – | – | – | – | – | – | not auto-detected |
| `roles.mex` file | – | – | `segmented_outputs/filtered_feature_cell_matrix` | – | – | – | – | – | – | not auto-detected |
| `roles.cellxgene` file | – | – | – | – | `cell_by_gene.csv` | – | – | – | – | not auto-detected |
| `roles.gef` / `roles.cellbin_gef` | – | – | – | – | – | – | `<in_prefix>.tissue.gef`; `<in_prefix>.cellbin.gef` | – | – | not auto-detected |
| other `roles` keys | – | – | boundaries.format=`geojson`; boundaries.cell_id_format=`cellid_{:09d}-1`; boundaries.cell_id_prop=`cell_id`; boundaries.units_json=`binned_outputs/square_002um/spatial/scalefactors_json.json` | – | – | – | – | – | – | none |

### Factor models

| Key | Meaning | Read by |
|---|---|---|
| `ficture[]` | Factor analyses, one entry per `id`. `mode` `train` learns new models (one per `width` × `n_factor`); `--width` / `--n-factor` rewrite this entry | `build_config`, `cmd_ficture_analysis` |
| `ficture_defaults.min_ct_per_unit_hexagon` | Hexagons with fewer molecules are not used for training (`--min-ct-per-unit-hexagon` wins) | `build_config`, `cmd_ficture_analysis` |
| `ficture_defaults.decode_scale` | `run_ficture2_multi --decode-scale`: the pixel size of the decoded factor images | `cmd_ficture_analysis` |
| `ficture_defaults.cooc_graph`, `ficture_defaults.cooc_pixel_size` | `run_ficture2_multi --cooc-graph` and `--cooc-pixel-size`: how molecules are paired; used only for models with `cooc_init` | `resolve_cooc_init`, `cmd_ficture_analysis` |

<!-- generated by gen_tables.py: ficture -->
| Key | `10x_xenium` | `10x_atera` | `10x_visium_hd` | `cosmx_smi` | `merfish` | `illumina` | `stereoseq` | `seqscope` | `generic` | Default when absent |
|---|---|---|---|---|---|---|---|---|---|---|
| `ficture[].mode` | `train` | `train` | `train` | `train` | `train` | `train` | `train` | `train` | `train` | (no entry: no factor model) |
| `ficture[].width` | `12` | `12` | `12` | `12` | `12` | `12` | `12` | `12` | `12` | – |
| `ficture[].n_factor` | `12,24,48` | `12,24,48` | `12,24,48` | `12,24,48` | `12,24,48` | `12,24,48` | `12,24,48` | `12,24,48` | `12,24,48` | – |
| `ficture_defaults.min_ct_per_unit_hexagon` | – | – | – | `100` | – | – | – | – | – | `50` |
| `ficture_defaults.decode_scale` | – | – | `2` | – | – | – | – | – | – | not passed (`run_ficture2_multi` default 1) |
| `ficture_defaults.cooc_graph` | – | – | `pixel` | – | – | – | – | – | – | not passed (punkst default `delaunay`) |
| `ficture_defaults.cooc_pixel_size` | – | – | `2` | – | – | – | – | – | – | – |

The factor settings are deliberately the same on every platform: 12 µm hexagons and models with 12, 24 and 48 factors. Only CosMx changes the training threshold and only Visium HD the image scale.

### Cell analyses

A cell analysis is a set of per-cell labels packaged as cell points and outlines. It runs for the samples that have the roles it needs:

| Key | Meaning |
|---|---|
| `uses` | Roles a sample must have, all of them |
| `any_uses` | At least one of these roles must be present (`tx_cell_id` means "the raw transcript carries a cell-ID column") |
| `optional_uses` | Roles passed along when present |
| `require_all` | Run only when **every** sample of the run has the roles (joint decode) |
| `generic_cell` | The `generic` rule: run when `--colname-cell` is given **or** every sample has a `mex`; both is an error, neither skips it |
| `multi_import` | In a multi-sample run, import this analysis per sample with that command (`cartloader import_xenium_cell`) instead of decoding it jointly |
| `name`, `role_from`, `alias_from` | Display name; a role taken from a `reformat_*` output (`ingest.produces` key); a cluster-label file from such an output |

These are read by `_resolve_cell_inputs`, `_contributes`, `plan_cell_analyses` and `plan_images` (for `multi_import`).

<!-- generated by gen_tables.py: cells -->
| Key | `10x_xenium` | `10x_atera` | `10x_visium_hd` | `cosmx_smi` | `merfish` | `illumina` | `stereoseq` | `seqscope` | `generic` | Default when absent |
|---|---|---|---|---|---|---|---|---|---|---|
| `cell_analyses[].id` | `cartloader`; `xeniumranger` | `cartloader`; `graphclust`; `azimuth-broad`; `azimuth-coarse`; `azimuth-fine` | `cartloader` | `cartloader` | `cartloader` | `cartloader` | `cartloader` | `[]` (none) | `cartloader` | `[]` |
| `uses` (all required) | cartloader: `boundaries, xy`; xeniumranger: `clusters, boundaries, xy` | cartloader: `boundaries, xy`; graphclust: `clusters, boundaries, xy`; azimuth-broad: `clusters, boundaries, xy`; azimuth-coarse: `clusters, boundaries, xy`; azimuth-fine: `clusters, boundaries, xy` | cartloader: `mex` | cartloader: `boundaries, xy` | – | cartloader: `boundaries` | cartloader: `cell_tsv` | – | – | none |
| `any_uses` (one required) | – | – | – | – | cartloader: `boundaries, mex, tx_cell_id` | – | – | – | – | none |
| `optional_uses` | – | – | cartloader: `boundaries` | – | cartloader: `xy` | cartloader: `xy` | – | – | cartloader: `xy, boundaries` | none |
| `require_all` | – | – | cartloader: `true` | – | – | – | – | – | – | `false` |
| `generic_cell` | – | – | – | – | – | – | – | – | cartloader: `true` | `false` |
| `multi_import` | xeniumranger: `import_xenium_cell` | graphclust: `import_xenium_cell`; azimuth-broad: `import_xenium_cell`; azimuth-coarse: `import_xenium_cell`; azimuth-fine: `import_xenium_cell` | – | – | – | – | – | – | – | none |
| `name` | – | azimuth-broad: `Azimuth broad`; azimuth-coarse: `Azimuth coarse`; azimuth-fine: `Azimuth fine` | – | – | – | – | – | – | – | the id |
| `role_from` | – | azimuth-broad: `clusters←clusters_azimuth_broad`; azimuth-coarse: `clusters←clusters_azimuth_coarse`; azimuth-fine: `clusters←clusters_azimuth_fine` | – | – | – | – | – | – | – | none |
| `alias_from` | – | azimuth-broad: `alias_azimuth_broad`; azimuth-coarse: `alias_azimuth_coarse`; azimuth-fine: `alias_azimuth_fine` | – | – | – | – | – | – | – | none |

### Packaging

| Key | Meaning | Read by |
|---|---|---|
| `cartload.pmtiles` | Backend for the molecule PMTiles: `pmpoint`, `tippecanoe` or `ficture2` (`--pmtiles-*` wins) | `pmtiles_backend_flags` |
| `cartload.bin_count` | Number of gene bins the molecules are split into (`--bin-count` wins) | `cmd_cartload`, `cmd_cartload_multi` |
| `cartload.sge_scale` | `run_cartload2 --sge-scale`: the pixel size of the molecule-density raster | `cmd_cartload`, `cmd_cartload_multi` |
| `cartload.tile_format` | `MVT` or `MLT` (`--tile-format` wins) | `pmtiles_backend_flags` |

`cartload` also accepts `bin_pmtiles_from_joined`, `max_point_tile_bytes`, `max_point_feature_counts` and `point_max_zoom` ([Specifying Inputs](./run_together_inputs.md#top-level-keys)).

<!-- generated by gen_tables.py: cartload -->
| Key | `10x_xenium` | `10x_atera` | `10x_visium_hd` | `cosmx_smi` | `merfish` | `illumina` | `stereoseq` | `seqscope` | `generic` | Default when absent |
|---|---|---|---|---|---|---|---|---|---|---|
| `cartload.pmtiles` | `pmpoint` | `pmpoint` | `pmpoint` | `pmpoint` | `pmpoint` | `pmpoint` | `pmpoint` | `pmpoint` | `pmpoint` | `pmpoint` |
| `cartload.bin_count` | `500` | `500` | `500` | `500` | `500` | `500` | `500` | `500` | `500` | not passed (`run_cartload2` default 50) |
| `cartload.sge_scale` | – | – | `2` | – | – | – | – | – | – | not passed (`run_cartload2` default 1) |
| `cartload.tile_format` | – | – | – | – | – | – | – | – | – | `MVT` |

### Images and platform imports

| Key | Meaning | Read by |
|---|---|---|
| `images[]` | Images found automatically: `id`, a file (`match`, a path or pattern under `--in-dir`; or `suffix`, appended to `--in-prefix`), `kind` (`single`, `rgb`, `xenium_hne`, `prebuilt`), `color`, `convert`, `extra_flags`. Entries with the same `id` are fallbacks: the first file found is used | `resolve_image_ops`, `plan_images` |
| `image_defaults` | Settings for every image that does not set them: `um_per_pixel`, `shrink_factor`, `high_memory`, `georeferenced`, ... ([Image Modalities](./run_together_images.md#fields)) | `plan_images`, `_cmd_rgb_image` |
| `image_transform` | The image-sheet column that holds a platform transform file, and the `import_image` flag it is passed with | `image_row_to_spec`, `plan_images` |
| `squares` | Square-bin layers to import with `cartloader import_visiumhd_square` | `plan_images` |
| `cell_import` | Platform cell segmentation to import with `cartloader import_visiumhd_cell` | `plan_images` |
| `hne` | How a sample's `hne` image is placed (Visium HD) | `plan_images`, `_cmd_rgb_image` |

<!-- generated by gen_tables.py: images -->
| Key | `10x_xenium` | `10x_atera` | `10x_visium_hd` | `cosmx_smi` | `merfish` | `illumina` | `stereoseq` | `seqscope` | `generic` | Default when absent |
|---|---|---|---|---|---|---|---|---|---|---|
| `images[]` (id, file) | `dapi` (`morphology_focus/morphology_focus_0000.ome.tif`); `boundary` (`morphology_focus/morphology_focus_0001.ome.tif`); `rna` (`morphology_focus/morphology_focus_0002.ome.tif`); `protein` (`morphology_focus/morphology_focus_0003.ome.tif`); `dapi` (`morphology_focus.ome.tif`); `dapi` (`morphology.ome.tif`) | `dapi` (`morphology_2d/ch0000_*.ome.tif`); `boundary` (`morphology_2d/ch0001_*.ome.tif`); `rna` (`morphology_2d/ch0002_*.ome.tif`); `protein` (`morphology_2d/ch0003_*.ome.tif`); `hne` (`*_he_image.ome.tif`) | `[]` (none) | `[]` (none) | `[]` (none) | `[]` (none) | `hne` (`_HE_regist.tif`); `ssdna` (`_ssDNA_regist.tif`); `dapi` (`_DAPI_regist.tif`) | `[]` (none) | `[]` (none) | `[]` |
| `images[].kind` | dapi: `single`; boundary: `single`; rna: `single`; protein: `single`; dapi: `single`; dapi: `single` | dapi: `single`; boundary: `single`; rna: `single`; protein: `single`; hne: `xenium_hne` | – | – | – | – | hne: `rgb`; ssdna: `single`; dapi: `single` | – | – | `single` |
| `image_defaults` | – | – | – | – | `shrink_factor`: `5.0`; `high_memory`: `true` | – | `um_per_pixel`: `0.5` | `georeferenced`: `true` | – | none |
| `image_transform` | – | – | – | – | `column`: `merfish_csv`; `flag`: `--micron2pixel-csv` | – | – | – | – | none |
| `squares` (bin sizes) | – | – | `8` µm, `16` µm | – | – | – | – | – | – | none |
| `cell_import` | – | – | `detect_dir`: `segmented_outputs`; `suffix`: `spaceranger` | – | – | – | – | – | – | none |
| `hne` | – | – | `georef_plain`: `true`; `um_per_pixel_json`: `binned_outputs/square_002um/spatial/scalefactors_json.json`; `um_per_pixel_key`: `microns_per_pixel`; `out_id`: `hne` | – | – | – | – | – | – | none |

### Resources

No profile sets `resources`. A `--config` (or a `--platform-json`) can, and then it wins over `--threads` and `-j` ([above](#the-order-of-the-layers)).

<!-- generated by gen_tables.py: resources -->
| Key | `10x_xenium` | `10x_atera` | `10x_visium_hd` | `cosmx_smi` | `merfish` | `illumina` | `stereoseq` | `seqscope` | `generic` | Default when absent |
|---|---|---|---|---|---|---|---|---|---|---|
| `resources.threads` | – | – | – | – | – | – | – | – | – | `4` (or `--threads`) |
| `resources.n_jobs` | – | – | – | – | – | – | – | – | – | `1` (or `-j`) |
| `resources.max_ram_gb` | – | – | – | – | – | – | – | – | – | unset (or `--max-ram-gb`) |

### Global defaults no profile changes

These apply on every platform, from constants at the top of `run_together.py`; each has a flag and a top-level config key.

| Setting | Default | Change it with |
|---|---|---|
| Features dropped at ingest | `^(Unassigned|Neg|BLANK|Blank|Intergenic|Deprecated|System|NCS-|NCP-)` | `--ingest-exclude-feature-regex` |
| Features left out of model fitting (kept in the data) | `^(Gm[0-9]|MT-|mt-|Rps|Rpl)` | `--exclude-feature-regex` |
| Sample id of a single-sample run | `rep1` | `--id` |
| Single-molecule mode | on for the pixel decode, off for the cell decode | `--always-single-molecule`, `--never-single-molecule` |

---
## Each platform as a generic run

Because a profile is only data, the `generic` profile plus a `--config` holding another profile's settings plans exactly the same run as that platform. This was checked for all eight platforms: on the mock inputs used for the regression dry runs, the two dry runs below wrote **byte-identical `run_together.mk` files** (`diff` printed nothing) and the same warnings. The resolved configurations differed only in `platform` and in the role entries switched off below.

```bash
# the platform's own profile
cartloader run_together --platform <name> <inputs> --out-dir out --dry-run
# the same run through the generic profile
cartloader run_together --platform generic --config as_generic.json <inputs> --out-dir out --dry-run
diff <dir of run 1>/out/run_together.mk <dir of run 2>/out/run_together.mk   # no output
```

`as_generic.json` is the platform's profile with three changes, needed because `--config` merges into `generic.json` rather than replacing it:

1. Leave out the `platform` key (the command line names `generic`).
2. Write `cell_analyses` as `{"replace": [...]}`, so the generic `cartloader` analysis (with its `generic_cell` rule) is dropped instead of merged with the platform's.
3. Switch off the generic role files the platform does not use (`"file": null`): `generic.json` would otherwise look for `transcripts.tsv.gz`, `cells.csv.gz` and `cell_boundaries.csv.gz` in `--in-dir`.

For example, the Xenium version:

`as_generic_10x_xenium.json`:

```json
{
  "ingest": {
    "sge_platform": "10x_xenium",
    "autodetect": [{"file": "transcripts.csv.gz", "flag": "--in-csv"}, {"file": "transcripts.parquet", "flag": "--in-parquet"}, {"file": "transcripts/transcripts.parquet", "flag": "--in-parquet"}],
    "csv_colnames_others": ["cell_id", "z_location", "overlaps_nucleus", "nucleus_distance"],
    "extra_flags": ["--sge-visual"]
  },
  "roles": {
    "xy": {"file": "cells.csv.gz", "colname_x": "x_centroid", "colname_y": "y_centroid"},
    "boundaries": {"file": "cell_boundaries.csv.gz"},
    "clusters": {"file": "analysis/clustering/gene_expression_graphclust/clusters.csv"},
    "transcript": {"file": null}
  },
  "ficture": [
    {"id": "denovo", "mode": "train", "width": "12", "n_factor": "12,24,48"}
  ],
  "cell_analyses": { "replace": [
    {"id": "cartloader", "uses": ["boundaries", "xy"]},
    {"id": "xeniumranger", "uses": ["clusters", "boundaries", "xy"], "multi_import": "import_xenium_cell"}
  ] },
  "cartload": {
    "pmtiles": "pmpoint",
    "bin_count": 500
  },
  "images": [
    {"id": "dapi", "match": "morphology_focus/morphology_focus_0000.ome.tif", "kind": "single", "color": "0F73E6", "convert": "ome2png"},
    {"id": "boundary", "match": "morphology_focus/morphology_focus_0001.ome.tif", "kind": "single", "color": "F300A5", "convert": "ome2png"},
    {"id": "rna", "match": "morphology_focus/morphology_focus_0002.ome.tif", "kind": "single", "color": "A4A400", "convert": "ome2png"},
    {"id": "protein", "match": "morphology_focus/morphology_focus_0003.ome.tif", "kind": "single", "color": "008A00", "convert": "ome2png"},
    {"id": "dapi", "match": "morphology_focus.ome.tif", "kind": "single", "color": "0F73E6", "convert": "ome2png"},
    {"id": "dapi", "match": "morphology.ome.tif", "kind": "single", "color": "0F73E6", "convert": "ome2png", "extra_flags": ["--use-middle-page", "--high-memory"]}
  ]
}
```

What this shows: the eight platforms differ only in the settings of their profile. What it does not mean: for three of them, the profile switches on an ingest step that exists only for that platform (`reformat_atera`, `reformat_cosmx`, and the SAW step of Stereo-seq). Through `generic` the same platform-specific command runs, because the config sets the same `ingest.method`. Those three cannot be reproduced with an `sge_convert` preset; the other five run plain `sge_convert`, so for them the whole difference is the preset plus the settings shown.

Each section below has the profile in full, a reading of each choice with its reason where one is recorded in the code, its help text or the platform page (otherwise "reason not recorded"), and the generic form.

### 10x Xenium (`10x_xenium`) { #10x_xenium }

A Xenium output folder (`--in-dir`). Ingest is plain `sge_convert` with the `10x_xenium` preset. Platform page: [10x Xenium](platforms/xenium.md).

??? note "Profile `assets/run_together_profiles/10x_xenium.json` (click to expand)"

    ```json
    {
      "platform": "10x_xenium",
      "ingest": {
        "sge_platform": "10x_xenium",
        "autodetect": [
          { "file": "transcripts.csv.gz", "flag": "--in-csv" },
          { "file": "transcripts.parquet", "flag": "--in-parquet" },
          { "file": "transcripts/transcripts.parquet", "flag": "--in-parquet" }
        ],
        "csv_colnames_others": ["cell_id", "z_location", "overlaps_nucleus", "nucleus_distance"],
        "extra_flags": ["--sge-visual"]
      },
      "roles": {
        "xy":         { "file": "cells.csv.gz", "colname_x": "x_centroid", "colname_y": "y_centroid" },
        "boundaries": { "file": "cell_boundaries.csv.gz" },
        "clusters":   { "file": "analysis/clustering/gene_expression_graphclust/clusters.csv" }
      },
      "ficture": [
        { "id": "denovo", "mode": "train", "width": "12", "n_factor": "12,24,48" }
      ],
      "cell_analyses": [
        { "id": "cartloader",   "uses": ["boundaries", "xy"] },
        { "id": "xeniumranger", "uses": ["clusters", "boundaries", "xy"], "multi_import": "import_xenium_cell" }
      ],
      "cartload": { "pmtiles": "pmpoint", "bin_count": 500 },
      "images": [
        { "id": "dapi",     "match": "morphology_focus/morphology_focus_0000.ome.tif", "kind": "single", "color": "0F73E6", "convert": "ome2png" },
        { "id": "boundary", "match": "morphology_focus/morphology_focus_0001.ome.tif", "kind": "single", "color": "F300A5", "convert": "ome2png" },
        { "id": "rna",      "match": "morphology_focus/morphology_focus_0002.ome.tif", "kind": "single", "color": "A4A400", "convert": "ome2png" },
        { "id": "protein",  "match": "morphology_focus/morphology_focus_0003.ome.tif", "kind": "single", "color": "008A00", "convert": "ome2png" },
        { "id": "dapi",     "match": "morphology_focus.ome.tif", "kind": "single", "color": "0F73E6", "convert": "ome2png" },
        { "id": "dapi",     "match": "morphology.ome.tif", "kind": "single", "color": "0F73E6", "convert": "ome2png", "extra_flags": ["--use-middle-page", "--high-memory"] }
      ]
    }
    ```

| Setting | What it does | Why |
|---|---|---|
| `ingest.sge_platform`: `10x_xenium` | Reads `x_location`, `y_location`, `feature_name` from a comma-separated table, one molecule per row, and drops rows whose `qv` is below 20. | The preset's columns are the Xenium column names. The `qv` cutoff of 20 is the `sge_convert` default for this preset; the reason for 20 is not recorded. |
| `ingest.autodetect` | Takes `transcripts.csv.gz`, else `transcripts.parquet`, else `transcripts/transcripts.parquet`. | Xenium output folders hold one or both of these files. A parquet file is converted to CSV before it is read. Reason for the order not recorded. |
| `ingest.csv_colnames_others` | Carries `cell_id` (as column 5), `z_location`, `overlaps_nucleus`, `nucleus_distance` into the molecule table. | Column 5 is where the cell analyses read the cell ID (code comment in `cmd_sge_convert`). Reason for keeping the other three not recorded. A file without one of them stops ingest; see the [Xenium page](platforms/xenium.md#file-contents). |
| `ingest.extra_flags`: `--sge-visual` | Draws `tsv/<id>/xy.png`, a picture of every molecule. | A check image (`sge_convert --sge-visual`). |
| `roles` | Finds `cells.csv.gz` (centroid columns `x_centroid`, `y_centroid`), `cell_boundaries.csv.gz` and the 10x graph-based `clusters.csv` under `--in-dir`. | The standard Xenium file names and columns. |
| `cell_analyses` | `cartloader` (needs outlines and centroids) and `xeniumranger` (also needs the 10x clusters). In a multi-sample run `xeniumranger` is imported per sample with `import_xenium_cell`. | `xeniumranger` packages the clusters 10x computed. In a joint run it is imported per sample instead of being decoded jointly (code comment in `plan_images`); a further reason is not recorded. |
| `images` | The four `morphology_focus_000{0-3}.ome.tif` channels as `dapi`, `boundary`, `rna`, `protein`; two fallbacks for `dapi`: `morphology_focus.ome.tif`, then `morphology.ome.tif` with `--use-middle-page --high-memory`. | Older outputs have one focus file or only the z-stack `morphology.ome.tif`. A z-stack is large, hence the middle page and the high-memory path (code comment in `plan_images`). Colors: reason not recorded. |

Everything not listed uses the defaults in [What a profile can contain](#what-a-profile-can-contain).

**As a generic run.**

```bash
cartloader run_together --platform generic --config as_generic_10x_xenium.json \
    --in-dir /data/xenium_outs
```

`as_generic_10x_xenium.json` is the profile above with the [three changes](#each-platform-as-a-generic-run); role files switched off: `transcript`. The dry run planned a `run_together.mk` identical to that of `--platform 10x_xenium`.

With only a transcript table (no output folder), the preset alone gives the same ingest command: `--platform generic --raw-transcript transcripts.csv.gz` with `{"ingest": {"sge_platform": "10x_xenium", "csv_colnames_others": ["cell_id", "z_location", "overlaps_nucleus", "nucleus_distance"], "extra_flags": ["--sge-visual"]}}` (checked against `--platform 10x_xenium --raw-transcript` on a one-row table: identical `sge_convert` line). Cell layers and images then need their files named explicitly.

### 10x Atera (`10x_atera`) { #10x_atera }

A 10x Atera bundle (`--in-dir`) of `.zarr.zip` files. Ingest is the platform-specific `cartloader reformat_atera`. Platform page: [10x Atera](platforms/atera.md).

??? note "Profile `assets/run_together_profiles/10x_atera.json` (click to expand)"

    ```json
    {
      "platform": "10x_atera",
      "ingest": {
        "method": "reformat_atera",
        "in_dir_flag": "--in-dir",
        "produces": {
          "transcript": ".transcripts.tsv.gz",
          "xy": ".cells.csv.gz",
          "boundaries": ".cell_boundaries.csv.gz",
          "clusters": ".clusters.graphclust.csv",
          "clusters_azimuth_broad": ".clusters.azimuth_broad.csv",
          "alias_azimuth_broad": ".clusters.azimuth_broad.alias.tsv",
          "clusters_azimuth_coarse": ".clusters.azimuth_coarse.csv",
          "alias_azimuth_coarse": ".clusters.azimuth_coarse.alias.tsv",
          "clusters_azimuth_fine": ".clusters.azimuth_fine.csv",
          "alias_azimuth_fine": ".clusters.azimuth_fine.alias.tsv",
          "clusters_azimuth_full_hierarchy": ".clusters.azimuth_full_hierarchy.csv",
          "alias_azimuth_full_hierarchy": ".clusters.azimuth_full_hierarchy.alias.tsv"
        }
      },
      "roles": {
        "xy": { "colname_x": "x_centroid", "colname_y": "y_centroid" }
      },
      "ficture": [
        { "id": "denovo", "mode": "train", "width": "12", "n_factor": "12,24,48" }
      ],
      "cell_analyses": [
        { "id": "cartloader", "uses": ["boundaries", "xy"] },
        { "id": "graphclust", "uses": ["clusters", "boundaries", "xy"], "multi_import": "import_xenium_cell" },
        { "id": "azimuth-broad", "name": "Azimuth broad", "uses": ["clusters", "boundaries", "xy"],
          "role_from": { "clusters": "clusters_azimuth_broad" }, "alias_from": "alias_azimuth_broad",
          "multi_import": "import_xenium_cell" },
        { "id": "azimuth-coarse", "name": "Azimuth coarse", "uses": ["clusters", "boundaries", "xy"],
          "role_from": { "clusters": "clusters_azimuth_coarse" }, "alias_from": "alias_azimuth_coarse",
          "multi_import": "import_xenium_cell" },
        { "id": "azimuth-fine", "name": "Azimuth fine", "uses": ["clusters", "boundaries", "xy"],
          "role_from": { "clusters": "clusters_azimuth_fine" }, "alias_from": "alias_azimuth_fine",
          "multi_import": "import_xenium_cell" }
      ],
      "cartload": { "pmtiles": "pmpoint", "bin_count": 500 },
      "images": [
        { "id": "dapi",     "match": "morphology_2d/ch0000_*.ome.tif", "kind": "single", "color": "0F73E6", "convert": "ome2png" },
        { "id": "boundary", "match": "morphology_2d/ch0001_*.ome.tif", "kind": "single", "color": "F300A5", "convert": "ome2png" },
        { "id": "rna",      "match": "morphology_2d/ch0002_*.ome.tif", "kind": "single", "color": "A4A400", "convert": "ome2png" },
        { "id": "protein",  "match": "morphology_2d/ch0003_*.ome.tif", "kind": "single", "color": "008A00", "convert": "ome2png" },
        { "id": "hne", "match": "*_he_image.ome.tif", "kind": "xenium_hne", "alignment": "*_he_imagealignment.csv",
          "morphology_px_json": "experiment.spatial", "morphology_px_key": "pixel_size" }
      ]
    }
    ```

| Setting | What it does | Why |
|---|---|---|
| `ingest.method`: `reformat_atera`; `in_dir_flag`: `--in-dir` | Runs `cartloader reformat_atera --in-dir <bundle>`, which reads the zarr files and writes the transcript table and the cell files. | Atera ships its data as `.zarr.zip` archives, read in place with `zarr>=3`; `sge_convert` reads only tables and matrix folders. |
| `ingest.produces` | Declares the files `reformat_atera` writes: transcripts, cell centroids (`xy`), outlines, the graph-based clusters, and four Azimuth label sets with their alias files. | The role keys (`transcript`, `xy`, `boundaries`, `clusters`) fill those roles; the `*_azimuth_*` keys are named by the cell analyses below. `clusters_azimuth_full_hierarchy` is written but no analysis uses it; reason not recorded. |
| `roles.xy`: `x_centroid`, `y_centroid` | Column names of the centroid file `reformat_atera` writes. | Same names as Xenium's `cells.csv.gz`. |
| `cell_analyses` | `cartloader`; `graphclust` (10x clusters); `azimuth-broad`, `azimuth-coarse`, `azimuth-fine`, each with a display name, its own cluster file (`role_from`) and label file (`alias_from`). All but `cartloader` are imported per sample in a multi-sample run. | One layer per label set Atera provides. Reason for leaving out the full hierarchy not recorded. |
| `images` | Four `morphology_2d/ch000{0-3}_*.ome.tif` channels (same ids and colors as Xenium) and the H&E `*_he_image.ome.tif`, placed with `*_he_imagealignment.csv` and the morphology pixel size read from `experiment.spatial` (`pixel_size`). | The H&E alignment CSV maps H&E pixels onto morphology pixels (code comment in `plan_images`). |

Everything not listed uses the defaults in [What a profile can contain](#what-a-profile-can-contain).

**As a generic run.**

```bash
cartloader run_together --platform generic --config as_generic_10x_atera.json \
    --in-dir /data/atera_bundle
```

`as_generic_10x_atera.json` is the profile above with the [three changes](#each-platform-as-a-generic-run); role files switched off: `xy`, `transcript`, `boundaries`. The dry run planned a `run_together.mk` identical to that of `--platform 10x_atera`. The ingest step is still `reformat_atera`, specific to this platform.

??? note "`as_generic_10x_atera.json` for `--platform generic --config` (click to expand)"

    ```json
    {
      "ingest": {
        "method": "reformat_atera",
        "in_dir_flag": "--in-dir",
        "produces": {"transcript": ".transcripts.tsv.gz", "xy": ".cells.csv.gz", "boundaries": ".cell_boundaries.csv.gz", "clusters": ".clusters.graphclust.csv", "clusters_azimuth_broad": ".clusters.azimuth_broad.csv", "alias_azimuth_broad": ".clusters.azimuth_broad.alias.tsv", "clusters_azimuth_coarse": ".clusters.azimuth_coarse.csv", "alias_azimuth_coarse": ".clusters.azimuth_coarse.alias.tsv", "clusters_azimuth_fine": ".clusters.azimuth_fine.csv", "alias_azimuth_fine": ".clusters.azimuth_fine.alias.tsv", "clusters_azimuth_full_hierarchy": ".clusters.azimuth_full_hierarchy.csv", "alias_azimuth_full_hierarchy": ".clusters.azimuth_full_hierarchy.alias.tsv"}
      },
      "roles": {
        "xy": {"colname_x": "x_centroid", "colname_y": "y_centroid", "file": null},
        "transcript": {"file": null},
        "boundaries": {"file": null}
      },
      "ficture": [
        {"id": "denovo", "mode": "train", "width": "12", "n_factor": "12,24,48"}
      ],
      "cell_analyses": { "replace": [
        {"id": "cartloader", "uses": ["boundaries", "xy"]},
        {"id": "graphclust", "uses": ["clusters", "boundaries", "xy"], "multi_import": "import_xenium_cell"},
        {"id": "azimuth-broad", "name": "Azimuth broad", "uses": ["clusters", "boundaries", "xy"], "role_from": {"clusters": "clusters_azimuth_broad"}, "alias_from": "alias_azimuth_broad", "multi_import": "import_xenium_cell"},
        {"id": "azimuth-coarse", "name": "Azimuth coarse", "uses": ["clusters", "boundaries", "xy"], "role_from": {"clusters": "clusters_azimuth_coarse"}, "alias_from": "alias_azimuth_coarse", "multi_import": "import_xenium_cell"},
        {"id": "azimuth-fine", "name": "Azimuth fine", "uses": ["clusters", "boundaries", "xy"], "role_from": {"clusters": "clusters_azimuth_fine"}, "alias_from": "alias_azimuth_fine", "multi_import": "import_xenium_cell"}
      ] },
      "cartload": {
        "pmtiles": "pmpoint",
        "bin_count": 500
      },
      "images": [
        {"id": "dapi", "match": "morphology_2d/ch0000_*.ome.tif", "kind": "single", "color": "0F73E6", "convert": "ome2png"},
        {"id": "boundary", "match": "morphology_2d/ch0001_*.ome.tif", "kind": "single", "color": "F300A5", "convert": "ome2png"},
        {"id": "rna", "match": "morphology_2d/ch0002_*.ome.tif", "kind": "single", "color": "A4A400", "convert": "ome2png"},
        {"id": "protein", "match": "morphology_2d/ch0003_*.ome.tif", "kind": "single", "color": "008A00", "convert": "ome2png"},
        {"id": "hne", "match": "*_he_image.ome.tif", "kind": "xenium_hne", "alignment": "*_he_imagealignment.csv", "morphology_px_json": "experiment.spatial", "morphology_px_key": "pixel_size"}
      ]
    }
    ```

Not expressible with an `sge_convert` preset: the ingest stage is `reformat_atera`. `--units-per-um`, `--jitter-xy`, `--raw-transcript` and `--colname-transcript-*` are refused on this ingest method, through `generic` as well.

### 10x Visium HD (`10x_visium_hd`) { #10x_visium_hd }

A Space Ranger `outs/` folder (`--in-dir`). Ingest is plain `sge_convert` with the `10x_visium_hd` preset, reading the 2 µm bins. Platform page: [10x Visium HD](platforms/visium_hd.md).

??? note "Profile `assets/run_together_profiles/10x_visium_hd.json` (click to expand)"

    ```json
    {
      "platform": "10x_visium_hd",
      "ingest": {
        "sge_platform": "10x_visium_hd",
        "inputs": {
          "--scale-json": "binned_outputs/square_002um/spatial/scalefactors_json.json",
          "--in-mex": "binned_outputs/square_002um/filtered_feature_bc_matrix/",
          "--pos-parquet": "binned_outputs/square_002um/spatial/tissue_positions.parquet"
        },
        "extra_flags": ["--sge-visual", "--scale-xy 2.0"]
      },
      "roles": {
        "mex": { "file": "segmented_outputs/filtered_feature_cell_matrix" },
        "boundaries": {
          "file": "segmented_outputs/cell_segmentations.geojson",
          "format": "geojson",
          "cell_id_format": "cellid_{:09d}-1",
          "cell_id_prop": "cell_id",
          "units_json": "binned_outputs/square_002um/spatial/scalefactors_json.json"
        }
      },
      "ficture_defaults": { "decode_scale": 2, "cooc_graph": "pixel", "cooc_pixel_size": 2 },
      "ficture": [
        { "id": "denovo", "mode": "train", "width": "12", "n_factor": "12,24,48" }
      ],
      "cell_analyses": [
        { "id": "cartloader", "uses": ["mex"], "optional_uses": ["boundaries"], "require_all": true }
      ],
      "cartload": { "pmtiles": "pmpoint", "bin_count": 500, "sge_scale": 2 },
      "images": [],
      "squares": [
        { "subdir": "binned_outputs/square_008um", "bin_size": 8, "suffix": "spaceranger-sq008" },
        { "subdir": "binned_outputs/square_016um", "bin_size": 16, "suffix": "spaceranger-sq016" }
      ],
      "cell_import": { "detect_dir": "segmented_outputs", "suffix": "spaceranger" },
      "hne": {
        "georef_plain": true,
        "um_per_pixel_json": "binned_outputs/square_002um/spatial/scalefactors_json.json",
        "um_per_pixel_key": "microns_per_pixel",
        "out_id": "hne"
      }
    }
    ```

| Setting | What it does | Why |
|---|---|---|
| `ingest.sge_platform`: `10x_visium_hd`; `ingest.inputs` | Passes the 2 µm bin matrix, its `tissue_positions.parquet` and `scalefactors_json.json` from `binned_outputs/square_002um/`. | The scale file gives `microns_per_pixel`, from which `sge_convert` sets the units per µm, so no `units_per_um` is needed. |
| `ingest.extra_flags`: `--sge-visual`, `--scale-xy 2.0` | Draws `xy.png` at 2 µm per pixel. | See the next row. |
| `ficture_defaults.decode_scale`: `2`; `cartload.sge_scale`: `2` | Draws the decoded factor images and the packaged molecule-density raster at 2 µm per pixel. | The three settings only set image resolution, not coordinates ([Visium HD page](platforms/visium_hd.md)); 2 µm is the bin size of `square_002um`. A further reason is not recorded. |
| `ficture_defaults.cooc_graph`: `pixel`; `ficture_defaults.cooc_pixel_size`: `2` | With `--cooc-init`, pairs the molecules that share a 2 µm pixel; pixels with fewer than 7 molecules (punkst's default) are also paired with their 8 neighbors. No effect otherwise. | Each 2 µm bin holds many molecules at one position. |
| `roles.mex`, `roles.boundaries` | Finds the segmented cell matrix and `cell_segmentations.geojson`, read as GeoJSON with cell IDs written `cellid_{:09d}-1` from the `cell_id` property and scaled with `scalefactors_json.json`. | Space Ranger segmentation has no centroid file, so centroids are derived from the polygons (code comment in `cmd_cells`). |
| `cell_analyses`: `cartloader` with `uses: [mex]`, `optional_uses: [boundaries]`, `require_all` | Clusters the segmented cells from their matrix; runs only when every sample has the matrix. | Analyses that decode all samples jointly need every sample to contribute (code comment in `_resolve_cell_inputs`). |
| `squares`, `cell_import`, `hne` | Imports the 8 µm and 16 µm Space Ranger bin layers and the Space Ranger cell segmentation, and places a sample's `hne` image with `microns_per_pixel`. | Space Ranger's own results, imported as extra layers. `images` is empty: the H&E image is given per sample (`hne` column) and placed with the `hne` block. |

Everything not listed uses the defaults in [What a profile can contain](#what-a-profile-can-contain).

**As a generic run.**

```bash
cartloader run_together --platform generic --config as_generic_10x_visium_hd.json \
    --in-dir /data/spaceranger/outs
```

`as_generic_10x_visium_hd.json` is the profile above with the [three changes](#each-platform-as-a-generic-run); role files switched off: `transcript`, `xy`. The dry run planned a `run_together.mk` identical to that of `--platform 10x_visium_hd`.

??? note "`as_generic_10x_visium_hd.json` for `--platform generic --config` (click to expand)"

    ```json
    {
      "ingest": {
        "sge_platform": "10x_visium_hd",
        "inputs": {"--scale-json": "binned_outputs/square_002um/spatial/scalefactors_json.json", "--in-mex": "binned_outputs/square_002um/filtered_feature_bc_matrix/", "--pos-parquet": "binned_outputs/square_002um/spatial/tissue_positions.parquet"},
        "extra_flags": ["--sge-visual", "--scale-xy 2.0"]
      },
      "roles": {
        "mex": {"file": "segmented_outputs/filtered_feature_cell_matrix"},
        "boundaries": {"file": "segmented_outputs/cell_segmentations.geojson", "format": "geojson", "cell_id_format": "cellid_{:09d}-1", "cell_id_prop": "cell_id", "units_json": "binned_outputs/square_002um/spatial/scalefactors_json.json"},
        "transcript": {"file": null},
        "xy": {"file": null}
      },
      "ficture_defaults": {
        "decode_scale": 2
      },
      "ficture": [
        {"id": "denovo", "mode": "train", "width": "12", "n_factor": "12,24,48"}
      ],
      "cell_analyses": { "replace": [
        {"id": "cartloader", "uses": ["mex"], "optional_uses": ["boundaries"], "require_all": true}
      ] },
      "cartload": {
        "pmtiles": "pmpoint",
        "bin_count": 500,
        "sge_scale": 2
      },
      "images": [],
      "squares": [
        {"subdir": "binned_outputs/square_008um", "bin_size": 8, "suffix": "spaceranger-sq008"},
        {"subdir": "binned_outputs/square_016um", "bin_size": 16, "suffix": "spaceranger-sq016"}
      ],
      "cell_import": {
        "detect_dir": "segmented_outputs",
        "suffix": "spaceranger"
      },
      "hne": {
        "georef_plain": true,
        "um_per_pixel_json": "binned_outputs/square_002um/spatial/scalefactors_json.json",
        "um_per_pixel_key": "microns_per_pixel",
        "out_id": "hne"
      }
    }
    ```

### CosMx SMI (`cosmx_smi`) { #cosmx_smi }

A folder of CosMx flat files (`--in-dir`). Ingest is the platform-specific `cartloader reformat_cosmx`. Platform page: [CosMx SMI](platforms/cosmx_smi.md).

??? note "Profile `assets/run_together_profiles/cosmx_smi.json` (click to expand)"

    ```json
    {
      "platform": "cosmx_smi",
      "ingest": {
        "method": "reformat_cosmx",
        "inputs": {
          "--tx": "*tx_file.csv.gz",
          "--meta": "*metadata*.csv.gz",
          "--poly": "*polygons.csv.gz"
        },
        "produces": {
          "transcript": ".transcripts.tsv.gz",
          "xy": ".metadata.csv.gz",
          "boundaries": ".polygons.csv.gz"
        }
      },
      "roles": {
        "xy": { "colname_x": "X", "colname_y": "Y" }
      },
      "ficture_defaults": { "min_ct_per_unit_hexagon": 100 },
      "ficture": [
        { "id": "denovo", "mode": "train", "width": "12", "n_factor": "12,24,48" }
      ],
      "cell_analyses": [
        { "id": "cartloader", "uses": ["boundaries", "xy"] }
      ],
      "cartload": { "pmtiles": "pmpoint", "bin_count": 500 },
      "images": []
    }
    ```

| Setting | What it does | Why |
|---|---|---|
| `ingest.method`: `reformat_cosmx`; `ingest.inputs` | Runs `cartloader reformat_cosmx --tx <*tx_file.csv.gz> --meta <*metadata*.csv.gz> --poly <*polygons.csv.gz>`; each pattern must match exactly one file. | `reformat_cosmx` reads the three files together and converts pixels to µm (its `--um-per-px` default 0.12028), which the `cosmx_smi` preset of `sge_convert` does not. |
| `ingest.produces`; `roles.xy`: `X`, `Y` | The transcript table, the cell metadata (centroid columns `X`, `Y`) and the polygons that `reformat_cosmx` writes become the `transcript`, `xy` and `boundaries` roles. | Column names of the files `reformat_cosmx` writes. |
| `ficture_defaults.min_ct_per_unit_hexagon`: `100` | Hexagons with fewer than 100 molecules are not used for training (50 elsewhere). | Reason not recorded. |
| `cell_analyses`: `cartloader` | Needs outlines and centroids, both written by `reformat_cosmx`. | – |

Everything not listed uses the defaults in [What a profile can contain](#what-a-profile-can-contain).

**As a generic run.**

```bash
cartloader run_together --platform generic --config as_generic_cosmx_smi.json \
    --in-dir /data/cosmx_flatfiles
```

`as_generic_cosmx_smi.json` is the profile above with the [three changes](#each-platform-as-a-generic-run); role files switched off: `xy`, `transcript`, `boundaries`. The dry run planned a `run_together.mk` identical to that of `--platform cosmx_smi`. The ingest step is still `reformat_cosmx`, specific to this platform.

??? note "`as_generic_cosmx_smi.json` for `--platform generic --config` (click to expand)"

    ```json
    {
      "ingest": {
        "method": "reformat_cosmx",
        "inputs": {"--tx": "*tx_file.csv.gz", "--meta": "*metadata*.csv.gz", "--poly": "*polygons.csv.gz"},
        "produces": {"transcript": ".transcripts.tsv.gz", "xy": ".metadata.csv.gz", "boundaries": ".polygons.csv.gz"}
      },
      "roles": {
        "xy": {"colname_x": "X", "colname_y": "Y", "file": null},
        "transcript": {"file": null},
        "boundaries": {"file": null}
      },
      "ficture_defaults": {
        "min_ct_per_unit_hexagon": 100
      },
      "ficture": [
        {"id": "denovo", "mode": "train", "width": "12", "n_factor": "12,24,48"}
      ],
      "cell_analyses": { "replace": [
        {"id": "cartloader", "uses": ["boundaries", "xy"]}
      ] },
      "cartload": {
        "pmtiles": "pmpoint",
        "bin_count": 500
      },
      "images": []
    }
    ```

Not expressible with an `sge_convert` preset: the ingest stage is `reformat_cosmx`. `--units-per-um`, `--jitter-xy`, `--raw-transcript` and `--colname-transcript-*` are refused on this ingest method.

### Vizgen MERSCOPE (`merfish`) { #merfish }

A MERSCOPE region folder (`--in-dir`). Ingest is plain `sge_convert` with the `vizgen_merscope` preset. Platform page: [Vizgen MERSCOPE](platforms/merscope.md).

??? note "Profile `assets/run_together_profiles/merfish.json` (click to expand)"

    ```json
    {
      "platform": "merfish",
      "ingest": {
        "sge_platform": "vizgen_merscope",
        "assign_cell_id": true,
        "csv_colname_cell_auto": "cell_id",
        "raw_input_flag": "--in-csv",
        "autodetect": [
          { "file": "detected_transcripts.csv.gz", "flag": "--in-csv" },
          { "file": "detected_transcripts.csv", "flag": "--in-csv" },
          { "file": "transcripts.csv.gz", "flag": "--in-csv" },
          { "file": "transcripts.csv", "flag": "--in-csv" }
        ]
      },
      "roles": {
        "xy":         { "file": "cell_metadata.csv", "colname_cell": "", "colname_x": "center_x", "colname_y": "center_y" },
        "boundaries": { "file": "cell_boundaries.csv", "colname_cell": "cell_id", "colname_x": "vertex_x", "colname_y": "vertex_y" },
        "cellxgene":  { "file": "cell_by_gene.csv" }
      },
      "ficture": [
        { "id": "denovo", "mode": "train", "width": "12", "n_factor": "12,24,48" }
      ],
      "cell_analyses": [
        { "id": "cartloader", "any_uses": ["boundaries", "mex", "tx_cell_id"], "optional_uses": ["xy"] }
      ],
      "cartload": { "pmtiles": "pmpoint", "bin_count": 500 },
      "image_transform": { "column": "merfish_csv", "flag": "--micron2pixel-csv" },
      "image_defaults": { "shrink_factor": 5.0, "high_memory": true },
      "images": []
    }
    ```

| Setting | What it does | Why |
|---|---|---|
| `ingest.sge_platform`: `vizgen_merscope`; `ingest.autodetect` | Reads `global_x`, `global_y`, `gene` from the first of `detected_transcripts.csv.gz`, `detected_transcripts.csv`, `transcripts.csv.gz`, `transcripts.csv`. | The MERSCOPE column names and file names, gzipped or not. |
| `ingest.assign_cell_id`: `true` | After ingest, gives each molecule the cell whose outline (from `cell_boundaries.csv`) contains it. | MERSCOPE transcripts carry no per-molecule cell assignment, so this writes the cell-ID column the cell decode reads (`cmd_tsv_add_cell_id` docstring). When outlines exist they decide, even if the table has a `cell_id` column. |
| `ingest.csv_colname_cell_auto`: `cell_id` | If the table has a `cell_id` column and no outlines, matrix or cell-by-gene file is given, carries it to column 5 and runs the cell analysis from it. | Then that column is the only thing that assigns molecules to cells (`autodetect_transcript_cell_column` docstring). |
| `ingest.raw_input_flag`: `--in-csv` | `--raw-transcript` is passed as `--in-csv`. | Same as the default; reason for stating it not recorded. |
| `roles` | `cell_metadata.csv` (cell ID in the unnamed first column, `colname_cell: ""`; centroids `center_x`, `center_y`), `cell_boundaries.csv` (`cell_id`, `vertex_x`, `vertex_y`), `cell_by_gene.csv` (converted to a matrix). | MERSCOPE writes the cell metadata with an unnamed index column (code comment in `build_config`). |
| `cell_analyses`: `cartloader` with `any_uses: [boundaries, mex, tx_cell_id]` | Runs when a sample has outlines, a cell matrix (from `cell_by_gene.csv`) or a cell-ID column. | Accepts alternative cell-count sources (code comment in `_resolve_cell_inputs`). |
| `image_transform`; `image_defaults`: `shrink_factor` 5, `high_memory` | An image row's `merfish_csv` file is passed as `--micron2pixel-csv`; mosaics are shrunk 5-fold and imported in high-memory mode. | Full mosaics are very large ([MERSCOPE page](platforms/merscope.md)). No image is found automatically (`images` is empty). |

Everything not listed uses the defaults in [What a profile can contain](#what-a-profile-can-contain).

**As a generic run.**

```bash
cartloader run_together --platform generic --config as_generic_merfish.json \
    --in-dir /data/merscope_region
```

`as_generic_merfish.json` is the profile above with the [three changes](#each-platform-as-a-generic-run); role files switched off: `transcript`. The dry run planned a `run_together.mk` identical to that of `--platform merfish`.

??? note "`as_generic_merfish.json` for `--platform generic --config` (click to expand)"

    ```json
    {
      "ingest": {
        "sge_platform": "vizgen_merscope",
        "assign_cell_id": true,
        "csv_colname_cell_auto": "cell_id",
        "raw_input_flag": "--in-csv",
        "autodetect": [{"file": "detected_transcripts.csv.gz", "flag": "--in-csv"}, {"file": "detected_transcripts.csv", "flag": "--in-csv"}, {"file": "transcripts.csv.gz", "flag": "--in-csv"}, {"file": "transcripts.csv", "flag": "--in-csv"}]
      },
      "roles": {
        "xy": {"file": "cell_metadata.csv", "colname_cell": "", "colname_x": "center_x", "colname_y": "center_y"},
        "boundaries": {"file": "cell_boundaries.csv", "colname_cell": "cell_id", "colname_x": "vertex_x", "colname_y": "vertex_y"},
        "cellxgene": {"file": "cell_by_gene.csv"},
        "transcript": {"file": null}
      },
      "ficture": [
        {"id": "denovo", "mode": "train", "width": "12", "n_factor": "12,24,48"}
      ],
      "cell_analyses": { "replace": [
        {"id": "cartloader", "any_uses": ["boundaries", "mex", "tx_cell_id"], "optional_uses": ["xy"]}
      ] },
      "cartload": {
        "pmtiles": "pmpoint",
        "bin_count": 500
      },
      "image_transform": {
        "column": "merfish_csv",
        "flag": "--micron2pixel-csv"
      },
      "image_defaults": {
        "shrink_factor": 5.0,
        "high_memory": true
      },
      "images": []
    }
    ```

With only a transcript table, `--platform generic --raw-transcript detected_transcripts.csv.gz --colname-transcript-cell cell_id --colname-cell cell_id` and `{"ingest": {"sge_platform": "vizgen_merscope"}}` planned a Makefile identical to `--platform merfish --raw-transcript` on the mock table, whose `cell_id` column the `merfish` profile picks up automatically.

### Illumina StrataMap (`illumina`) { #illumina }

A matrix folder given per sample in a sheet (`mex` column), with optional cell outlines and centroids. Ingest is plain `sge_convert` with the `illumina` preset. Platform page: [Illumina StrataMap](platforms/illumina.md).

??? note "Profile `assets/run_together_profiles/illumina.json` (click to expand)"

    ```json
    {
      "platform": "illumina",
      "ingest": {
        "sge_platform": "illumina",
        "input_roles": { "--in-mex": "mex" },
        "assign_cell_id": true,
        "extra_flags": ["--sge-visual"]
      },
      "roles": {
        "xy":         { "colname_cell": "cell_id", "colname_x": "X", "colname_y": "Y" },
        "boundaries": { "colname_cell": "cell_id", "colname_x": "vertex_x", "colname_y": "vertex_y" }
      },
      "ficture": [
        { "id": "denovo", "mode": "train", "width": "12", "n_factor": "12,24,48" }
      ],
      "cell_analyses": [
        { "id": "cartloader", "uses": ["boundaries"], "optional_uses": ["xy"] }
      ],
      "cartload": { "pmtiles": "pmpoint", "bin_count": 500 },
      "images": []
    }
    ```

| Setting | What it does | Why |
|---|---|---|
| `ingest.sge_platform`: `illumina`; `ingest.input_roles`: `--in-mex` ← `mex` | Passes the sample's `mex` folder as `--in-mex`; the preset reads X and Y from the barcodes and picks the unit from them. | The folder layout is not standardized, so it comes from the sample's `mex` role, not from `--in-dir` (code comment in `cmd_sge_convert`). The unit is read from the barcode file because two conventions exist, nm and µm (code comment in `sge_convert.py`). |
| `ingest.assign_cell_id`: `true` | Gives each molecule the cell whose outline (the `boundaries` file) contains it. | Reason not recorded for Illumina; the same step is explained for MERSCOPE (`cmd_tsv_add_cell_id` docstring: the molecules carry no cell assignment). |
| `ingest.extra_flags`: `--sge-visual` | Draws `xy.png`. | A check image. |
| `roles` | Column names: centroids `cell_id`, `X`, `Y`; outlines `cell_id`, `vertex_x`, `vertex_y`. No file is auto-detected. | These equal the code defaults; reason for stating them not recorded. |
| `cell_analyses`: `cartloader` with `uses: [boundaries]`, `optional_uses: [xy]` | Runs for samples with an outline file. | – |

Everything not listed uses the defaults in [What a profile can contain](#what-a-profile-can-contain).

**As a generic run.**

```bash
cartloader run_together --platform generic --config as_generic_illumina.json \
    --samples samples.tsv   # columns id, mex[, boundaries, xy]
```

`as_generic_illumina.json` is the profile above with the [three changes](#each-platform-as-a-generic-run); role files switched off: `xy`, `boundaries`, `transcript`. The dry run planned a `run_together.mk` identical to that of `--platform illumina`.

??? note "`as_generic_illumina.json` for `--platform generic --config` (click to expand)"

    ```json
    {
      "ingest": {
        "sge_platform": "illumina",
        "input_roles": {"--in-mex": "mex"},
        "assign_cell_id": true,
        "extra_flags": ["--sge-visual"]
      },
      "roles": {
        "xy": {"colname_cell": "cell_id", "colname_x": "X", "colname_y": "Y", "file": null},
        "boundaries": {"colname_cell": "cell_id", "colname_x": "vertex_x", "colname_y": "vertex_y", "file": null},
        "transcript": {"file": null}
      },
      "ficture": [
        {"id": "denovo", "mode": "train", "width": "12", "n_factor": "12,24,48"}
      ],
      "cell_analyses": { "replace": [
        {"id": "cartloader", "uses": ["boundaries"], "optional_uses": ["xy"]}
      ] },
      "cartload": {
        "pmtiles": "pmpoint",
        "bin_count": 500
      },
      "images": []
    }
    ```

### BGI Stereo-seq (`stereoseq`) { #stereoseq }

A sample prefix (`--in-prefix <dir>/<SN>`) with the SAW binary (`--saw`). Ingest runs SAW to expand the GEF files, then `sge_convert` with the `bgi_stereoseq` preset. Platform page: [BGI Stereo-seq](platforms/stereoseq.md).

??? note "Profile `assets/run_together_profiles/stereoseq.json` (click to expand)"

    ```json
    {
      "platform": "stereoseq",
      "ingest": {
        "method": "stereoseq",
        "sge_platform": "bgi_stereoseq",
        "units_per_um": 2,
        "csv_colnames": { "feature": "geneName", "count": "ExonCount" },
        "extra_flags": ["--csv-comment"]
      },
      "roles": {
        "gef":         { "suffix": ".tissue.gef" },
        "cellbin_gef": { "suffix": ".cellbin.gef" }
      },
      "ficture": [
        { "id": "denovo", "mode": "train", "width": "12", "n_factor": "12,24,48" }
      ],
      "cell_analyses": [
        { "id": "cartloader", "uses": ["cell_tsv"] }
      ],
      "cartload": { "pmtiles": "pmpoint", "bin_count": 500 },
      "image_defaults": { "um_per_pixel": 0.5 },
      "images": [
        { "id": "hne",   "type": "hne",   "kind": "rgb",    "suffix": "_HE_regist.tif",
          "georef_plain": true, "um_per_pixel": 0.5 },
        { "id": "ssdna", "type": "ssdna", "kind": "single", "suffix": "_ssDNA_regist.tif", "color": "F0F0F0" },
        { "id": "dapi",  "type": "dapi",  "kind": "single", "suffix": "_DAPI_regist.tif",  "color": "0F73E6" }
      ]
    }
    ```

| Setting | What it does | Why |
|---|---|---|
| `ingest.method`: `stereoseq` | Runs `saw convert gef2gem` on `<SN>.tissue.gef` (bin 1), reads the GEM with `sge_convert`, then turns the cell-bin GEF into a cell table with `convert_stereoseq_cellbin`. | GEF is a binary format; the cell-bin GEM cannot be mapped onto the bin-1 rows, so it becomes a separate cell table (`cmds_stereoseq_ingest` docstring). |
| `ingest.units_per_um`: `2` | Divides coordinates by 2. | Bin 1 is a 0.5 µm grid (`cmds_stereoseq_ingest` docstring). |
| `ingest.csv_colnames`: `geneName`, `ExonCount` | Gene symbol and the exonic count. The preset already uses these; the profile repeats them. | Symbols are what CartoScope shows and what the feature filters match (comment in `sge_helper.py`). Repeated so that `convert_stereoseq_cellbin` reads the cell-bin GEM with the same columns (code comment). |
| `ingest.extra_flags`: `--csv-comment` | Skips lines starting with `#`. | A GEM written by SAW starts with `#` header lines (see the [generic tutorial](../vignettes/subregion_tutorials/generic.md#ingest-presets)). |
| `roles.gef`, `roles.cellbin_gef` | Finds `<SN>.tissue.gef` and `<SN>.cellbin.gef` after the prefix. | – |
| `cell_analyses`: `cartloader` with `uses: [cell_tsv]` | Clusters the cell bins from the converted cell table. | – |
| `images`; `image_defaults.um_per_pixel`: `0.5` | `<SN>_HE_regist.tif` (RGB), `<SN>_ssDNA_regist.tif`, `<SN>_DAPI_regist.tif`, placed at 0.5 µm per pixel. | A plain TIFF carries no pixel size, so it is stated; a registered Stereo-seq TIFF is on the 0.5 µm grid (code comment in `plan_images`). |

Everything not listed uses the defaults in [What a profile can contain](#what-a-profile-can-contain).

**As a generic run.**

```bash
cartloader run_together --platform generic --config as_generic_stereoseq.json \
    --in-prefix /data/stereoseq/SN --saw /path/to/saw
```

`as_generic_stereoseq.json` is the profile above with the [three changes](#each-platform-as-a-generic-run); role files switched off: `transcript`, `xy`, `boundaries`. The dry run planned a `run_together.mk` identical to that of `--platform stereoseq`. The ingest step is still SAW + `sge_convert`, specific to this platform.

??? note "`as_generic_stereoseq.json` for `--platform generic --config` (click to expand)"

    ```json
    {
      "ingest": {
        "method": "stereoseq",
        "sge_platform": "bgi_stereoseq",
        "units_per_um": 2,
        "csv_colnames": {"feature": "geneName", "count": "ExonCount"},
        "extra_flags": ["--csv-comment"]
      },
      "roles": {
        "gef": {"suffix": ".tissue.gef"},
        "cellbin_gef": {"suffix": ".cellbin.gef"},
        "transcript": {"file": null},
        "xy": {"file": null},
        "boundaries": {"file": null}
      },
      "ficture": [
        {"id": "denovo", "mode": "train", "width": "12", "n_factor": "12,24,48"}
      ],
      "cell_analyses": { "replace": [
        {"id": "cartloader", "uses": ["cell_tsv"]}
      ] },
      "cartload": {
        "pmtiles": "pmpoint",
        "bin_count": 500
      },
      "image_defaults": {
        "um_per_pixel": 0.5
      },
      "images": [
        {"id": "hne", "type": "hne", "kind": "rgb", "suffix": "_HE_regist.tif", "georef_plain": true, "um_per_pixel": 0.5},
        {"id": "ssdna", "type": "ssdna", "kind": "single", "suffix": "_ssDNA_regist.tif", "color": "F0F0F0"},
        {"id": "dapi", "type": "dapi", "kind": "single", "suffix": "_DAPI_regist.tif", "color": "0F73E6"}
      ]
    }
    ```

Not expressible with an `sge_convert` preset alone for GEF input: the SAW step is specific to this ingest method. A text GEM that is already expanded can be read through the preset alone (`--platform generic --raw-transcript <gem>` with `{"ingest": {"sge_platform": "bgi_stereoseq", "units_per_um": 2, "extra_flags": ["--csv-comment"]}}`; see the [generic tutorial](../vignettes/subregion_tutorials/generic.md#ingest-presets)), without the cell-bin layer.

### Seq-Scope (`seqscope`) { #seqscope }

The matrix folder itself (`--in-dir`), or a raw per-molecule TSV (`--raw-transcript`). Ingest is plain `sge_convert` with the `seqscope` preset. Platform page: [Seq-Scope](platforms/seqscope.md).

??? note "Profile `assets/run_together_profiles/seqscope.json` (click to expand)"

    ```json
    {
      "platform": "seqscope",
      "ingest": {
        "sge_platform": "seqscope",
        "in_dir_flag": "--in-mex",
        "raw_input_flag": "--in-csv",
        "extra_flags": ["--units-per-um 1000", "--icols-mtx 2", "--sge-visual"]
      },
      "roles": {},
      "ficture": [
        { "id": "denovo", "mode": "train", "width": "12", "n_factor": "12,24,48" }
      ],
      "cell_analyses": [],
      "cartload": { "pmtiles": "pmpoint", "bin_count": 500 },
      "image_defaults": { "georeferenced": true },
      "images": []
    }
    ```

| Setting | What it does | Why |
|---|---|---|
| `ingest.in_dir_flag`: `--in-mex` | Passes `--in-dir` as the matrix folder. | The folder holds the three matrix files and has no standard parent layout (code comment in `cmd_sge_convert`). |
| `ingest.raw_input_flag`: `--in-csv` | `--raw-transcript` selects the raw-TSV route instead of the matrix. | The raw TSV is a second, complete input route (code comment). |
| `ingest.extra_flags`: `--units-per-um 1000` | Coordinates are divided by 1000 (nm to µm). | Seq-Scope coordinates are in nanometers (comment in `sge_helper.py`). When `--units-per-um` (or `ingest.units_per_um`) is given, this entry is dropped and that value is passed instead ([Seq-Scope page](platforms/seqscope.md)). |
| `ingest.extra_flags`: `--icols-mtx 2` | Counts the second count column of the matrix (GeneFull). | See the [Seq-Scope page](platforms/seqscope.md); reason for GeneFull over Gene not recorded. |
| `ingest.extra_flags`: `--sge-visual` | Draws `xy.png`. | A check image. |
| `cell_analyses`: `[]` | No cell analysis. | Reason not recorded. |
| `image_defaults.georeferenced`: `true` | An RGB image is placed by its own geotransform. | The H&E image is expected to be georeferenced already ([Seq-Scope page](platforms/seqscope.md)). |

Everything not listed uses the defaults in [What a profile can contain](#what-a-profile-can-contain).

**As a generic run.**

```bash
cartloader run_together --platform generic --config as_generic_seqscope.json \
    --in-dir /data/seqscope_mex
```

`as_generic_seqscope.json` is the profile above with the [three changes](#each-platform-as-a-generic-run); role files switched off: `transcript`, `xy`, `boundaries`. The dry run planned a `run_together.mk` identical to that of `--platform seqscope`.

??? note "`as_generic_seqscope.json` for `--platform generic --config` (click to expand)"

    ```json
    {
      "ingest": {
        "sge_platform": "seqscope",
        "in_dir_flag": "--in-mex",
        "raw_input_flag": "--in-csv",
        "extra_flags": ["--units-per-um 1000", "--icols-mtx 2", "--sge-visual"]
      },
      "roles": {
        "transcript": {"file": null},
        "xy": {"file": null},
        "boundaries": {"file": null}
      },
      "ficture": [
        {"id": "denovo", "mode": "train", "width": "12", "n_factor": "12,24,48"}
      ],
      "cell_analyses": { "replace": [
      ] },
      "cartload": {
        "pmtiles": "pmpoint",
        "bin_count": 500
      },
      "image_defaults": {
        "georeferenced": true
      },
      "images": []
    }
    ```

With the raw TSV, the preset plus the same `extra_flags` (`{"ingest": {"sge_platform": "seqscope", "extra_flags": ["--units-per-um 1000", "--icols-mtx 2", "--sge-visual"]}}` with `--platform generic --raw-transcript`) planned the same `sge_convert` line as `--platform seqscope --raw-transcript` on a one-row table.

---
## Ingest presets of `sge_convert`

`ingest.sge_platform` selects one of these presets (`sge_convert --platform`, the `choices` in `cartloader/scripts/sge_convert.py`). The table rows are taken from `update_csvformat_by_platform` in `cartloader/utils/sge_helper.py` and from `sge_convert.py`. A column flag (`--colname-transcript-*`, i.e. `ingest.csv_colnames`) replaces the preset's column, because the preset only fills a column that is still unset.

**Table presets** (raw table given with `--in-csv`; `10x_xenium` also takes `--in-parquet`):

| Preset | X | Y | Gene | Count | Delimiter | Lines starting with `#` | Other rules | Unit when `--units-per-um` is not given |
|---|---|---|---|---|---|---|---|---|
| `generic` | `X` | `Y` | `gene` | none (1 per row) | tab | kept as data | | 1 per µm |
| `10x_xenium` | `x_location` | `y_location` | `feature_name` | none (1 per row) | `,` | kept as data | rows with `qv` below 20 are dropped | 1 per µm |
| `vizgen_merscope` | `global_x` | `global_y` | `gene` | none (1 per row) | `,` | kept as data | | 1 per µm |
| `cosmx_smi` | `x_global_px` | `y_global_px` | `target` | none (1 per row) | `,` | kept as data | | 1 per µm (no pixel size is applied) |
| `bgi_stereoseq` | `x` | `y` | `geneName` | `ExonCount` | tab | kept as data (add `--csv-comment` for a GEM that starts with `#` lines) | zero-count rows are dropped | 1 per µm (the profile sets 2) |
| `pixel_seq` | `xcoord` | `ycoord` | `geneName` | none (1 per row) | tab | kept as data | | 1 per µm |
| `nova_st` | `x` | `y` | `geneID` | `MIDCount` | tab | **skipped** | | 1 per µm |
| `seqscope` (raw TSV route) | `X` | `Y` | `gene` | `gn` | tab | kept as data | rows with `lane`, `tile`, `X` or `Y` not above 0 are dropped | 1000 per µm (nm) |

When lines starting with `#` are kept, a header line that starts with `#` is still read as the header, with the `#` removed (`sge_format_generic`). When they are skipped (the `nova_st` preset, or `--csv-comment`), the first line that does not start with `#` is taken as the header; if it lacks the expected columns but the last leading `#` line has them all, that `#` line is used as the header instead, with a `NOTE:` (`sge_format_generic`). Rows with a count of 0 are dropped. "Kept as data" means a `#` line after the header is read as a row unless `--csv-comment` is added to `ingest.extra_flags`. The delimiter can be changed with `--csv-delim` in `ingest.extra_flags`; there is no `run_together` flag for it.

**Matrix presets** (a 10x-style MEX folder given with `--in-mex`; the column flags do not apply):

| Preset | Where the coordinates are | Unit when `--units-per-um` is not given |
|---|---|---|
| `10x_visium_hd` | `--pos-parquet` (`tissue_positions.parquet`): X = `pxl_col_in_fullres`, Y = `pxl_row_in_fullres`, joined by `barcode` | 1 / `microns_per_pixel` of `--scale-json` |
| `seqscope` (MEX route) | the barcode file, columns 6 (X) and 7 (Y); count column chosen by `--icols-mtx` | 1 per µm in `sge_convert`; the Seq-Scope profile passes 1000 |
| `illumina` | inside the barcode, split at `:`: X = field 3, Y = field 2 | read from the barcode file: a coordinate with a decimal point means µm (1); otherwise a largest coordinate of 100,000 or more means nm (1000), a smaller one µm (1); an unreadable file gives 1000 with a `WARNING:` |

The CosMx profile does not use the `cosmx_smi` preset: `reformat_cosmx` reads the same columns and also converts pixels to µm (0.12028 µm per pixel), which the preset does not. To read a CosMx transcript table through the preset, give the scale yourself (`ingest.units_per_um` 8.314, that is 1 / 0.12028; derived, not tested on real data).

An `ingest.sge_platform` value that is not in the list above stops planning, `--dry-run` included: `ERROR: ingest.sge_platform '<value>' is not a sge_convert platform; choose one of: 10x_visium_hd, seqscope, illumina, 10x_xenium, bgi_stereoseq, cosmx_smi, vizgen_merscope, pixel_seq, nova_st, generic.`

---
## Writing your own profile

There are two ways to keep your own settings for a platform, and they take the same keys:

| | `--platform-json <file>` | `--config <file>` |
|---|---|---|
| Merged over | the built-in profile named by `--platform` (step 2 of [the order](#the-order-of-the-layers)) | the profile and the factor flags (step 4) |
| Lists (`cell_analyses`, `images`, `ficture`) | replaced whole | merged by `id`; `{"replace": [...]}` replaces |
| Unknown keys | not checked | stop the run (unless `--allow-unknown-config-keys`) |
| Can also hold | profile keys only | run keys too: `samples`, `out_dir`, `colname_cell`, the feature filters, ... |

Use `--platform-json` for a reusable profile of an instrument or lab layout, and check it with `--dry-run`, since nothing warns about a misspelled key. Use `--config` for one run, or to have the keys checked.

### Worked example: an in-house layout

The layout below is invented for this example; it is not a vendor format. Each sample is a folder holding `molecules.csv.gz` (comma-separated, coordinates in nanometers, columns `x_nm`, `y_nm`, `target`, `cell`) and `cells.csv.gz` (columns `cell`, `X`, `Y` in µm):

```text
x_nm,y_nm,target,cell
1021400,388200,Slc17a7,c_000012
1021900,389000,Gad1,c_000012
1440000,95500,Mbp,NA
```

A profile that finds both files in `--in-dir`, reads the table, and runs the cell analysis from the `cell` column, saved as `mylab.json`:

```json
{
  "ingest": {
    "autodetect": [ { "file": "molecules.csv.gz", "flag": "--in-csv" } ],
    "csv_colnames": { "x": "x_nm", "y": "y_nm", "feature": "target" },
    "units_per_um": 1000,
    "csv_colname_cell_auto": "cell",
    "extra_flags": ["--csv-delim ,", "--sge-visual"]
  },
  "roles": {
    "transcript": { "file": null },
    "xy": { "file": "cells.csv.gz", "colname_cell": "cell", "colname_x": "X", "colname_y": "Y" },
    "boundaries": { "file": null }
  },
  "cell_analyses": [
    { "id": "cartloader", "any_uses": ["tx_cell_id"], "optional_uses": ["xy"] }
  ]
}
```

What each part does:

- `ingest.autodetect` makes `--in-dir` find the raw table, so a sample sheet needs only `id` and `in_dir`. There is no `sge_platform`, so the `generic` preset is used, and `csv_colnames` names the columns.
- `units_per_um` 1000 converts nanometers to µm. `--csv-delim ,` reads the commas; `--sge-visual` draws `xy.png`.
- `csv_colname_cell_auto` carries the `cell` column to column 5 when the table has it, and the cell analysis with `any_uses: ["tx_cell_id"]` then runs from it. This is the MERSCOPE mechanism. The `generic` analysis would instead need `--colname-cell` on every command line, a run key that a profile cannot hold.
- `roles` turns off the `generic` auto-detection of `transcripts.tsv.gz` and `cell_boundaries.csv.gz`, and reads the centroids from `cells.csv.gz`.

Run it for two samples (sheet `samples.tsv`, tab-separated, columns `id` and `in_dir`):

```bash
cartloader run_together --platform generic --platform-json mylab.json \
    --samples samples.tsv --out-dir OUT --dry-run
```

The dry run prints `NOTE: the raw transcripts carry a 'cell' column and no cell boundaries or cell-by-gene matrix were given: assigning molecules to cells from it ...` and plans, per sample:

```text
cartloader sge_convert --platform generic --out-dir OUT/tsv/S1 ... --in-csv <in_dir>/molecules.csv.gz
    --csv-colname-x x_nm --csv-colname-y y_nm --csv-colname-feature-name target
    --csv-colnames-others cell --units-per-um 1000.0 --csv-delim , --sge-visual
```

and one `cartloader run_ficture2_multi_cells` command with `--list-xy ... --xy-colname-cell-id 'cell'`. For one run, the same settings work as `--config mylab_config.json`, where the only change is `"cell_analyses": {"replace": [ ... ]}`; the two dry runs wrote identical Makefiles. Running the ingest stage on the three rows above (`--only ingest`, no `--dry-run`) wrote:

```text
X	Y	gene	count	cell
1021.40	388.20	Slc17a7	1	c_000012
1021.90	389.00	Gad1	1	c_000012
1440.00	95.50	Mbp	1	NA
```

### Tips

- Start from the closest built-in profile, and copy only the keys you change. Dict blocks merge, so `{"ingest": {"units_per_um": 2}}` keeps every other `ingest` key; a list is replaced whole, so restate the profile's `extra_flags` you want to keep.
- After `--dry-run`, compare `run_together.resolved.json` with what you meant, and read the ingest line of `run_together.mk`. The dry run does not open the raw table, so a wrong column name or delimiter shows only when ingest runs: run `--only ingest` first and look at `OUT/tsv/<id>/xy.png`.
- A run key (`samples`, `out_dir`, `colname_cell`, the feature filters) belongs in `--config` or on the command line; `--platform-json` takes profile keys only.

---
## See also

- [Supported Platforms](./supported_platforms.md) · [Generic platform](./platforms/generic.md) · [Generic tutorial](../vignettes/subregion_tutorials/generic.md)
- [Specifying Inputs → Mode 3](./run_together_inputs.md#mode-3-full-config-json): every `--config` key.
- [`sge_convert`](./sge_convert.md): the ingest options behind the presets.
- [Pass a raw option with `extra_flags`](../vignettes/customize.md#extra-flags)
- [Known Gaps](../faq/known_gaps.md)

# CSDF interoperability: intermediate representation, importers, exporters

Status: design, not implemented. Read `spec.md` for the format itself. Store counts and store facts below come from surveys of `/disk1/hmkang/data/lamin` (4,079 SpatialData stores) and `/disk1/hmkang/data/celldega` (seven Celldega sets); the per-store outcomes in section 7 were derived by walking the rules against the metadata of those stores, not by running an importer.

## 1. Summary

- Every input, native or imported, is first brought to one **sample bundle**: files in tissue micrometres plus a descriptor, `bundle.json`. The bundle is what FICTURE, the tilers and both exporters read.
- Importing has three steps: **probe** (read the store, cheaply), **plan** (an editable JSON file that records every decision), **materialize** (write the bundle under make).
- An importer stops when it cannot establish the micrometre scale. A wrong guess rescales a whole sample without any error.
- Exporters read the bundle and the CSDF tables, which are exact. The bundle stays on the machine that ran the pipeline and is normally not published; a published dataset is therefore exported from its tables and max-zoom tiles, and the export is marked `quantized` (section 8).
- Importing needs `zarr`, `pyarrow`, `anndata` and `shapely` only. Neither `spatialdata` nor `celldega` is a dependency.

## 2. The sample bundle

A bundle is a directory `<out>/bundle/<sample>/` with a descriptor `bundle.json` and a set of role files. The role files do not have to live inside that directory: for the existing native platforms the descriptor points at the files cartloader already writes (`<out>/tsv/<sample>/transcripts.unsorted.tsv.gz` and the resolved cell, boundary, cluster and matrix files). That makes every run, including a plain `--platform 10x_xenium` run, exportable without porting the native ingest code first. One exception needs handling: the `reformat_*` routes (Atera, CosMx) write neither `feature.clean.tsv.gz` nor `coordinate_minmax.tsv` at ingest; FICTURE tiling recomputes both. For those platforms the descriptor points at the feature file recomputed under `fic/`, or, when the FICTURE stage is skipped, the bundle step writes one.

All coordinates in a bundle are tissue micrometres in the `micron` system of the spec. Columns are found by the names recorded in `bundle.json`, never by position.

| Role | Carrier today | Optional exact carrier (`--keep-canonical`) | Content |
|---|---|---|---|
| `molecules` | `transcripts.unsorted.tsv.gz` (`X Y gene count [cell_id ...]`) | `molecules.parquet` | x, y, feature, count, optional cell id, z, quality, pass-through columns |
| `features` | `feature.clean.tsv.gz` (for `reformat_*` platforms: the file recomputed under `fic/`) | `features.parquet` | name, feature id, feature type, count kept, count removed |
| `cells` | cells CSV | `cells.parquet` | cell id, x, y, area, counts |
| `boundaries` | long vertex CSV (one exterior ring) | GeoParquet 1.1, WKB, `crs: null`, `edges: "planar"` | cell id, entity (cell or nucleus), geometry |
| `matrix` | 10x MEX directory | — | cell-by-feature counts, with `count_semantics` |
| `annotations` | cluster CSV plus categories table | — | cell id, label; categories: factor, source label, colour, count |
| `embeddings` | table | — | cell id, dim1, dim2 |
| `bins` | MEX plus positions table plus `grid.json` | — | bin id, array row, array column, x, y, in-tissue flag |
| `images` | TIFF or PNG plus a JSON descriptor | — | path, channels, dtype, affine to `micron`, `pixel_origin`, lossy flag |

The parquet carriers are written only on request. While FICTURE and spatula read TSV, writing parquet as well doubles the ingest output; materialize therefore streams the source straight into the TSV carriers by default.

`bundle.json` holds:

| Key | Content |
|---|---|
| `bundle_version`, `sample_id` | |
| `source` | the manifest `source` object of the spec (technology, container, record type, bin size, count semantics, filters, z kind) |
| `unit_resolution` | `{um_per_unit, rung, provenance, confidence: "high" | "low", evidence, checks}` (section 5). `provenance` uses the vocabulary of the spec (`user`, `declared`, `derived`, `inferred`, `assumed`). |
| `coordinate_system_chosen` | name of the source system the data were taken from, and the affine from it to `micron` |
| `roles` | per role: file path, format, column names, row count |
| `segmentations` | per segmentation: entity, geometry kind, and `molecule_link {method, matched_fraction}` |
| `annotations` | per annotation: source column, `label_order` (`abundance`, `source`, `numeric`), number of labels |
| `mode` | `molecule`, `bin`, `coarse_bin` or `cells_only` (section 6.3) |
| `warnings`, `losses` | lists of stable codes with counts: `W_*` and `L_*` of section 10 |

The bundle is a local working product. When a run publishes `bundle.json` (without the role files), the manifest names it in `provenance.bundle`; otherwise that key is `null` or absent.

## 3. Probe, plan, materialize

### 3.1 Probe

`cartloader import_probe --platform spatialdata|lamin|celldega --in PATH [--lamin-root DIR] --out import_plan.json [overrides]`

`lamin` is `spatialdata` plus the per-store metadata file `metadata/metadata_by_uid/<uid>.json` under `--lamin-root` (section 4, step 4).

The probe reads in two tiers and says which tier produced each fact.

| Tier | Reads | Used for |
|---|---|---|
| 0, metadata | SpatialData: the root `zarr.json` with consolidated metadata (about 100 KB), GeoParquet file metadata (bbox, geometry type, index name), parquet footers (radius min and max), `uns/spatialdata_io` (`integer_counts`, `unit_size_um`, `observation_unit`, `coordinates.unit`), root attributes. Celldega: `landscape_parameters.json`, the transform CSV, parquet schemas. | elements, transforms, roles, declared units, flags |
| 1, light data | At most 200,000 rows of one points part and of each id column; at most 50,000 shapes; at most 1,000 matrix rows. | cell-id join test, bin pitch, nearest-neighbour spacing, integer-count check when the flag is absent, category counts of annotation columns |

A `.zarr.zip` store is read through the zip central directory. Zarr v2 stores (`.zattrs`) are read through the same code with a per-element version dispatch; they are outside the surveyed corpus and need their own fixtures.

### 3.2 Plan

`import_plan.json` is the single record of every decision. Its keys (the JSON Schema ships with the package, implementation plan Phase 1):

| Key | Content |
|---|---|
| `plan_version`, `generator` | version of this file's schema; `{name, version}` of the probe |
| `input` | `{path, container: "spatialdata" | "celldega", container_versions, store_uid?}` |
| `technology` | `{value, step, evidence, confirmed: bool}`; `step` is the number in section 4 |
| `coordinate_system` | `{chosen, candidates[], affine_to_micron}` |
| `unit_resolution` | as in `bundle.json` (section 2) |
| `y_direction` | `down`, `up` |
| `mode` | `molecule`, `bin`, `coarse_bin`, `cells_only` (section 6.3) |
| `roles` | per role of section 2: `{element, reason, columns, tier}`, or `null` when absent |
| `tables` | `{selected, ignored: [{name, reason}]}` |
| `segmentations` | list of `{id, element, entity, geometry_kind, link: {column, method, matched_fraction}}` |
| `annotations` | `{selected: [{column, label_order, labels: [{factor, source_label, count, color?}]}], candidates: [{column, n_categories}]}` |
| `images` | list of `{element, channels, dtype, affine_to_micron, pixel_origin, placed: bool, reason?}` |
| `samples` | used `region` values when the store holds several samples; else absent |
| `filters` | the `source.filters` object that materialize will apply |
| `warnings` | list of `{code, count?, detail?}` (section 10) |
| `decision` | `ok` or `needs_user_input`, with `needs: [{code, field, flag}]` naming what to set |

Rules:

- The probe runs when `run_together` plans the run, never as a make target (a plan built under make could not shape the Makefile).
- The plan file is a file prerequisite of the bundle target, so an edited scale re-triggers materialization.
- An existing plan is used as it is and is not regenerated: users edit it to override any decision, and `--import-plan FILE` uses a given one. Only `--reprobe` regenerates it, and the file is then rewritten only if its content changed (so an unchanged plan does not retrigger make).
- A plan with `decision: needs_user_input` stops `run_together` before any make rule is written, with a message that names the flag or plan field to set.
- The label list and numbering of each selected annotation are stored in the plan, because cartloader ranks labels when it plans cell analyses.

### 3.3 Materialize

`cartloader import_materialize --plan import_plan.json --out bundle/<sample>` runs under make, streams by parquet part or by tile, never densifies a matrix, and writes the role files and `bundle.json`. Technology filters (quality cutoff, control-feature pattern) are applied here, and the removed counts are recorded.

## 4. Technology

The container (`spatialdata`, `celldega`) is not the technology. The technology selects the quality cutoff, the control-feature pattern, and whether records are molecules or bins. It is resolved in this order and recorded with its evidence:

1. `--source-technology`.
2. SpatialData root attribute `spatialdata_io_reader` (`xenium`, `visium_hd`, `merscope`); the value `cell_table` gives no technology.
3. `metadata_general.Assay`.
4. With `--platform lamin`: `technology` in `metadata/metadata_by_uid/<uid>.json` (which also supplies organism, tissue and disease ontology ids).
5. Structure: a `qv` column on points means Xenium rules; `square_<NNN>um` tables mean Visium HD.
6. Celldega: `technology` in `landscape_parameters.json`, corrected by one check: when `microns_per_pixel` differs from 0.2125, `image_scaling` is present and there are more than 10,000 features, the plan proposes `10x_atera` and asks for confirmation (Celldega labels Atera as "Xenium").
7. Otherwise `other`. The plan is `needs_user_input` only if a technology-dependent step (quality filter, control pattern) would run.

A technology that comes from step 5 or from the correction in step 6 is a heuristic: the plan carries `W_TECHNOLOGY_UNCONFIRMED` until the user confirms it with `--source-technology`.

## 5. Units and the tissue frame

### 5.1 Resolution order

The first rung that applies decides. The plan records the rung, the evidence, a `provenance` (the vocabulary of the spec: `user`, `declared`, `derived`, `inferred`, `assumed`) and, separately, a `confidence` of `high` or `low`. Confidence is `high` unless stated.

| Rung | Evidence | Provenance |
|---|---|---|
| 0 | `--um-per-unit` (or a value edited into the plan) | `user` |
| 1 | Bin geometry: micrometres per unit = nominal bin size (µm) / measured bin pitch (units). Recoverable in all 234 surveyed Visium HD stores. For Celldega Visium HD, the pitch is the fundamental period of the polygon edge-length histogram (edges come in multiples: 7.3, 14.6, 21.9 px), and the confidence is `low`. | `derived` (Celldega: `derived` with `confidence: "low"`) |
| 2 | An explicit declaration: `uns/spatialdata_io/coordinates.unit = um`; `sddb_reconstruct.<platform>.pixel_size` with its `pixel_size_source`; Celldega `microns_per_pixel`; Celldega `micron_to_image_transform.csv`. | `declared` |
| 3 | Transform structure. Compose the transform from the element's own coordinates to the chosen system by axis name, take the x,y block, and compute `s = sqrt(abs(det))`. If the block is isotropic (the two scale factors differ by less than 0.1%) and `1/s` lies between 0.05 and 2 and `s` is not 1, then the element's own coordinates are micrometres and the target system is pixels at `1/s` µm per pixel. | `derived` |
| 4 | Identity (or scale 1) to the only non-downscaled system, on a technology whose vectors are micrometre-native (Xenium, MERSCOPE, MERFISH), with the spacing check of 5.3 passing. | `inferred` |
| 5 | Technology default (Xenium 0.2125 µm per pixel), only when the data support the technology: Xenium-style cell ids and the four `dapi`/`bound`/`rna`/`prot` channels for Celldega. | `assumed` |

Further rules:

- `metadata_general.MPP` is never used. It was wrong in all 42 Xenium stores that have it and disagrees by more than 2% in at least 8 Visium HD stores.
- Two declarations of rung 2 that differ by more than 0.5% stop the plan (`E_UNIT_CONFLICT`). A technology default never contradicts a declared value (the Atera sets declare 0.21249222, the Xenium default is 0.2125).
- A result with `confidence: "low"` sets `needs_user_input` (`E_UNIT_NEEDS_CONFIRMATION`) until the user confirms it with `--um-per-unit`.
- A result of provenance `inferred` or `assumed` proceeds with warning `W_UNIT_INFERRED` or `W_UNIT_ASSUMED`, printed in the plan summary. (Open decision 9 in `README.md`: the owner may prefer to stop here too.)
- No rung applies: `E_UNIT_UNRESOLVED`.

### 5.2 Which coordinates become tissue micrometres

- When the element's own coordinates are micrometres (rungs 2 to 4 for Xenium, MERSCOPE, MERFISH), they are taken unchanged as `micron`. Images registered to a pixel system are placed with the exact inverse of the composed affine, including translation and unequal x and y scales. A single scalar is not used: on the MERSCOPE store `UQT4FiK6dNTxMarm0000` (affine of 9.2594 pixels per µm) the x and y scales differ by 1.5e-5 and the translation reaches −95,881 pixels, so a scalar would misplace the far edge by about 0.19 µm.
- When the element's own coordinates are pixels (Visium HD, Celldega), `micron = um_per_unit · pixel coordinates` of the full-resolution system, origin unchanged.
- Coordinates may be negative. Nothing is shifted to the origin.
- The y direction of an imported sample is `down` when the source frame is an image frame (all surveyed cases). When the frame cannot be classified, the plan stops with `E_Y_DIRECTION_UNKNOWN` until `--y-direction` is given.

### 5.3 Spacing check

The median nearest-neighbour distance between cell centroids must lie between 2 and 20 µm. (A Xenium sample read as pixels gives 23 to 52, so the window separates the two readings.)

- When rung 4 decided, a failure stops the plan (`E_UNIT_SPACING`).
- Otherwise a failure is warning `W_UNIT_SUSPECT`.
- The check is not applied to bins. For bins the only check is that the measured pitch reproduces the nominal size.

## 6. Role assignment

### 6.1 SpatialData

| Role | Rule |
|---|---|
| Coordinate system | The system reachable from the molecules (or, without molecules, the cells or bins) by the most selected elements, preferring full resolution. Systems named `*_downscaled_*` are ignored. Visium HD stores have no `global`; the `<sample>` system is chosen. `--target-cs` overrides. An element with no path to the chosen system (for example `morphology_unregistered`) is skipped with `W_ELEMENT_UNREACHABLE`. |
| Transforms | Composed by axis name, including `sequence`, `affine` and `mapAxis`. Output axes such as `c,x,y` and `z,x,y` occur in the surveyed stores. z is dropped only after composition. |
| Molecules | A points element with a `feature_key`. With several, the largest; the rest are listed. |
| Table | In order: `--table`; root attribute `metadata_general["Default Table"]`; the table with integer counts and the most rows. Every other table is listed in the plan under `ignored` with a reason (`normalized`, `fluorescence`, `hvg_subset`, `no_region`, ...) and counted under `W_TABLE_IGNORED`. |
| Cells | The element named by the chosen table's `region`, with `region_key` and `instance_key`. `region` may be a list. |
| Boundaries | A shapes element of Polygon or MultiPolygon type is linked to a segmentation when at least 90% of its index values occur among the table's instance ids, after converting both to strings. The index name is read from the parquet pandas metadata (`cell_id`, `__index_level_0__`, or a column-less range index). Element names are not used. Standard Xenium stores need this rule: their table's `region` is `cell_circles`, so nothing points at `cell_boundaries`. |
| Nuclei | A linked polygon element whose index repeats (a cell with several nuclei) or whose name or entity says nucleus becomes a second boundary set with `entity: nucleus`, identified by shape row. |
| Geometry kind | Polygon or MultiPolygon: `outline`. Point with a radius that varies between cells: `circle` (the importer writes no boundary layer for circles in version 1). Point with one constant radius: `placeholder_radius` (no boundary layer). Point with no radius column: `centroid`. The values are those of spec section 4.6. |
| Bins | Tables matching `square_(\d+)um`, or `uns/spatialdata_io/observation_unit` of `subcellular_bin` or `spot_or_bin`. The `in_tissue` flag is not used as a filter when it is zero everywhere or `no_tissue_call` is set. |
| Molecule-to-cell link | Candidate column: the points `instance_key`; else a column named `cell_id`; else a column named like the table's `instance_key`. Test on up to 200,000 rows after converting both sides to strings and removing the unassigned sentinels (`UNASSIGNED`, `-1`, `0`, empty). Matched fraction at least 0.95: keep. Otherwise, with polygons: reassign by point-in-polygon and record `method: point_in_polygon` (`W_CELL_LINK_REASSIGNED`). Without polygons: drop the column (`W_CELL_LINK_DROPPED`). |
| Annotations | Candidates are categorical `obs` columns with 2 to 512 used categories. At most one is selected automatically: the first entry of a ranked name list (`cell_type`, `celltype`, `subclass`, `class`, `cluster`, `leiden`, `predictions`, ...) that equals a candidate's name and whose column has at most 100 categories. Names are compared whole and case-insensitively (`Class` matches `class`; `Subtype` does not match `type`), and the order of the list decides, not the order of the columns. All other candidates are listed in the plan. `--annotation COL[,COL]` selects explicitly; `--annotation none` selects nothing. Labels are numbered by abundance and the original label is kept as `source_label`. |
| Feature key | When the table's `var` index is an Ensembl id and points use symbols, join through `var/symbol`; the features table keeps both. |
| Images | The finest image per modality is kept (`full` over `hires` over `lowres`). RGB or multichannel is decided by dtype and channel count. For multichannel images the first channel is tiled unless `--image-channels` names others. Version 1 places images whose composed affine is axis-aligned or a similarity (rotation, uniform scale, translation); others are skipped with `W_IMAGE_SKIPPED`. |
| Ignored | `*_for_vitessce` shapes (viewer duplicates). `labels/` rasters (`W_LABELS_IGNORED`; recorded as a loss when no polygons exist). |

### 6.2 Celldega

- The landscape root is the directory holding `landscape_parameters.json`, at the input path or one level down. Two landscapes under one input stop the plan with a list (`E_MULTIPLE_LANDSCAPES`).
- Branch on `technology`, `use_int_index` and `use_row_groups`, checking the actual column dtypes instead of trusting the flags.
- Integer ids are 0-based row positions in `cell_metadata.parquet` and `meta_gene.parquet`. Columns are read by position where names are artefacts (`__index_level_0__`, an empty name, a value column named after the gene).
- The matrix is rebuilt from `cbg/`. A feature with no `cbg` file is a zero column (Atera kidney has 42 fewer files than `meta_gene` rows, pancreas 35 fewer).
- `meta_gene` statistics are recomputed, never trusted.
- `meta_cluster.color` is carried into the categories table and from there into the factors table.
- Molecules carry no cell assignment. With segmentation polygons the link is rebuilt by point-in-polygon and recorded as approximate; the `cbg` matrix stays authoritative for counts.
- Images are stitched from the top Deep Zoom level and marked `lossy: true`, `source_dtype: uint8`; `image_scaling` is copied into the channel record. An image listed under `aligned_he` is already warped to the reference frame and is placed with the identity; its `alignment` matrix is kept as provenance only.
- `technology: "point-cloud"` (3D) is refused in version 1 (`E_UNSUPPORTED_3D`).

### 6.3 Modes

| Mode | When | Pipeline |
|---|---|---|
| `molecule` | a molecule role exists | the full pipeline |
| `bin` | bins only, finest pitch at most 2 µm | finest bins become the molecule role (`record_type: bin`); coarser bin sets become bin layers |
| `coarse_bin` | bins only, finest pitch above 2 µm (124 Visium HD stores) | bin layers and clustering on the bins themselves; no molecule layer, no pixel decode (`W_NO_PIXEL_DECODE`) |
| `cells_only` | no molecules and no bins (81 Xenium, 671 MERFISH, 397 MERSCOPE stores) | cell layers, tables and embeddings from the matrix; no hexagon model, no pixel decode (`W_NO_PIXEL_DECODE`) |

Non-integer counts (190 stores) set `count_semantics: normalized` (`W_COUNTS_NORMALIZED`): no model fitting, no differential expression, no pseudobulk. Such a sample is imported for display with its source annotation; without one the plan stops (`E_NOTHING_TO_ANALYZE`).

Delivery order: `molecule` and `bin` first, `cells_only` second, `coarse_bin` third.

A store that holds several samples (several used `region` values) produces a plan that lists the split, stops with `E_MULTIPLE_SAMPLES`, and asks for one `run_together` invocation per sample (`--sample-region`). Automatic fan-out is deferred, because sample lists are fixed before the probe runs (open decision 26 in `README.md`).

## 7. Hard cases: outcome per real example

SpatialData stores are `/disk1/hmkang/data/lamin/<platform>/<uid>.zarr`.

| Store | Verified facts | Outcome under these rules |
|---|---|---|
| xenium `yK9Rl1ep5qT08cW90000` | scale 1.0 to `global`; `sddb_reconstruct.xenium.pixel_size: 1.0`, "global in um"; no image; cropped `cell_labels` and `nucleus_labels` rasters; 2,253 cells (boundaries, circles and table); 2,247 nucleus polygons over 2,245 distinct cell ids | Rung 2, micrometres, `declared`. Mode `molecule`. Nucleus boundaries identified by shape row, so no nucleus is dropped. Label rasters ignored (`W_LABELS_IGNORED`). |
| xenium `PZR8nWGuNeE6I0fc0000` | no transcripts; circles and boundaries; scale 1.0; table `region: cell_circles`; no categorical `obs` | Mode `cells_only`. Boundaries linked by the index-set rule. No source annotation; clusters computed from the matrix when counts are raw. |
| xenium `NYO8qNduQkLzCYEr0000` | no transcripts, no polygons; `cell_circles` with a varying radius (0.96 to 18.3), label rasters, and a 4-channel `morphology_focus` image (37500 x 34136, identity in `global`); scale 4.7059; no `uns/spatialdata_io` | Rung 3: own coordinates are µm, `global` is 0.2125 µm pixels. Mode `cells_only`, `geometry_kind: circle`, no boundary layer. The image is placed by the inverse scale (first channel unless `--image-channels` is given). Label rasters ignored and recorded as a loss (`W_LABELS_IGNORED`, `L_LABEL_RASTERS`). |
| xenium `5UfDFpkLOnVOEDqC0000` (`cell_table` reader) | radius constant 5.0; int64 ids; seven categorical columns (`Class` 5, `Immunocentric_Type` 22, `leiden` 17, `Sub_leiden` 210, `Subtype` 37, `topic` 6, `Type` 15) | `placeholder_radius`: no boundary layer. `Class` (5 categories) is selected: `class` precedes `leiden` in the ranked list and names are compared case-insensitively. The other six are listed in the plan. `Sub_leiden` (210 categories) is never auto-selected. Technology from steps 3 to 5 of section 4. |
| xenium `USOaqAveOg9ScruM0001` | `he_image` affine with output axes `c,x,y` from `c,y,x` (a 90° rotation with scale 1.288) | Vectors unaffected. The H&E affine is a similarity, so the image is placed; a sheared affine would be skipped with `W_IMAGE_SKIPPED`. |
| xenium `xUqDtDun88U9IxAx0000` | `spatialdata_io_reader` absent; table `region: cell_boundaries`; `obs.predictions` (10) | Technology from `metadata_general.Assay`, then the `qv` column. `predictions` selected as the annotation. |
| visium_hd `xVK6T0rajFTgOKci0000` (8 µm only), `Hv3BzDaNafAGKUNg0000` (16), `ZGoGzVaNy3ma8ogG0000` (24), `mEDsRs3MXYkSQn3R0001` (56) | no `global`; systems `<sample>`, `_downscaled_hires`, `_downscaled_lowres`; shapes index is a range index `location_id`; `mEDsRs...` has `no_tissue_call` and a second table `author_normalized` (781 rows, floats) on the same region | `<sample>` system chosen. Rung 1 from bin geometry. Mode `coarse_bin`. No spacing check on bins, so no false unit warning at 24 and 56 µm. For `mEDsRs...`: `square_056um` selected (default table, integer counts), `author_normalized` ignored as `normalized`, `in_tissue` not used as a filter. |
| visium_hd `TRGLWSJPH8wOupnD0000` (2, 8 and 16 µm) | own coordinates are hires pixels; CytAssist image affine with a 5° rotation and translation | Rung 1. Mode `bin`: 2 µm bins become molecule records with `record_type: bin`, `bin_um: 2`; 8 and 16 µm sets become bin layers. CytAssist image placed as a similarity. |
| merfish `QrZDtc5la65IHGPm0000` | centroids with radius 5.0; `X` non-integer; `uns/spatialdata_io/integer_counts: False`; second table `table_fluorescence`; the only categorical `obs` column is `region` (one category), in both tables | Mode `cells_only`, `placeholder_radius`, `count_semantics: normalized` from the tier-0 flag (`W_COUNTS_NORMALIZED`). No model fitting. `table_fluorescence` ignored. No annotation candidate exists (a candidate needs at least 2 categories), so the plan stops with `E_NOTHING_TO_ANALYZE`. |
| merscope `TFaYWWC6Z8BYgJcZ0000` | points `cell_id` int64 (2905787300...), table `EntityID` (1577541400...), no `instance_key` on points; 1,048 geometries, all of type MultiPolygon with exactly one part; z is a plane index 0 to 7 | Candidate column `cell_id` found by name. Join 0 of 6,559: reassigned by point-in-polygon (`W_CELL_LINK_REASSIGNED`). The one-part MultiPolygons are written as single rings, so nothing is reduced and `W_MULTIPOLYGON_REDUCED` has count 0 (the code applies only to a geometry with several parts or holes). `z_kind: plane_index`. |
| merscope `X4YPPxSfROSDwaAO0000` | affine with output axes `z,x,y`: x = 9.259429·x + 136.28, y = 9.259329·y + 1130.07; no image element; a polygons element (67,872 rows); ids int64 on points, strings in the table | Composed by name. Rung 3 (`1/s` = 0.108 µm per pixel): own coordinates are µm and stay unchanged. The string-normalized join passes (100% of the sampled rows) and the link is kept. Polygons: `outline`, boundary layer kept. |
| merscope `UQT4FiK6dNTxMarm0000` | affine with output axes `z,x,y`: x = 9.259411·x − 20391.24, y = 9.259551·y − 95881.16; one image (`merscope_region_0_z3`, 5 channels) that is identity in `global`; circles only, with a varying radius; ids int64 on points, strings in the table | Composed by name. Rung 3 (`1/s` = 0.108 µm per pixel): own coordinates are µm and stay unchanged; the image is placed with the exact inverse affine. The string-normalized join passes (100%) and the link is kept. `geometry_kind: circle`, no boundary layer. |
| merscope `AuxVybEgw09YodFq0000`, `03prBLenhzv4mnco0000` | reader absent; no `uns/spatialdata_io`; identity to `global` | Technology from the lamin metadata or `Assay`. Rung 4: micrometres, `inferred`, with `W_UNIT_INFERRED`; the spacing check is a hard condition here. |

Celldega sets are under `/disk1/hmkang/data/celldega/`.

| Set | Verified facts | Outcome |
|---|---|---|
| Atera kidney, Atera breast | `technology: "Xenium"`; `microns_per_pixel: 0.21249222`; CSV 4.7060547; kidney has 24,674 `meta_gene` rows and 24,632 `cbg` files; breast lists H&E only under `aligned_he` | Rung 2 (the two declarations agree within 0.5%). Plan proposes `10x_atera` and waits for confirmation. Missing `cbg` files read as zero columns. H&E placed with the identity. Molecule-to-cell link rebuilt by point-in-polygon, marked approximate. |
| Visium HD mouse brain | no CSV, no `microns_per_pixel`; int32 gene index; cluster id column named `""`; stair-step polygons with edges 7.3, 14.6, 21.9 px | Rung 1 from the fundamental period (7.3 px for 2 µm, about 0.274 µm per pixel), confidence `low`: `needs_user_input` until confirmed. `record_type: jittered_bin`, `bin_um: 2`. Cluster ids read by position. |
| Xenium Prime mouse brain | no CSV, no `microns_per_pixel`; string ids; extra `cell_id` and `__index_level_0__` columns | Rung 5 (0.2125, `assumed`) when the Xenium checks pass, with `W_UNIT_ASSUMED`. |
| Xenium human pancreas | CSV 4.705882; string ids; 541 genes, 506 `cbg` files | Rung 2. Missing files read as zeros. Quality cutoff unknown: `filters.min_qv: null`. |
| E15.5 section | integer ids; CSV; `meta_gene` mean 0.0 with std 27.9 | Ids resolved by row position after the dtype check. Statistics recomputed. |
| E15.5 point cloud | 3D; no transcripts or images; a second landscape in the same folder | `E_MULTIPLE_LANDSCAPES` at the folder; `E_UNSUPPORTED_3D` at the point cloud itself. |

## 8. Exporters

```
cartloader export_spatialdata --manifest cartoscope.json [--bundle DIR] --out X.zarr
cartloader export_celldega    --manifest cartoscope.json [--bundle DIR] --out DIR [--model ID] [--mpp F] [--tile-px N]
```

Sources, in order of preference:

1. The sample bundle (exact micrometres, all columns): found through `--bundle`, or through `provenance.bundle` of the manifest when the descriptor's role files are reachable.
2. CSDF tables (cells, embeddings, model tables, factors).
3. Max-zoom tiles: complete, quantized to the declared quantum (0.037 µm at z18), polygons merged by the declared `dedupe_by`. The export is then marked `quantized`.

The bundle exists where the pipeline ran and is normally not uploaded. An export on that machine uses source 1. An export of a published dataset (one fetched from object storage, with no bundle) uses sources 2 and 3: positions are quantized, molecule columns are those kept in the tiles, and image intensities are the 8-bit display values (section 8.3).

Exporters never read low zooms and never write Mercator values. Each export writes `export_report.json` with the realized losses as `L_*` codes (section 10) and counts. A dataset with `y_direction: "unknown"` is refused (`E_Y_DIRECTION_UNKNOWN`) unless `--y-direction` is given.

### 8.1 To SpatialData (storage format 0.4, Zarr v3)

Element names are unique across all element types in SpatialData, so shapes and their tables get different names. The exporter writes coordinate-system names without a colon (`micron`, never `image:dapi`), keeping to the character set that SpatialData allows for element names; whether SpatialData restricts coordinate-system names at all was not verified.

| CSDF | SpatialData | Notes |
|---|---|---|
| `micron` | Identity to `global` and to `micron` on every vector element | `global` is micrometres. Axis units still read `"unit"` (the format has no unit field); the real unit is in root `attrs["csdf"]`. |
| molecules | `points/transcripts`: `x`, `y` (, `z`) float32, categorical `gene`, `count`, `cell_id` (string, `UNASSIGNED` for null), `qv`; `feature_key="gene"`, `instance_key="cell_id"` | |
| molecule labels | columns `<layer>_K1`, `<layer>_P1`, ... on the same points, probabilities as float32 | underscores replace hyphens where a name is illegal |
| segmentation | `shapes/<seg>_boundaries`; `shapes/<seg>_circles` (centroid plus radius from area) | The shapes index must be unique. It is `cell_id` when each cell has one shape; otherwise (several nuclei per cell) it is the shape row index, with `cell_id` as a column. |
| cell table, matrix, cell models | `tables/<seg>_table`: `X` from the matrix, one categorical `obs` column per cell model with `<column>_colors` in `uns`, embeddings in `obsm`, refit weights in `obsm["<model>_weights"]`; `region` is the boundaries element | SpatialData allows `region` to be a list; the exporter links each table to one element |
| hexagons | `shapes/hex_<w>um` and `tables/hex_<w>um_table` with weights in `obsm["ficture_<model>"]` | |
| square bins | `shapes/square_<n>um` and `tables/square_<n>um_table` | |
| image raster | `images/<id>`: `cyx` pyramid with the pixel-to-µm affine (half-pixel shift applied when `pixel_origin` is `corner`) and channel labels | from the source image if the bundle has it; otherwise from tiles, marked resampled |
| pixel raster | `labels/<layer>_top1` (factor + 1, 0 is background) only when a pixel table exists; otherwise the picture as `images/<layer>_rgb` | a resampled label raster is not exported as labels |
| pixel table | `points/<layer>_pixels` | |
| model matrix, DE, factors | `tables/<model>_model` (factors by features, `region` null); DE and factor names in `uns` | |
| manifest | root `attrs["csdf"]` (manifest without `assets`) | per-element attributes are not saved by the library |

The writer uses `zarr`, `pyarrow` and `anndata` directly. When the `spatialdata` package is installed, a read-back check (`spatialdata.read_zarr`) runs after writing.

### 8.2 To Celldega DegaFiles (per-tile layout)

| CSDF | DegaFiles | Notes |
|---|---|---|
| `micron` to pixels | `micron_to_image_transform.csv` (space-delimited 3x3) and `microns_per_pixel` | default 0.2125 µm per pixel with `technology: "Xenium"`, because the viewer hard-codes that scale bar; negative coordinates are shifted by a translation baked into the matrix and recorded |
| molecules | `transcript_tiles/transcripts_tile_<X>_<Y>.parquet` (`name` = integer feature index, `geometry` = [x, y] pixels rounded to 0.01) | records with count above 1 are repeated |
| features | `meta_gene.parquet`, statistics computed from the matrix | row position is the id |
| cells | `cell_metadata.parquet`; `cell_segmentation/cell_tile_<X>_<Y>.parquet`, tiled by centroid | one exterior ring per cell |
| matrix | `cbg/<feature>.parquet`, `df_sig.parquet` | feature names escaped for file names |
| one cell model | `cell_clusters/cluster.parquet`, `meta_cluster.parquet` with colours from the factors table | chosen with `--model` |
| images | `pyramid_images/<channel>.dzi` cut with `vips dzsave`; a blank pyramid when the dataset has no image | the viewer takes the canvas size from the first image |
| manifest | `landscape_parameters.json` with an extra key `csdf` | |

A dataset without a molecule role is not exported to Celldega in version 1 (`E_EXPORT_NO_MOLECULES`): the viewer's tile grid is derived from the transcripts.

### 8.3 Losses

Each row has a loss code. `bundle.json` (`losses`) and `export_report.json` record a code, with a count, only when that loss actually happened.

| Code | Content | To SpatialData | To Celldega | From SpatialData | From Celldega |
|---|---|---|---|---|---|
| `L_POSITION` | Molecule position | exact from the bundle; one quantum from tiles | rounded to 0.01 pixel | exact | as stored (0.01 pixel in recent sets) |
| `L_MOLECULE_COLUMNS` | z, quality, pass-through columns | kept | lost | kept | absent |
| `L_CELL_LINK` | Molecule-to-cell link | kept | lost | kept when the join passes | absent; point-in-polygon approximation |
| `L_COUNT_EXPANDED` | Count above 1 | kept | repeated rows | kept | not applicable |
| `L_POLYGON_PARTS` | Holes, multi-part polygons | kept | lost (largest ring) | kept in GeoParquet; lost in the CSV carrier | not applicable |
| `L_SEGMENTATIONS` | Nuclei, several segmentations | kept; a nucleus set in which a cell has several nuclei is indexed by shape row, with `cell_id` as a column | suffix scheme; may not render | kept | kept if listed |
| `L_LABEL_RASTERS` | Label rasters (`labels/`) | not applicable | not applicable | ignored; a loss when no polygons exist | not applicable |
| `L_CELL_MODELS` | Several cell models | kept | one | at most one auto-selected; more on request | one |
| `L_ANNOTATION` | Factor names, colours, annotation evidence | kept (`uns`, root attributes) | names and colours | colours when `<column>_colors` exists | colours kept |
| `L_HEXAGONS` | Hexagon layers and weights | kept | lost | not applicable | not applicable |
| `L_MOLECULE_LABELS` | Per-molecule labels | kept | lost | not applicable | not applicable |
| `L_PIXEL_RESULTS` | Pixel-level results | exact with a pixel table; otherwise a picture | lost | not applicable | not applicable |
| `L_MODEL_TABLES` | DE and model tables | kept, loosely structured | lost | absent in the surveyed stores | absent |
| `L_EMBEDDINGS` | Embeddings | kept | lost | kept if present | absent |
| `L_INTENSITY` | Image intensities | only when the source image is in the bundle; otherwise 8-bit display values | 8-bit, lossy | kept (source dtype) until tiling | 8-bit, lossy, contrast-scaled |
| `L_TILING` | Tile pyramids, level of detail, feature bins | lost (can be rebuilt) | lost | not applicable | not applicable |
| `L_UNIT` | Unit | root attributes only | CSV and key (the viewer reads neither) | inferred by section 5 | inferred by section 5 |

## 9. Dependencies and licence

| Component | Position |
|---|---|
| Import | `zarr>=3`, `pyarrow`, `anndata`, `shapely`, in a new optional extra `interop`. `zarr>=3` needs Python 3.11; on Python 3.10 the importer exits with a clear message. |
| `spatialdata` | Not required. Optional, for the read-back check after export. It was not importable in the surveyed environment, and reading does not need it. |
| `celldega` | Not a dependency. Its licence is an academic, non-commercial software licence that covers derivative works; cartloader is Apache-2.0. The DegaFiles reader and writer are written from the format documentation and the example files, not ported from Celldega source. |
| `celldega.pre` as a test oracle | Allowed only in a separate, optional CI environment (it pins `spatialdata<0.8` and Python below 3.13), comparing schemas and ids on one small Xenium input. |
| `vips` | Needed only for Celldega image export. |

Both external formats move. SpatialData has draft RFCs for tiled points (RFC 3) and tiled shapes (RFC 4), both open for feedback, and an RFC for semantic conventions (RFC 5) that has only the status "idea". CSDF's priority-sorted embedding table is close to RFC 3 and its role vocabulary to RFC 5. DegaFiles has no version field and three manifest generations in the local examples; the exporter targets the per-tile layout seen there and needs a viewer smoke test.

## 10. Codes

`E_*` codes stop a plan or an export; `W_*` codes are warnings; `L_*` codes name a loss. The section in brackets is where the event is described.

| Code | Meaning |
|---|---|
| `E_UNIT_UNRESOLVED` | no rung of section 5 applies (5.1) |
| `E_UNIT_CONFLICT` | two declarations differ by more than 0.5% (5.1) |
| `E_UNIT_NEEDS_CONFIRMATION` | the unit was resolved with `confidence: "low"` and must be confirmed with `--um-per-unit` (5.1) |
| `E_UNIT_SPACING` | rung 4 decided and the spacing check failed (5.3) |
| `E_Y_DIRECTION_UNKNOWN` | the y direction is unknown and `--y-direction` was not given: import (5.2) or export (8) |
| `E_MULTIPLE_SAMPLES` | the store holds several samples and `--sample-region` was not given (6.3) |
| `E_MULTIPLE_LANDSCAPES` | more than one Celldega landscape under the input |
| `E_UNSUPPORTED_3D` | 3D point cloud |
| `E_NOTHING_TO_ANALYZE` | normalized counts and no annotation selected (6.3) |
| `E_EXPORT_NO_MOLECULES` | Celldega export of a dataset without molecules (8.2) |
| `W_UNIT_INFERRED`, `W_UNIT_ASSUMED`, `W_UNIT_SUSPECT` | unit decided by rung 4, by rung 5, or failing the spacing check (5.1, 5.3) |
| `W_TECHNOLOGY_UNCONFIRMED` | technology proposed by a heuristic (4) |
| `W_CELL_LINK_REASSIGNED`, `W_CELL_LINK_DROPPED` | molecule-to-cell link rebuilt or removed (6.1) |
| `W_COUNTS_NORMALIZED` | non-integer counts; model fitting skipped (6.3) |
| `W_NO_PIXEL_DECODE` | mode without pixel-level decoding (6.3) |
| `W_IMAGE_SKIPPED`, `W_LABELS_IGNORED`, `W_ELEMENT_UNREACHABLE` | element not imported (6.1) |
| `W_MULTIPOLYGON_REDUCED` | a polygon with several parts or holes was reduced to one ring in a carrier; the count is the number of geometries changed (6.1, 8.3) |
| `W_TABLE_IGNORED` | a table was not selected (6.1) |
| `L_POSITION`, `L_MOLECULE_COLUMNS`, `L_CELL_LINK`, `L_COUNT_EXPANDED`, `L_POLYGON_PARTS`, `L_SEGMENTATIONS`, `L_LABEL_RASTERS`, `L_CELL_MODELS`, `L_ANNOTATION`, `L_HEXAGONS`, `L_MOLECULE_LABELS`, `L_PIXEL_RESULTS`, `L_MODEL_TABLES`, `L_EMBEDDINGS`, `L_INTENSITY`, `L_TILING`, `L_UNIT` | one loss code per row of the table in 8.3 |

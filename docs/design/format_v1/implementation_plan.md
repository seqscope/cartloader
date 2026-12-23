# CSDF 1.0 implementation plan

Status: plan. Paths are relative to `/disk1/hmkang/code/working/cartloader/cartloader/` unless they start with `/`. Line numbers were read from the code on branch `feature_run_together` and will drift. Items marked *(to verify)* were inferred from code or tool help and not run.

## 1. Approach

- The default output does not change until readers are ready. Two flags of `run_together` (passed through to `run_cartload2`) select the output:

| Flag | Values | Default | Effect |
|---|---|---|---|
| `--format` | `legacy`, `csdf1` | `legacy` | `csdf1` writes `cartoscope.json`, the canonical tables and embedded blocks. |
| `--tile-names` | `legacy`, `canonical` | `legacy` | With `csdf1`: `legacy` keeps today's tile attributes, described by role (`described/1`), and also writes `catalog.yaml`, recorded in the manifest as `provenance.legacy_catalog` with `provenance.upgraded: false` (a native dual-write is not an upgrade, so none of the relaxations of spec 3.5 apply); `canonical` writes `canonical/1` tiles and no `catalog.yaml`. |

- This gives three stages for a dataset: legacy; manifest over unchanged tiles (old and new readers both work); canonical tiles (new readers only). `catalog.yaml` is never written next to canonical tiles, so an old reader fails loudly instead of misreading.
- Phases 0 and 1 need no punkst change. Phase 2 does.
- In `csdf1` mode with canonical names, punkst writes molecules, hexagons and boundaries; tippecanoe writes cell points and embedding tiles; pmpoint remains a legacy-only backend. One backend per layer keeps each rename to one implementation.

## 2. Phases

### Phase 0 — hygiene, no format change

| Change | Where |
|---|---|
| Write scratch (`*.georef.tif`, `*.warped.tif`, `*.transform.png`, joined TSVs, `.mk`, `.done`) to `<out>/work/<sample>/`, not the package directory | `scripts/run_cartload2.py`, `scripts/import_image.py`, `scripts/image_png2pmtiles.py`, the image rules in `scripts/run_together.py` |
| Stop copying shared UMAP files into every sample directory; reference the multi-sample root | The copy is made in `scripts/run_cartload2.py` (`--reuse-shared-umap-dir`, defined at line 75, used at about 407-410 and 684-685); `scripts/run_cartload2_multi.py` (about 322) only passes the flag |
| Replace `echo '    dapi: ...' >> catalog.yaml` with a structured catalog update | `scripts/run_together.py` (about line 2456) |
| Build the upload list from parsed catalog entries, not from "last token of a line containing a dot" | `scripts/run_together.py` (about 2775), `scripts/upload_aws.py` |
| Fix file names for cell-analysis ids containing `_` (`run_cartload2.py:338` hyphenates; `utils/ficture2_helper.py:778-816` does not) *(to verify by running)* | both files |
| Remove the duplicate `genes.bin_counts.json` and `genes.pmtiles_index.tsv` | `scripts/run_cartload2.py` |
| Add a parameter stamp per stage (a JSON of the settings that shaped the stage; rewritten only when changed; a prerequisite of the stage target), following FICTURE's `multi.*.params.json` | `scripts/run_together.py`, `utils/minimake.py` |

The stamp matters for everything after: make state is touch-files only, so a changed plan, profile or `--format` would otherwise leave stale outputs in place.

### Phase 1 — manifest, tools, legacy bridge

New package `cartloader/csdf/`:

| Module | Content |
|---|---|
| `spec.py` | vocabularies, id minting and slug rules, class names |
| `manifest.py` | manifest model; fragment merge; `content_id`; checksum cache keyed by path, size and mtime (re-hashing 2 TB on every rerun is not acceptable) |
| `block.py` | build a block for each layer type; derive `columns` from `punkst_vector_schema` or `vector_layers`/`tilestats`; legacy dialect detection and the Annex A maps |
| `pmtiles_meta.py` | read PMTiles header and metadata; rewrite metadata |
| `validate.py`, `describe.py`, `upgrade.py`, `readme.py` | the commands below |
| `schemas/*.json` | JSON Schema 2020-12 for the manifest, the block, `bundle.json` and `import_plan.json`; shipped as package data (today only `r/*.r` and `utils/*.sh` are shipped) |

Commands (new scripts registered in the `cartloader` CLI):

| Command | Does |
|---|---|
| `cartloader validate PATH|URL [--deep] [--json]` | runs the rules of spec section 10; follows `part_of` |
| `cartloader describe PATH|URL [--json]` | one screen: samples, extent, counts, layers with attributes and roles, models with K and names, what is lossy, one worked query per layer; works on legacy datasets through the upgrader |
| `cartloader upgrade DIR [--level 1|2] [--index datasets.parquet] [--organism ... --tissue ... --source-technology ...] [--dry-run]` | legacy catalog to manifest (spec 3.5); sets `provenance.upgraded: true`. `--source-technology` is the same flag as in `run_together` and the importers. |
| `cartloader stamp_pmtiles ARCHIVE --block FILE` | adds or replaces the `csdf` key |
| `cartloader readme DIR` | writes `README.md` from the manifest |

Pipeline changes:

| Change | Where |
|---|---|
| Each stage writes a manifest fragment (assets, models, layers it produced) in one normalized shape, replacing the differently shaped `*_assets.json` files | `scripts/run_cartload2.py`, `scripts/run_cartload2_multi.py`, `scripts/import_image.py`, `scripts/import_xenium_cell.py`, `scripts/import_visiumhd_cell.py`, `scripts/import_visiumhd_square.py`, `scripts/anno_cartload_folder.py` |
| One function builds a model entry for every family, replacing `utils/ficture2_helper.py:670-829` and `make_factor_dict` (`scripts/import_xenium_cell.py:251`); explicit `fit_scope`, table `role`/`source`/`scope` | `utils/ficture2_helper.py`, `scripts/import_xenium_cell.py` |
| A final target `manifest.<sample>.done` merges fragments after `anno` and before `upload`, hashes assets, writes `cartoscope.json` and `README.md` | `scripts/run_together.py`; new `scripts/write_manifest.py` (replaces `scripts/write_catalog_for_assets.py` in `csdf1` mode) |
| Canonical tables: `features.tsv.gz`, `<model>.factors.tsv` (merging `-rgb`, `-info`, `-alias`, `-alias-ai`), `<model>.annotation.json`, model/DE/pseudobulk tables with canonical headers, `<seg>.cells.parquet`, `<embedding>.embedding.parquet`, `provenance/run.json` | `scripts/write_manifest.py`, `scripts/anno_cartload_folder.py`, `scripts/render_umap.py`; one shared DE writer replacing the block copied across the three `import_*` scripts |
| Dataset metadata (`--organism`, `--tissue`, new `--disease`, `--condition`, `--title`, `--license`) flows into the manifest (`--condition` into `samples[].condition`, the only place a condition is recorded) | `scripts/run_together.py` |
| Block stamping in the same make recipe that writes each archive (a later stamp would change mtimes and retrigger rules) | `scripts/run_cartload2.py` after each archive write: 243-280, 600-627, 792-818 (rasters), 144-199 and 345-453 (UMAP), 455-557 (cells, boundaries), 699-750 (hexagons), 874-1075 (molecules) |
| Upload from the manifest asset list; assets first, manifest last; a sample upload also uploads the root manifest and shared assets it references | `scripts/upload_aws.py`, upload rules in `scripts/run_together.py` (2774-2803) |
| `bundle.json` written for native platforms, pointing at the existing `tsv/<sample>` and role files | `scripts/run_together.py` |

How a block gets into an archive:

| Writer | Method |
|---|---|
| tippecanoe, geotiff2pmtiles, any existing archive | `pmtiles edit ARCHIVE --metadata FILE` (go-pmtiles; the binary under `submodules/bin/` has this subcommand). Expected, not run: it rewrites the archive to a temporary file, one sequential copy and twice the disk for a moment, with tiles byte-identical *(to verify on a real archive, benchmark B7)*. |
| punkst | Phase 1: the same. Phase 2: a new `--extra-metadata-json` flag so the block is written once, with the tiles. |

The rewrite adds the `csdf` key, replaces path-valued `name` and `description`, and removes `generator_options`. It keeps every `punkst_*`, `polygon_source`, `polygon_pyramid_hint`, `coordinate_mode` and `zoom` key: punkst reads them (`pmtiles_pyramid.cpp:2009-2013`, `pmtiles_points.cpp:66`).

### Phase 2 — canonical tiles (`--tile-names canonical`)

What needs which kind of change:

| Canonical rule | cartloader (Python) | punkst (C++) |
|---|---|---|
| Molecule count attribute `count` | — | `ct` is hard-coded (`tileoperator_mlt.cpp:618, 1204`); add a flag or rename. `mvt_utils.cpp:750` infers types from the names `ct`, `topK`, `hex_q`, `hex_r`, `gene`, `feature` and must learn `count`. |
| Feature attribute `gene` | pass `--feature-field-name gene` (flag exists) | — |
| Probability always written with its index | pass a non-positive `--encode-prob-eps` (flag exists; disables the rank-1 omission) | — |
| Rank above 1 dropped below the stored quantum | pass `--encode-prob-min` (flag exists) | — |
| Probabilities as `uint8` | declare in the block | new option: integer-quantized probability columns (today `FLOAT` in `build_point_schema`) |
| Pass-through floats as scaled integers; `z_location` named `z` | quantize and rename before tiling (`utils/ficture2_helper_patch.py:57-89` already types these columns) | — |
| `cell_id`: no `UNASSIGNED` sentinel | blank the sentinel before tiling | absent value must be omitted, not written as empty string *(to verify)* |
| Layer name `molecules` | pass the new option | required: `tile-op` and `build-pyramid` have no layer-name option on the point path; the name is derived from the output prefix (`tileoperator_mlt.cpp`: `basename(outPrefix + "_all")` at 2819, `point_bin_layer_name` at 1862, used at 2246 and 2308). Add a `--layer-name` option. |
| Molecule-bin archives with `gene`, `count` only | drop other columns from the bin input; stop the dummy factor run (`scripts/run_cartload2.py`, about 895) | a point-writing path that needs no factor source. Until then bins declare the empty `K1`/`P1` as `reserved`, which spec 7.2 allows under `canonical/1` with a warning. |
| Same max zoom and extent for molecules and bins | pass the same `--point-max-zoom` to both | — |
| Per-zoom counts in `lod.per_zoom` | copy into the block | write the counts that `build-pyramid` only logs today (`pmtiles_pyramid.cpp:3144`) into metadata. Until then `per_zoom` is omitted. |
| `lod.method: random-priority`, `nested` | declare | exists. Point path: `build_seed_row_priorities` (`pmtiles_pyramid.cpp:1011`, a seeded `mt19937_64`) and a priority merge of child prefixes (about 1504-1578). `make_random_priority` (1671, used at about 2134-2143) is the polygon path. |
| Hexagon layer name `hexagons` | pass `--layer-name` (flag exists on `poly2pmtiles`) | — |
| Hexagon `grid` | compute from `polygon_source.parameters` and the formula in `hexgrid.h` (pointy: `x = √3·s·(q + r/2)`, `y = 1.5·s·r`, origin 0,0) | — |
| Hexagon id `hex-axial-52` | declare `opaque` until available (valid under `canonical/1`, spec 6.2) | change the id from `(uint32(q) << 32) | uint32(r)` (`factor_polygon_pmtiles.cpp:329-331`) |
| Boundaries: layer `boundaries`, integer `topK`/`maxK`, no `"NA"` | type the columns in `scripts/run_boundaries2pmtiles.py` (146-164) and its punkst call (`scripts/run_cartload2.py:484-557`) | integer attributes in `poly2pmtiles-generic` if types come from the tool *(to verify)* |
| Nucleus boundaries identified by shape row | write a row-index id | accept an id column |
| Cell points: layer `cells`, integer `topK`, no `"NA"` | `scripts/run_cells2pmtiles.py`: tippecanoe `-T topK:int -T maxK:int`, `-l cells`, empty instead of `NA` | — |
| Square bins: layer `bins`, closed rings, `array_row`/`array_col`, `grid_to_um`, registered as bins | `scripts/import_visiumhd_square.py` (303-335) | — |
| Embedding tiles: declared affine, unit key, integer `topK`, max zoom 10 | `scripts/render_umap.py`, UMAP tiling in `scripts/run_cartload2.py` (144-199, 345-453): scale to wire metres, pass `-s EPSG:3857`, `-z10` | — |
| MLT archives say `format: "mlt"` | fix in the stamp | fix at the source |
| Raster blocks (channels, scaling, pixel sizes) | collect the settings that today exist only in `dapi.mk` into the fragment (`scripts/import_image.py`, `scripts/image_png2pmtiles.py`) | — |

punkst is an external repository (`Yichen-Si/punkst`, a submodule; a fork `punkst.hmk` exists). Every C++ item needs an upstream pull request or the fork. punkst also has its own packager, `deploy-cartoscope` (`script/deploy_cartoscope.cpp`), which writes `catalog.yaml` and `ficture_assets.json`; it is a second catalog producer that must either gain a CSDF mode or be documented as legacy-only (owner decision 12 in `README.md`).

### Phase 3 — importers

New: `scripts/import_probe.py`, `scripts/import_materialize.py`, `csdf/importers/spatialdata.py`, `csdf/importers/celldega.py`, `csdf/bundle.py`, and profiles `/disk1/hmkang/code/working/cartloader/assets/run_together_profiles/spatialdata.json` and `celldega.json`. The profile directory is at the repository root, outside the package and not in `package-data`, like the existing profiles.

`scripts/run_together.py`:

| Seam | Change |
|---|---|
| `--platform` | accepts `spatialdata`, `lamin` (alias that also reads `metadata/metadata_by_uid/<uid>.json` under `--lamin-root`), `celldega` |
| new flags | `--source-technology`, `--um-per-unit`, `--y-direction`, `--target-cs`, `--table`, `--annotation`, `--image-channels`, `--sample-region`, `--lamin-root`, `--import-plan`, `--reprobe`, `--keep-canonical` |
| `REFORMAT_METHODS` (line 30), `REFORMAT_PRODUCES_FROM_INPUT` (39) and the reformat checks (521, 702, 820, 855, 1030, 1719, 2885) | a third ingest family `BUNDLE_METHODS = ("import_bundle",)` whose roles come from the plan, not from static `ingest.produces` |
| `resolve_sample` (starts at 1578; its `in_dir` check is at 1598), `ingest_source_problem` (1699-1717) | accept a `.zarr` directory, a `.zarr.zip` file, a Celldega root; do not require a transcript role when the plan's mode is not `molecule` |
| ingest dispatch (2839-2935) | target `bundle.<sample>.done` with `import_plan.json` and the stage stamp as prerequisites; point-in-polygon assignment (`spatula tsv-add-cell-id`, today only in the `sge_convert` branch at 2920) available here |
| `plan_images`, `resolve_image_ops` (2406-2463) | new image kind `bundle`: files that will exist after materialization (a TIFF plus bounds or affine written by materialize). Rotated images go through the similarity route of `scripts/image_xenium_hne2pmtiles.py`; `scripts/image_ome2png.py:161-173` rejects off-diagonal terms and stays for axis-aligned images. |
| annotation labels at plan time (3525-3529, 3631-3728) | a "labels from plan" mode: the label list and numbering come from `import_plan.json` |
| `plan_cell_analyses` (3939) | stop requiring both `boundaries` and `xy`; one analysis per segmentation and selected annotation |
| stage graph (1676) | stages skipped by mode; `ficture.done` and `assets.sge.{bins,counts}` become conditional |

Modes are delivered in this order: `molecule` and `bin`; then `cells_only`, reusing the MEX mode of `scripts/run_ficture2_multi_cells.py` (258-273, 433) and `import_xenium_cell --mex-dir`, after making `pixel_bin_prefix` and `pixel_png_path` optional in `utils/ficture2_helper.py` (about 790); then `coarse_bin`.

### Phase 4 — exporters and optional tables

- `scripts/export_spatialdata.py`, `scripts/export_celldega.py` (interop.md section 8).
- `cell-matrix/1`: the cell-by-feature table and its index file. The native pipeline has no published matrix today; the likely source is `fic/samples/<sample>/*.sptsv` *(to verify)* or the MEX role. Sorting by feature needs an out-of-core sort for large inputs (one surveyed table has 1.28 billion non-zeros).
- `pixel-table/1` from the punkst pixel `.bin`/`.index` files.
- Port native platforms to write full bundles one at a time (`reformat_atera` first).

### Phase 5 — changes gated by benchmarks

Each needs a measurement from section 4 and, where it changes what CartoScope reads, the app team's agreement: a tile-feature budget for low zooms (a cap on tile features per tile in place of the byte cap); dropping the complete low zooms of molecule-bin archives; a lower vector max zoom; top-1 as the default for molecule labels; MLT as the default; integer feature and cell codes (`compact`); factor-index label rasters (`raster-index`, two punkst changes: `draw-pixel-factors` output and `image2pmtiles` resampling, which is nearest plus 2x2 average today, `image_pmtiles.cpp:585-637`); a feature-sorted parquet in place of molecule-bin archives; single-band intensity rasters.

## 3. Tests

| Test | Content |
|---|---|
| Schema fixtures | every example under `docs/design/format_v1/examples/` validates; one deliberately broken file per rule id |
| Wire vectors | the five vectors of spec 5.4 against each writer (punkst, tippecanoe, the Python readers) |
| Writer conformance | the two writer requirements that a validator cannot check from the output. (1) Image matrix (spec 5.2): for a fixture image with a declared pixel size, the manifest matrix equals the declared forward value (0.2125), not the inverse of a rounded pixels-per-micrometre value. (2) Probability rounding (spec 6.3): for a fixture of known probabilities, including 0, 1, 0.5/255 and 254.5/255, each stored byte equals `floor(255·p + 0.5)`. |
| Upgrade | L1 and L2 on the kidney Xenium run, the 35-sample SEA-AD run and the Visium HD run under `/disk1/hmkang/st/cart/cartostore`; `validate --deep` passes; L2 tiles byte-identical |
| Migration acceptance | the existing cartoagent and cartoagent-lite readers and the bookmark `verify` path give identical results on the legacy dataset and on the same dataset after L1 upgrade and after `--format csdf1 --tile-names legacy` |
| Reader equivalence | the shared role-based reader returns the same molecule table, hexagon table and cell labels from a legacy run and a canonical run of one input, up to the declared quantization |
| Canonical conformance | a small synthetic dataset through each backend used in canonical mode passes `validate --deep` |
| Importer corpus | every store and set named in interop.md section 7, each with its expected plan (mode, rung, provenance, confidence, selected table and annotation, warnings, decision) as a fixture; plans are metadata-sized and can be checked in |
| Round trip | bundle → package → SpatialData → probe: molecule count, cell count and coordinates agree; with `spatialdata` installed, `read_zarr` succeeds |
| Celldega export | schema and id comparison against the local example sets; viewer smoke test in a separate environment |

## 4. Measurements and benchmarks

Measured so far. The per-molecule figures are from the kidney Xenium archive of the `20261208-cellfit` run (five label layers). The MLT and MVT sizes are from separate 2026_11 runs of the same kidney data with one model (`t12f48`). Directory scans cover three datasets as stated. Nothing was measured on tiles of another platform.

| Fact | Value | Source |
|---|---|---|
| Unreferenced scratch in the package directory | 2.8 of 3.9 GB (kidney); 79.6 of 99.2 GB (one SEA-AD sample); 102 of 219 GB (Visium HD) | directory scan. Local disk only: upload already skips these files. |
| Shared UMAP tiles copied per sample | 4.6 GB per sample (measured); about 160 GB over 35 samples (extrapolated) | directory scan |
| UMAP tiles | 142,703 tiles, 10.6 MB, for 25,726 points; table 0.7 MB | archive header |
| Molecule archive, z18 | 44.6 bytes per molecule; z18 is 142.7 MB and z10 to z17 are 110.4 MB (44%) of 253 MB | decoding and re-encoding 24 max-zoom tiles (160,278 molecules, 4.9% of the sample), gzip 6 |
| `uint8` probabilities, top-3 kept, probability always written (the canonical rule) | 22.8 bytes per molecule (−49%); 22.2 (−50%) if punkst's rank-1 omission were kept | same re-encoding |
| Top-1, `uint8` | 17.9 (−60%); 17.5 with the rank-1 omission | same |
| Cost of always writing the probability | 2.3% for top-1 (17.5 to 17.9); 2.7% for top-3 (22.2 to 22.8) | same |
| Float pass-through columns | 5.8 bytes per molecule after quantizing probabilities; 16.1 with floats as 0.1-unit integers, 12.1 with them dropped (both top-1) | same |
| Canonical default as one variant (top-3, `uint8` always written, pass-through in 0.1 steps) | not measured. The nearest variant measured has the rank-1 omission: 20.4 | same; benchmark B1 |
| Integer codes for `gene` or `cell_id` | 44.5 against 44.6: no gain in MVT, where strings are stored once per tile. After quantizing probabilities the gain is 2% (21.8 against 22.2); on a bin archive 4% (13.2 against 13.7) | same |
| `gene` + `count` only | 5.4 bytes per molecule on `genes_all` tiles; 4.0 on `genes_bin1` (4 tiles), against 13.7 there today | same |
| Molecule-bin archives | 421 MB beside 253 MB (kidney); 97 GB beside 8.6 GB (Visium HD) | file sizes |
| Low zooms of a molecule-bin archive | in `genes_bin1` (11.76 MB), z18 is 1.59 MB and z10 to z17 are 86% of the bytes. The archive is complete (118,480 records) from z14, so z14 to z17 are four more full copies (1.45 to 1.57 MB each); only z10 to z13 are thinned. Pyramid ratio about 7.4, against 1.77 for `genes_all` | one archive |
| MLT against MVT, float probabilities | 167 against 214 MB (−22%, punkst); 182 against 244 MB (pmpoint) | file sizes of the 2026_11 `t12f48` runs |

Benchmarks that decide open questions (kidney Xenium, one Atera or Visium HD set, one multi-sample run):

| Id | Measure | Decides |
|---|---|---|
| B1 | Whole-archive size and worst tile for: current; canonical (`uint8` always written, top-3, scaled pass-through); top-1; each with a tile-feature cap replacing the byte cap at low zooms | default `top_k`; whether to adopt a tile-feature budget (in `genes_all`, 44% of the bytes sit in byte-capped low zooms, so attribute slimming alone will be refilled there) |
| B2 | MLT against MVT after quantization: size, browser decode time per tile (MapLibre GL JS 5.12 or later), with max zoom 18, 17 and 16 (z16 with extent 4096 has a quantum of 0.149 µm, above the 0.1 µm limit of spec 5.5, so it is tested with extent 8192) | MLT as default; lower vector max zoom |
| B3 | Slim molecule-bin archives (`gene`, `count`): size, with and without the complete low zooms; time to first paint for one feature over the whole tissue, against a feature-sorted parquet. Expected size, not measured: roughly 100 to 130 MB for the kidney with today's pyramid. Arithmetic: on `genes_bin1`, `gene` + `count` is 4.0 bytes per molecule against 13.7 today, 29% of 421 MB, about 120 MB; or 5.4 bytes × 3.27 M molecules = 17.6 MB at z18, times the bin pyramid ratio of about 7.4, about 130 MB. Writing only one complete zoom would bring it near 30 MB (17.6 MB × 1.77, the `genes_all` ratio). | keep, slim or replace molecule-bin archives; whether to drop their complete low zooms; whether to skip them for `record_type: bin` |
| B4 | Embedding as parquet with shallow tiles (max zoom 10): size and render time in CartoScope | whether embedding tiles are needed |
| B5 | `cell-matrix/1`: file size, footer size, bytes fetched and latency for one feature at 377 and at about 18,000 features, for two row-group sizes; against Celldega `cbg` (28 MB to 8.9 GB in the local 2D sets) | matrix layout parameters; whether the index file is needed |
| B6 | DAPI as single-band lossless WebP against RGBA PNG (154 MB): size and visual check; 256 against 512 pixel tiles at equal ground resolution | raster codec and tile size; intensity rasters |
| B7 | `pmtiles edit` on a multi-GB archive: time, peak disk, byte-identity of tiles; and whether an in-place metadata patch is safe for PMTiles readers | cost of L2 upgrade and of re-stamping; the default upgrade level (README decision 24) |
| B8 | SHA-256 over one multi-sample run with the size-and-mtime cache cold and warm | whether checksums can stay mandatory for native writers |

Expected, not measured: every size figure for the canonical output other than the z18 bytes per molecule above; the size of slim molecule-bin archives; the geometry share of a cells and boundaries pair, and so the saving from one cells archive per segmentation; the cost and byte-identity of `pmtiles edit`; parquet sizes; import and export run times.

## 5. Migration of readers

| Consumer | Change |
|---|---|
| CartoScope app | Read `cartoscope.json` when present, else the legacy catalog. Find attributes by role from the block. Resolve stored bookmarks through `legacy_keys`. Honour `defaults.view.flip_y`. Before names are frozen, the app team supplies the list of keys and attributes the app requires, captured as a contract test; the app source was not available for this design. |
| cartoagent, cartoagent-lite | One shared reader module that returns role-addressed tables for CSDF and for each legacy dialect. It removes the failures seen today on punkst output: missing `count` (`cartoagent_lite/region_counts.py:32`), missing `lon`/`lat` (`pmtiles_read.py:762`), tile type 6 refused (`pmtiles_read.py:66`), int64 overflow on hexagon ids (`pmtiles_read.py:782`), and a rank-1 probability read as 0 when punkst omitted it (`pmtiles_read.py:1269`, *to verify*). Affected: `pmtiles_read.py`, `region_counts.py`, `datasets.py`, `bookmark_file.py`, `cartostore.py`; `cartoagent/dataset.py`, `cartoagent/molecules.py`. |
| CartoStore index (`metadb/datasets.parquet`, `collections.parquet`) | Add `manifest` (address of `cartoscope.json`) and `csdf_version` columns beside `yaml` and `multisample`; generate biology, platform, extent and counts from manifests. |
| Bookmarks | Stored `catalogId`, `factorId`, mode ids, `basemapKey` and asset URLs keep resolving because PMTiles file names are unchanged, every model and basemap carries `legacy_keys` (models including `proj_id` and `raw_pixel_col`), and every layer carries `legacy_keys.pmtiles_key` (`hex`, `hex_coarse`, `hex_fine`, `raster`, `cells`, `boundaries`), which maps the app's mode ids to layers. |
| Published legacy datasets | L1 upgrade in place (adds one file). L2 and canonical re-runs are per-dataset choices; they change bytes and need a re-upload. |

Order: Phase 1 ships; CartoScope and the agents move to the manifest and to roles while tiles are unchanged; then `--tile-names canonical` is turned on per dataset; `--format csdf1` becomes the default; `legacy` stays as a writer for at least two releases (README decision 25).

## 6. Packaging and dependencies

- `jsonschema` becomes a dependency of the base package (validation).
- New extra `interop`: `zarr>=3`, `pyarrow`, `anndata`, `shapely` (Python 3.11 or later; the base package stays at 3.10).
- `pyarrow` is also needed by `csdf1` mode for the parquet tables; it moves to the base dependencies when `csdf1` becomes the default.
- The go-pmtiles binary is not installed by `pip` and `submodules/bin/` is untracked; `install-pmtiles.sh` must be part of the documented setup, and `stamp_pmtiles` must report its absence clearly.
- Optional extra `spatialdata` for the export read-back test. No `celldega` dependency.

## 7. Risks

| Risk | Mitigation |
|---|---|
| The CartoScope app's real requirements are unknown | contract test from the app team before freezing names; Phase 1 changes no tiles |
| punkst changes depend on an external upstream | Phase 1 independent of punkst; every C++ item has a declared fallback that the spec allows under `canonical/1`: `reserved` columns in molecule-bin archives (7.2), `id.kind: "opaque"` (6.2), omitted `per_zoom` (6.5), `float32` probabilities (6.4). Two items have no fallback and gate canonical output: the `count` attribute name and the `molecules` layer name. |
| Two output modes double the test matrix | fixed backend per layer in canonical mode; pmpoint legacy-only |
| Metadata rewrite and hashing cost at multi-terabyte scale | B7 and B8; hash cache; L2 optional |
| Unit inference silently rescales a sample | stop on unresolved or low-confidence units; plan summary prints the rung and evidence |
| The lamin corpus is one curated re-conversion | fixtures for Zarr v2 and older element versions before claiming general SpatialData support |
| DegaFiles is unversioned and its viewer hard-codes technologies and scales | direct writer for the layout seen locally; viewer smoke test; exporter marked experimental |
| `cells_only` and `coarse_bin` touch code that assumes molecules everywhere | delivered after `molecule` and `bin`; conditional stages |
| A legacy tool rewrites `catalog.yaml` after the manifest was written | `provenance.legacy_catalog` digest and validator warning (CSDF-M009); in `csdf1` mode only the manifest writer writes the catalog |
| Hexagon centre formula differs between punkst versions | validator rule CSDF-T010 on every dataset |

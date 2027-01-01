# CartoScope Dataset Format (CSDF) 1.0 — proposal overview

Status: proposal for the owner's decision. Nothing is implemented. Files in this directory:

| File | Content |
|---|---|
| `spec.md` | the draft standard (normative) |
| `interop.md` | intermediate representation, SpatialData and Celldega importers and exporters |
| `implementation_plan.md` | phased plan against the cartloader code, tests, benchmarks, migration |
| `examples/` | worked manifests and PMTiles metadata blocks (valid JSON, consistent with `spec.md`) |

## 1. Conclusions

1. **One JSON manifest, `cartoscope.json`, replaces `catalog.yaml` and `multi-catalog.yaml`.** It states what today has to be guessed from ids, file names and list positions: units, axis direction, platform, biology, counts, every file with size and checksum, and for every model its family, K, fit scope and tables.
2. **Every PMTiles archive carries a `csdf` metadata block** that declares its coordinate system, each tile attribute with a *role*, type and null rule, and how complete each zoom level is. Readers find attributes by role, not by name.
3. **Existing datasets are upgraded without re-tiling.** Because meaning is declared by role, a legacy archive becomes conformant by description. At level 1 the upgrader writes only a manifest and touches no archive. At level 2 it also rewrites each archive's metadata; the tiles are expected to stay byte-identical, which has not been run yet (benchmark B7).
4. **Tile attributes change in few places, and only behind a flag**: `ct` becomes `count`; labels are always integers with "absent means null"; probabilities are stored as one byte and always written; molecule-bin archives carry only `gene` and `count`; layer names are fixed. Gene names and cell ids stay strings: replacing them with integers saved nothing on today's tiles and 2 to 4% after the other changes, in a measurement on real tiles.
5. **A legacy catalog is never written next to changed tiles.** Old readers hard-code attribute names and would misread them silently. The rollout therefore has three stages per dataset: legacy; new manifest over unchanged tiles (old and new readers both work); canonical tiles (new readers only).
6. **Importers for SpatialData and Celldega follow probe, plan, materialize.** The plan is an editable JSON file recording every decision. The importer stops when it cannot establish the micrometre scale. The rules were walked against 17 real SpatialData stores and 7 Celldega sets; the outcome for each is tabulated in `interop.md`.
7. **Exporters read exact data where it exists.** Every run writes a small descriptor of its micrometre-space inputs (the sample bundle), so a plain Xenium run is exportable too. The bundle stays where the pipeline ran; a published dataset is exported from its tables and max-zoom tiles, with positions quantized to 0.037 µm. Loss tables are explicit; the FICTURE pixel layer transfers to SpatialData only in part and to Celldega not at all.
8. **The first two phases need no change to punkst** and no change to what CartoScope reads. The canonical tile schema (phase 2) needs a handful of C++ changes in punkst, which is an external repository.

## 2. What changes and why

| Today | In CSDF | Why |
|---|---|---|
| `catalog.yaml` (list of "factors"), `multi-catalog.yaml` (map), keys whose meaning depends on context (`de`, `info`, `post`) | one manifest schema for both; models with explicit `family`, `k`, `fit_scope`; tables with `role`, `source`, `scope` | every reader has two code paths and guesses K, hexagon width and family from ids |
| no version, units, platform, organism, extent, checksums | `csdf_version`, `source`, `biology`, `extent_um`, `counts`, `bytes` and `checksum` per file | the catalog depends on a separate index; caches use a 24-hour guess |
| nothing says 1 unit = 1 µm, or which way y points | one `micron` system, declared mapping to EPSG:3857, declared `y_direction`, exact formulas with test vectors | three tools use three slightly different constants; exporters need the direction |
| three metadata dialects (tippecanoe, pmpoint, punkst); server paths published in tippecanoe metadata | one `csdf` block in every archive; paths removed | tile contents differ by backend under the same file name |
| `ct` or `count`; `topK` as int, string or `"NA"`; "probability absent means 1" in one place and "absent means below threshold" in another | canonical names and types; absent always means null; probability always written | two reader failures exist today on punkst output |
| 0.5% of molecules at low zoom, with nothing saying so | `lod` block: method, first complete zoom, per-zoom counts | readers must know when data are thinned |
| UMAP tiled as raw degrees to zoom 18, without ids | parquet table with ids as the canonical form; optional shallow tiles with a declared mapping | 142,703 tiles for 25,726 points (measured) |
| `-rgb.tsv`, `-info.tsv`, `-alias.tsv`, `-alias-ai.tsv` with three names for the factor column (`Name`, `Factor`, `index`; a fourth, `factor`, in `-bulk-de.tsv`) and two colour scales | one `factors.tsv` per model, with name source and approval status | readers guess the column and the colour scale |
| scratch files in the package directory; shared files copied into every sample | only referenced files; shared assets stored once and referenced | 72% of the kidney package directory and 80% of a SEA-AD sample directory are scratch (measured; local disk only) |
| `--platform` means file layout and technology at once; static profiles | `source.technology` separate from `source.container`; importers plan from the store | SpatialData and Celldega hold many technologies |

## 3. Layout of a dataset

```
<dataset>/
  cartoscope.json                    manifest: the only entry point
  README.md                          generated from the manifest
  genes_all.pmtiles                  molecules (all features, labels of every model)
  genes_bin1.pmtiles ... binN        molecules by feature bin (gene, count only)
  sge-mono-dark.pmtiles  sge-mono-light.pmtiles    molecule density rasters
  dapi.pmtiles  hne.pmtiles ...      image rasters
  t12-f24.pmtiles                    hexagons of model t12-f24
  t12-f24-pixel-pixel-raster.pmtiles pixel raster of its decode
  <model>-cells.pmtiles  <model>-boundaries.pmtiles    cell points and outlines
  <model>-umap.pmtiles               embedding tiles (optional)
  tables/
    features.tsv.gz                  name, id, type, count, bin
    <model>.factors.tsv              factor, name, colour, weight, name source and status
    <model>.model.tsv.gz  <model>.de.tsv.gz  <model>.annotation.json
    <layer>.de.tsv.gz  <layer>.pseudobulk.tsv.gz  <layer>.factor-stats.tsv
    <segmentation>.cells.parquet     cell id, x, y, labels per model
    <segmentation>.matrix.parquet    cell-by-feature counts (optional), with <segmentation>.matrix.index.tsv
    <embedding>.embedding.parquet    unit id, dim1, dim2, label
    <layer>.pixels.parquet           pixel table of a decode (optional)
  provenance/run.json                resolved run configuration, local paths removed

<multi-sample root>/
  cartoscope.json                    kind "multi": samples, joint models, shared assets
  tables/...                         shared tables and embeddings, stored once
  <sample dir>/cartoscope.json       kind "sample", part_of the root; references ../tables/...
```

PMTiles file names are today's names, so existing links and bookmarks keep resolving. Readers use the manifest `href`, never a naming pattern.

## 4. Layer types

| Layer type | Geometry | Canonical layer name | Key attributes (role) | Notes |
|---|---|---|---|---|
| `molecule` | point | `molecules` | `gene` (feature name), `count`, `cell_id`, `<layer>_K<r>` and `<layer>_P<r>` (ranked labels), `z`, pass-through | complete at max zoom; `record_type` says molecule, bin or jittered bin |
| `molecule-bin` | point | `molecules` | `gene`, `count` | one asset with N parts; feature-to-bin map in the features table |
| `hexagon` | polygon | `hexagons` | `hex_q`, `hex_r`, `topK`, `topP`, sparse weights `"0"`..`"K-1"` | declared grid, so centres are computable; identified by (q, r) |
| `cell-point` | point | `cells` | `cell_id`, `topK`, `maxK`, `maxP`, sparse weights | `topK` is the assigned cluster; `maxK` the refit argmax |
| `cell-boundary` | polygon | `boundaries` | `cell_id`, `topK`, `maxK`, `maxP` | stored whole per tile; `entity` cell or nucleus |
| `bin` | polygon | `bins` | `barcode`, `topK`, `array_row`, `array_col` | pitch of 8 µm and above; grid affine declared |
| `raster-image` | raster | — | channels, colour, intensity scaling, native and stored pixel size | stains, H&E, molecule density |
| `raster-label` | raster | — | palette reference to the factors table | lossless; declared as a picture of labels, not exact labels |
| `embedding-tiles` | point | `embedding` | `topK`, unit key | optional; own coordinate system with a declared mapping |

Each layer type has a conformance class of the same name (`molecule/1`, ..., `embedding-tiles/1`). Tables have classes named after the table: `tables/1`, `cell-table/1`, `cell-matrix/1`, `embedding-table/1`, `pixel-table/1`.

## 5. Efficiency: what is measured and what is expected

Measured (kidney Xenium archive of the `20261208` run unless stated; the MLT and MVT sizes come from separate 2026_11 runs of the same data with one model; sources in `implementation_plan.md` section 4):

| Finding | Value |
|---|---|
| Scratch in package directories | 2.8 of 3.9 GB (kidney), 79.6 of 99.2 GB (one SEA-AD sample), 102 of 219 GB (Visium HD); never uploaded, so the gain is local disk |
| Shared UMAP tiles copied per sample | 4.6 GB per sample |
| Molecule tiles at z18 | 44.6 bytes per molecule today; 22.8 with one-byte probabilities always written (−49%; 22.2 if punkst's rank-1 omission were kept); 17.9 with top-1 labels as well (−60%) |
| Always writing the probability | costs 2.3% with top-1 labels (17.5 to 17.9) and 2.7% with top-3 (22.2 to 22.8) |
| Float pass-through columns | 5.8 bytes per molecule once probabilities are quantized |
| Integer codes for gene or cell id | no gain on today's tiles (44.5 against 44.6); 2% after quantization (21.8 against 22.2); 4% on a molecule-bin archive (13.2 against 13.7) |
| Low zooms | 44% of the molecule archive and 86% of a molecule-bin archive are zoom levels below the maximum. In the molecule archive they are thinned and capped by tile bytes. In the bin archive only z10 to z13 are thinned: it is complete from z14, so z14 to z17 each hold one more full copy |
| Molecule-bin archives | 421 MB beside a 253 MB molecule archive; 97 GB beside 8.6 GB on Visium HD |
| MLT against MVT | −22% with float probabilities; not measured after quantization |

Not measured as one variant: the canonical default of decisions 6 and 7 together (top-3, one-byte probabilities always written, pass-through columns in 0.1 steps). The nearest measured variant, which keeps the rank-1 omission, is 20.4 bytes per molecule.

Expected, to be benchmarked: every whole-archive size of the canonical output; slim molecule-bin archives (roughly 100 to 130 MB for the kidney with today's pyramid, because every zoom from about z14 holds a full copy; near 30 MB if the complete low zooms are dropped; benchmark B3 shows the arithmetic); embedding tables under 1 MB; all raster codec gains; all parquet layouts; the cost of the metadata rewrite; importer and exporter run times. Because the low zooms of the molecule archive are capped by bytes, slimmer attributes will partly be refilled with more molecules there; the whole-archive saving is below the z18 saving until a tile-feature budget is adopted (benchmark B1).

### How the goals of the brief are met

| Goal | Feature of the format | Evidence or benchmark |
|---|---|---|
| Generalizable | `source.technology` apart from `source.container`; `record_type` for molecules, bins and jittered bins; open vocabularies; four importer modes | rules walked against 17 SpatialData stores and 7 Celldega sets (`interop.md` section 7); no importer run yet |
| Interoperable | one micrometre system with a declared wire mapping and y direction; sample bundle; importers and exporters with loss codes | loss table in `interop.md` 8.3; round-trip test in the plan (section 3); not run |
| Storage-efficient | one-byte probabilities; slim molecule-bin archives; embedding tables with shallow tiles; shared assets stored once; no scratch in the dataset | measured: z18 bytes per molecule, scratch shares, copied UMAP tiles. Expected: whole-archive sizes (B1 to B4, B6) |
| Compute-efficient | no re-tiling for the upgrade; `tile` in the manifest so a viewer registers sources without opening archives; `complete_from_zoom` so readers know which zoom to read; matrix index for one-feature range reads; checksum cache | nothing measured. Benchmarks: B2 (decode time), B3 (time to first paint), B5 (bytes fetched per feature), B7 (metadata rewrite), B8 (hashing) |
| Human-friendly | one manifest; generated `README.md`; `describe` and `validate` commands with stable rule ids; names and approval status in the factors table | schema fixtures and rule tests in the plan (section 3) |
| Agent-friendly | attributes found by role; every column with type, unit and null rule; JSON Schemas; stable ids and error codes; editable import plan | migration acceptance and reader equivalence tests in the plan (section 3) |

## 6. Decisions for the owner

| # | Decision | Options | Recommendation | Consequence |
|---|---|---|---|---|
| 1 | Name | (a) CartoScope Dataset Format, `cartoscope.json`, metadata key `csdf`; (b) "CartoPack", `cartopack.json`, key `cartopack` | (a) | The name is fixed in file names, metadata keys and schema URLs; changing it after publication is a breaking change. |
| 2 | Manifest language | JSON only; or YAML as well | JSON only | Browsers and agents parse it natively; `catalog.yaml` remains only for legacy-readable datasets. |
| 3 | Rollout | (a) `--format legacy|csdf1` and `--tile-names legacy|canonical`, default legacy, three stages; (b) switch at once | (a) | Two output modes to test for a few releases; no silent misreads; CartoScope can migrate before tiles change. |
| 4 | y direction | keep northing = +image row and declare it; or flip the wire | keep and declare | No re-tiling and stored ROIs stay valid. The amount avoided is about 0.7 TB in one multi-sample run alone; this is extrapolated from one sample (19.6 GB of referenced files × 35 samples) and includes non-tile files and the 4.6 GB per sample of copied shared UMAP tiles. Generic map clients show the tissue mirrored unless they honour `flip_y`. Needs CartoScope to confirm what it does at render time. |
| 5 | Gene names and cell ids in tiles | strings; or integer codes | strings | Any MVT client can filter by gene. Measured gain of integers: none on today's tiles; 2% once probabilities are quantized; 4% on a molecule-bin archive. Revisit for MLT and 18,000-feature panels. |
| 6 | Molecule labels | (a) top-3, one-byte probabilities; (b) top-1 by default; (c) unchanged floats | (a) now, (b) after benchmark B1 and reader review | (a) cuts z18 bytes by 49% and keeps region statistics that read ranks 2 and 3; (b) saves a further 11 points but changes analysis results unless a pixel table is published. |
| 7 | Pass-through columns on molecules (`z_location`, `nucleus_distance`, ...) | keep as scaled integers; or drop by default | keep, quantized to 0.1 units, with `--molecule-passthrough` to choose | About 4 bytes per molecule against dropping them; no information lost beyond the rounding. |
| 8 | Molecule-bin archives | keep slim (`gene`, `count`); replace by a feature-sorted parquet; drop for bin-type data | keep slim in 1.0; decide replacement from benchmark B3 | Single-feature display keeps working in stock clients; the duplicate storage remains, smaller. |
| 9 | Unit resolution when only weak evidence exists | (a) stop always; (b) stop on unresolved or low-confidence, proceed with a printed warning on `inferred` and `assumed`; (c) always proceed | (b) | Stores with an identity transform and no declaration import without a flag; the plan shows the evidence. How many surveyed stores fall to rungs 4 and 5 was not counted; "hundreds" is an estimate, from the MERFISH and MERSCOPE stores that have an identity to `global` and may lack a `uns/spatialdata_io` declaration (the 124 Xenium stores with scale 1 carry a declaration and are rung 2). (a) is safer and forces a flag for those stores. |
| 10 | Embeddings | parquet table plus shallow tiles; table only; tiles only | table plus shallow tiles until CartoScope has a non-tile scatter view | Table is canonical and carries ids; tiles shrink from zoom 18 to zoom 10. |
| 11 | Cell layers | one archive pair per cell model (today); or one per segmentation with a column per model | per model in 1.0 | No change to the make graph or the viewer. Geometry stays duplicated. Each extra cell model adds a cells and boundaries pair of about 17 MB in the kidney (6.7 + 11.1 and 6.0 + 11.0 MB), attributes included; the geometry share of that was not measured. Per-segmentation archives are a candidate for 1.1. |
| 12 | punkst | upstream pull requests; or carry the changes in the fork; and what to do with punkst `deploy-cartoscope` | upstream where accepted, fork otherwise; `deploy-cartoscope` documented as legacy-only until it emits a manifest | Phase 2 is gated on these C++ changes; there must be one owner for both catalog producers. |
| 13 | Default tile encoding | MVT; or MLT | MVT; MLT as an opt-in class | MLT needs MapLibre GL JS 5.12 or later, readers that accept tile type 6, and is not written by tippecanoe. |
| 14 | Checksums | SHA-256 mandatory for new output, optional for upgraded datasets; or optional everywhere | mandatory for new output, with a size-and-mtime hash cache | Exact cache invalidation and upload verification; cost to be confirmed by benchmark B8. |
| 15 | Imported annotations | select at most one automatically; or none unless the user names one | at most one, by a ranked name list, with all candidates listed in the plan | A first import shows a cell-type layer without extra flags; never seven analyses from seven columns. |
| 16 | Label rasters | keep palette-painted rasters, declared as pictures; or factor-index rasters recoloured by the client | keep in 1.0 | Stock clients keep working. Exact pixel results need the optional pixel table. Index rasters need two punkst changes and a custom shader. |
| 17 | Celldega | direct writer and reader written from documentation and examples, marked experimental; or depend on the `celldega` package | direct, no dependency | Avoids an academic-only licence and version pins; the format is unversioned, so the exporter needs a viewer smoke test. |
| 18 | Importer scope for the first release | `molecule` and `bin` modes; then `cells_only`; then `coarse_bin` | as listed | The first two cover the Xenium stores with transcripts (2,258 of 2,339) and the Visium HD stores with 2 µm bins (110 of 234). |
| 19 | Home of the standard | (a) spec and schemas versioned inside the cartloader repository; (b) a repository of their own; (c) the CartoScope site. Separately: whether to comment on the SpatialData draft RFCs for tiled points (RFC 3) and tiled shapes (RFC 4), and on RFC 5 (semantic conventions, status "idea") | (a), and comment on RFCs 3 and 4 | No public URL is chosen yet: the owner names one before 1.0, and schema URLs become immutable then. `https://example.org/csdf/...` in the examples is a placeholder. |
| 20 | Vector max zoom | keep 18; or lower it to 17 or 16 | keep 18 in 1.0; decide from benchmark B2 | The spec limits the molecule quantum to 0.1 µm (5.5). With extent 4096 that allows z17 (0.075 µm) but not z16 (0.149 µm); z16 needs extent 8192 or a relaxed limit. |
| 21 | Low zooms | byte cap per tile (today); or a tile-feature budget; and whether molecule-bin archives keep complete copies at z14 to z17 | unchanged in 1.0; decide from benchmarks B1 and B3 | Until then the whole-archive saving is below the z18 saving, and slim bin archives stay near 100 to 130 MB instead of about 30 MB. |
| 22 | Cell-by-feature matrix layout | long sparse parquet sorted by feature, with an index file; or one row group per feature; or no matrix in 1.0 | optional class `cell-matrix/1` with provisional layout parameters; fix them from benchmark B5 | The exporters need a matrix; the native pipeline publishes none today. |
| 23 | Raster codec and tile size | PNG, 256 pixels (today); or lossless WebP; or 512 pixels; single-band intensity rasters | unchanged in 1.0; decide from benchmark B6 | Both codecs and both sizes are already valid in the format, so a later change needs no new version. |
| 24 | Default upgrade level | L1 (manifest only); or L2 (metadata rewritten) | L1 by default, L2 on request, until benchmark B7 gives the cost | L1 adds one file and changes no archive. L2 makes every archive self-describing but changes bytes and needs a re-upload. |
| 25 | How long the legacy writer stays | remove when `csdf1` becomes the default; keep for two releases; keep indefinitely | two releases after `csdf1` becomes the default | Two output modes to test for that time. Legacy datasets stay readable regardless. |
| 26 | Stores that hold several samples | one `run_together` invocation per sample (`--sample-region`); or automatic fan-out | per sample in the first release | Rare in the surveyed corpus. Fan-out needs the probe to run before the sample list is fixed. |
| 27 | Zarr v2 SpatialData stores | support in the first release; or v3 only until fixtures exist | v3 only, with a clear error for v2, until v2 fixtures are added | The surveyed corpus is all v3; stores written before spatialdata 0.6 are v2. |

## 7. Not verified

- The CartoScope web app source was not available. What the app requires, and whether it flips y at render time, must come from the app team before names are frozen.
- No importer or exporter was run. The outcomes in `interop.md` section 7 were derived from store metadata.
- `pmtiles edit` was not run on a real archive; the binary has the `edit --metadata` subcommand, and its cost and the byte-identity of tiles are benchmark B7.
- Several punkst facts were read from source, not exercised: the hexagon centre formula and the available flags. One was settled by reading the source: the point path has no layer-name option (the name comes from the output prefix), so the layer name `molecules` needs a C++ change.
- The canonical molecule encoding was not measured as one variant, and no whole-archive size of canonical output was measured (section 5).
- The number of surveyed stores that would resolve their unit at rungs 4 and 5 was not counted (decision 9).
- The corpus under `/disk1/hmkang/data/lamin` is one curated re-conversion; SpatialData stores in the wild (Zarr v2, older element versions) will differ.

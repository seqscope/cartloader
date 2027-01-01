# CartoScope Dataset Format (CSDF) 1.0 — draft standard

Status: draft for review. Nothing here is implemented yet. The key words MUST, MUST NOT, SHOULD, SHOULD NOT and MAY are used as in RFC 2119.

This document is self-contained. Background, importer and exporter design, and the build plan are in `README.md`, `interop.md` and `implementation_plan.md`. Worked examples are in `examples/`.

## 1. Scope

CSDF describes one spatial-omics dataset as a directory of files:

- one JSON **manifest**, `cartoscope.json`, the only entry point;
- **PMTiles v3** archives (vector tiles in MVT or MLT, raster tiles in PNG or WebP), each carrying an embedded metadata block that is enough to decode and place that archive on its own;
- **sidecar tables** in TSV, JSON or Parquet.

CSDF does not define a new tile encoding or renderer. Everything a stock PMTiles/MapLibre client can draw today stays drawable.

## 2. Terminology

| Term | Meaning |
|---|---|
| Dataset | One directory with one `cartoscope.json`. |
| Sample | One specimen measured on one slide area. A dataset of kind `sample` holds one sample. |
| Multi-sample dataset | A root dataset (kind `multi`) whose samples were fitted jointly, plus one sample dataset per sample. |
| Asset | One published file (or a numbered family of files) listed in the manifest under a stable asset id. |
| Layer type | What a PMTiles archive holds: `molecule`, `molecule-bin`, `hexagon`, `cell-point`, `cell-boundary`, `bin`, `raster-image`, `raster-label`, `embedding-tiles`. Each layer type has a conformance class of the same name (section 3.2). |
| Feature | A measured gene, probe or protein. (A vector-tile geometry is always called a *tile feature*, and keys that count geometries say `tile_feature`.) |
| Feature bin | A group of features tiled together in one archive (layer type `molecule-bin`). |
| Square bin | One cell of a regular capture grid (layer type `bin`; `record_type: bin` for molecule records). |
| Tile layer | The named layer inside a vector tile (block key `tile_layer`). Not a model layer. |
| Molecule record | One point in a molecule layer. Its meaning is given by `record_type`: a single molecule, one feature in one bin, or a jittered bin count. |
| Segmentation | A named set of cells (or nuclei) with ids, centroids and optionally outlines. |
| Model | A fitted annotation with K labels: an LDA factor model, a cell clustering, a bin clustering, or an external labelling. |
| Factor | One label of a model, identified by an integer `factor` in `0..K-1`. |
| Model layer | One way a model is rendered: hexagons, a pixel raster, labels on molecules, cell points, cell boundaries, bins. Keys that hold a model-layer id are named `model_layer` in the block and `layer` in the manifest. |
| Embedding | A 2D projection (UMAP, t-SNE) of cells, hexagons or bins. It is not tissue space. |
| Block | The `csdf` object embedded in a PMTiles metadata JSON. |
| Role | The declared meaning of a tile attribute (`count`, `label`, ...). Readers find attributes by role. |
| Tissue micrometre | The unit of the `micron` coordinate system (section 5). |
| Wire | The coordinates actually stored in tiles: EPSG:3857 used as a planar grid. |
| Legacy | Output written before CSDF: `catalog.yaml` / `multi-catalog.yaml` and PMTiles without a block. |

## 3. Versioning, conformance and legacy

### 3.1 Versions

Four versions are kept apart.

| Field | Where | Meaning |
|---|---|---|
| `csdf_version` | manifest, block | SemVer of this standard. Major: incompatible. Minor: additive. Patch: clarification. |
| class versions | `requires`, `conforms_to` | `name/major`, e.g. `molecule/1`. |
| `content_id` | manifest | `sha256:` digest of the asset checksums (section 4.4). It changes whenever any asset changes and needs no counter. |
| `generator` | manifest, block | `{name, version, commit?}` of the writing tool. |

Reader rules:

- A reader MUST refuse a manifest whose `csdf_version` major it does not know, or fall back to legacy handling if a legacy catalog is also present.
- A reader MUST accept a higher minor version.
- A reader MUST ignore unknown keys. A tool that rewrites a manifest or a block MUST preserve them.
- All vocabularies in this document (roles, layer types, asset roles, enumerations) are **open**: a later minor version may add values. A reader that meets an unknown role MUST treat the column as role `extra`. A reader that meets an unknown `layer_type`, or an asset class it does not support, MUST skip that asset and SHOULD warn. Schemas MUST NOT reject unknown vocabulary values.
- Draft classes carry a `-dev` suffix and MUST NOT appear in published datasets.

### 3.2 Conformance classes

`requires` (manifest) lists the classes a reader needs to interpret the *manifest itself*. A reader that does not support a class in `requires` MUST refuse the dataset. In 1.0 this list is `["core/1"]`, plus `multi/1` for the root manifest of a multi-sample dataset and for every sample manifest that has `part_of` (such a sample references shared assets through its root).

Every asset has its own `conforms_to`. A reader that does not support one of those classes MUST skip that asset only.

| Class | Applies to | Requires |
|---|---|---|
| `core/1` | manifest | Sections 4 and 5. |
| `multi/1` | manifest | Section 9. |
| `molecule/1`, `molecule-bin/1`, `hexagon/1`, `cell-point/1`, `cell-boundary/1`, `bin/1`, `embedding-tiles/1` | vector archive | The matching part of section 7. |
| `raster-image/1`, `raster-label/1` | raster archive | Section 7.7. |
| `described/1` | any archive | A complete block (embedded, or carried in the manifest) that declares every attribute by role. Attribute names and types may be those of a legacy writer. |
| `canonical/1` | any archive | `described/1`, plus the canonical layer name, attribute names, types and null rules of section 7, with the block embedded. |
| `mvt/1`, `mlt/1` | vector archive | Tile type 1 with metadata `format: "pbf"`, or tile type 6 with `format: "mlt"`. |
| `tables/1` | table | Features, factors and model tables of section 8. |
| `cell-table/1`, `embedding-table/1`, `cell-matrix/1`, `pixel-table/1` | table | The matching table of section 8. (`cell-matrix/1` covers the matrix and its index file.) |

Reserved names, not defined in 1.0: `compact` (integer feature and cell codes in tiles) and `raster-index` (factor index stored in pixel values).

### 3.3 Detecting CSDF and legacy

1. A directory containing `cartoscope.json` is a CSDF dataset. If `catalog.yaml` or `multi-catalog.yaml` is also present, `cartoscope.json` governs.
2. Otherwise a directory containing `catalog.yaml` or `multi-catalog.yaml` is a legacy dataset.
3. A PMTiles archive without a `csdf` key in its metadata is a legacy archive. Its dialect is detected in this order:

| Test | Dialect |
|---|---|
| `punkst_vector_schema` present | `punkst` |
| a layer name ends in `_molecules` | `pmpoint` |
| `generator` starts with `tippecanoe` | `tippecanoe` |
| `generator` or `name` is `geotiff2pmtiles` (the archives seen have `name: "geotiff2pmtiles"` and no `generator` key) | `geotiff2pmtiles` |
| raster tile type, no `generator` key, and `version` is `"1.1"` (punkst `image2pmtiles`: the `sge-mono-*` and pixel rasters, whose metadata is only `description`, `format`, `minzoom`, `maxzoom`, `name`, `type`, `version`) | `punkst-raster` |
| none of the above | `unknown` |

### 3.4 Coexistence with a legacy catalog

A legacy catalog and a manifest MAY sit in the same directory only while every archive stays readable by legacy readers:

- `catalog.yaml` MUST NOT be present in a dataset in which any asset claims `canonical/1`. (Legacy readers hard-code `ct`/`count`, string `cell_id` joins, float probabilities and `genes_bin<N>.pmtiles` contents; they would misread canonical tiles without an error.)
- When both files are present the manifest MUST record `provenance.legacy_catalog {href, sha256}`. A validator MUST warn when the recorded digest no longer matches the catalog file.
- `provenance.legacy_catalog` says only that a catalog sits beside the manifest. It is written both by the upgrader and by a native writer that emits the two files together. Whether the manifest was derived from a legacy dataset is a separate fact, `provenance.upgraded` (section 3.5); only that flag relaxes requirements.

### 3.5 Upgrading legacy datasets

A legacy dataset is upgraded without re-tiling, at one of two levels.

| Level | What is written | Data I/O | Resulting classes |
|---|---|---|---|
| L1, manifest only | `cartoscope.json`. Each archive gets a `tile_schema` object in its asset entry: the block of section 6 with `"embedded": false` and a `dialect`. | none beyond reading headers and metadata | `core/1`; assets `described/1` |
| L2, metadata rewrite | L1, plus the block written into each archive's metadata. Tile contents are not decoded or re-encoded. | expected: one sequential copy per archive, tiles byte-identical (not yet run on a real archive; implementation plan, benchmark B7) | the same, with `"embedded": true` |

`canonical/1` is reached only by writing the tiles again.

A manifest written by the upgrader MUST set `provenance.upgraded` to `true`. The relaxations in this section apply only to such manifests; a native writer sets `false` (or omits the key) even when it also writes a legacy catalog.

An L2 rewrite MUST only add the `csdf` key, replace the values of `name` and `description` when they hold file paths, and remove `generator_options`. It MUST NOT remove other keys (punkst tools read their own `punkst_*`, `polygon_source`, `coordinate_mode` and `zoom` keys).

Fields that a pure upgrader cannot know are handled as follows.

| Field | Rule for upgraded datasets |
|---|---|
| `checksum` | MAY be omitted, or given as `{algo: "etag", value}` from object storage. `bytes` SHOULD be given. |
| `lod.per_zoom` | MAY be omitted. `complete_from_zoom` is set to the archive's max zoom with `provenance: "assumed"`. |
| `source.record_type`, `source.filters`, `counts`, `created`, decode parameters, `references.segmentation`, `y_direction`, `overlap` | Value `"unknown"` (or `null` for numbers) is allowed, with the field named in `field_provenance`. |
| `biology`, `source.technology` | Taken from the CartoStore index or from command-line flags; otherwise `null`. |
| hexagon `grid` | Stamped from the per-dialect rule in Annex A. |

Any object MAY carry `field_provenance: {<field>: "declared" | "derived" | "inferred" | "user" | "assumed" | "unknown"}`. Values not listed are `declared`. (`derived`: computed from declared values. `inferred`: concluded from the structure of the data without a declaration. `assumed`: a default.)

Legacy quirks that the block can express (all only valid together with `dialect`): a non-null `p_compaction`, `null_values`, column type `int-or-string`, and a `wire.mapping.type` other than `scale-offset` (`"lonlat-degrees"` or `"unknown"`). Annex A gives the mapping per dialect. `id.kind: "opaque"` is not a legacy quirk: it is valid in any archive (section 6.2).

## 4. Dataset layout and manifest

### 4.1 Layout

File names are not normative; readers MUST use manifest `href` values. The recommended layout keeps today's PMTiles names (so existing URLs keep working) and puts new tables under `tables/`.

```
<dataset>/
  cartoscope.json
  README.md                         generated from the manifest
  genes_all.pmtiles                 molecule
  genes_bin<N>.pmtiles              molecule-bin (one asset, N parts)
  sge-mono-dark.pmtiles  sge-mono-light.pmtiles     raster-image (molecule density)
  <image>.pmtiles                   raster-image (dapi, hne, ...)
  <model>.pmtiles                   hexagon
  <layer>-pixel-raster.pmtiles      raster-label
  <model>-cells.pmtiles  <model>-boundaries.pmtiles cell-point, cell-boundary
  <model>-sq<NNN>.pmtiles           bin
  <embedding>.pmtiles               embedding tiles (optional)
  tables/features.tsv.gz
  tables/<model>.factors.tsv  <model>.model.tsv.gz  <model>.de.tsv.gz  <model>.annotation.json
  tables/<layer>.de.tsv.gz  <layer>.pseudobulk.tsv.gz  <layer>.factor-stats.tsv
  tables/<segmentation>.cells.parquet  <segmentation>.matrix.parquet  <segmentation>.matrix.index.tsv
  tables/<embedding>.embedding.parquet
  tables/<layer>.pixels.parquet     pixel table (optional)
  provenance/run.json               resolved run configuration, local paths removed
```

A dataset directory SHOULD contain only files referenced by the manifest, plus `README.md` and, where section 3.4 allows it, the legacy catalog and its tables. (SHOULD, not MUST: a directory upgraded in place still holds the legacy tables and possibly scratch files; rule CSDF-A005 warns.) A native writer MUST NOT leave scratch files in the dataset directory.

### 4.2 Identifiers

| Id | Pattern | Rule |
|---|---|---|
| dataset `id` | `^[A-Za-z0-9][A-Za-z0-9._-]{0,127}$` | Authoritative. It SHOULD equal the directory name; a validator warns when it does not. |
| asset, model, layer, segmentation, embedding, basemap, sample ids | `^[a-z0-9][a-z0-9-]{0,95}$` | Unique within their kind. Never derived from a display title. Never reused for different content. |

Ids are minted by one table, used by both the native writer and the upgrader, so that an upgraded dataset and a re-run of the same data get the same ids:

| Object | Id |
|---|---|
| PMTiles asset | slug of the file stem (`genes_all.pmtiles` → `genes-all`; `t12-f12-pixel-pixel-raster.pmtiles` → `t12-f12-pixel-pixel-raster`) |
| numbered PMTiles family | slug of the common stem plus `s` (`genes_bin<N>.pmtiles` → `genes-bins`) |
| model | slug of the legacy catalog `id` (FICTURE `t12_f12` → `t12-f12`) |
| hexagon layer | the model id; additional hexagon layers of the same model (legacy `hex_coarse`, `hex_fine`) are `<model id>-coarse` and `<model id>-fine` |
| molecule-label layer | slug of the legacy `decode_id` (`t12-f12-pixel`; equal to the model id for cell models) |
| other layers | `<molecule-label layer id>-raster`, `<model id>-cells`, `<model id>-boundaries`, `<model id>-sq<NNN>` |
| table asset | `<owner id>-<table role>` with `_` written as `-` (`t12-f12-factors`, `t12-f12-pixel-de`) |

Slug: lower-case; every character outside `[a-z0-9-]` becomes `-`; runs of `-` collapse. When slugging changes a name, the original is kept in `source_name`.

Models and basemaps carry `legacy_keys` (the ids a legacy catalog, bookmark or link used for them), and a layer carries `legacy_keys.pmtiles_key` (its key under the legacy `pmtiles` map) whenever the dataset has or had a legacy catalog, so stored bookmarks can be resolved (sections 4.7 and 4.9).

### 4.3 Top-level keys

| Key | Req. | Content |
|---|---|---|
| `format` | MUST | `"csdf"` |
| `csdf_version` | MUST | e.g. `"1.0.0"` |
| `$schema` | SHOULD | URL of the manifest JSON Schema |
| `id`, `title` | MUST | section 4.2; `title` is display text |
| `description`, `license`, `attribution` | MAY | strings |
| `kind` | MUST | `"sample"` or `"multi"` |
| `requires` | MUST | section 3.2 |
| `created` | MUST | RFC 3339 time, or `null` when `provenance.upgraded` is `true` |
| `generator` | MUST | `{name, version, commit?}` (as in 3.1) |
| `content_id` | SHOULD | section 4.4 |
| `part_of` | multi only | in a sample dataset: `{id, href}` of the root manifest |
| `samples` | MUST | list of `{id, key, title, href?, condition?}`. Kind `sample`: exactly one entry, no `href`. Kind `multi`: one entry per sample with `href` to its manifest. `key` is the short sample name used inside a multi-sample run. `condition` (string, e.g. `control`) is the only place the condition of a sample is recorded. |
| `biology` | SHOULD | `{organism, tissue, disease}` each `{label, ontology_id}` or `null` |
| `source` | MUST | section 4.5 |
| `coordinate_systems`, `transformations` | MUST | section 5 |
| `extent_um` | MUST (kind `sample`) | `[xmin, ymin, xmax, ymax]` in tissue micrometres: the bounding box of the sample's field of view. It contains every molecule, cell centroid, cell outline and image footprint. Grid polygons that straddle its edge (hexagons, square bins) may reach beyond it by less than one grid step (rule CSDF-C006). |
| `counts` | MUST (kind `sample`) | `{molecules, features, cells}`: JSON numbers or `null`. `features` is the number of rows of the features table with an empty `excluded` column (8.1). |
| `assets` | MUST | section 4.4 |
| `segmentations` | MAY | section 4.6 |
| `models` | MAY | section 4.7 |
| `embeddings` | MAY | section 4.8 |
| `basemaps` | MAY | section 4.9 |
| `defaults` | SHOULD | `{basemap, model, layer, view: {flip_y}}` (ids; `flip_y` see section 5.3) |
| `provenance` | SHOULD | `{run, import_plan?, bundle?, legacy_catalog?, upgraded?}`. `run`, `import_plan` and `bundle` are asset ids (role `provenance`); `bundle` is the sample bundle descriptor of `interop.md` when it is published, else `null` or absent. `legacy_catalog` is `{href, sha256}` (section 3.4). `upgraded` is a boolean, default `false`: `true` only when the manifest was derived from a legacy dataset by the upgrader (section 3.5). |

### 4.4 Assets

`assets` is an object keyed by asset id.

| Key | Req. | Content |
|---|---|---|
| `href` | MUST (unless `parts`) | Relative POSIX path. It MUST NOT be absolute, MUST NOT contain a URL scheme, and MUST NOT contain `..` except as a prefix that resolves inside the directory of the `part_of` root manifest (section 9). |
| `media_type` | MUST | `application/vnd.pmtiles`, `application/vnd.apache.parquet`, `text/tab-separated-values`, `application/json`, `image/png`, `application/pdf`. It names the content after any `content_encoding` is removed. |
| `content_encoding` | MAY | `"gzip"` when the file as stored is gzip-compressed (every `*.tsv.gz`); absent means none. Readers MUST use this key, not the file name. |
| `roles` | MUST | list; values in the table below |
| `layer_type` | MUST for PMTiles | section 2 |
| `conforms_to` | MUST | section 3.2 |
| `scope` | MUST | `"sample"`, or `"shared"` for an asset owned by the root of a multi-sample dataset |
| `bytes` | MUST | file size (SHOULD when upgraded) |
| `checksum` | MUST | `{algo, value}`; `algo` is `sha256` for native writers (section 3.5 for upgraded datasets) |
| `rows` | SHOULD | rows of a table; distinct tile features at full detail for a vector archive (the block's `tile_feature_count`) |
| `tile` | SHOULD for PMTiles | `{type, minzoom, maxzoom, size?}` with `type` one of `mvt`, `mlt`, `png`, `webp`, and `size` the tile edge in pixels (rasters only). The same object, with the same key names, is in the block (6.1). Lets a viewer register a source before fetching the archive. |
| `parts` | MAY | For a numbered family: list of `{key, href, bytes, checksum, rows}`, with integer keys from 1. All parts share the entry's other keys. `href` and `checksum` are then given per part only, and the entry's `bytes` and `rows` are the sums over the parts. |
| `derived_from` | MAY | asset ids this asset repeats or summarizes |
| `title`, `source_name` | MAY | display text; pre-slug name |
| `tile_schema` | L1 only | the block of section 6 with `"embedded": false` |

The assets with roles `molecules`, `molecules-by-feature-bin`, `features` and `overview` are found by role; at most one asset per manifest carries each of these roles. Other assets are reached through `segmentations`, `models`, `embeddings`, `basemaps` and `provenance`; an asset with role `figure` MAY be listed without being referenced.

Asset roles: `molecules`, `molecules-by-feature-bin`, `overview`, `basemap`, `model-hexagons`, `model-pixel-raster`, `cells`, `boundaries`, `bins`, `embedding-tiles`, `embedding-table`, `features`, `cell-table`, `cell-matrix`, `cell-matrix-index`, `pixel-table`, `factors`, `model-matrix`, `de`, `pseudobulk`, `factor-stats`, `heatmap`, `annotation`, `figure`, `provenance`.

`content_id` is `"sha256:"` followed by the SHA-256 of the UTF-8 text made of one line `<asset id>\t<part key or empty>\t<algo>:<value>\n` per asset and part, sorted by asset id and then part key.

Publication order: a writer or uploader SHOULD publish all assets first and the manifest last, so that a reader never sees a manifest whose checksums describe files that are not there yet. Readers cache the manifest by HTTP `ETag`, and assets by checksum.

### 4.5 Source

| Key | Content |
|---|---|
| `technology` | The measuring technology, never the container it arrived in: `10x_xenium`, `10x_atera`, `10x_visium_hd`, `vizgen_merscope`, `merfish`, `cosmx_smi`, `bgi_stereoseq`, `seqscope`, `illumina`, `pixel_seq`, `nova_st`, `other`, or `null` |
| `container` | `native`, `spatialdata`, `celldega` |
| `record_type` | `molecule` (one record per detected molecule), `bin` (one record per feature per bin, at the bin centre), `jittered_bin` (bin counts expanded to randomly displaced points), `none` (no molecule layer), `unknown` |
| `bin_um`, `jitter_um` | numbers or `null` |
| `count_semantics` | `raw`, `normalized`, `unknown` |
| `expansion_factor` | Coordinate micrometres per biological micrometre (default 1.0; e.g. 3 for an expanded specimen). Biological size = coordinate size / `expansion_factor`. Every `*_um` value in a dataset is in coordinate micrometres. |
| `z_kind` | `micrometer`, `plane_index`, `none` |
| `filters` | `{min_qv, exclude_feature_regex, model_exclude_feature_regex, n_molecules_excluded}`: what ingest removed, and what model fitting additionally ignored; numbers may be `null` |
| `source_ids` | free object: original store uid, element names, etc. |

### 4.6 Segmentations

List of:

```
{id, title, entity: "cell" | "nucleus", origin: "<tool or import:<element>>",
 geometry_kind: "outline" | "centroid" | "circle" | "placeholder_radius",
 n_cells, cells_table: <asset id> | null, matrix: <asset id> | null, matrix_index: <asset id> | null,
 molecule_link: {asset, column, method: "source" | "point_in_polygon" | "none" | "unknown", matched_fraction} | null}
```

`molecule_link` states which molecule attribute refers to this segmentation and how reliable the link is. `matrix` and `matrix_index` name the cell-by-feature matrix (role `cell-matrix`) and its index file (role `cell-matrix-index`) of section 8.5.

`geometry_kind` has four values, which do not overlap:

| Value | Meaning | `cell-boundary` layer |
|---|---|---|
| `outline` | polygons | MAY |
| `circle` | a centre and a measured radius that varies between cells | MAY (the circle as a polygon) |
| `centroid` | a point only | MUST NOT |
| `placeholder_radius` | a point and one constant default radius that carries no information | MUST NOT |

### 4.7 Models

List of objects with one shape for every family:

```
{id, title, family: "lda" | "cell-cluster" | "bin-cluster" | "external",
 k, fit_scope: "sample" | "joint",
 unit: {type: "hexagon" | "cell" | "bin", hex_width_um?, segmentation?, bin_um?},
 factors: <asset id>,
 tables: [{role, source: "model" | "decode" | "cluster", scope: "sample" | "shared", asset, layer?}],
 layers: [ <layer> ],
 embeddings: [<embedding id>],
 annotation: {status: "none" | "draft" | "approved", source: "none" | "ai" | "manual" | "source", asset?},
 legacy_keys: {id?, model_id?, proj_id?, decode_id?, raw_pixel_col?, cells_id?, square_id?}}
```

- `fit_scope` answers whether factor k means the same thing across the samples of a multi-sample dataset (`joint`) or not (`sample`).
- Table `role` is one of `model-matrix`, `de`, `pseudobulk`, `factor-stats`, `heatmap`, `pixel-table`. `source` says what the table was computed from: the fitted model, a decode (then `layer` names the molecule-label layer), or cluster assignments. A `pixel-table` entry always has `source: "decode"` and MUST give `layer`; this is how the pixel table of section 8.8 is referenced.
- Each layer is one rendering and names exactly one asset. The layer `kind` MUST match the asset's `layer_type` as in this table:

| Layer `kind` | Asset layer type | Extra keys |
|---|---|---|
| `hexagon` | `hexagon` | — |
| `molecule-labels` | `molecule` | `column_prefix`, `top_k`, `decode` |
| `pixel-raster` | `raster-label` | `decode` |
| `cell-point` | `cell-point` | `segmentation` |
| `cell-boundary` | `cell-boundary` | `segmentation` |
| `bin` | `bin` | `bin_um` |

`decode` is `{mode: "pixel" | "single-molecule" | "unknown", pixel_um, fit_width_um, anchor_um}` with JSON numbers or `null`.

Every layer has `{id, kind, asset, legacy_keys?}`. Layer `legacy_keys` is `{pmtiles_key}`: the key this archive had under the legacy catalog's `pmtiles` map (`hex`, `hex_coarse`, `hex_fine`, `raster`, `cells`, `boundaries`, `raw_pixel`). The attribute names inside the asset are found through the block (section 6), not through the manifest.

A model has at most one hexagon layer whose id equals the model id. A legacy model with `hex`, `hex_coarse` and `hex_fine` gets three hexagon layers with the ids of section 4.2.

### 4.8 Embeddings

List of `{id, title, method: "umap" | "tsne" | "pca" | "other", unit: "hexagon" | "cell" | "bin", model, scope: "sample" | "shared", n, table: <asset id>, tiles?: <asset id>, figures?: [<asset id>]}`. `n` is the number of units, or `null` when unknown.

The table (section 8.6) is the canonical form. Tiles are optional.

### 4.9 Basemaps

List of `{id, title, kind: "density" | "image", asset? , variants?: {<name>: <asset id>}, default_variant?, legacy_keys: {basemap_key}}`. Exactly one of `asset` and `variants` is given.

## 5. Coordinate model

### 5.1 Coordinate systems

`coordinate_systems` is a list of `{name, kind, unit, axes, ...}`.

| `kind` | `name` | `unit` | Rule |
|---|---|---|---|
| `physical` | `micron` | `micrometer` | Exactly one per manifest. Axes `["x", "y"]`. All tissue-space layers, tables and ROIs use it. Carries `y_direction` (5.3). |
| `pixel` | `image:<id>` | `pixel` | A source image grid; `<id>` is the basemap id (4.9). Carries `pixel_origin`: `"corner"` (integer coordinates are pixel corners; pixel (col, row) covers `[col, col+1) x [row, row+1)`) or `"center"` (integer coordinates are pixel centres). |
| `embedding` | `embedding:<id>` | `null` | `<id>` is the embedding id (4.8). Axes are `["dim1", "dim2"]`, the column names of the embedding table (8.6); a display label such as "UMAP 1" comes from the embedding's `method`. Never mixed with tissue space. Required in the manifest only for an embedding that has tiles; an embedding with a table only needs no entry. |

Coordinates in `micron` MAY be negative. They SHOULD lie within ±1,000,000 µm.

CSDF 1.0 is 2D. A third coordinate is an attribute with role `z`, interpreted through `source.z_kind`.

### 5.2 Transformations

`transformations` is a list of `{from, to, type: "affine", matrix, provenance, note?}`.

- `matrix` is 2x3, `[[a, b, tx], [c, d, ty]]`, applied as `out = M · [in0, in1, 1]ᵀ`, with `in` and `out` in the `axes` order of the two systems.
- `provenance` is `declared`, `derived`, `inferred`, `user` or `assumed`, with the meanings of section 3.5.
- For every image asset whose source grid is known, a transformation from `image:<id>` to `micron` MUST be given.
- Writer requirement: the matrix stored is the forward matrix as the source declares it (for example 0.2125), not the inverse of a rounded pixels-per-micrometre value. A validator cannot see this from the output; it is covered by the writer conformance tests of the implementation plan (section 3).

### 5.3 Axis direction

- x increases with the column, and y with the row, of the source image when `y_direction` is `"down"`. This is what cartloader writes today.
- `"up"` means y already points up on the page (a Cartesian plot of the data is the intended view).
- `"unknown"` is allowed only when `provenance.upgraded` is `true`. An exporter to an image-based format MUST refuse a dataset with `y_direction: "unknown"` unless the user states the direction.

The wire always stores northing = +y. Tile row coordinates decrease as northing grows, so a north-up map client draws a `"down"` dataset mirrored top-to-bottom relative to the source image. `defaults.view.flip_y` tells a viewer whether to mirror the display so that it matches the source image; writers SHOULD set it to `true` for `"down"` and `false` for `"up"`. Stored coordinates, ROIs and tables are never flipped.

### 5.4 Wire mapping

Tiles store EPSG:3857 metres used as a planar grid. The mapping from a coordinate system to the wire is declared as

```
"wire": {"crs": "EPSG:3857", "earth_radius_m": 6378137,
         "mapping": {"type": "scale-offset", "scale": [sx, sy], "offset": [ox, oy]}}
```

with easting `E = sx·a0 + ox` and northing `N = sy·a1 + oy`, where `a0, a1` are the system's axes in order.

- For `micron`, `scale` MUST be `[1.0, 1.0]` and `offset` MUST be `[0.0, 0.0]` in CSDF 1.x: one tissue micrometre is one wire metre.
- For an embedding, `scale` and `offset` are chosen by the writer and MUST be declared.

Normative arithmetic, with `R = 6378137` and `H = π·R = 20037508.342789244`:

- Longitude and latitude (PMTiles header only): `lon = E/R · 180/π`; `lat = (2·atan(exp(N/R)) − π/2) · 180/π`.
- Global lattice at zoom `z` with tile extent `S` (4096 unless declared): `Gx = floor((E + H) · S·2^z / (2H) + 0.5)`, `Gy = floor((H − N) · S·2^z / (2H) + 0.5)`.
- Tile and in-tile coordinates: `X = Gx div S`, `u = Gx mod S`; `Y = Gy div S`, `v = Gy mod S`.
- Decoding: `E = Gx · 2H/(S·2^z) − H`, `N = H − Gy · 2H/(S·2^z)`. A decoded integer is a lattice point, not a cell centre.
- The quantum is `2H / (S·2^z)`: 0.037323 µm at z18 with extent 4096.

Writers MUST produce positions within one quantum of this formula at the archive's max zoom. (Existing tools differ in the last digits of `R` and in rounding; pmpoint is a quarter quantum off.) Coordinates of the same molecule in two archives are equal only when both archives come from the same writer with the same max zoom and extent.

Test vectors (extent 4096):

| x, y (µm) | z | X, Y | u, v | lon, lat (deg) |
|---|---|---|---|---|
| 0, 0 | 18 | 131072, 131072 | 0, 0 | 0, 0 |
| 1000, 1000 | 18 | 131078, 131065 | 2217, 1879 | 0.008983152841, 0.008983152804 |
| 1838.3375, 7959.6125 | 18 | 131084, 131019 | 103, 3824 | 0.016514066736, 0.071502397085 |
| −12.5, 250.03 | 18 | 131071, 131070 | 3761, 1493 | −0.000112289411, 0.002246057704 |
| 1838.3375, 7959.6125 | 10 | 512, 511 | 192, 3263 | as above |

### 5.5 Precision and zoom

- Every vector archive declares `encoding.quantum_um`. For molecule layers it MUST be at most 0.1 µm. (With extent 4096 this means a max zoom of 17 or more: the quantum is 0.149 µm at z16 and 0.075 µm at z17. A lower max zoom needs a larger extent.)
- All molecule and molecule-bin archives of one sample MUST share one max zoom and one extent.
- Every raster archive declares `native_pixel_um` and `pixel_um_at_maxzoom`, which MUST equal `2H / (tile.size · 2^tile.maxzoom)`, so that storage below native resolution is visible.

## 6. The embedded block

Every archive that claims `canonical/1` MUST carry a `csdf` key in its PMTiles metadata JSON, beside the TileJSON keys. `vector_layers` MUST remain for both MVT and MLT archives, and its layer `id` MUST equal the block's `tile_layer`. The block SHOULD stay under 64 KB and MUST NOT contain feature lists, colour tables, command lines, or absolute paths.

If a fact appears in both the block and the manifest, the block governs decoding and a validator checks that they agree.

### 6.1 Keys for all archives

| Key | Req. | Content |
|---|---|---|
| `csdf_version` | MUST | |
| `layer_type` | MUST | section 2 |
| `conforms_to` | MUST | the asset's classes |
| `asset_id` | MUST | the id under which manifests list this archive. A shared archive has the same id in every manifest that references it. |
| `coordinate_system` | MUST | `{name, kind, unit, axes, y_direction?, wire}` as in section 5 |
| `bounds` | MUST | `[xmin, ymin, xmax, ymax]`: bounding box of this archive's own content (tile features, or the image footprint), in the units of `coordinate_system`: micrometres for `micron`, embedding units for an embedding system (hence no `_um` suffix) |
| `tile` | MUST | `{type, minzoom, maxzoom, size?}`: the same object as the asset's `tile` (4.4). `type` is `mvt`, `mlt`, `png` or `webp`; the zooms equal those of the PMTiles header; `size` (tile edge in pixels) is MUST for rasters and absent for vectors. |
| `generator` | MUST | `{name, version, commit?}` |
| `dataset_id` | MAY | informational only. A validator MUST NOT fail on a mismatch (archives are copied, renamed and shared between datasets). |
| `dialect`, `embedded` | legacy | section 3.5 |

### 6.2 Keys for vector archives

| Key | Req. | Content |
|---|---|---|
| `tile_layer` | MUST | name of the layer inside the tiles |
| `geometry` | MUST | `Point`, `Polygon` |
| `tile_feature_count` | SHOULD | distinct tile features at full detail, or `null` |
| `encoding` | MUST | `{extent, quantum_um}`: the tile extent (4096 unless stated) and the coordinate quantum at `tile.maxzoom` in micrometres (`null` for an embedding system). The tile format and zoom range are in `tile` (6.1), not here. |
| `id` | MUST | `{kind}`: `none`, `opaque` (present, meaning not defined; readers MUST NOT interpret it; valid in any archive, canonical ones included), `row-index` (0-based row of the source table, below 2^53), `hex-axial-52` (section 7.3) |
| `columns` | MUST | one entry per attribute not covered by a family |
| `column_families` | MAY | patterned attribute groups (6.4) |
| `lod` | MUST | 6.5 |

Every attribute that occurs in the tiles MUST be declared, by a column or by a family.

### 6.3 Columns

`{name, role, type, nullable, unit, description?, scale?, offset?, references?, absent_means?, null_values?}`

- `role` (open vocabulary): `feature_name`, `count`, `cell_id`, `z`, `quality`, `label`, `label_probability`, `refit_label`, `refit_probability`, `grid_q`, `grid_r`, `grid_row`, `grid_col`, `bin_id`, `center_x`, `center_y`, `sample`, `extra`, `reserved`.
  - `reserved` marks an attribute that carries no information (for example the empty `K1`/`P1` that some writers emit in molecule-bin archives). Readers MUST ignore it.
- **Readers MUST locate attributes by `role` (and, for families, by `model_layer`, `model` and rank or factor), not by name.** Canonical names (section 7) are a rule for writers.
- `type` is the stored type, that is, the type of the value `q` found in the tile: `string`, `bool`, `int32`, `int64`, `uint8`, `uint16`, `uint32`, `float32`, `float64`. When `scale` is given, the stored value is an integer and the value it stands for is the real number `q·scale + offset` (see "Scaled values" below); `type` still names the integer.
  - In MVT, a numeric stored type MAY use any numeric wire type that represents the value exactly; readers MUST accept any of them. Negative integers MUST use `sint_value` or `int_value`.
  - In MLT, a column has one physical type for the whole archive.
  - Under `canonical/1` a column MUST NOT mix strings and numbers.
- `unit` is a UDUNITS name (`micrometer`, `1`) or `null`. It MUST be present.
- Scaled values: when `scale` is given, the stored value `q` is an integer and the value is `q·scale + offset` (`offset` defaults to 0). For probabilities stored as `uint8`, `scale` MUST be `1/255` (written `0.00392156862745098`) and readers SHOULD compute `q/255`. Writer requirement: `q = floor(255·p + 0.5)`. The rounding cannot be checked from the output and is covered by the writer conformance tests of the implementation plan (section 3).
- Null: tiles have no null value. **An absent attribute is null.** `absent_means` (`unassigned`, `not_applicable`, `below_threshold`, `unknown`) says how to read it. Under `canonical/1`, sentinel strings such as `NA`, `UNASSIGNED` or `-1` MUST NOT be written. `null_values` (a list of sentinels to read as null) is allowed only with `dialect`.
- `references` is `{asset, column}` (a table column holding the same key) or `{segmentation}`. Asset ids resolve in the manifest that lists the archive, then in its `part_of` root.

### 6.4 Column families

Two families exist in 1.0.

**Ranked labels** (per-molecule factor assignments):

```
{"family": "label_rank", "model_layer": "<molecule-label layer id>", "model": "<model id>", "k": K, "top_k": n,
 "index":       {"name_pattern": "<prefix>_K{rank}", "type": "int32"},
 "probability": {"name_pattern": "<prefix>_P{rank}", "type": "uint8", "scale": 0.00392156862745098},
 "p_compaction": null}
```

- `{rank}` runs from 1 to `top_k`. The index is the 0-based factor.
- For each rank, the index and probability attributes MUST be both present or both absent. Rank 1 is present on every labelled record. A rank above 1 is absent when its stored probability would be 0.
- A record with no rank-1 attributes is unlabelled.
- `probability.type` MAY be `float32` (then without `scale`).
- `p_compaction` MUST be `null` under `canonical/1`. For the `punkst` dialect it is `{"rank1_omitted_if_ge": 0.999999, "rank_n_dropped_if_lt": 0.0001}`: a present index with an absent rank-1 probability then means probability 1.

**Sparse weights** (per-hexagon or per-cell factor weights):

```
{"family": "weight", "model": "<model id>", "k": K,
 "name_pattern": "{factor}", "type": "float32", "absent_below": 0.0001}
```

- One attribute per factor, named by `name_pattern` with `{factor}` in `0..K-1`. An absent attribute means a weight below `absent_below`, read as 0.
- With a scaled integer type, `absent_below` MUST equal `scale/2`.

### 6.5 Level of detail

```
"lod": {"method", "nested", "complete_from_zoom", "cap": {"type", "value"},
        "per_zoom": [{"z", "tile_features", "fraction"}], "provenance"}
```

| Key | Req. | Content |
|---|---|---|
| `method` | MUST | How tile features are thinned at low zoom, and nothing else: `none` (every zoom complete), `random-priority` (each tile feature has a fixed random priority; a tile keeps the lowest), `drop-densest`, `unknown` |
| `complete_from_zoom` | MUST | lowest zoom from which every tile feature is present with all attributes |
| `nested` | SHOULD | `true` when the tile features at zoom z are a subset of those at z+1; `null` if unknown |
| `cap` | SHOULD | `{type: "tile_features" | "bytes", value}` per tile, or `null` |
| `per_zoom` | SHOULD | tile features stored and fraction of `tile_feature_count`, per zoom |
| `provenance` | MUST | `writer` (reported by the tile writer), `counted` (by decoding), `assumed` |

How a polygon that crosses a tile edge is stored is a separate fact. Polygon archives MUST add, inside `lod`, `duplication`: `"clipped"` (cut at tile edges, with a buffer) or `"whole-feature"` (stored whole in every tile it touches), and `dedupe_by`: what identifies one feature across tiles — a role name, a list of role names, or `"id"` (the tile feature id).

Readers that need complete data MUST read at or above `complete_from_zoom`.

### 6.6 Keys for raster archives

| Key | Req. | Content |
|---|---|---|
| `tile` | MUST | the common key of 6.1, here with `type` `png` or `webp` and with `size` |
| `native_pixel_um`, `pixel_um_at_maxzoom` | MUST | numbers; `native_pixel_um` MAY be `null` when unknown; `pixel_um_at_maxzoom` as in 5.5 |
| `resampled` | MUST | `true` unless max-zoom pixels coincide with source pixels |
| `pixel_origin` | MUST | `"corner"` or `"center"`: how the source grid was georeferenced |
| `lossy` | MUST | `true` for lossy tile codecs |
| `value_encoding` | MUST | section 7.7 |
| `channels` or `palette` | MUST | section 7.7 (`channels` for `raster-image`, `palette` for `raster-label`) |
| `intensity_preserved` | MUST for `raster-image` | boolean, section 7.7 |
| `label_resampling`, `exact` | MUST for `raster-label` | section 7.7 |

## 7. Layer schemas

The names in this section are the canonical names (`canonical/1`). Under `described/1` the same roles are required, under whatever names the block declares.

### 7.1 Molecules (`molecule/1`)

Point layer named `molecules`. Block keys beyond section 6: `record_type`, `bin_um`, `jitter_um` (as in 4.5).

| Attribute | Type | Role | Rule |
|---|---|---|---|
| `gene` | string | `feature_name` | MUST. Equals `name` in the features table. |
| `count` | int32 | `count` | MUST on every record, including 1. |
| `cell_id` | string | `cell_id` | MAY. Absent means not assigned to a cell. `references: {segmentation}` MUST name the segmentation. |
| `<prefix>_K<r>`, `<prefix>_P<r>` | family | `label_rank` | One family per molecule-label layer. `<prefix>` is the layer id. |
| `z` | declared | `z` | MAY |
| `qv` | declared | `quality` | MAY |
| others | declared | `extra` | Pass-through source columns. |

- Writers SHOULD store probabilities as `uint8` and SHOULD store floating-point pass-through columns as scaled integers (for example 0.1 µm steps), because unique float values dominate tile size (README, measurements).
- The archive MUST be complete at its max zoom.

### 7.2 Molecules by feature bin (`molecule-bin/1`)

A numbered family of point archives, each holding the molecules of a group ("bin") of features, so that a client can fetch one feature without reading all molecules. Features are grouped by descending count into bins of similar molecule totals.

- Layer `molecules`; the only attributes that carry information are `gene` and `count`. No cell, label or pass-through attributes. Columns declared with role `reserved` (the empty `K1`/`P1` that the punkst point writer emits until it has a path without a factor source) are allowed under `canonical/1`, with a validator warning (CSDF-T013); they are the one exception to the canonical attribute names (CSDF-T008).
- Each part's block states `feature_bin` (the part key).
- The feature-to-bin map is the `bin` column of the features table.
- The asset MUST declare `derived_from` the molecule asset, when one exists.
- Same max zoom and extent as the molecule archive (5.5). Complete at max zoom.

### 7.3 Hexagons (`hexagon/1`)

Polygon layer named `hexagons`. Block keys: `model`, `k`, `grid`, `overlap`.

| Attribute | Type | Role | Rule |
|---|---|---|---|
| `hex_q`, `hex_r` | int32 | `grid_q`, `grid_r` | MUST. Axial grid coordinates. |
| `topK` | int32 | `label` | factor with the largest weight |
| `topP` | float32 | `label_probability` | its weight |
| `"0"` .. `"K-1"` | family | `weight` | sparse; `absent_below` 0.0001 |

- A hexagon is identified by (`hex_q`, `hex_r`). Readers MUST merge clipped pieces by that pair and MUST NOT rely on the tile feature id unless `id.kind` is `hex-axial-52`.
- `hex-axial-52`: id = `(hex_q + 2^25) · 2^26 + (hex_r + 2^25)`, requiring `|hex_q|, |hex_r| < 2^25`. The value is below 2^52 and safe as a JavaScript number. New writers SHOULD use it; a writer that cannot yet produce it declares `opaque`, which is valid under `canonical/1`.
- `grid` is `{type: "hex", orientation: "pointy" | "flat", width_um, origin_um: [x0, y0], axial_to_center_um: [[a, b], [c, d]]}`. The centre of a hexagon is `x = x0 + a·hex_q + b·hex_r`, `y = y0 + c·hex_q + d·hex_r`. `width_um` is the flat-to-flat width.
  - For the pointy-top grid written by punkst (side `s = width/√3`, origin 0,0): `[[w, w/2], [0, w·√3/2]]`.
  - A validator checks on sampled tiles that the computed centre lies inside the polygon.
- `overlap` is `"none"` or `"overlapping"` (hexagon sets that overlap by design MUST say so), or `"unknown"` when upgraded.
- `lod.duplication` is `"clipped"` for the punkst writer; `dedupe_by` is `["grid_q", "grid_r"]`. `lod.method` is `none` when every zoom holds all hexagons.

### 7.4 Cell points (`cell-point/1`) and cell boundaries (`cell-boundary/1`)

Point layer named `cells`; polygon layer named `boundaries`. One archive pair per cell model in 1.0. Block keys: `model`, `k`, `segmentation`, `entity` (`cell` or `nucleus`); boundaries add `rings`: `exterior-only`, `with-holes` or `multipolygon`.

| Attribute | Type | Role | In | Rule |
|---|---|---|---|---|
| `cell_id` | string | `cell_id` | both | MUST |
| `topK` | int32 | `label` | both | assigned cluster of the model. Absent means unclustered. |
| `maxK` | int32 | `refit_label` | both | MAY. Factor with the largest refitted weight (`--cell-fit`). It can differ from `topK`. |
| `maxP` | float32 | `refit_probability` | both | MAY |
| `"0"` .. `"K-1"` | family | `weight` | points | MAY, sparse |
| `count` | int32 | `count` | points | MAY. Molecules in the cell. |

- Boundaries are stored whole in every tile they touch: `lod.duplication: "whole-feature"`.
- `dedupe_by` is `"cell_id"` when each cell has exactly one shape. When a cell can have several shapes (for example several nuclei), the tile feature id MUST be a `row-index` and `dedupe_by` MUST be `"id"`.

### 7.5 Square bins (`bin/1`)

Polygon layer named `bins`, for bin pitches of 8 µm and above. Block keys: `model`, `k`, `grid`.

- Attributes: `barcode` (string, role `bin_id`), `topK` (int32, `label`), and MAY `array_row`, `array_col` (int32, `grid_row`, `grid_col`).
- Rings MUST be closed.
- `grid` is `{type: "square", pitch_um, grid_to_um: [[a, b, tx], [c, d, ty]]}`: the affine from (`array_col`, `array_row`) to the bin centre in `micron`. It covers rotated and reflected grids.
- Bins finer than 8 µm MUST NOT be written as polygon layers. They are carried by the molecule layer with `record_type: "bin"`.

### 7.6 Embedding tiles (`embedding-tiles/1`, optional)

Layer type `embedding-tiles`: a point layer whose tile layer is named `embedding`. The block's `coordinate_system` is the embedding system with a declared `wire.mapping` (5.4); `bounds` is in embedding units and `encoding.quantum_um` is `null`.

- Attributes: `topK` (int32, `label`), the unit key (`cell_id`; or `hex_q` and `hex_r`; or `barcode`), and MAY `sample` (string, role `sample`).
- Max zoom SHOULD be at most 10.
- Upgraded archives declare `wire.mapping.type` as `"lonlat-degrees"` (`lon = sx·a0 + ox`, `lat = sy·a1 + oy`, in degrees) or `"unknown"`.

### 7.7 Rasters

**`raster-image/1`** — pictures: stains, H&E, molecule density.

- `value_encoding`: `rgb`, `rgba`, `gray`, `colorized-rgba` (one source channel tinted and stored as RGBA), `density-mono` (molecule density).
- `channels`: list of `{name, source_channel, color, source_dtype, scaling: {method, lower, upper, quantile, transparent_below}}` with `null` for what does not apply. The rendering settings MUST be recorded: original intensities cannot be recovered from a display raster.
- `intensity_preserved`: `false` for all encodings in 1.0.

**`raster-label/1`** — a categorical raster of a model (FICTURE pixel factors).

- `value_encoding`: `palette-rgb` (each pixel painted with its factor's colour).
- `palette`: `{model, factors_asset}`; the colours are those of the factors table at the time of writing.
- Tiles MUST use a lossless codec.
- `label_resampling`: `{maxzoom: "nearest", overviews: "average" | "mode"}`.
- `exact`: `false` whenever `resampled` is `true` or overviews are averaged. A label raster is then a picture of the labels, not the labels. The only exact carriers of pixel-level results are the molecule label attributes and the pixel table (8.8).

### 7.8 FICTURE pixel-level results

One decode of a model is published in up to three forms, each declared under the model: a `molecule-labels` layer (label attributes on molecules), a `pixel-raster` layer, and optionally a pixel table. The first two are entries of the model's `layers`. The pixel table is not a tile layer: it is an entry of the model's `tables` with `role: "pixel-table"`, `source: "decode"` and `layer` set to the molecule-label layer id (4.7). The manifest `decode` object of each layer states the mode, pixel size and parameters.

## 8. Sidecar tables

Format rule: tables that a browser reads at start-up or that scale with features or factors are TSV (gzip when large). Tables that scale with cells, molecules, pixels or matrix entries are Parquet (zstd, explicit column names, no pandas index columns). Column names are lower snake case, with two exceptions: columns named by a factor number (`0` .. `K-1`), and columns that embed an id after a double underscore (`label__<model>`), where the id is written verbatim, hyphens included (`label__t12-f12`). The factor key is always `factor` (integer, 0-based).

Every Parquet table carries a file metadata key `csdf` whose value is a JSON object `{csdf_version, table, ...}`; `table` is `cells`, `matrix`, `embedding` or `pixels`, and the further keys are listed per table.

### 8.1 Features — `tables/features.tsv.gz` (`tables/1`, MUST)

| Column | Type | Content |
|---|---|---|
| `name` | string | key; equals the `gene` attribute |
| `feature_id` | string | stable id (e.g. Ensembl), may be empty |
| `feature_type` | string | `gene`, `control_probe`, `control_codeword`, `blank`, `intergenic`, `protein`, `other` |
| `count` | int | molecules of this feature in the sample |
| `bin` | int | molecule-bin part key; empty if the feature is not tiled |
| `in_model` | 0/1 | used for model fitting |
| `excluded` | string | empty, or the reason the feature was removed at ingest (then `count` is the removed count) |

Manifest `counts.features` is the number of rows with an empty `excluded`.

### 8.2 Factors — `tables/<model>.factors.tsv` (`tables/1`, MUST per model)

One row per factor, `0..K-1`, including factors with no units.

| Column | Content |
|---|---|
| `factor` | key |
| `name` | display name; defaults to the factor number |
| `color` | `#RRGGBB` |
| `weight`, `n_units` | share of the model, and number of units (hexagons, cells) assigned |
| `top_features` | comma-separated |
| `name_source` | `none`, `manual`, `ai`, `source` |
| `name_status` | `none` (no name beyond the factor number), `draft`, `approved` — the same values as the model's `annotation.status` |
| `source_label` | original label when the source used strings |

`tables/<model>.annotation.json` (role `annotation`) holds the evidence behind AI names: `{annotator: {type, model, prompt_version}, created, tissue, organism, per_factor: [{factor, name, confidence, key_features, rationale, alternatives}]}`.

### 8.3 Model tables (`tables/1`)

| Table | Columns |
|---|---|
| model matrix `tables/<model>.model.tsv.gz` | `feature`, then `0` .. `K-1` |
| pseudobulk `tables/<layer>.pseudobulk.tsv.gz` | `feature`, then `0` .. `K-1` |
| differential expression `tables/<owner>.de.tsv.gz` | `feature`, `factor`, `chi2`, `pval`, `log10pval`, `fold_change`, `feature_total`. `log10pval` is authoritative (`pval` underflows). |
| factor statistics `tables/<layer>.factor-stats.tsv` | `factor`, `weight`, `n_units`, `top_features` |
| heatmap `tables/<model>.heatmap.tsv` | `factor`, then one column per compared factor of another model |

### 8.4 Cells — `tables/<segmentation>.cells.parquet` (`cell-table/1`)

`cell_id` string (key, unique); `x`, `y` float32 (µm); `area_um2` float32?; `n_molecules` int32?; `n_features` int32?; and per cell model `label__<model>` int32?, `refit_label__<model>` int32?, `refit_p__<model>` float32?. File metadata key `csdf` = `{csdf_version, table: "cells", segmentation}`.

### 8.5 Cell-by-feature matrix — `tables/<segmentation>.matrix.parquet` (`cell-matrix/1`, optional)

Long sparse form: `feature` string (dictionary-encoded), `cell_id` string (dictionary-encoded), `value` int32 or float32. Rows MUST be sorted by `feature`, then `cell_id`. Row groups of at most 131,072 rows; column statistics and the page index written. File metadata `csdf` = `{csdf_version, table: "matrix", segmentation, count_semantics: "raw" | "normalized"}` (`count_semantics` as in 4.5). The asset has role `cell-matrix` and is named by the segmentation's `matrix` key.

A companion `tables/<segmentation>.matrix.index.tsv` (`feature`, `first_row`, `n_rows`, `first_row_group`, `last_row_group`) lets a client read one feature with range requests. It is an asset of its own, with role `cell-matrix-index`, class `cell-matrix/1` and media type `text/tab-separated-values`, named by the segmentation's `matrix_index` key (4.6).

The layout parameters are provisional until measured (implementation plan, benchmark B5).

### 8.6 Embeddings — `tables/<embedding>.embedding.parquet` (`embedding-table/1`)

`unit_id` string (`cell_id`, barcode, or `"<hex_q>_<hex_r>"`); `hex_q`, `hex_r` int32 (hexagon units); `sample` string (shared embeddings); `dim1`, `dim2` float32 (the axes of the `embedding:<id>` system, 5.1); `label` int32?; `label_probability` float32?; `priority` uint16. Rows MUST be sorted by `priority`, so that any prefix is a uniform subsample. File metadata `csdf` = `{csdf_version, table: "embedding", embedding, method, unit}`.

### 8.7 Provenance — `provenance/run.json`

The resolved run configuration with local paths removed, tool versions, and the import plan when the data were imported.

### 8.8 Pixel table — `tables/<layer>.pixels.parquet` (`pixel-table/1`, optional)

`x`, `y` float32 (pixel centre, µm); `k1` .. `kn` int16; `p1` .. `pn` float32; sorted by max-zoom tile; file metadata `csdf` = `{csdf_version, table: "pixels", model_layer, pixel_um, top_k}`. The asset has role `pixel-table` and is referenced from the model's `tables` (4.7, 7.8).

## 9. Multi-sample datasets (`multi/1`)

```
<root>/cartoscope.json            kind "multi": samples[], joint models, shared assets
<root>/tables/...  <root>/*.pmtiles     shared tables and shared embedding tiles
<root>/<sample dir>/cartoscope.json     kind "sample", part_of {id, href: "../cartoscope.json"}
```

- The root manifest lists every sample with `{id, key, href}`. Sample ids are explicit; they are not derived from directory names.
- Shared assets are stored once, in the root. The root lists them with `scope: "shared"`. A sample manifest that uses a shared asset lists it under the **same asset id**, with `scope: "shared"` and an `href` beginning with `../`. Asset ids are unique within one manifest. A sample manifest MUST NOT use the id of a root asset for a different file (two samples may both have a `genes-all`).
- A model fitted jointly has `fit_scope: "joint"` in the root and in every sample, with the same `id`, `k` and `factors` asset. Each of its tables states `scope`: `shared` for tables computed over all samples, `sample` for per-sample tables.
- Each sample has its own features table (per-sample `count`); the `bin` column MUST be identical across the samples of one root.
- A sample dataset is not self-contained when it references shared assets. Tools that copy, upload or validate a sample MUST follow `part_of` and include the root manifest and the referenced shared assets.
- The root manifest has no `extent_um` and no `counts`; it MAY carry `coordinate_systems` and `transformations` as empty lists.

## 10. Validation rules

Severity E (error: not conformant) or W (warning). Rule ids are stable; retired ids are not reused. Every rule is written as an assertion: the validator reports the rule when the assertion is false.

Every MUST of this document that can be checked from a finished dataset has a rule here. Two requirements cannot be checked from the output and are instead writer conformance tests in the implementation plan (section 3): storing the forward image matrix as declared (5.2), and the rounding of quantized probabilities (6.3).

| Id | Sev. | Rule |
|---|---|---|
| CSDF-M001 | E | `cartoscope.json` parses and validates against the manifest schema for its major version. |
| CSDF-M002 | E | `format` is `csdf`; `csdf_version` major is supported. |
| CSDF-M003 | E | Every class in `requires` is known to the validator. |
| CSDF-M004 | W | `id` equals the directory name. |
| CSDF-M005 | E | Ids match their patterns and are unique within their kind. |
| CSDF-M006 | E | Every id referenced (assets from models, layers, embeddings, basemaps, segmentations, defaults, provenance) exists. |
| CSDF-M007 | E | Each model has a factors table with exactly `k` rows, `factor` = 0..k-1. |
| CSDF-M008 | E | Kind `sample`: exactly one `samples` entry; `extent_um` and `counts` present. |
| CSDF-M009 | W | When a legacy catalog is present, `provenance.legacy_catalog` is given and its `sha256` matches the catalog on disk. |
| CSDF-M010 | E | No legacy catalog is present in a dataset in which an asset claims `canonical/1`. |
| CSDF-M011 | E | No class name in `requires` or `conforms_to` ends in `-dev` (3.1). |
| CSDF-M012 | E | At most one asset carries each of the roles `molecules`, `molecules-by-feature-bin`, `features` and `overview` (4.4). |
| CSDF-M013 | E | No `cell-boundary` layer names a segmentation whose `geometry_kind` is `centroid` or `placeholder_radius` (4.6). |
| CSDF-M014 | E | Each layer's `kind` matches the `layer_type` of its asset (table in 4.7); each model table of role `pixel-table` has `source: "decode"` and a `layer`. |
| CSDF-M015 | E | Each basemap gives exactly one of `asset` and `variants` (4.9). |
| CSDF-M016 | E | Kind `multi`: `requires` contains `multi/1` and every `samples[]` entry has `href`. A manifest with `part_of` also lists `multi/1` (3.2, 4.3). |
| CSDF-A001 | E | Every `href` is relative, has no scheme, and uses `..` only as allowed in 4.4. |
| CSDF-A002 | E | Every referenced file exists. |
| CSDF-A003 | E | `bytes` and `checksum` match the file (W when the checksum is absent in an upgraded dataset). |
| CSDF-A004 | E | `media_type`, `layer_type` and PMTiles header tile type agree with `conforms_to` (`mvt/1` ↔ type 1 and `format: "pbf"`; `mlt/1` ↔ type 6 and `format: "mlt"`). |
| CSDF-A005 | W | Every file in the dataset directory is referenced by the manifest, or is `README.md`, or is the legacy catalog or one of its tables (4.1). |
| CSDF-A006 | W | `content_id` matches the asset checksums. |
| CSDF-A007 | E | A `molecule-bin` asset lists the molecule asset in `derived_from` when a molecule asset exists (7.2). |
| CSDF-C001 | E | Exactly one `physical` system named `micron` with unit `micrometer`; `wire.mapping` is scale 1, offset 0. |
| CSDF-C002 | E | `y_direction` is present; it is `unknown` only when `provenance.upgraded` is `true`. |
| CSDF-C003 | E | Each `image:<id>` system names a basemap id, has `pixel_origin`, and has a transformation to `micron`. |
| CSDF-C004 | E | Molecule and molecule-bin archives of a sample share max zoom and extent. |
| CSDF-C005 | E | Molecule `encoding.quantum_um` ≤ 0.1. |
| CSDF-C006 | E | Tissue-space archives only (not applied when `coordinate_system.kind` is `embedding`): header bounds, converted by 5.4, lie within `bounds` grown by one max-zoom quantum; and `bounds` lies within `extent_um` grown by a margin of `grid.width_um` (hexagon), `grid.pitch_um` (bin), or one max-zoom quantum (all other layer types). |
| CSDF-C007 | W | Raster `pixel_um_at_maxzoom` does not exceed `native_pixel_um` (otherwise the image is stored below native resolution). |
| CSDF-C008 | E | Raster `pixel_um_at_maxzoom` equals `2H / (tile.size · 2^tile.maxzoom)` to six significant digits (5.5). |
| CSDF-T001 | E | An archive claiming `canonical/1` has an embedded block; one claiming only `described/1` has an embedded block or a manifest `tile_schema`. |
| CSDF-T002 | E | The block has all required keys for its layer type. |
| CSDF-T003 | E | Block and manifest agree on `asset_id`, `layer_type`, `conforms_to` and `tile`; `tile` agrees with the PMTiles header (tile type, min and max zoom). |
| CSDF-T004 | W | Block `dataset_id`, when present, equals the manifest `id`. |
| CSDF-T005 | E | Neither the block nor the rest of the metadata contains an absolute path or a `generator_options` key. |
| CSDF-T006 | E | (deep) Every attribute found in sampled max-zoom tiles is declared; every non-nullable column is present on every tile feature. |
| CSDF-T007 | E | (deep) Sampled values fit the declared stored type; no string/number mix under `canonical/1`. |
| CSDF-T008 | E | (deep) `canonical/1`: the tile layer name and the attribute names are those of section 7, except columns declared with role `reserved`; no sentinel strings. |
| CSDF-T009 | E | (deep) `label_rank`: index and probability of a rank are both present or both absent; indices lie in 0..k-1. |
| CSDF-T010 | E | (deep) Hexagons: the centre computed from `grid` lies inside the polygon. |
| CSDF-T011 | E | `lod.method` and `lod.complete_from_zoom` present; `complete_from_zoom` ≤ max zoom for molecule archives. |
| CSDF-T012 | W | `lod.per_zoom` is present and `lod.provenance` is not `assumed`. |
| CSDF-T013 | W | No column has role `reserved`. |
| CSDF-T014 | E | (deep) `feature_name` values of sampled tiles occur in the features table. |
| CSDF-T015 | E | `raster-label/1` tiles use a lossless codec. |
| CSDF-T016 | E | Legacy-only fields (a non-null `p_compaction`, `null_values`, type `int-or-string`, a `wire.mapping.type` other than `scale-offset`) appear only together with `dialect`, and never in an asset claiming `canonical/1`. |
| CSDF-T017 | E | The metadata of a vector archive has `vector_layers`, and its layer `id` equals the block's `tile_layer` (6). |
| CSDF-T018 | E | A `weight` family with a scaled integer type has `absent_below` equal to `scale/2` (6.4). |
| CSDF-T019 | E | `cell-boundary`: `dedupe_by` is `"cell_id"` or `"id"`, and with `"id"` the `id.kind` is `row-index`. (deep) With `"cell_id"`, no two tile features of one sampled tile share a `cell_id` (7.4). |
| CSDF-T020 | E | No `bin` archive has `grid.pitch_um` below 8 (7.5). |
| CSDF-T021 | W | The block is at most 64 KB (6). |
| CSDF-T022 | E | The block holds no feature list and no colour table: no array of more than 1,024 strings, and no key named `features`, `genes` or `colors` (6). |
| CSDF-T023 | E | Polygon archives declare `lod.duplication` and `lod.dedupe_by` (6.5). |
| CSDF-S001 | E | Tables have the required columns with the stated names. |
| CSDF-S002 | E | `features.name` is unique; `bin` values are part keys of the molecule-bin asset. |
| CSDF-S003 | E | `factors.color` matches `#RRGGBB`. |
| CSDF-S004 | E | `cells.cell_id` is unique; `rows` equals the segmentation's `n_cells`. |
| CSDF-S005 | W | `molecule_link.matched_fraction`, when given, is at least 0.95. |
| CSDF-S006 | E | The matrix is sorted by `feature`, then `cell_id`; the embedding table is sorted by `priority` (8.5, 8.6). |
| CSDF-X001 | E | Kind `multi`: every `samples[].href` resolves to a manifest whose `part_of.id` is the root id. |
| CSDF-X002 | E | A shared asset has the same id, `bytes` and `checksum` in the root and in each sample that lists it. |
| CSDF-X003 | E | A joint model has the same `k` and `factors` asset in the root and in each sample. |
| CSDF-X004 | E | The `bin` column of the features tables is identical across samples of one root. |
| CSDF-P001 | W | (remote) Every referenced asset is present and matches the manifest whenever the manifest is newer than the asset (otherwise the publication order of 4.4 was not respected). |

"(deep)" rules decode sampled tiles and run only with `validate --deep`.

## Annex A. Describing legacy archives

Role maps that an upgrader writes into `tile_schema` (L1) or the block (L2).

| Dialect and layer | Declared mapping |
|---|---|
| `punkst` molecules | layer `genes_all`; `gene` → `feature_name`; `ct` → `count`; `cell_id` → `cell_id` with `null_values: ["UNASSIGNED"]`; `<decode_id>_K<r>`/`_P<r>` → `label_rank` with `probability.type: "float32"` and the punkst `p_compaction`; other columns → `extra`; `lod.method: "random-priority"`, `provenance: "assumed"` |
| `punkst` molecule bins | as above; bare `K1`, `P1` → `reserved` |
| `pmpoint` molecules | layer `<stem>_molecules`; `count` → `count`; `p_compaction: null` |
| `tippecanoe` molecules | `count` → `count`; `lod.method: "drop-densest"`; `per_zoom` from `strategies` |
| `punkst` hexagons | `hex_q`, `hex_r`, `topK`, `topP`, digits → `weight`; `id.kind: "opaque"`; `grid` from `polygon_source.parameters` (`hex_grid_dist_scaled` → `width_um`, `hex_orientation`), origin 0,0 and the matrix of 7.3 for that punkst version |
| `tippecanoe` hexagons | `lon` → `center_x`, `lat` → `center_y` (they hold micrometres); no `grid_q`/`grid_r`; `id.kind: "opaque"`; `lod.method: "drop-densest"`, `complete_from_zoom` = max zoom |
| cells (tippecanoe) | `topK` → `label` with `type: "int-or-string"`, `null_values: ["NA", ""]` |
| boundaries | `topK`, `maxK` → `label`, `refit_label` with `type: "int-or-string"`, `null_values: ["NA", ""]` |
| squares | found under `pmtiles.boundaries` with `square_id`; described as layer type `bin`; `barcode` → `bin_id` |
| UMAP | `factor_id` → `label` with `type: "int-or-string"`; `wire.mapping.type: "lonlat-degrees"`, scale 1 and offset 0 for hexagon UMAPs, `"unknown"` where the importer rescaled |
| rasters (`punkst-raster`, `geotiff2pmtiles`) | `value_encoding` from the layer kind; `native_pixel_um: null`; channels unknown |

Legacy catalog shapes the upgrader MUST handle: `assets.factors` as list or map; `hex`, `hex_coarse`, `hex_fine` (three hexagon layers with ids `<model id>`, `<model id>-coarse`, `<model id>-fine` and `legacy_keys.pmtiles_key` set; `proj_id` and `raw_pixel_col` kept in the model's `legacy_keys`; `hex_fine` gets `overlap: "overlapping"`); datasets without `genes_all` (molecule-bin asset only); `de`/`info`/`post` whose meaning depends on single- or multi-sample context (mapped to explicit `role`, `source`, `scope`).

## Annex B. About the examples

`examples/manifest.single.example.json` describes the real Xenium kidney run (`xenium-human-kidney-igan-bull2024-20261208-cellfit-rep1`) as it would look after a canonical re-run. Ids, extent, counts, K values, file names, the 50 bin row counts, and zoom ranges are those of the real output. `bytes` of PMTiles are the sizes of the current legacy files and will change; `bytes` of new tables are illustrative; checksums are placeholders of the right form; `created`, `generator`, `biology` ontology ids and `n_molecules_excluded` are illustrative. For the two cell UMAPs (`cartloader-umap`, `xeniumranger-umap`) the number of points was not counted: the embedding `n` is `null` and the assets have no `rows`. `examples/manifest.multi.example.json` (the root) and `examples/manifest.multi.sample.example.json` (one of its two samples) are synthetic; they declare no embedding coordinate system because their one embedding has a table only. In the PMTiles metadata examples, `bounds` of the molecule and hexagon archives and the `lod.cap` are illustrative (the hexagon `bounds` reaches past `extent_um` by less than one hexagon width, as rule CSDF-C006 allows); the per-zoom counts are those measured on the current archive.

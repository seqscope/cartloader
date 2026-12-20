# Supported Platforms & Inputs

`run_together`'s one-command convenience comes from **platform profiles**. Each profile assumes that a sample is delivered in its platform's **standard output format**: the vendor's files, under their standard names, unpacked, in one folder (or, for Stereo-seq, sharing one name stem). If your files came from somewhere else (GEO, Zenodo, a collaborator) and were renamed, flattened, packed or converted, either rebuild the standard layout (usually a few `ln -s` commands) or name the files individually where the platform allows it. Each platform page has an **Expected Input** section with the exact layout, the file contents and these remedies; the tables below link to each one.

For the profile mechanics (input modes, the canonical config, layer merging), see [Specifying Inputs](./run_together_inputs.md).

Two terms used in the table: a **MEX** directory is a count matrix in the 10x Matrix Market format, three gzipped files `barcodes.tsv.gz`, `features.tsv.gz` and `matrix.mtx.gz`; a **role** is the kind of input a file supplies (`transcript`, `xy` for cell centroids, `boundaries`, `clusters`, `mex`, ...), and is also the name of its sample-sheet column ([How the Pipeline Works](../vignettes/concepts.md#basic-terms)).

---
## Every technology at a glance { #technologies }

One row per technology named in the [CartoScope ecosystem figure](../index.md#ecosystem-overview). The route is one of:

- **dedicated profile**: `--platform <name>` selects a built-in profile for the vendor's standard output;
- **preset through generic**: `--platform generic` plus an `sge_convert` ingest preset (`ingest.sge_platform`) that knows the table's column names;
- **generic table**: `--platform generic`, and you name the columns and the coordinate unit yourself;
- **not supported**: `run_together` cannot run it.

| Technology | Type | Route | `--platform` (preset) | Guide | Expected Input | Example data in the guide |
|---|---|---|---|---|---|---|
| 10x Xenium | imaging | dedicated profile | `10x_xenium` | [Xenium](../vignettes/subregion_tutorials/xenium.md) | [Xenium](./platforms/xenium.md#expected-input) | yes |
| MERFISH (Vizgen MERSCOPE) | imaging | dedicated profile | `merfish` | [MERSCOPE](../vignettes/subregion_tutorials/merscope.md) | [MERSCOPE](./platforms/merscope.md#expected-input) | yes |
| 10x Atera | imaging | dedicated profile | `10x_atera` | [Atera](../vignettes/subregion_tutorials/atera.md) | [Atera](./platforms/atera.md#expected-input) | no |
| CosMx SMI | imaging | dedicated profile | `cosmx_smi` | [CosMx SMI](../vignettes/subregion_tutorials/cosmxsmi.md) | [CosMx SMI](./platforms/cosmx_smi.md#expected-input) | yes |
| STARmap+ (STARmap PLUS) | imaging | generic table | `generic` | [STARmap PLUS](../vignettes/subregion_tutorials/starmap.md) | [Generic](./platforms/generic.md#expected-input) | no |
| SeqFISH+ | imaging | generic table | `generic` | [seqFISH+](../vignettes/subregion_tutorials/seqfish.md) | [Generic](./platforms/generic.md#expected-input) | no |
| Singular G4X | imaging | generic table | `generic` | [Singular G4X](../vignettes/subregion_tutorials/g4x.md) | [Generic](./platforms/generic.md#expected-input) | no |
| CODEX | imaging (protein) | **not supported** | none | none | none | none |
| Seq-Scope | sequencing | dedicated profile | `seqscope` | [Seq-Scope](../vignettes/subregion_tutorials/seqscope.md) | [Seq-Scope](./platforms/seqscope.md#expected-input) | yes |
| 10x Visium HD | sequencing | dedicated profile | `10x_visium_hd` | [Visium HD](../vignettes/subregion_tutorials/visiumhd.md) | [Visium HD](./platforms/visium_hd.md#expected-input) | yes |
| Stereo-seq | sequencing | dedicated profile | `stereoseq` | [Stereo-seq](../vignettes/subregion_tutorials/stereoseq.md) | [Stereo-seq](./platforms/stereoseq.md#expected-input) | yes |
| Pixel-seq | sequencing | preset through generic | `generic` (`pixel_seq`) | [Pixel-seq](../vignettes/subregion_tutorials/pixelseq.md) | [Generic](./platforms/generic.md#expected-input) | yes |
| Open-ST | sequencing | generic table | `generic` | [Open-ST](../vignettes/subregion_tutorials/openst.md) | [Generic](./platforms/generic.md#expected-input) | no |
| Nova-ST | sequencing | preset through generic | `generic` (`nova_st`) | [Nova-ST](../vignettes/subregion_tutorials/novast.md) | [Generic](./platforms/generic.md#expected-input) | no |
| Salus-STS | sequencing | generic table | `generic` | [Salus-STS](../vignettes/subregion_tutorials/salus.md) | [Generic](./platforms/generic.md#expected-input) | no |
| StrataMap (Illumina) | sequencing | dedicated profile | `illumina` | [Illumina StrataMap](../vignettes/subregion_tutorials/illumina.md) | [Illumina StrataMap](./platforms/illumina.md#expected-input) | no |

Notes on this table:

- **"Example data: no"** means the guide uses placeholder paths. Its commands were checked with `--dry-run` on mock files, not on real data from that platform, and the guide says so at the top.
- **Generic table** rows (STARmap PLUS, seqFISH+, Singular G4X, Open-ST, Salus-STS): the CartLoader repository holds no file, column list or unit for these platforms. Their guides are fill-in templates for a molecule table (X, Y, gene, optional count and cell ID) and state nothing about the vendor's format.
- **Nova-ST**: the only format evidence is the `nova_st` preset of `sge_convert`; it was not verified against real data.
- **CODEX is not supported by `run_together`.** It is protein imaging and has no table of transcripts, and `run_together` stops when a sample has no transcript source (`ERROR: ... sample(s) have no transcript source`). An image can be attached only as a background layer of a sample that has transcripts.
- A Stereo-seq text GEM (no GEF files, no SAW) can also go through `generic` with the `bgi_stereoseq` preset: see [the Stereo-seq guide](../vignettes/subregion_tutorials/stereoseq.md#a-text-gem-instead-of-gef-files).
- Anything else that can be written as a molecule table: [Generic guide](../vignettes/subregion_tutorials/generic.md) and [Unsupported platform?](../faq/unsupported_platform.md).

What is still unknown for each platform is listed under [Known Gaps](../faq/known_gaps.md#platforms).

---
## Platforms at a glance

The eight dedicated profiles and the generic profile: what each one reads from the standard delivery.

| Platform (`--platform`) | Standard delivery | Entry flag | Minimum files | Cell layers from | Images from | Details |
|---|---|---|---|---|---|---|
| 10x Xenium (`10x_xenium`) | Xenium Onboard Analysis / Xenium Ranger output folder | `--in-dir` | `transcripts.csv.gz`, else `transcripts.parquet`, else `transcripts/transcripts.parquet` (the first found is read) | `cells.csv.gz` + `cell_boundaries.csv.gz`; 10x clusters from `analysis/clustering/gene_expression_graphclust/clusters.csv` | `morphology_focus/morphology_focus_000{0-3}.ome.tif`, `morphology_focus.ome.tif` or `morphology.ome.tif` (auto) | [Expected Input](./platforms/xenium.md#expected-input) |
| 10x Atera (`10x_atera`) | Atera output folder | `--in-dir` | `transcripts.zarr.zip`, `cells.zarr.zip`, `cell_feature_matrix.zarr.zip` (kept zipped) | written by `reformat_atera` from the bundle (cells, boundaries, graph-based and Azimuth clusters) | `morphology_2d/ch000{0-3}_*.ome.tif`; H&E `*_he_image.ome.tif` (auto) | [Expected Input](./platforms/atera.md#expected-input) |
| 10x Visium HD (`10x_visium_hd`) | Space Ranger `outs/` | `--in-dir` | under `binned_outputs/square_002um/`: `filtered_feature_bc_matrix/`, `spatial/tissue_positions.parquet`, `spatial/scalefactors_json.json` | `segmented_outputs/filtered_feature_cell_matrix/` (+ `cell_segmentations.geojson`); Space Ranger square-bin and cell layers | H&E named in the sheet's `hne` column | [Expected Input](./platforms/visium_hd.md#expected-input) |
| CosMx SMI (`cosmx_smi`) | AtoMx flat-file export, one folder per slide | `--in-dir` | `*tx_file.csv.gz`, `*metadata*.csv.gz`, `*polygons.csv.gz` (all three) | the metadata and polygon files | none | [Expected Input](./platforms/cosmx_smi.md#expected-input) |
| MERSCOPE (`merfish`) | MERSCOPE output folder | `--in-dir`, or per-file flags | `detected_transcripts.csv[.gz]` (or `transcripts.csv[.gz]`) | `cell_boundaries.csv`, or `cell_by_gene.csv`, or a transcript `cell_id` column; centroids from `cell_metadata.csv` | mosaic TIFFs via `--image` with the transform CSV | [Expected Input](./platforms/merscope.md#expected-input) |
| Illumina StrataMap (`illumina`) | MEX directory; no folder layout assumed | `mex` column of `--samples` (or config) | `barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz` | a `boundaries` CSV (+ optional `xy`) | `hne` column or `--image` | [Expected Input](./platforms/illumina.md#expected-input) |
| BGI Stereo-seq (`stereoseq`) | SAW output for one chip | `--in-prefix` + `--saw` | `<chip>.tissue.gef` | `<chip>.cellbin.gef` | `<chip>_HE_regist.tif`, `_ssDNA_regist.tif`, `_DAPI_regist.tif` (auto) | [Expected Input](./platforms/stereoseq.md#expected-input) |
| Seq-Scope (`seqscope`) | NovaScope SGE MEX directory | `--in-dir` (the MEX folder itself), or `--raw-transcript` | `barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz` | none (pixel-level only) | `--image` | [Expected Input](./platforms/seqscope.md#expected-input) |
| Generic (`generic`) | none: a transcript table from any source (Pixel-seq, Nova-ST, Open-ST, Salus-STS, STARmap PLUS, seqFISH+, Singular G4X, GEO tables) | `--in-dir`, `--in-transcript` or `--raw-transcript` | one transcript table (X, Y, gene[, count]) | a cell-ID column (`--colname-cell`) or a MEX per sample; optional `cells.csv.gz`, `cell_boundaries.csv.gz` | `--image` | [Expected Input](./platforms/generic.md#expected-input) |

"auto" means the profile finds the image by its standard name. The minimum files are what a run needs before it can plan. What happens when an optional file is missing (skipped silently, skipped with a warning, or an error) differs by platform and file; each Expected Input section has a table of it.

---
## Profile status

| `--platform` | Profile | Ingest | Details |
|--------------|:-------:|:------:|---------|
| `10x_xenium` | built-in | `sge_convert` (`10x_xenium`) | [Xenium page](./platforms/xenium.md) |
| `10x_atera` | built-in | `reformat_atera` | [Atera page](./platforms/atera.md) (newer profile, partly tested) |
| `10x_visium_hd` | built-in | `sge_convert` (`10x_visium_hd`) | [Visium HD page](./platforms/visium_hd.md) |
| `cosmx_smi` | built-in | `reformat_cosmx` | [CosMx SMI page](./platforms/cosmx_smi.md) |
| `merfish` (Vizgen MERSCOPE) | built-in | `sge_convert` (`vizgen_merscope`) | [MERSCOPE page](./platforms/merscope.md) |
| `illumina` (Illumina StrataMap) | built-in | `sge_convert` (`illumina`) | [Illumina StrataMap page](./platforms/illumina.md) |
| `stereoseq` (BGI Stereo-seq) | built-in | SAW `gef2gem` + `sge_convert` (`bgi_stereoseq`) | [Stereo-seq page](./platforms/stereoseq.md) |
| `seqscope` (Seq-Scope) | built-in | `sge_convert` (`seqscope`) | [Seq-Scope page](./platforms/seqscope.md) |
| `generic` (any source) | built-in | an already-ingested transcript TSV, or `sge_convert` (`generic`) | [Generic page](./platforms/generic.md) |
| Pixel-seq, Nova-ST | `generic` with a preset | `sge_convert` (`pixel_seq`, `nova_st`) | [Generic → Presets](./platforms/generic.md#presets-for-other-platforms) |
| Open-ST, Salus-STS, STARmap PLUS, seqFISH+, Singular G4X | `generic`, columns named by you | `sge_convert` (`generic`) | their guides: [Open-ST](../vignettes/subregion_tutorials/openst.md), [Salus-STS](../vignettes/subregion_tutorials/salus.md), [STARmap PLUS](../vignettes/subregion_tutorials/starmap.md), [seqFISH+](../vignettes/subregion_tutorials/seqfish.md), [Singular G4X](../vignettes/subregion_tutorials/g4x.md) |
| CODEX | none | not supported | [above](#technologies) |

- **built-in**: `run_together --platform <name>` works with no extra configuration. The profiles are `assets/run_together_profiles/<name>.json`.
- One platform, three names: `--platform merfish` is the run_together profile for **Vizgen MERSCOPE** data, and `vizgen_merscope` is the name of its `sge_convert` ingest preset.
- **`generic` with a preset**: `sge_convert` has an ingest preset (column names, delimiter) for the platform, selected with `ingest.sge_platform`; there is no dedicated `run_together` profile.
- How every key of every profile is set, and each platform's run written as a generic config: [How Each Platform Is Configured](./platform_profiles.md).

---
## Custom profiles

`--platform-json <file>` **deep-merges** a JSON file over the built-in profile named by `--platform`: nested blocks merge key by key, while lists (e.g. `ingest.extra_flags`, `ingest.autodetect`, `images`) are replaced whole. `--platform` must still name a built-in profile, so a custom profile is always a modification of one — start from the closest match, or from `generic` for a plain transcript table. The file is not checked for unknown keys.

For example, `{ "ingest": { "sge_platform": "pixel_seq" } }` with `--platform generic` reads a Pixel-seq table with that preset's column names; see [Generic → Presets](./platforms/generic.md#presets-for-other-platforms). [How Each Platform Is Configured → Writing your own profile](./platform_profiles.md#writing-your-own-profile) has a worked example. Any profile key can be set this way; a `--config` can carry the same blocks for a single run (see [Specifying Inputs → Mode 3](./run_together_inputs.md#mode-3-full-config-json)), with strict key validation.

---
## See also

- [`run_together` Overview](./run_together.md) · [Specifying Inputs](./run_together_inputs.md) · [Image Modalities](./run_together_images.md)
- [How Each Platform Is Configured](./platform_profiles.md): every profile key on every platform, side by side.
- Guides: [single sample](../vignettes/pipelines/run_together.md) · [multiple samples](../vignettes/pipelines/run_together_multi.md) · [platform guides](../vignettes/intro.md#platform-guides)
- [`sge_convert` reference](./sge_convert.md) — per-platform ingest details.

!!! info "Related guides"
    - What every stage does: [How the Pipeline Works](../vignettes/concepts.md).
    - A full Visium HD run: [Visium HD Full Run](../vignettes/pipelines/visiumhd.md).
    - After a run: [Understanding Your Results](../vignettes/results.md), [Share and Publish](../vignettes/publish.md).
    - Changing a profile default: [Customizing a Run](../vignettes/customize.md).
    - Input not detected: [Troubleshooting](../faq/troubleshooting.md).

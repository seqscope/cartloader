# Background Images

A **background image** is a picture of the tissue, such as an H&E stain, a DAPI nuclear stain or an immunofluorescence (IF) stain, shown underneath the molecules, factors and cells in CartoScope. This page shows how to add one to a `run_together` run, for each platform, with complete commands.

---
## How images fit into a run

`run_together` handles images in its **images stage**, after packaging (the `cartload` stage). For each image it:

1. reads the image file;
2. works out where every pixel sits in the transcript coordinates, in micrometres (µm). This is called **georeferencing**;
3. converts it into a tiled map file, `<id>.pmtiles`, in the sample's packaged directory `cartl/<catalog id>/`;
4. adds a line `<id>: <id>.pmtiles` under `basemap:` in that directory's `catalog.yaml`, which is what CartoScope reads.

The `<id>` is the image's name in the catalog (for example `dapi` or `hne`). Each sample gets its own copy of each image.

Some terms used below:

| Term | Meaning |
|---|---|
| **single-channel image** (`kind: single`) | A grayscale image (DAPI, one IF stain). `run_together` colours it with one colour, given as a hex code such as `0F73E6`. |
| **RGB image** (`kind: rgb`) | A colour image (H&E). It is used as it is, without recolouring. |
| **OME-TIFF** | A TIFF file (`.ome.tif`) that stores its pixel size in µm inside the file. `run_together` reads that size, so an OME-TIFF usually needs no extra scale information. A plain `.tif` has no such information, so you give the scale yourself (`um_per_pixel`). |
| **profile** | The built-in settings for a platform (`--platform`). Some profiles find standard image files on their own (auto-detection). |
| **prebuilt** (`kind: prebuilt`) | A `.pmtiles` file you already made; it is copied in as it is. |

For how this stage fits with the others, see [How the Pipeline Works](./concepts.md).

---
## What you get without asking

| Platform (`--platform`) | Images added automatically |
|---|---|
| 10x Xenium (`10x_xenium`) | The four `morphology_focus/morphology_focus_000N.ome.tif` channels as `dapi`, `boundary`, `rna`, `protein`. Older outputs without that folder: `morphology_focus.ome.tif`, else the middle plane of `morphology.ome.tif`, as `dapi`. |
| 10x Atera (`10x_atera`) | The four `morphology_2d/ch000N_*.ome.tif` channels, and the H&E `*_he_image.ome.tif` placed by its alignment file (see [Xenium H&E](#xenium-he-with-an-alignment-file) and the [Atera page](../reference/platforms/atera.md)). |
| Stereo-seq (`stereoseq`) | `<prefix>_HE_regist.tif` as `hne`, `<prefix>_ssDNA_regist.tif` as `ssdna`, `<prefix>_DAPI_regist.tif` as `dapi`, at 0.5 µm per pixel. |
| Visium HD (`10x_visium_hd`) | None. The H&E must be named (see [Visium HD H&E](#visium-hd-he)). |
| MERSCOPE (`merfish`), CosMx (`cosmx_smi`), Seq-Scope (`seqscope`), Illumina (`illumina`), Generic (`generic`) | None. Add images as shown below. |

A file that is not there is skipped without a message, so the profile's list is safe to keep when your output lacks a channel.

Which stain each of the four Xenium files holds, and their default colours, is listed on the Xenium page: [Morphology images](../reference/platforms/xenium.md#morphology-images).

---
## Four ways to add an image

| Route | Where you write it | Best for |
|---|---|---|
| [`--image key=value,...`](#route-1-image-on-the-command-line) | the command line, repeat once per image | one sample, one or a few images |
| [`--images images.tsv`](#route-2-an-images-sheet) | a tab-separated sheet, one row per image | several samples, several images |
| [`dapi` / `hne` column](#route-3-a-dapi-or-hne-column-in-the-sample-sheet) | the sample sheet (`--samples`) | one DAPI or one H&E per sample; the only way for a Visium HD H&E |
| [`"images"` in `--config`](#route-4-the-images-block-of-a-config-file) | a JSON settings file | removing auto-detected channels, the Xenium H&E with its alignment file, anything you want saved with the run's other settings |

The command-line and sheet routes use the same field names. The main ones are below; the [Image Modalities reference](../reference/run_together_images.md) lists all of them.

| Field | Meaning |
|---|---|
| `type` | Required. What the image is: `dapi`, `boundary`, `rna`, `protein`, `polyt`, `cellbound1`, `cellbound2`, `cellbound3`, `ssdna` (single-channel, each with a default colour), or `hne` (RGB). Another word works if you also give `color`. |
| `source` | Required. The image file. A relative path is looked up in the current directory, then in the sample's input directory. |
| `id` | The layer name in the catalog. Defaults to `type`. Give each image of a sample its own `id`: when two share one, only the first is imported. |
| `color` | Hex colour for a single-channel image, replacing the type's default. |
| `um_per_pixel` | Micrometres per pixel, for a plain TIFF that does not carry its own pixel size. |
| `georef_plain` | `true` places a plain RGB image with its top-left corner at (0, 0) µm, using `um_per_pixel`. |
| `merfish_csv` (or `transform`) | MERSCOPE only: the `micron_to_mosaic_pixel_transform.csv` that places the mosaic. |
| `rotate`, `flip_horizontal`, `flip_vertical`, `swapxy` | Orientation of an RGB image; see [Orienting an image](#orienting-an-image). |
| `kind`, `flip_y` | `kind=prebuilt` copies a ready `.pmtiles`; see [Prebuilt PMTiles](#prebuilt-pmtiles). |

---
## Route 1: `--image` on the command line

Give each image as comma-separated `key=value` pairs, with no spaces. Repeat `--image` for each image.

### Xenium: add an extra stain and recolour DAPI

Suppose you have an extra IF stain, `CD45_stain.ome.tif`, saved as an OME-TIFF in the same frame as the Xenium morphology images, and you want DAPI shown in white:

```bash
cartloader run_together \
  --platform 10x_xenium \
  --in-dir ${work_dir}/raw \
  --out-dir ${work_dir}/output \
  --id lung \
  --image type=protein,id=cd45,source=${work_dir}/extra/CD45_stain.ome.tif,color=FF8800 \
  --image type=dapi,source=morphology_focus/morphology_focus_0000.ome.tif,color=FFFFFF
```

| Option | What it does |
|---|---|
| `--platform 10x_xenium` | Use the Xenium profile, which also imports the four morphology channels. |
| `--in-dir ${work_dir}/raw` | The Xenium output directory. |
| `--out-dir ${work_dir}/output` | Where everything is written. |
| `--id lung` | The sample name. The packaged directory becomes `cartl/output-lung/` (the `--out-dir` folder name, a dash, the id). |
| `--image type=protein,id=cd45,...,color=FF8800` | Adds a new single-channel layer `cd45`, coloured orange. Its `id` is set because the profile already uses the id `protein`. |
| `--image type=dapi,source=morphology_focus/...,color=FFFFFF` | Has the same id as the profile's `dapi` (the id defaults to the type), so it replaces it. The relative path is found under `--in-dir`. |

The result has five image layers: `cd45`, `dapi` (white), `boundary`, `rna` and `protein`.

### MERSCOPE: add the DAPI mosaic

MERSCOPE mosaics are not in µm. The `micron_to_mosaic_pixel_transform.csv` file in the output's `images/` folder converts between the two, and the image must be given with it, or it will not line up with the molecules:

```bash
cartloader run_together \
  --platform merfish \
  --in-dir ${work_dir}/merscope/brainA \
  --out-dir ${work_dir}/output_merscope \
  --id brainA \
  --image type=dapi,source=images/mosaic_DAPI_z3.tif,merfish_csv=images/micron_to_mosaic_pixel_transform.csv
```

- `source=images/mosaic_DAPI_z3.tif`: the DAPI mosaic of one z-plane (here `z3`). Both paths are relative, so they are found under `--in-dir`.
- `merfish_csv=...`: the transform file. Without it, `run_together` prints a `WARNING: image 'dapi' ... has no transform` and the image will likely not line up.
- The MERSCOPE profile shrinks large mosaics by a factor of 5 (`shrink_factor`) and uses the high-memory import path. Set `shrink_factor=` on the image to change the shrinking.

---
## Route 2: an images sheet

For several samples, list images in a tab-separated file and pass it with `--images`. The `sample` column says which sample a row belongs to; `*` means every sample.

```bash
cat > ${work_dir}/samples.tsv <<EOF
id	in_dir
brainA	${work_dir}/merscope/brainA
brainB	${work_dir}/merscope/brainB
EOF

cat > ${work_dir}/images.tsv <<EOF
sample	type	source	merfish_csv
*	dapi	images/mosaic_DAPI_z3.tif	images/micron_to_mosaic_pixel_transform.csv
brainA	polyt	images/mosaic_PolyT_z3.tif	images/micron_to_mosaic_pixel_transform.csv
EOF

cartloader run_together \
  --platform merfish \
  --samples ${work_dir}/samples.tsv \
  --images ${work_dir}/images.tsv \
  --out-dir ${work_dir}/output_brain
```

- The columns must be separated by tabs; spaces do not work. If your editor or terminal turned the tabs into spaces, retype them. `cat -t images.tsv` shows each tab as `^I`.
- The `*` row adds a `dapi` layer to both samples. Its relative paths are looked up in each sample's own `in_dir`, so each sample gets its own mosaic and transform.
- The second row adds a `polyt` layer (default colour cyan, `00FFFF`) to `brainA` only.
- Blank cells, or `-`, `.` or `NA`, mean "not set".
- A row whose `sample` is not in the run is reported with a warning and not imported.

This writes `cartl/output_brain-brainA/` with `dapi` and `polyt`, and `cartl/output_brain-brainB/` with `dapi`. See [Multiple Samples](./pipelines/run_together_multi.md) for joint runs in general.

---
## Route 3: a `dapi` or `hne` column in the sample sheet

A sample sheet may carry one DAPI and one H&E per sample as plain paths:

| Column | What it becomes |
|---|---|
| `dapi` | A single-channel `dapi` layer in blue. The file must be an OME-TIFF (`.ome.tif`): any other file has no scale and the import fails. Use `--image`/`--images` with `um_per_pixel` for a plain TIFF. A relative path is looked up under `in_dir`. |
| `hne` | On Visium HD: the H&E, scaled from Space Ranger's scale factors (next section). On other platforms: an RGB `hne` layer placed by the OME-TIFF's own pixel size, so it needs an `.ome.tif`. |

This is the route for a Visium HD H&E (a config file's `"samples"` entries take the same `hne` key). There is no `--hne` option, so a single Visium HD sample uses a one-row sample sheet.

### Visium HD H&E

Write a one-row sample sheet with the columns `id`, `in_dir` (the Space Ranger `outs/` directory) and `hne` (the H&E, as an absolute path), and pass it with `--samples`. The [Visium HD Full Run](./pipelines/visiumhd.md#name-the-sample-and-the-he) shows the complete steps on a public dataset.

Two things decide whether the image lines up, and both are explained once, on the Visium HD platform page:

- **Which file.** It must be the full-resolution microscope image that Space Ranger was run with, not the CytAssist image or the reduced copies under `spatial/`. A wrong image is placed at the wrong scale without any error. See [Which image is the H&E?](../reference/platforms/visium_hd.md#which-image-is-the-he)
- **Its name.** The name must end in `.tif`, `.tiff`, `.btf`, `.tf8` or `.png`, so the 10x `.btf` file is given as it is. See [Accepted file names](../reference/platforms/visium_hd.md#accepted-file-names).

The step reads the image scale with the `jq` tool; check that it is installed with `jq --version`. When it is missing, planning prints `WARNING: jq is not on PATH; the H&E step reads its pixel size with jq and will fail. Install jq (apt-get install jq / brew install jq).`

!!! warning "Do not give a Visium HD H&E with `--image type=hne`"
    An H&E given by `--image` or `--images` is treated as an ordinary RGB image and does **not** read the scale factors. A plain TIFF then has no placement at all, and the import stops with `georeferencing bounds not found or ambiguous`. `--dry-run` does not catch this; it happens when the stage runs. Use the sample sheet's `hne` column, and do not give the same H&E both ways.

**Orientation.** Normally none is needed: the bin positions are defined on this image's pixel grid. If you do need to rotate or flip it, there is no image entry to put the keys on; put them in the profile's `hne` block of a config file instead (see [Orienting an image](#orienting-an-image)).

---
## Route 4: the `images` block of a config file

A `--config` JSON file can hold an `"images"` list. Start from this example; the rules follow it.

### Add and recolour

This is the config version of the Route 1 Xenium example:

```bash
cat > ${work_dir}/config_images.json <<EOF
{
  "images": [
    { "id": "cd45", "kind": "single", "color": "FF8800",
      "source": "${work_dir}/extra/CD45_stain.ome.tif" },
    { "id": "dapi", "kind": "single", "color": "FFFFFF",
      "match": "morphology_focus/morphology_focus_0000.ome.tif" }
  ]
}
EOF

cartloader run_together \
  --platform 10x_xenium \
  --in-dir ${work_dir}/raw \
  --out-dir ${work_dir}/output \
  --id lung \
  --config ${work_dir}/config_images.json
```

The `dapi` entry replaces all three of the profile's `dapi` entries, including the two fallbacks for older outputs.

### How a config entry differs from `--image`

Entries in a config are written in the profile's own form:

- `id` is required (it does not default to the type).
- `type` sets nothing. Give `kind` (`single` if left out) and, for a single-channel image, `color`; without `color` the run stops with `needs a 'color'`.
- The file is named by exactly one of: `source` (a path), `match` (a path or `*` pattern under the sample's `in_dir`; the first match in sorted order is used) or `suffix` (appended to `--in-prefix`, used by Stereo-seq).
- The MERSCOPE `merfish_csv`/`transform` key is not read here. Use Route 1 or 2 for MERSCOPE images.
- An entry whose file is missing is skipped without a message, so check the dry run.

How entries combine with the profile's list:

| You write | Effect |
|---|---|
| `"images": [ ... ]` | Each entry replaces every profile entry with the same `id`; new ids are added. |
| `"images": { "replace": [ ... ] }` | The profile's list is discarded; only your entries are used. |

The same list can go inside one sample's entry in a config `"samples"` list, to apply to that sample only.

### Keep only some of the auto-detected channels

The Xenium profile imports all four morphology channels. To keep only DAPI, replace the whole list:

```json
{
  "images": {
    "replace": [
      {
        "id": "dapi",
        "match": "morphology_focus/morphology_focus_0000.ome.tif",
        "kind": "single",
        "color": "0F73E6"
      }
    ]
  }
}
```

Save it as `${work_dir}/dapi_only.json` and add `--config ${work_dir}/dapi_only.json` to the command. To skip images altogether, use `--skip images` instead.

---
## Xenium H&E with an alignment file

An H&E stain made on the same section after a Xenium run is not in the Xenium coordinates. 10x provides an **alignment file** (`*_he_imagealignment.csv`, made with Xenium Explorer) that maps H&E pixels onto the Xenium morphology image. `run_together` uses it through a config entry of kind `xenium_hne`. There is no command-line form: `--image kind=xenium_hne` stops with `unknown kind 'xenium_hne'`.

**1. Download the H&E and its alignment file next to the Xenium output.** For the lung dataset of the [Single Sample guide](./pipelines/run_together.md):

```bash
cd ${work_dir}/raw
url=https://cf.10xgenomics.com/samples/xenium/2.0.0/Xenium_V1_humanLung_Cancer_FFPE
curl -L -O ${url}/Xenium_V1_humanLung_Cancer_FFPE_he_image.ome.tif
curl -L -O ${url}/Xenium_V1_humanLung_Cancer_FFPE_he_imagealignment.csv
# or, with wget: wget ${url}/Xenium_V1_humanLung_Cancer_FFPE_he_image.ome.tif   (and the same for the .csv)
```

**2. Write the config:**

```bash
cat > ${work_dir}/xenium_hne.json <<'EOF'
{
  "images": [
    {
      "id": "hne",
      "kind": "xenium_hne",
      "match": "*_he_image.ome.tif",
      "alignment": "*_he_imagealignment.csv",
      "morphology_px_json": "experiment.xenium",
      "morphology_px_key": "pixel_size"
    }
  ]
}
EOF
```

**3. Run:**

```bash
cartloader run_together \
  --platform 10x_xenium \
  --in-dir ${work_dir}/raw \
  --out-dir ${work_dir}/output \
  --id lung \
  --config ${work_dir}/xenium_hne.json
```

The four morphology channels are still imported; the H&E becomes a fifth layer, `hne`. To keep only DAPI and the H&E, put both entries in a `"replace"` list, as in [Keep only some of the auto-detected channels](#keep-only-some-of-the-auto-detected-channels).

| Key | Required | Meaning |
|---|:---:|---|
| `id` | yes | Layer name; `hne` here. |
| `kind` | yes | `xenium_hne`. |
| `match` or `source` | yes | The H&E OME-TIFF: a pattern under `--in-dir`, or a path. |
| `alignment` | yes | The alignment CSV: a pattern under `--in-dir` (the first match in sorted order is used, with a warning when several match), or an absolute path. If nothing matches, the run prints `WARNING: ... H&E image 'hne' ... is not imported: no alignment CSV matching ...` and carries on without the layer. |
| `morphology_px_json`, `morphology_px_key` | no | A JSON file under `--in-dir` and the key in it that holds the morphology image's pixel size in µm (Xenium: `experiment.xenium`, key `pixel_size`). The H&E pixel size is then worked out from the alignment's scale. The value is read with the `jq` tool when the stage runs. Without them, it is read from the H&E OME-TIFF's own metadata. |

The alignment file holds a 3×3 matrix, one row per line, values separated by commas. If the import stops with `The transformation matrix seems incorrect`, the file is not in that form. The `10x_atera` profile uses this same entry for Atera bundles (with `experiment.spatial`), so on Atera the H&E is added without a config.

This recipe was checked with `--dry-run` only, not with a full run on the downloaded image ([Known Gaps](../faq/known_gaps.md#images)).

??? note "The same run in Docker"
    Mount the work directory and use container paths. The config above names its files by pattern, so it needs no change:

    ```bash
    docker run --rm \
      -v ${work_dir}:/data \
      hyunminkang/cartloader:latest \
      run_together \
        --platform 10x_xenium \
        --in-dir /data/raw \
        --out-dir /data/output \
        --id lung \
        --config /data/xenium_hne.json
    ```

    Any absolute path written inside a config file must also be a container path (`/data/...`).

---
## Other platforms

- **Stereo-seq.** The registered images are found from `--in-prefix`. When a file is named differently, give it with `--image`; an H&E needs `georef_plain=true,um_per_pixel=0.5`. Some SAW versions write a 16-bit H&E, which needs `rescale=linear,rescale_min=0,rescale_max=65535`. See the [Stereo-seq page](../reference/platforms/stereoseq.md).
- **Seq-Scope.** An H&E given with `--image type=hne,source=...` is treated as already placed in transcript coordinates (the profile sets `georeferenced`). The spatial-barcode image is added with `type=sbcd`. See the [Seq-Scope page](../reference/platforms/seqscope.md).
- **CosMx, Illumina, Generic.** No images are auto-detected. An OME-TIFF already in the transcript frame can be added with `--image`; a plain TIFF needs `um_per_pixel` (and, for an RGB image, `georef_plain=true`). Which CosMx export file to use as a background image, and its pixel size, is not covered ([Known Gaps](../faq/known_gaps.md#images)).

---
## Prebuilt PMTiles

If you already have an image as a raster `.pmtiles`, copy it in unchanged with `kind=prebuilt`:

```bash
cartloader run_together \
  --platform 10x_xenium \
  --in-dir ${work_dir}/raw \
  --out-dir ${work_dir}/output \
  --id lung \
  --image type=hne,kind=prebuilt,flip_y=true,source=${work_dir}/extra/hne_northup.pmtiles
```

- `kind=prebuilt` copies the file to `cartl/<catalog id>/<id>.pmtiles`; `color` and orientation keys do not apply.
- `flip_y=true` mirrors it top to bottom on the way (with [`image_pmtiles_flip_y`](../reference/image_pmtiles_flip_y.md)). Use it for a file tiled from an ordinary north-up GeoTIFF: CartLoader puts pixel row *r* at y = +*r* µm, while such a file puts it at y = −*r*, so without the flip it appears below the data and upside down. Leave `flip_y` out for a `.pmtiles` that CartLoader made.

---
## Orienting an image

An image that is rotated or mirrored relative to the molecules needs an orientation setting. Find the right one by comparing the image with `tsv/<id>/xy.png`, the picture of the molecules that the ingest stage draws; the [orientation FAQ](../faq/background_image_orientation.md) explains how.

| Key | Values | Effect |
|---|---|---|
| `rotate` | `90`, `180`, `270` | Rotate clockwise. Applied before flips. |
| `flip_horizontal` | `true` | Mirror left to right. |
| `flip_vertical` | `true` | Mirror top to bottom. |
| `swapxy` | `true` | Swap the x and y axes (same as `rotate=90` plus `flip_vertical`). It cannot be combined with the other three. |

Where to put them:

- **`--image` / `--images` / config entry:** on the image itself, e.g. `--image type=hne,source=/path/he.ome.tif,rotate=90,flip_horizontal=true`.
- **Visium HD H&E (sample-sheet `hne`):** in the `hne` block of a config file. It is merged with the profile's own `hne` settings, so the scale handling stays:

    ```bash
    # sample.tsv and DATA_ID as in the Visium HD Full Run guide
    cat > ${work_dir}/hne_rotate.json <<'EOF'
    { "hne": { "rotate": 90 } }
    EOF

    cartloader run_together \
      --platform 10x_visium_hd \
      --samples ${work_dir}/sample.tsv \
      --out-dir ${work_dir}/output/${DATA_ID} \
      --config ${work_dir}/hne_rotate.json
    ```

The keys apply to **RGB images only** (H&E and other colour images). On a single-channel image they are ignored, with a warning. `run_together` has no orientation setting for single-channel images.

---
## Preview and check

**Before running**, add `--dry-run` to the command. It writes the plan and prints every command without running anything. Each image layer shows up as one catalog line:

```bash
cartloader run_together ... --dry-run | grep "pmtiles' >>"
```

```
echo '    cd45: cd45.pmtiles' >> .../output/cartl/output-lung/catalog.yaml
echo '    dapi: dapi.pmtiles' >> .../output/cartl/output-lung/catalog.yaml
```

Read the messages at the top of the output too. An image you named that cannot be found gives `WARNING: image '<id>' (...) was not found ... and is not imported`. A profile image or a config `images` entry whose file is missing is left out without a message, so a missing line in this list is the sign.

**After the run**, each image is a `<id>.pmtiles` file in `cartl/<catalog id>/`, listed under `basemap:` in `catalog.yaml`:

```bash
ls ${work_dir}/output/cartl/output-lung/*.pmtiles
grep -A8 "basemap:" ${work_dir}/output/cartl/output-lung/catalog.yaml
```

An image that will not import (for example a damaged OME-TIFF) stops the run in the images stage. To skip a single-channel image that cannot be read and finish without it, rerun the same command with `--skip-image-errors`. RGB and prebuilt images still stop the run. See [Troubleshooting](../faq/troubleshooting.md) for other failures.

!!! warning "Adding or changing an image after a run has finished"
    Plan your images before the first run. On a finished run:

    - Repeating the command with an extra `--image` does nothing: the done flag `OUT/mk/images.<id>.done` already exists and does not notice a new image.
    - Deleting that flag makes the whole images stage run again. The stage appends the catalog line of every image to `catalog.yaml` again, so the images that were already there end up listed twice.

    If the output is already on S3 and you have the image as an aligned PMTiles file, [`update_deployed --image`](../reference/update_deployed.md#adding-or-replacing-images) adds or replaces it there.

    Otherwise, no tested procedure for this case is documented ([Known Gaps](../faq/known_gaps.md#images)). `--restart` rebuilds everything and is the only route that is known to give a clean catalog.

To share the result, see [Share and Publish](./publish.md). What else a run writes is described in [Understanding Your Results](./results.md).

---
## See also

- [Image Modalities reference](../reference/run_together_images.md): every field, the type registry, how each kind is placed, and the commands the stage runs.
- [How do I decide orientation for background image import?](../faq/background_image_orientation.md)
- Platform pages: [Xenium](../reference/platforms/xenium.md), [Visium HD](../reference/platforms/visium_hd.md), [MERSCOPE](../reference/platforms/merscope.md), [Stereo-seq](../reference/platforms/stereoseq.md), [Seq-Scope](../reference/platforms/seqscope.md).
- [Customizing a Run](./customize.md)

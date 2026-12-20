# How do I decide orientation for background image import?

Compare your background image with `xy.png`, a picture of the molecules that the ingest stage of `run_together` draws. If the two do not look the same way round, add `rotate` / `flip_*` keys to the image.

## Quick recipe

1. **Get `xy.png`.** Run only the ingest stage. On the `10x_xenium`, `10x_visium_hd`, `seqscope` and `illumina` profiles it is drawn by default:

    ```bash
    cartloader run_together \
      --platform 10x_xenium \
      --in-dir ${work_dir}/raw \
      --out-dir ${work_dir}/output \
      --id lung \
      --only ingest
    ```

    It is written to `${work_dir}/output/tsv/lung/xy.png` (`tsv/<id>/xy.png`). On other platforms, see [Getting `xy.png` on other platforms](#getting-xypng-on-other-platforms) first.

2. **Open your image and `xy.png` side by side** in any image viewer, and match landmarks: the tissue outline, empty corners, distinctive structures.

3. **Pick the transform** that makes your image look like `xy.png`:

    | What you see | Key to add |
    |---|---|
    | Same way round | nothing |
    | Turned a quarter-turn anticlockwise (needs a clockwise turn to match) | `rotate=90` |
    | Upside down (turned half-way) | `rotate=180` |
    | Turned a quarter-turn clockwise | `rotate=270` |
    | Mirror image left to right | `flip_horizontal=true` |
    | Mirror image top to bottom | `flip_vertical=true` |
    | Rows and columns swapped (mirrored about the diagonal) | `swapxy=true` |

    Rotation is applied before the flips, so `rotate=90,flip_horizontal=true` first turns, then mirrors.

4. **Add the keys to the image** and run the full command, for example:

    ```bash
    --image type=hne,source=/path/to/he.ome.tif,rotate=90,flip_horizontal=true
    ```

    Where the keys go for each kind of image is in [Applying the transform](#applying-the-transform).

5. **Check the overlay** in the viewer (see [Share and Publish](../vignettes/publish.md#open-your-data-in-cartoscope) for what is known about opening your own data).

!!! note "Changing the keys after the images stage has finished"
    Rerunning the same command does not redo a finished stage, and no tested way to redo only the images stage of a finished run is documented (see [Background Images](../vignettes/images.md#preview-and-check)). Decide the orientation from `xy.png` before the full run.

## The reference image (`xy.png`)

The ingest stage ([`sge_convert`](../reference/sge_convert.md)) writes `xy.png` when it is given `--sge-visual`: a monochrome picture of the converted transcript positions. Its columns run along X and its rows along Y, with the smallest X and Y at the top-left corner, at 1 µm per pixel by default (2 µm on Visium HD, set by the profile's `--scale-xy 2.0`).

A background image that carries no geotransform of its own is placed the same way: pixel row *r* lands at y = +*r* µm, the same frame as the transcripts (see [`image_pmtiles_flip_y`](../reference/image_pmtiles_flip_y.md)). So an image is correctly oriented when, after the transform, it looks like `xy.png` when both are opened in an ordinary image viewer.

### Getting `xy.png` on other platforms

The `10x_xenium`, `10x_visium_hd`, `seqscope` and `illumina` profiles pass `--sge-visual` already. On the other platforms whose ingest runs `sge_convert` (every profile except `cosmx_smi` and `10x_atera`), request it in a `--config` file:

```json
{ "ingest": { "extra_flags": ["--sge-visual"] } }
```

This list **replaces** the profile's own `ingest.extra_flags`, so repeat any flags the profile already sets. Stereo-seq sets `--csv-comment`, so on Stereo-seq write `["--csv-comment", "--sge-visual"]`. `run_together.resolved.json` in the output directory shows the list a run used. The `cosmx_smi` and `10x_atera` profiles have their own ingest and do not draw `xy.png`.

!!! note "North-up GeoTIFF"
    `run_together` has no `--north-up` option and no profile sets it. `sge_convert --north-up` is reachable only through `ingest.extra_flags`, together with `--sge-visual` (for example `["--sge-visual", "--north-up"]` on 10x Xenium); it needs `gdal_translate` and `gdalwarp`. It writes `tsv/<id>/xy_northup.tif`, a georeferenced north-up GeoTIFF in which Y increases upward, so in an image viewer it is `xy.png` mirrored top to bottom. Use `xy.png`, not `xy_northup.tif`, to decide the transform.

## Applying the transform

The keys are `rotate` (`90`, `180`, `270`, clockwise), `flip_horizontal`, `flip_vertical` and `swapxy` (shorthand for `rotate=90` plus `flip_vertical`; it cannot be combined with the other three). The images stage passes them to `image_png2pmtiles` as `--rotate`, `--flip-horizontal` and `--flip-vertical`.

| Image | Where the keys go |
|---|---|
| RGB image (e.g. H&E) given with `--image`, `--images` or a config `images` entry | On the image itself, e.g. `--image type=hne,source=...,rotate=90`, or `"rotate": 90` in the config entry. |
| Visium HD H&E (the sample's `hne` column) | In the `hne` block of a `--config` file: `{ "hne": { "rotate": 90 } }`. It is merged with the profile's own `hne` settings, so the scaling stays. Normally none is needed, since Space Ranger's bin positions are pixel positions on the full-resolution H&E. |
| Single-channel image (DAPI, IF stains) | Not settable from `run_together`: the keys are ignored, with a warning. |
| Xenium H&E with an alignment file (`kind: xenium_hne`) | Not used: the alignment file sets the placement. |
| Prebuilt `.pmtiles` (`kind: prebuilt`) | Not used. Only `flip_y=true`, for a file tiled as a north-up GeoTIFF. |

See [Background Images](../vignettes/images.md) for complete commands and [Image Modalities](../reference/run_together_images.md) for the details.

## Practical tips

- Start with rotation only; add flips only if left/right or up/down are mirrored.
- Rotation is applied before flips.
- Keep one transform per image source and reuse it for consistency.

See also:

- [Background Images](../vignettes/images.md)
- [Image Modalities in `run_together`](../reference/run_together_images.md)
- [SGE Format Conversion reference](../reference/sge_convert.md): the `--sge-visual` and `--north-up` options

!!! info "Related guides"
    - An image that is missing or was skipped: [Troubleshooting](./troubleshooting.md).

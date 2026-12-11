# How do I define scaling (`--units-per-um`)?

`--units-per-um` means: **how many coordinate units in your input equal 1 micrometer (um)**.

In other words:

`units_per_um = input_coordinate_units / um`

## Quick rules

- If input coordinates are already in **um**: use `--units-per-um 1`.
- If input coordinates are in **pixels**: use  
  `--units-per-um = pixels_per_um = 1 / microns_per_pixel`.
- If input coordinates are in **nanometers (nm)**: use `--units-per-um 1000`.

## Where to set it

- **`run_together`**: `--units-per-um` (or `ingest.units_per_um` in the config; the command-line flag wins) is passed to the ingest stage ([`sge_convert`](../reference/sge_convert.md)). Most platform profiles already know their platform's unit, so you usually only set it for `--platform generic` or unusual inputs; your [platform page](../reference/supported_platforms.md) says whether the profile fixes it. See [Coordinate units at ingest](../reference/run_together_inputs.md#coordinate-units-at-ingest) for the full rules.
- It does not apply to the `cosmx_smi` and `10x_atera` profiles, whose ingest writes the transcript table without `sge_convert`; `run_together` stops with an error if you set it there.
- It is ignored, with a warning, for a sample given as an already-converted transcript (`--in-transcript`), which must already be in um.

## Platform guidance

- **10x Xenium**: the transcript coordinates (`x_location`, `y_location`) are already in µm, so the scale is `1`. The `10x_xenium` profile sets no unit, and ingest then uses `1`. The same holds for a Xenium transcript file given with `--raw-transcript` (for example a file downloaded from GEO). Do not assume this for every file: check the unit of your own data, for example by comparing the coordinate range in `tsv/<id>/coordinate_minmax.tsv` with the size of the tissue.
- **Vizgen MERSCOPE**: the transcript coordinates (`global_x`, `global_y` in `detected_transcripts.csv`) are already in µm, so the scale is `1`, and the `merfish` profile uses them as given. The `micron_to_mosaic_pixel_transform.csv` file is for the background images, not for the transcripts (see [Background Images](../vignettes/images.md)).
- **10x Visium HD**: the `10x_visium_hd` profile passes the Space Ranger `scalefactors_json.json` (`binned_outputs/square_002um/spatial/`) to `sge_convert`, which computes the scale from `microns_per_pixel`. `--units-per-um` has no effect on this profile.
- **Seq-Scope**: coordinates are in nanometers (the [NovaScope](https://seqscope.github.io/NovaScope/) pipeline writes the SGE at 1 nm per unit, and 1000 nm = 1 um), so the `seqscope` profile passes `--units-per-um 1000` in its `ingest.extra_flags`, for both the MEX directory and a raw per-molecule TSV. To use another scale, give `--units-per-um` (or `ingest.units_per_um`): the profile's `--units-per-um 1000` is then dropped and only your value is passed (see the [Seq-Scope page](../reference/platforms/seqscope.md#coordinates-and-count-columns)).
- **Stereo-seq**: spots are about 220 nm in diameter with a center-to-center distance of about 500 nm (per the [Stereo-seq paper](https://doi.org/10.1016/j.cell.2022.04.003)), so each coordinate unit is 0.5 um and the scale is `2`. The `stereoseq` profile sets this itself; a text GEM file run through `--platform generic` needs `--units-per-um 2`.
- **CosMx SMI**: each pixel has an edge length of 120 nm (from the README provided with the example CosMx dataset), so a transcript table in pixel coordinates run through `--platform generic` needs `--units-per-um 8.333333` (1000 / 120). The `cosmx_smi` profile converts the pixel coordinates itself (see above).
- **Pixel-seq**: each pixel is 0.325 × 0.325 um² (per the [Pixel-seq paper](https://doi.org/10.1016/j.cell.2022.10.021)), so the scale is 1 / 0.325 = `3.076923`. Pixel-seq has no built-in profile; use `--platform generic` with `--units-per-um 3.076923`.
- **Illumina StrataMap**: coordinates are embedded in the barcode, and two conventions exist — older barcodes are in nanometers (`SBC:433503:2393851`, `--units-per-um 1000`), current ones in microns (`SBC:686.951:4668.15`, `--units-per-um 1`). The ingest stage reads the barcode file and picks the right one, printing what it used; pass `--units-per-um` to override it.
- **Other platforms / generic CSV**: set `--units-per-um` based on your file's coordinate unit metadata.

## Common mistakes

- Using `1` when coordinates are actually in pixels.
- Mixing units across samples in one project.
- Rounding scale too aggressively (keep enough precision).

## Sanity checks after conversion

- **Tissue size.** `tsv/<id>/coordinate_minmax.tsv` holds the smallest and largest X and Y after conversion, in µm. The difference should match the real size of your tissue section (for example a few thousand µm for a section of several millimetres).
- **The picture.** `tsv/<id>/xy.png` shows every molecule position. The Xenium, Visium HD, Seq-Scope and Illumina profiles draw it; on other platforms add `--sge-visual` to `ingest.extra_flags` in a config file (keep any flags the profile already sets there). Spot or molecule spacing should look plausible.
- If the geometry looks too small or too large by a constant factor, re-check `--units-per-um`. Ingest has already finished by then and its converted files are reused, so rerun the corrected command with `--restart`, which redoes ingest and every stage after it, or use a new `--out-dir` (see [After changing a setting](./restart_or_resume.md)).

## Examples

```bash
# Coordinates already in um
cartloader run_together --platform generic --raw-transcript /path/to/input.tsv.gz \
    --out-dir /path/to/out/my_sample --units-per-um 1

# Coordinates in pixels, and microns_per_pixel = 0.2125
# units_per_um = 1 / 0.2125 = 4.705882...
cartloader run_together --platform generic --raw-transcript /path/to/input.tsv.gz \
    --out-dir /path/to/out/my_sample --units-per-um 4.705882

# Visium HD: no flag needed; the profile reads scalefactors_json.json under --in-dir
cartloader run_together --platform 10x_visium_hd --in-dir /path/to/outs \
    --out-dir /path/to/out/my_sample
```

See also:

- [Coordinate units at ingest](../reference/run_together_inputs.md#coordinate-units-at-ingest)
- [SGE Format Conversion reference](../reference/sge_convert.md): the stage that applies the scale

!!! info "Related guides"
    - What ingest does with the scale: [How the Pipeline Works](../vignettes/concepts.md).
    - A result that is the wrong size: [Troubleshooting](./troubleshooting.md).

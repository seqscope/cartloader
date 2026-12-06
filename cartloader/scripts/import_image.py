import sys, os, gzip, argparse, subprocess, inspect, copy
import pandas as pd
import numpy as np
import tifffile

from cartloader.utils.minimake import minimake
from cartloader.utils.utils import cmd_separator, scheck_app, add_param_to_cmd, write_dict_to_file, load_file_to_dict, scheck_actions, execute_makefile
from cartloader.utils.orient_helper import update_orient
from cartloader.image import configure_color_mode, register_png2pmtiles_pipeline


def parse_arguments(_args):
    """
    Parse command-line arguments.
    """
    repo_dir = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

    parser = argparse.ArgumentParser(
        prog=f"cartloader {inspect.getframeinfo(inspect.currentframe()).function}",
        description="Import an image (OME-TIFF/TIFF/PNG) and produce PMTiles; optional georeferencing/orientation and catalog update. To apply a single action, please use the module directly (e.g., cartloader image_ome2png).",
    )

    run_params = parser.add_argument_group("Run Options", "Execution controls for generating and running the Makefile")
    run_params.add_argument('--dry-run', action='store_true', default=False, help='Generate the Makefile but do not execute it')
    run_params.add_argument('--restart', action='store_true', default=False, help='Ignore existing outputs and re-run all steps')
    run_params.add_argument('--makefn', type=str, default=None, help='Name of the generated Makefile (default: {out-prefix}.mk)')
    run_params.add_argument('--n-jobs', type=int, default=1, help='Number of parallel jobs to run (default: 1)')

    cmd_params = parser.add_argument_group("Commands", "Actions to apply (order: ome2png → georeference/orientation → png2pmtiles)")
    cmd_params.add_argument('--ome2png', action='store_true', default=False, help='Convert OME-TIFF to PNG (e.g., Vizgen/Xenium). Also enables --georeference using bounds read from the OME-TIFF')
    cmd_params.add_argument('--png2pmtiles', action='store_true', default=False, help='Generate PMTiles from a PNG (and intermediate GeoTIFF)')
    cmd_params.add_argument('--georeference', action='store_true', default=False, help='Georeference the image via bounds; require to provide bounds with --georef-*, unless bounds come from --ome2png; ')
    cmd_params.add_argument('--rotate', type=str, default=None, choices=["90", "180", "270"],  help='Rotate clockwise by 90/180/270 degrees (applied before flips)')
    cmd_params.add_argument('--flip-vertical', action='store_true', default=False, help='Flip vertically (around X axis); applied after rotation')
    cmd_params.add_argument('--flip-horizontal', action='store_true', default=False, help='Flip horizontally (around Y axis); applied after rotation')
    cmd_params.add_argument('--update-catalog', action='store_true', default=False, help='Update catalog.yaml with the generated PMTiles')
    cmd_params.add_argument('--skip-image-errors', action='store_true', default=False, help='Tolerate an unreadable/corrupt OME-TIFF during --ome2png: image_ome2png is run with --skip-if-invalid, and if it skips (writes a .skipped sentinel), the PMTiles/catalog steps are skipped with a warning instead of failing. Lets a pipeline continue past a corrupt histology image.')

    inout_params = parser.add_argument_group(
        "Input/Output Parameters",
        'Two input modes: 1) JSON + --img-id (use --in-json to map image IDs to paths); 2) direct path via --in-img'
    )
    inout_params.add_argument('--out-dir', type=str, required=True, help='Output directory')
    inout_params.add_argument('--in-json', type=str, default=None, help='JSON/YAML mapping from image IDs to file paths; when set, --img-id selects the entry and --in-img is ignored')
    inout_params.add_argument('--in-img', type=str, help='Path to input image (PNG or OME-TIFF/TIFF)')
    inout_params.add_argument('--img-id', type=str, required=True, help='Image ID used as output filename prefix. When used with --in-json, selects the image to process')
    inout_params.add_argument('--catalog-yaml', type=str, default=None, help='Catalog YAML path (required if --update-catalog; default: <out-dir>/catalog.yaml)')

    aux_params1 = parser.add_argument_group("Auxiliary parameters for --ome2png")
    aux_params1.add_argument('--micron2pixel-csv', type=str, help='CSV file containing transformation parameters from microns to mosaic pixels (platform: Vizgen; typical: micron_to_mosaic_pixel_transform.csv)')
    aux_params1.add_argument("--px-per-um-x", type=float, help='Pixels per micrometer along X. Use for a plain (non-OME) TIFF that carries no pixel-size metadata but whose scale is known, e.g. a Stereo-seq *_regist.tif at 0.5um/pixel (--px-per-um-x 2). Requires --px-per-um-y.')
    aux_params1.add_argument("--px-per-um-y", type=float, help='Pixels per micrometer along Y (see --px-per-um-x)')
    aux_params1.add_argument("--offset-px-x", type=float, help='Offset in pixels along X, used with --px-per-um-x (default: 0)')
    aux_params1.add_argument("--offset-px-y", type=float, help='Offset in pixels along Y, used with --px-per-um-y (default: 0)')
    aux_params1.add_argument("--shrink-factor", type=float, default=None, help='Downsample the image by this factor in both dimensions before processing (e.g., 2.0 = half resolution). Reduces memory when used with --high-memory.')
    aux_params1.add_argument("--use-middle-page", action='store_true', default=False, help='Automatically select the middle page of the OME-TIFF if --page is not provided; only applicable when multiple pages are detected')
    aux_params1.add_argument("--page", type=int, help='Z-slice index to extract from multi-page OME-TIFF (3D)')
    aux_params1.add_argument("--level", type=int, help='Resolution level index to extract from OME-TIFF')
    aux_params1.add_argument("--series", type=int, help='Series index to extract from OME-TIFF')
    aux_params1.add_argument("--upper-thres-quantile", type=float, default=None, help='Rescale cap by quantile; mutually exclusive with --upper-thres-intensity')
    aux_params1.add_argument("--upper-thres-intensity", type=float, default=None, help='Rescale cap by intensity; mutually exclusive with --upper-thres-quantile')
    aux_params1.add_argument("--lower-thres-quantile", type=float, default=None, help='Rescale floor by quantile; mutually exclusive with --lower-thres-intensity')
    aux_params1.add_argument("--lower-thres-intensity", type=float, default=None, help='Rescale floor by intensity; mutually exclusive with --lower-thres-quantile')
    aux_params1.add_argument("--transparent-below", type=int, default=None, help='Set pixels below this value to transparent (range: 0-255)')
    aux_params1.add_argument("--colorize", type=str, help='Colorize a mono image using an RGB hex or name. Cannot be used with RGB images.')
    aux_params1.add_argument('--high-memory', action='store_true', default=False, help='Use a memory-intensive path for better performance on large OME-TIFFs')

    aux_params2 = parser.add_argument_group("Auxiliary parameters for --png2pmtiles")
    aux_params2.add_argument('--srs', type=str, default='EPSG:3857', help='Spatial reference system identifier (default: EPSG:3857)')
    aux_params2.add_argument('--mono', action='store_true', default=False, help='Input is single-band (mono) PNG. Skip it if --ome2png is enabled.')
    aux_params2.add_argument('--rgba', action='store_true', default=False, help='Input is 4-band RGBA PNG. Skip it if --ome2png is enabled')
    aux_params2.add_argument('--resample', type=str, default='cubic', help='Resampling method: near, bilinear, cubic, etc (default: cubic)')
    aux_params2.add_argument('--blocksize', type=int, default=512, help='Block size in pixels for GDAL operations (default: 512)')
    aux_params2.add_argument('--min-zoom', type=int, default=6, help='Minimum zoom level for PMTiles (default: 6)')
    aux_params2.add_argument('--max-zoom', type=int, help='Maximum zoom level for PMTiles (default: 20)')
    aux_params2.add_argument('--tile-format', type=str, default='png', choices=['png', 'webp'], help='Tile image format for PMTiles (default: png)')
    aux_params2.add_argument('--rescale', type=str, default=None, choices=['auto', 'linear', 'log', 'none'],
                             help='Rescale mode for geotiff2pmtiles; needed for 16-bit imagery (e.g. some '
                                  'Stereo-seq H&E TIFs), which the tool rejects without an explicit range. '
                                  'Use "linear" with --rescale-range.')
    aux_params2.add_argument('--rescale-range', type=str, default=None,
                             help='Input value range "min,max" for --rescale (required for 16-bit data; e.g. "0,65535").')
    aux_params2.add_argument('--threads', type=int, default=None, help="Number of geotiff2pmtiles workers, passed as --concurrency (default: the binary's own default, one per core)")
    aux_params2.add_argument('--max-ram-gb', type=float, default=None, help="Memory cap in GB for the geotiff2pmtiles tile store before it spills to disk, passed as --mem-limit <GB*1024> MB (default: the binary's own default, ~90%% of RAM)")
    aux_params2.add_argument('--gdal-only', action='store_true', default=False, help='If set, only run gdal_translate to convert a georeferenced GeoTIFF to PMTileswithout using geotiff2pmtiles')

    aux_params3 = parser.add_argument_group("Auxiliary parameters for --georeference", "Pick one of the following three ways to provide georeferencing bounds")
    aux_params3.add_argument('--georef-pixel-tsv', type=str, default=None, help='Bounds source: *.pixel.sorted.tsv.gz from run_ficture2. Skip it if --ome2png is enabled')
    aux_params3.add_argument('--georef-bounds-tsv', type=str, default=None, help='Bounds source TSV with one line: <ulx>,<uly>,<lrx>,<lry>. Skip it if --ome2png is enabled')
    aux_params3.add_argument('--georef-bounds', type=str, default=None, help='Bounds string: "<ulx>,<uly>,<lrx>,<lry>". Skip it if --ome2png is enabled')
    aux_params3.add_argument('--georef-detect', type=str, default=None, help="Used the detect bounds from image metadata (e.g., 'OME'). Extracted bounds will automatically be applied to png2pmtiles")
    aux_params3.add_argument('--georef-offset-x', type=float, default=0.0, help='Offset to add to X coordinates of georeference bounds (default: 0.0)')
    aux_params3.add_argument('--georef-offset-y', type=float, default=0.0, help='Offset to add to Y coordinates of georeference bounds (default: 0.0)')

    env_params = parser.add_argument_group("Env Parameters", "Environment parameters, e.g., tools.")
    env_params.add_argument('--pmtiles', type=str, default=f"{repo_dir}/submodules/pmtiles/pmtiles", help='Path to pmtiles binary from go-pmtiles (default: pmtiles)')
    env_params.add_argument('--gdal_translate', type=str, default=f"gdal_translate", help='Path to gdal_translate binary (default: gdal_translate)')
    env_params.add_argument('--gdaladdo', type=str, default=f"gdaladdo", help='Path to gdaladdo binary (default: gdaladdo)')
    env_params.add_argument('--gdalinfo', type=str, default=f"gdalinfo", help='Path to gdalinfo binary (default: gdalinfo)')
    env_params.add_argument('--geotiff2pmtiles', type=str, default=f"{repo_dir}/submodules/geotiff2pmtiles/geotiff2pmtiles", help='Path to geotiff2pmtiles binary (default: geotiff2pmtiles)')


    if len(_args) == 0:
        parser.print_help()
        sys.exit(1)
    args = parser.parse_args(_args)

    # sanity check
    # assert args.img_id, f"Provide an ID for the image using --img-id" # already required
    scheck_actions(args, ["--ome2png", "--png2pmtiles", "--georeference", "--rotate", "--flip-vertical", "--flip-horizontal"], context="actions")

    return args 

aux_image_arg={
    "ome2png": ["page", "level", "series", "upper_thres_quantile", "upper_thres_intensity", "lower_thres_quantile", "lower_thres_intensity", "transparent_below", "colorize", "high_memory", "shrink_factor", "px_per_um_x", "px_per_um_y", "offset_px_x", "offset_px_y"],
    "png2pmtiles": ["srs", "mono", "rgba", "resample", "blocksize", "pmtiles", "gdaladdo", "gdal_only", "min_zoom", "max_zoom", "tile_format", "geotiff2pmtiles", "rescale", "rescale_range", "threads", "max_ram_gb"],
    "georeference": ["georef_pixel_tsv", "georef_bounds_tsv", "georef_bounds", "srs"],
    "orientate": ["gdalinfo"]
}


# def get_mono(args):
#     # get the mono information
#     with tifffile.TiffFile(args.in_img) as tif:
#         n_pages = len(tif.pages)
#         if args.page is None:
#             if n_pages > 1:
#                 raise ValueError("In --ome2png, multiple pages detected. Please specify the page number to extract the image from")
#             elif n_pages == 1:
#                 args.page = 0
#             else:
#                 raise ValueError("In --ome2png, no pages detected in the OME-TIFF file")
#         page = tif.series[args.series].levels[args.level].pages[args.page]
#         if len(page.shape) == 3:
#             if page.shape[2] != 3:
#                 raise ValueError("In --ome2png, the colored image is not in RGB format")
#             args.mono = False
#         else:
#             args.mono = True
#     if args.colorize is not None:
#         assert args.mono is True, "In --ome2png, the colorize option is only available for black-and-white images"
#         args.mono = False
#     return args.mono


def import_image(_args):
    args=parse_arguments(_args)

    # output dir
    os.makedirs(args.out_dir, exist_ok=True)
    img_prefix =  os.path.join(args.out_dir, args.img_id)

    if args.catalog_yaml is None:
        args.catalog_yaml = os.path.join(args.out_dir, "catalog.yaml")
    
    # input files
    # read in_json if provided
    if args.in_json is not None:
        assert os.path.exists(args.in_json), f"File not found: {args.in_json} (--in-json)"
        xenium_ranger_data=load_file_to_dict(args.in_json)
        image_data = xenium_ranger_data.get("IMAGES", xenium_ranger_data)
        # only keep the key:value pairs that have a key in ["DAPI", "BOUNDARY_IMG", "INTERIOR_RNA_IMG", "INTERIOR_PROTEIN_IMG", "DAPI_3D", "DAPI_MIP"]
        args.in_img = image_data.get(args.img_id, None)

    assert args.in_img is not None and os.path.exists(args.in_img), "Please provide a valid input figure file using --in-img or --in-json with --img-id"
    
    # start mm
    mm = minimake()
    
    # 0. Check the orientation, and update it to the equivalent transformations
    if args.flip_vertical or args.flip_horizontal or args.rotate is not None:
        args.rotate, args.flip_vertical, args.flip_horizontal = update_orient (args.rotate, args.flip_vertical, args.flip_horizontal)
        
    # 1. Transform the figure
    if args.ome2png:
        prereq = [args.in_img]
        transform_prefix = f"{img_prefix}.transform"
        transform_bounds_tsv = f"{transform_prefix}.bounds.csv"   
        transform_f = f"{transform_prefix}.png"
        color_mode=f"{transform_prefix}.color.csv"

        assert not args.georef_bounds and not args.georef_pixel_tsv and not args.georef_bounds_tsv, f"Since --ome2png, skip --georef-pixel-tsv, --georef-bounds, and --georef-bounds-tsv. The georeferenced bounds will be automatically extract from the OME TIFF file"

        if args.use_middle_page:
            if args.page is not None:
                print(f"Warning: --use-middle-page is enabled, but --page {args.page} is provided, which will override the automatic page selection.", file=sys.stderr)
            else:
                with tifffile.TiffFile(args.in_img) as tif:
                    n_pages = len(tif.pages)
                    if n_pages > 1:
                        args.page = n_pages // 2
                        print(f"Multiple pages detected in OME-TIFF. Automatically select the middle page: {args.page}")
                    elif n_pages == 1:
                        args.page = 0
                        print(f"Single page detected in OME-TIFF. Select page: {args.page}")
                    else:
                        raise ValueError("In --ome2png, no pages detected in the OME-TIFF file")

        cmds = cmd_separator([], f"Converting OME TIFF ({args.in_img}) to PNG ({transform_f})")
        cmd= " ".join([
            "cartloader image_ome2png",
            f"--tif {args.in_img}", 
            f"--csv {args.micron2pixel_csv}" if args.micron2pixel_csv is not None else "",
            f"--out-prefix {transform_prefix}",
            f"--rotate-clockwise" if args.rotate == "90" else "", # Note image_ome2png has different options than the 90,180,270
            f"--rotate-counter" if args.rotate == "270" else "",
            # f"--flip-vertical" if args.flip_vertical else "",
            # f"--flip-horizontal" if args.flip_horizontal else "",
            f"--page {args.page}" if args.page is not None else "",
            f"--level {args.level}" if args.level is not None else "",
            f"--series {args.series}" if args.series is not None else "",
            "--skip-if-invalid" if args.skip_image_errors else "",
            f"--write-color-mode"
        ])
        cmd = add_param_to_cmd(cmd, args, aux_image_arg["ome2png"])
        cmds.append(cmd)
        # >1 output: transform_f, transform_prefix.bounds
        skipped_sentinel = f"{transform_prefix}.skipped"
        if args.skip_image_errors:
            # image_ome2png writes <prefix>.skipped when it gracefully skips a corrupt
            # image; still touch .done so downstream targets can no-op instead of erroring.
            cmds.append(f"if [ -f {skipped_sentinel} ]; then touch {transform_prefix}.done; "
                        f"else [ -f {transform_f} ] && [ -f {transform_bounds_tsv} ] && touch {transform_prefix}.done; fi")
        else:
            cmds.append(f"[ -f {transform_f} ] && [ -f {transform_bounds_tsv} ] && touch {transform_prefix}.done")
        mm.add_target(f"{transform_prefix}.done", prereq, cmds)

        # update for georeference and bounds
        args.georeference = True
        args.georef_bounds_tsv =  transform_bounds_tsv

        # # update the flip/rotate information and georeferencing
        # args.rotate=None
        # args.flip_vertical=False
        # args.flip_horizontal=False
        
        # update input for the next step
        flat_img = transform_f
    else:
        flat_img = args.in_img
        color_mode=None

    # 2. PNG → PMTiles pipeline (georeference/orientation/tiles)
    pipeline_result = None
    pmtiles_f = None
    if args.png2pmtiles:
        prereq = [f"{transform_prefix}.done"] if args.ome2png else [flat_img]

        pmtiles_f = os.path.join(args.out_dir, f"{args.img_id}.pmtiles")

        cmds = cmd_separator([], f"Converting PNG ({flat_img}) to PMTiles ({pmtiles_f})")
        cmd = " ".join([
            "cartloader image_png2pmtiles",
            # actions
            "--georeference" if args.georeference else "",
            f"--rotate {args.rotate}" if args.rotate else "",
            "--flip-vertical" if args.flip_vertical else "",
            "--flip-horizontal" if args.flip_horizontal else "", 
            "--geotif2mbtiles",
            "--mbtiles2pmtiles", # this step will write down a asset JSON file
            # in
            f"--in-img {flat_img}",
            # out
            f"--out-prefix {img_prefix}",
            # params
            f"--color-mode-record {color_mode}" if color_mode else "",
            f"--mono" if args.mono and not color_mode else "",
            f"--rgba" if args.rgba and not color_mode else "",
            f"--georef-detect {args.georef_detect}" if args.georef_detect else "",
            f"--gdal_translate {args.gdal_translate}" if args.gdal_translate else "",
            f"--georef-offset-x {args.georef_offset_x}",
            f"--georef-offset-y {args.georef_offset_y}",
        ])
        cmd = add_param_to_cmd(cmd, args, list(set(aux_image_arg["png2pmtiles"] + aux_image_arg["georeference"])))
        cmd = add_param_to_cmd(cmd, args, ["restart", "n_jobs"])
        if args.skip_image_errors and args.ome2png:
            # If the OME→PNG step gracefully skipped a corrupt image, there is no PNG to
            # tile; warn and leave no PMTiles (recipe still exits 0 so make continues).
            cmds.append(f"if [ -f {transform_prefix}.skipped ]; then "
                        f"echo 'WARNING: {args.img_id}: corrupt image skipped, not building PMTiles' >&2; "
                        f"else {cmd}; fi")
        else:
            cmds.append(cmd)
        mm.add_target(pmtiles_f, prereq, cmds)

    # 3. Update the catalog.yaml file with the new pmtiles and upload to AWS
    if args.update_catalog:
        if pmtiles_f is None:
            pmtiles_f = os.path.join(args.out_dir, f"{args.img_id}.pmtiles")
        prereq=[pmtiles_f, args.catalog_yaml]
        cmds = cmd_separator([], f"Updating yaml for pmtiles: {pmtiles_f}")        
        cmd= " ".join([
            "cartloader write_catalog_for_assets",
            f"--out-catalog {args.catalog_yaml}",
            f"--basemap {args.img_id}:{args.img_id}.pmtiles",
            f"--basemap-dir {args.out_dir}"
        ])
        if args.skip_image_errors and args.ome2png:
            # No PMTiles were produced for a skipped corrupt image; do not add it to the catalog.
            cmds.append(f"if [ -f {transform_prefix}.skipped ] || [ ! -f {pmtiles_f} ]; then "
                        f"echo 'WARNING: {args.img_id}: corrupt image skipped, catalog not updated' >&2; "
                        f"else {cmd}; fi")
        else:
            cmds.append(cmd)
        cmds.append(f"touch {pmtiles_f}.yaml.done")
        mm.add_target(f"{pmtiles_f}.yaml.done", prereq, cmds)

    ## write makefile
    make_f=os.path.join(args.out_dir, args.makefn) if args.makefn is not None else f"{img_prefix}.mk"
    mm.write_makefile(make_f)

    execute_makefile(make_f, dry_run=args.dry_run, restart=args.restart, n_jobs=args.n_jobs)


if __name__ == "__main__":
    # Get the base file name without extension
    script_name = os.path.splitext(os.path.basename(__file__))[0]

    # Dynamically get the function based on the script name
    func = getattr(sys.modules[__name__], script_name)

    # Call the function with command line arguments
    func(sys.argv[1:])

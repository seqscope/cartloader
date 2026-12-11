import sys, os, argparse, inspect, subprocess, json

from cartloader.image import configure_color_mode
from cartloader.image.stages import geotiff2pmtiles_limit_flags
from cartloader.utils.utils import scheck_actions, write_dict_to_file, execute_makefile, cmd_separator, scheck_app, create_custom_logger, read_minmax, flexopen
from cartloader.utils.orient_helper import update_orient
import tifffile
import numpy as np


def parse_arguments(_args):
    """
    Parse command-line arguments.
    """
    repo_dir = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

    parser = argparse.ArgumentParser(prog=f"cartloader {os.path.splitext(os.path.basename(__file__))[0]}", description="""
                                    Convert Xenium H&E image to PMTiles format based on the alignment information using affine transformation.
                                     """)

    run_params = parser.add_argument_group("Run Options")
    run_params.add_argument('--dry-run', action='store_true', default=False, help='Dry run. Generate only the Makefile without running it')
    run_params.add_argument('--restart', action='store_true', default=False, help='Restart the run. Ignore all intermediate files and start from the beginning')
    run_params.add_argument('--n-jobs', type=int, default=1, help='Number of jobs (processes) to run in parallel')
    run_params.add_argument('--makefn', type=str, default=None, help='The file name of the Makefile to generate (default: {out-prefix}.png2pmtiles.mk)')

    inout_params = parser.add_argument_group("Input/Output Parameters")
    inout_params.add_argument('--tif', type=str, required=True, help='Path to the input H&E OME-TIFF file')
    inout_params.add_argument('--csv', type=str, required=True, help='Path to the Xenium alignment CSV file')
    inout_params.add_argument('--out-prefix', type=str, help='Prefix for naming the output files.')
    inout_params.add_argument('--px-size-xy', type=float, default=None, help='Override pixel size in um for both X and Y dimensions. If provided, skip reading OME-TIFF metadata.')
    inout_params.add_argument('--morphology-px-size', type=float, default=None, help='Pixel size in um of the morphology image the alignment CSV maps into (e.g. pixel_size in an Atera experiment.spatial). The H&E pixel size is then derived from the CSV scale instead of the OME-TIFF metadata. Ignored when --px-size-xy is given.')

    key_params = parser.add_argument_group("Key parameters")
    key_params.add_argument('--threads', type=int, default=12, help='Number of threads to use for processing (default: 12)')
    key_params.add_argument('--max-ram-gb', type=float, default=None, help="Memory cap in GB for the geotiff2pmtiles tile store before it spills to disk, passed as --mem-limit <GB*1024> MB (default: the binary's own default, ~90%% of RAM)")
    key_params.add_argument('--remove-intermediate-files', action='store_true', default=False, help='If set, remove intermediate files (e.g., .mbtiles) after generating the final output.')
    key_params.add_argument('--gdal-only', action='store_true', default=False, help='If set, only run gdal_translate to convert a georeferenced GeoTIFF to PMTileswithout using geotiff2pmtiles')
    
    env_params = parser.add_argument_group("Env Parameters", "Environment parameters, e.g., tools.")
    env_params.add_argument('--pmtiles', type=str, default=f"{repo_dir}/submodules/pmtiles/pmtiles", help='Path to pmtiles binary from go-pmtiles (default: <cartloader_dir>/submodules/pmtiles/pmtiles)')
    env_params.add_argument('--gdal_translate', type=str, default=f"gdal_translate", help='Path to gdal_translate binary (default: gdal_translate)')
    env_params.add_argument('--gdalwarp', type=str, default=f"gdalwarp", help='Path to gdalwarp binary (default: gdalwarp)')
    env_params.add_argument('--gdaladdo', type=str, default=f"gdaladdo", help='Path to gdaladdo binary (default: gdaladdo)')
    env_params.add_argument('--gdalinfo', type=str, default=f"gdalinfo", help='Path to gdalinfo binary (default: gdalinfo)')
    env_params.add_argument('--geotiff2pmtiles', type=str, default=f"{repo_dir}/submodules/geotiff2pmtiles/geotiff2pmtiles", help='Path to geotiff2pmtiles binary (default: <cartloader_dir>/submodules/geotiff2pmtiles/geotiff2pmtiles)')
#    env_params.add_argument('--vips', type=str, default=f"vips", help='Path to vips binary (default: vips)')

    aux_params = parser.add_argument_group("Auxiliary Parameters")    
    aux_params.add_argument('--log', action='store_true', default=False)
    aux_params.add_argument('--log-suffix', type=str, default=".log")
    aux_params.add_argument('--min-zoom', type=int, default=6, help='Minimum zoom level for PMTiles (default: 6)')
    aux_params.add_argument('--max-zoom', type=int, help='Maximum zoom level for PMTiles (default: chosen by geotiff2pmtiles from the image resolution)')
    aux_params.add_argument('--tile-format', type=str, default='png', choices=['png', 'webp'], help='Tile image format for PMTiles (default: png)')

    if len(_args) == 0:
        parser.print_help()
        sys.exit(1)

    return parser.parse_args(_args)

def image_xenium_hne2pmtiles(_args):

    args=parse_arguments(_args)

    # dirs/files
    # - output dir
    out_dir = os.path.dirname(args.out_prefix)
    if len(out_dir) > 0:
        print(f"Creating output directory: {out_dir}")
        os.makedirs(out_dir, exist_ok=True)
    
    # - input image
    assert os.path.exists(args.tif), f"File not found: {args.tif} (--tif)"
    assert os.path.exists(args.csv), f"File not found: {args.csv} (--csv)"

    logger = create_custom_logger(__name__, args.out_prefix + args.log_suffix if args.log else None)
    logger.info("Analysis Started")

    ## Read the CSV file
    trans_mat = np.zeros((3,3), dtype=np.float64)
    with flexopen(args.csv, 'rt') as rf:
        toks = rf.readline().split(',')
        trans_mat[0,0] = float(toks[0])
        trans_mat[0,1] = float(toks[1])
        trans_mat[0,2] = float(toks[2])

        toks = rf.readline().split(',')
        trans_mat[1,0] = float(toks[0])
        trans_mat[1,1] = float(toks[1])
        trans_mat[1,2] = float(toks[2])

        toks = rf.readline().split(',')
        trans_mat[2,0] = float(toks[0])
        trans_mat[2,1] = float(toks[1])
        trans_mat[2,2] = float(toks[2])

    logger.info("Transformation Matrix: \n" + str(trans_mat))
    if trans_mat[1,0] > 0 or trans_mat[0,1] < 0:
        raise ValueError("The transformation matrix seems incorrect. Please check the CSV file.")
    #scale = np.sqrt(np.linalg.det(trans_mat))

    if args.px_size_xy is not None or args.morphology_px_size is not None:
        if args.px_size_xy is not None:
            px_size_xy = args.px_size_xy
            logger.info(f"Using overridden pixel size: {px_size_xy} um")
        else:
            # The CSV maps H&E pixels onto morphology pixels, so its scale times the morphology
            # pixel size is the H&E pixel size that keeps rotation and translation consistent.
            px_size_xy = float(np.linalg.svd(trans_mat[0:2, 0:2], compute_uv=False).mean()) * args.morphology_px_size
            logger.info(f"H&E pixel size derived from the alignment scale and the {args.morphology_px_size} um morphology pixel: {px_size_xy:.6f} um")
        px_size_x = px_size_y = px_size_xy
        offset_um_x = offset_um_y = 0.0
    else:
        logger.info("Reading OME-TIFF metadata for pixel size...")
        # [CSV processing and metadata extraction remain the same]
        with tifffile.TiffFile(args.tif, _multifile=False) as tif:
            logger.info(f"Loaded OME-TIFF file {args.tif}")
            
            meta = tifffile.xml2dict(tif.ome_metadata) ## extract metadata
            meta = meta['OME']['Image']['Pixels']
            logger.info("Metadata: \n" + json.dumps(meta, indent=2))            
            px_size_x = float(meta['PhysicalSizeX'])
            px_size_y = float(meta['PhysicalSizeY'])
            px_size_unit = meta.get('PhysicalSizeXUnit', 'um')
            if px_size_unit != 'um' and px_size_unit != 'µm':
                raise ValueError(f"Physical size unit is not in um: {px_size_unit}")
            offset_um_x = float(meta.get('OffsetX', 0))
            offset_um_y = float(meta.get('OffsetY', 0))

            logger.info("Physical Size X: {:.4f} um".format(px_size_x))
            logger.info("Physical Size Y: {:.4f} um".format(px_size_y))
            logger.info("Offset X: {:.4f} um".format(offset_um_x))
            logger.info("Offset Y: {:.4f} um".format(offset_um_y))

            ## Generate affine transformation matrix
            px_size_xy = (px_size_x + px_size_y) / 2.0

    # --- Robust similarity extraction (rotation/reflection + uniform scale) ---
    R = trans_mat[0:2, 0:2]
    t = trans_mat[0:2, 2]

    # Project R onto the closest rotation/reflection matrix (removes tiny shear)
    U, Svals, Vt = np.linalg.svd(R)
    R_ortho = U @ Vt

    # Preserve reflection if present (det can be -1 for reflection)
    if np.linalg.det(R_ortho) < 0:
        U[:, -1] *= -1
        R_ortho = U @ Vt

    # Uniform scale estimate (should be equal in both singular values for a true similarity transform)
    #scale = float(Svals.mean())
    #scale_source = np.mean(Svals)

    scale_source = float(Svals.mean())  # fixed_px per he_px (or similar)
    if not np.isfinite(scale_source) or scale_source <= 0:
        raise ValueError(f"Bad scale derived from CSV matrix: {scale_source}")

    logger.info(f"SVD Scale (Source um/px): {scale_source:.6f}")
    logger.info("SVD Rotation Matrix (Ortho): \n" + str(R_ortho))

    affine_mat = np.eye(3, dtype=np.float64)

    affine_mat[0:2, 0] = R_ortho[:, 0] * px_size_x
    affine_mat[0:2, 1] = R_ortho[:, 1] * px_size_y

    affine_mat[0, 2] = (t[0] / scale_source) * px_size_x + offset_um_x
    affine_mat[1, 2] = (t[1] / scale_source) * px_size_y + offset_um_y

    # scale_factor_x = px_size_x / scale_source
    # scale_factor_y = px_size_y / scale_source

    # affine_mat = np.eye(3, dtype=np.float64)
    # affine_mat[0:2, 0] = R_ortho[:, 0] * scale_factor_x
    # affine_mat[0:2, 1] = R_ortho[:, 1] * scale_factor_y
    # affine_mat[0:2, 2] = trans_mat[0:2, 2]

    # # --- 5. Half-Pixel Shift (Correctness) ---
    # # Shifts origin from Pixel Center (Alignment) to Pixel Corner (GDAL).
    # # Even if subtle, this is theoretically required for 0.0px accuracy.
    # vec_x = affine_mat[0:2, 0]
    # vec_y = affine_mat[0:2, 1]
    
    # shift_correction = 0.5 * (vec_x + vec_y)
    # affine_mat[0:2, 2] -= shift_correction

    # Rebuild a "clean" similarity transform (prevents drift from tiny numeric shear)
    # trans_clean = np.eye(3, dtype=np.float64)
    # trans_clean[0:2, 0:2] = R_ortho * scale
    # trans_clean[0:2, 2] = t

    # --- Convert pixel-units into microns using your existing logic ---
    # (equivalent to your current trans_mat / scale * px_size_xy, but with robust scale + shear removal)
    # um_per_fixed_px = px_size_xy / scale
    # affine_mat = trans_clean * um_per_fixed_px

    #logger.info(f"Similarity scale (pixels): {scale_source}")
    logger.info("Affine Transformation Matrix (in um): \n" + str(affine_mat))

    # # --- Optional: pixel-center -> pixel-corner correction (half-pixel shift) ---
    # if getattr(args, "pixel_origin", "corner") == "center":
    #     vec_x = affine_mat[0:2, 0]  # world delta for +1 in image X
    #     vec_y = affine_mat[0:2, 1]  # world delta for +1 in image Y
    #     affine_mat[0, 2] -= 0.5 * (vec_x[0] + vec_y[0])
    #     affine_mat[1, 2] -= 0.5 * (vec_x[1] + vec_y[1])
    #     logger.info("Applied half-pixel (center->corner) correction to translation.")

    # res_ratio = scale / px_size_xy
    # affine_mat = trans_mat * res_ratio

    # vec_x = affine_mat[0:2, 0]
    # vec_y = affine_mat[0:2, 1]

    # affine_mat[0, 2] -= 0.5 * (vec_x[0] + vec_y[0])
    # affine_mat[1, 2] -= 0.5 * (vec_x[1] + vec_y[1])
    #affine_mat = trans_mat / scale * px_size_xy
    
    #logger.info("Affine Transformation Matrix (in um): \n" + str(affine_mat))

    ## perform affine transformation and convert to georeferenced GeoTIFF using gdal_translate
    cmd = f"GDAL_NUM_THREADS={args.threads} {args.gdal_translate} -of GTiff -a_srs EPSG:3857 -a_gt {affine_mat[0,2]} {affine_mat[0,0]} {affine_mat[0,1]} {affine_mat[1,2]} {affine_mat[1,0]} {affine_mat[1,1]} '{args.tif}' '{args.out_prefix}.georef.tif'"
    logger.info("Running gdal_translate command:\n" + cmd)
    result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if result.returncode != 0:
        logger.error("gdal_translate failed with error:\n" + result.stderr)
        raise RuntimeError("gdal_translate command failed.")
        # fallback 
        # logger.info("Trying vips as a fallback...")
        # cmd = f"{args.vips} copy '{args.tif}' '{args.out_prefix}.png'"
        # logger.info("Running vips command:\n" + cmd)
        # result2 = subprocess.run(cmd, shell=True, capture_output=True, text=True)
        # if result2.returncode != 0:
        #     logger.error("vips failed with error:\n" + result2.stderr)
        #     raise RuntimeError("Both gdal_translate and vips commands failed.")
        # cmd = f"GDAL_NUM_THREADS={args.threads} {args.gdal_translate} -of GTiff -a_srs EPSG:3857 -a_gt {affine_mat[0,2]} {affine_mat[0,0]} {affine_mat[0,1]} {affine_mat[1,2]} {affine_mat[1,0]} {affine_mat[1,1]} '{args.out_prefix}.png' '{args.out_prefix}.georef.tif'"
        # logger.info("Running gdal_translate command:\n" + cmd)
        # result2 = subprocess.run(cmd, shell=True, capture_output=True, text=True)        
        # if result2.returncode != 0:
        #     logger.error("gdal_translate failed with error:\n" + result2.stderr)
        #     raise RuntimeError("gdal_translate command failed even after vips conversion.")

    ## steps convert the georeferenced GeoTIFF to PMTiles
    if args.gdal_only:    
        cmd = f"GDAL_NUM_THREADS={args.threads} gdal_translate -ot Byte -of mbtiles -b 1 -b 2 -b 3 -strict -co 'ZOOM_LEVEL_STRATEGY=UPPER' -co 'RESAMPLING=cubic' -co 'BLOCKSIZE=512' -co 'QUALITY=100' -a_srs EPSG:3857 {args.out_prefix}.georef.tif {args.out_prefix}.mbtiles"
        logger.info("Running gdal_translate command:\n" + cmd)
        result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
        if result.returncode != 0:
            logger.error("gdal_translate failed with error:\n" + result.stderr)
            raise RuntimeError("gdal_translate command failed.")
        
        cmd = f"GDAL_NUM_THREADS={args.threads} {args.gdaladdo} '{args.out_prefix}.mbtiles' -r cubic 2 4 8 16 32 64 128 256 512 1024"
        logger.info("Running gdal_translate command:\n" + cmd)
        result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
        if result.returncode != 0:
            logger.error("gdal_translate failed with error:\n" + result.stderr)
            raise RuntimeError("gdaladdo command failed.")

        cmd = f"{args.pmtiles} convert --force '{args.out_prefix}.mbtiles' '{args.out_prefix}.pmtiles'"
        logger.info("Running pmtiles convert command:\n" + cmd)
        result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
        if result.returncode != 0:
            logger.error("pmtiles convert failed with error:\n" + result.stderr)
            raise RuntimeError("pmtiles convert command failed.")
        
        if args.remove_intermediate_files:
            os.remove(f"{args.out_prefix}.mbtiles")
            os.remove(f"{args.out_prefix}.georef.tif")
            #os.remove(f"{args.out_prefix}.northup.tif")
            logger.info("Removed intermediate files.")
    else:
        ## perform gdalwrap to convert the GeoTIFF to northup
        cmd = f"GDAL_NUM_THREADS={args.threads} {args.gdalwarp} -r bilinear -of GTiff {args.out_prefix}.georef.tif {args.out_prefix}.warped.tif"
        logger.info("Running gdalwarp command:\n" + cmd)
        result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
        if result.returncode != 0:
            logger.error("gdalwarp failed with error:\n" + result.stderr)
            raise RuntimeError("gdalwarp command failed.")
        max_zoom_params = f"--max-zoom {args.max_zoom}" if args.max_zoom is not None else ""
        cmd = f"{args.geotiff2pmtiles} --format {args.tile_format} --min-zoom {args.min_zoom} {max_zoom_params} {geotiff2pmtiles_limit_flags(args.threads, args.max_ram_gb)}{args.out_prefix}.warped.tif {args.out_prefix}.pmtiles"
        logger.info("Running geotiff2pmtiles command:\n" + cmd)
        result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
        if result.returncode != 0:
            logger.error("geotiff2pmtiles failed with error:\n" + result.stderr)
            raise RuntimeError("geotiff2pmtiles command failed.")
        if args.remove_intermediate_files:
            os.remove(f"{args.out_prefix}.georef.tif")
            os.remove(f"{args.out_prefix}.warped.tif")
            logger.info("Removed intermediate files.")
 

    logger.info("Analysis Finished")


if __name__ == "__main__":
    # Get the base file name without extension
    script_name = os.path.splitext(os.path.basename(__file__))[0]

    # Dynamically get the function based on the script name
    func = getattr(sys.modules[__name__], script_name)

    # Call the function with command line arguments
    func(sys.argv[1:])

import sys, os, re, argparse, logging, subprocess, inspect, shlex
import pandas as pd
from pathlib import Path

from cartloader.utils.minimake import minimake
from cartloader.utils.utils import cmd_separator, scheck_app, create_custom_logger, load_file_to_dict, write_dict_to_file, read_minmax, flexopen, execute_makefile, valid_and_touch_cmd
from cartloader.utils.cartload_helper import copy_rgb_tsv, render_umap_cmd, umap_tippecanoe_cmd
from cartloader.utils.ficture2_helper import ficture2_params_to_factor_assets
from cartloader.utils.ficture2_helper_patch import (max_ram_flags, infer_tiled_query_layout, make_direct_pmtiles_cmd, make_direct_pmtiles_pyramid_cmd,
    make_dummy_factor_cmds, make_compact_pmtiles_cmd, make_index_filter_cmd)

def parse_arguments(_args):
    """
    Package SGE and optional FICTURE outputs into PMTiles and a catalog for CartoScope (sge → optional ficture2/joins → pmtiles → catalog)
    """
    repo_dir = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

    parser = argparse.ArgumentParser(
        prog=f"cartloader run_cartload2",
        description="Package SGE and optional FICTURE outputs into PMTiles and a catalog for CartoScope (sge → optional ficture2/joins → pmtiles → catalog)"
    )

    run_params = parser.add_argument_group("Run Options", "Execution controls for generating and running the Makefile")
    run_params.add_argument('--dry-run', action='store_true', default=False, help='Generate the Makefile but do not execute it')
    run_params.add_argument('--restart', action='store_true', default=False, help='Ignore existing outputs and re-run all steps')
    run_params.add_argument('--makefn', type=str, default="run_cartload2.mk", help='Name of the generated Makefile (default: run_cartload2.mk)')
    run_params.add_argument('--n-jobs', type=int, default=1, help='Number of parallel jobs to run (default: 1)')
    run_params.add_argument('--threads', type=int, default=4, help='Maximum number of threads per job for tippecanoe (default: 4)')
    run_params.add_argument('--max-ram-gb', type=float, default=None, help='Best-effort RAM target (decimal GB) passed as --max-ram-gb to every punkst tile-op command and, with --pmtiles-ficture2, to every point build-pyramid command; not a hard limit, applies per job (up to --n-jobs pyramid jobs run at once). Unset or 0 leaves them without a target (default: none)')
    run_params.add_argument('--log', action='store_true', default=False, help='Write logs to a file under the output directory')
    run_params.add_argument('--log-suffix', type=str, default=".log", help='Suffix for the log filename; final path is <out_dir>_cartload<suffix> (default: .log)')

    inout_params = parser.add_argument_group("Input/Output Parameters", "Primary input and output locations")
    inout_params.add_argument('--out-dir', type=str, required=True, help='Output directory (PMTiles, assets JSON, and catalog YAML)')
    inout_params.add_argument('--sge-dir', type=str, help='Path to SGE directory produced by "cartloader sge_convert"; must include SGE files and an assets JSON (see --in-sge-assets)')
    inout_params.add_argument('--fic-dir', type=str, help='Path to FICTURE results directory produced by "cartloader run_ficture2"; must include FICTURE results and a parameter JSON (see --in-fic-params)')
    inout_params.add_argument('--cell-assets', type=str, nargs="+", default=[], help='Optional list of cell asset JSON/YAML files produced by import_xenium_cell or import_visiumhd_cell')
    inout_params.add_argument('--background-assets', type=str, nargs="+", default=[], help='Optional list of background asset specs (JSON/YAML or inline id:path or id1:id2:path)')
    inout_params.add_argument('--square-assets', type=str, nargs="+", default=[], help='Optional list of square asset JSON/YAML files produced by import_visiumhd_square')

    key_params = parser.add_argument_group("Key Parameters", "Metadata")
    key_params.add_argument('--id', type=str, required=True, help='Identifier for the output assets; avoid whitespace (use "-" instead of "_")')
    key_params.add_argument('--title', type=str, help='Human-readable title for the output assets')
    key_params.add_argument('--desc', type=str, help='Short description of the output assets')

    aux_params = parser.add_argument_group("Auxiliary Parameters", "Advanced settings; defaults work for most cases")
    aux_params.add_argument('--in-sge-assets', type=str, default="sge_assets.json", help='File name of a SGE assets JSON/YAML under --sge-dir, providing paths to transcript, feature, minmax files (default: sge_assets.json)')
    aux_params.add_argument('--in-fic-params', type=str, default="ficture.params.json", help='File name of FICTURE params JSON/YAML under --fic-dir, providing FICTURE parameters (default: ficture.params.json)')
    aux_params.add_argument('--in-cell-params', type=str, nargs="+", default=[], help='Optional list of FICTURE cell parameter JSON/YAML files produced by run_ficture2_multi_cells')
    aux_params.add_argument('--out-fic-assets', type=str, default="ficture_assets.json", help='File name of output JSON/YAML for FICTURE asset metadata under --out-dir (default: ficture_assets.json)')
    aux_params.add_argument('--out-catalog', type=str, default="catalog.yaml", help='File name of output catalog YAML under --out-dir (default: catalog.yaml)')
    # sge scale
    # aux_params.add_argument('--sge-scale', type=int, default=1, help='Scale factor from input coordinates to output sge image pixels (default: 1)')
    # tippecanoe/PMTiles
    aux_params.add_argument('--rename-x', type=str, default='x:lon', help='Column rename mapping for X axis in tippecanoe, format old:new (default: x:lon)')
    aux_params.add_argument('--rename-y', type=str, default='y:lat', help='Column rename mapping for Y axis in tippecanoe, format old:new (default: y:lat)')
    aux_params.add_argument('--colname-feature', type=str, default='gene', help='Column name for feature/gene (default: gene)')
    aux_params.add_argument('--colname-count', type=str, default='count', help='Column name for molecule counts (default: count)')
    aux_params.add_argument('--replace-features', type=str, default=None, help='Path to a shared feature list (e.g. multi.features.tsv from the FICTURE multi output). When set, a header-normalized copy (multi.features.rehdr.tsv) is written and used as --in-features when packaging point PMTiles, so gene-to-bin assignment is identical across all batches that share this feature list (default: use the per-dataset feature list)')
    aux_params.add_argument('--in-bin-json', type=str, default=None, help='Optional precomputed gene->bin assignment JSON (spatula assign-feature2bin output / _bin_counts.json). When set, it is forwarded to run_tsv2pmtiles so point PMTiles reuse this shared assignment instead of deriving one from the per-sample feature list. Typically supplied by run_cartload2_multi so all samples share one gene-to-bin assignment and one unified counts view. Takes precedence over --replace-features for point binning.')
    aux_params.add_argument('--out-molecules-id', type=str, default='genes', help='Base name for output molecules PMTiles files (no directory)')
    aux_params.add_argument('--max-join-dist-um', type=float, default=0.1, help='Max distance (in µm) to associate molecules with decoded pixels (default: 0.1)')
    aux_params.add_argument('--join-tile-size', type=float, default=500, help='Tile size (in µm) when joining molecules with decoded pixels (default: 500)')
    aux_params.add_argument('--bin-count', type=int, default=50, help='Number of bins when splitting input molecules (default: 50)')
    aux_params.add_argument('--point-min-zoom', type=int, default=10, help='Minimum zoom for direct point PMTiles pyramid building (default: 10)')
    aux_params.add_argument('--point-max-zoom', type=int, default=18, help='Maximum zoom for direct point PMTiles export (default: 18)')
    aux_params.add_argument('--max-point-tile-bytes', type=int, default=1000000, help='Maximum tile size of points in bytes for tippecanoe/PMTiles (default: 1000000)')
    aux_params.add_argument('--max-point-feature-counts', type=int, default=100000, help='Maximum features of points per tile for tippecanoe/PMTiles (default: 100000)')
    aux_params.add_argument('--bin-pmtiles-from-joined', action='store_true', default=False, help='Legacy: build the per-bin molecule PMTiles ([out-molecules-id]_bin*.pmtiles) from the factor-joined molecules, so they also carry every FICTURE factor/probability column. By default they are built from the tiled transcripts (<sample>.tiled.tsv) and carry its columns only (X, Y, feature, count and any extra transcript columns such as cell_id); the factor columns are in [out-molecules-id]_all.pmtiles. No effect without decoded factors')
    aux_params.add_argument('--polygon-min-zoom', type=int, default=10, help='Minimum zoom of the hexagon and cell-boundary PMTiles built with --pmtiles-ficture2 (default: 10)')
    aux_params.add_argument('--polygon-max-zoom', type=int, default=18, help='Maximum zoom of the hexagon and cell-boundary PMTiles built with --pmtiles-ficture2 (default: 18)')
    aux_params.add_argument('--max-polygon-tile-bytes', type=int, default=50000000, help='Maximum tile size of polygons in bytes for tippecanoe/PMTiles (default: 50000000)')
    aux_params.add_argument('--max-polygon-feature-counts', type=int, default=5000000, help='Maximum features of polygons per tile for tippecanoe/PMTiles (default: 5000000)')
    aux_params.add_argument('--preserve-point-density-thres', type=int, default=1024, help='Tippecanoe point-density preservation threshold (default: 1024)')
    aux_params.add_argument('--umap-colname-factor', type=str, default='topK', help='Column name encoding the dominant factor assignment in a UMAP TSV (default: topK)')
    aux_params.add_argument('--umap-colname-x', type=str, default='UMAP1', help='Column name for the UMAP X coordinate (default: UMAP1)')
    aux_params.add_argument('--umap-colname-y', type=str, default='UMAP2', help='Column name for the UMAP Y coordinate (default: UMAP2)')
    aux_params.add_argument('--umap-min-zoom', type=int, default=0, help='Minimum zoom for generated UMAP PMTiles (default: 0)')
    aux_params.add_argument('--umap-max-zoom', type=int, default=18, help='Maximum zoom for generated UMAP PMTiles (default: 18)')
    aux_params.add_argument('--skip-umap', action='store_true', default=False, help='Skip UMAP PMTiles and copied UMAP assets even when UMAP inputs are present')
    aux_params.add_argument('--reuse-shared-umap-dir', type=str, default=None, help='Directory holding pre-built shared UMAP PMTiles named <factor>-umap.pmtiles (e.g. the run_cartload2_multi output root). When set, each factor\'s shared UMAP PMTiles is copied from here instead of re-running tippecanoe per sample (the shared UMAP is identical across samples)')
    # ?
    aux_params.add_argument('--skip-raster', action='store_true', default=False, help='Skip raster image generation (no GDAL/go-pmtiles required)')
    # tmp
    aux_params.add_argument('--tmp-dir', type=str, help='Temporary directory (default: <out_dir>/tmp). Also passed to punkst tile-op as --temp-dir for its spill files')
    aux_params.add_argument('--keep-intermediate-files', action='store_true', default=False, help='Keep intermediate files instead of cleaning up')
    # img
    aux_params.add_argument('--transparent-below', type=int, help='Set pixels below this value to transparent for dark background (range: 0~255)')
    aux_params.add_argument('--transparent-above', type=int, help='Set pixels above this value to transparent for light background (range: 0~255)')
    aux_params.add_argument('--sge-scale', type=int, default=1, help='scales input coordinates to pixels in the output image (default: 1)')
    aux_params.add_argument('--hex-thres-prob', type=float, default=0.0001, help='Minimum probability threshold for storing per-factor probability in hex PMTiles. With --cell-fit also applied to the per-cluster weights of the cell-point PMTiles')
    aux_params.add_argument('--cell-fit', action='store_true', default=False, help='Package the cell fit of the cell analyses that have one (run_ficture2_multi_cells --cell-fit; manifest keys cell_fit_xy_path and cell_fit_path): the cell-point PMTiles also store the fitted cluster (maxK), its weight (maxP) and one weight per cluster (see --hex-thres-prob), the cell-boundary PMTiles maxK and maxP. topK stays the assigned cluster. Without this option those manifest keys are ignored')
    aux_params.add_argument('--pmtiles-pmpoint', action='store_true', default=False, help='Use pmpoint/MLT instead of tippecanoe for point PMTiles generation (requires --pmpoint)')
    aux_params.add_argument('--pmtiles-tippecanoe', action='store_true', default=False, help='Use tippecanoe for point PMTiles generation (the default when neither --pmtiles-pmpoint nor --pmtiles-ficture2 is given)')
    aux_params.add_argument('--tile-format', choices=['MVT', 'MLT'], default=None, help='Tile format of the molecule (point) PMTiles built with --pmtiles-pmpoint or --pmtiles-ficture2 (default: MVT). tippecanoe writes MVT only')
    aux_params.add_argument('--tile-format-pmpoint', choices=['MLT', 'MVT'], default=None, help='Deprecated alias of --tile-format')
    aux_params.add_argument('--pmtiles-ficture2', action='store_true', default=False, help='Build the molecule, hexagon and cell-boundary PMTiles with punkst (FICTURE2) alone (tile-op, poly2pmtiles, build-pyramid) instead of spatula/pmpoint/tippecanoe. Cell-centroid and UMAP PMTiles still use tippecanoe')
    aux_params.add_argument('--use-image-png2pmtiles', action='store_true', default=False, help='Do not use image2pmtiles even if it is availableand use image_png2pmtiles instead')
    aux_params.add_argument('--pmpoint-compression-scale', type=float, default=10.0, help='Additional compression scale for pmpoint when --pmtiles-pmpoint is turned on. Default: 10.0')
    aux_params.add_argument('--raster-min-zoom', type=int, default=6, help='Minimum zoom for generated Raster PMTiles (default: 6)')
    aux_params.add_argument('--raster-max-zoom', type=int, default=18, help='Maximum zoom for generated UMAP PMTiles (default: 18)')


    env_params = parser.add_argument_group("Env Parameters", "Tool paths (override defaults if needed)")
    # aux_params.add_argument('--magick', type=str, default=f"magick", help='Path to ImageMagick binary') # Disable this function. The user need to add the path to the ImageMagick binary directory to the PATH environment variable
    env_params.add_argument('--gzip', type=str, default="gzip", help='Path to gzip-compatible binary (tip: use "pigz" for speed)')
    env_params.add_argument('--pmtiles', type=str, default=f"{repo_dir}/submodules/pmtiles/pmtiles", help='Path to pmtiles binary from go-pmtiles')
    env_params.add_argument('--gdal_translate', type=str, default=f"gdal_translate", help='Path to gdal_translate binary')
    env_params.add_argument('--gdaladdo', type=str, default=f"gdaladdo", help='Path to gdaladdo binary')
    env_params.add_argument('--tippecanoe', type=str, default=f"{repo_dir}/submodules/tippecanoe/tippecanoe", help='Path to tippecanoe binary') # default=f"{repo_dir}/submodules/tippecanoe/tippecanoe",
    env_params.add_argument('--spatula', type=str, default=f"{repo_dir}/submodules/spatula/bin/spatula",  help='Path to spatula binary') # default=f"{repo_dir}/submodules/spatula/bin/spatula",
    env_params.add_argument('--pmpoint', type=str, default=f"{repo_dir}/submodules/pmpoint/bin/pmpoint",  help='Path to pmpoint binary') # default=f"{repo_dir}/submodules/pmpoint/bin/pmpoint",
    env_params.add_argument('--ficture2', type=str, default=os.path.join(repo_dir, "submodules", "punkst"), help='Path to punkst (ficture2) repository (default: <cartloader_dir>/submodules/punkst)')

    if len(_args) == 0:
        parser.print_help()
        sys.exit(1)

    args=parser.parse_args(_args)

    # dir
    if args.tmp_dir is None:
        args.tmp_dir = os.path.join(args.out_dir, "tmp")

    if args.pmtiles_tippecanoe and (args.pmtiles_pmpoint or args.pmtiles_ficture2):
        parser.error("--pmtiles-tippecanoe cannot be combined with --pmtiles-pmpoint or --pmtiles-ficture2")

    # molecule tile format: --tile-format wins over its deprecated alias; MVT by default
    args.tile_format = args.tile_format or args.tile_format_pmpoint or "MVT"
    if args.tile_format == "MLT" and not (args.pmtiles_pmpoint or args.pmtiles_ficture2):
        parser.error("--tile-format MLT requires --pmtiles-pmpoint or --pmtiles-ficture2 (tippecanoe writes MVT only)")

    # env
    scheck_app(args.spatula)
    scheck_app(args.tippecanoe)
    if not args.skip_raster:
        scheck_app(args.pmtiles)
        if args.use_image_png2pmtiles:
            scheck_app(args.gdal_translate)
            scheck_app(args.gdaladdo)

    return args

def pick_sge_inputs(args):
    # Try SGE JSON
    if args.sge_dir:
        sge_json = os.path.join(args.sge_dir, args.in_sge_assets)
        sge = load_file_to_dict(sge_json)
        if all(k in sge for k in ("transcript", "feature", "minmax")):
            return (sge["transcript"], sge["feature"], sge["minmax"], f"{sge_json} (provided by --sge-dir and --in-sge-assets)")
    # fallthrough, try FICTURE
    if args.fic_dir:
        fic_json = os.path.join(args.fic_dir, args.in_fic_params)
        fic = load_file_to_dict(fic_json).get("in_sge", {})
        #need = ("in_transcript", "in_feature", "in_minmax")
        need = ("in_tiled", "in_feature", "in_minmax")
        if all(k in fic for k in need):
            return (fic["in_tiled"], fic["in_feature"], fic["in_minmax"], f"{fic_json} (provided by --fic-dir and --in-fic-params)")
        # has fic_dir but missing keys, concise error
        missing = ",".join(k for k in need if k not in fic)
        raise KeyError(f"Path not provided for SGE. Missing keys {missing} in FICTURE JSON {fic_json} (provided by --fic-dir and --in-fic-params)")
    # neither source provided, actionable error
    raise KeyError("Path not provided for SGE. Provide using --sge-dir with --in-sge-assets or --fic-dir with --in-fic-params")

def process_umap(umap, mm, args, out_prefix, model_id, fic_jsonf, reuse_pmtiles=None):
    """Add Makefile target to convert a UMAP bundle into PMTiles and copies.

    When ``reuse_pmtiles`` is given, the PMTiles are copied from that pre-built file
    (e.g. a shared UMAP already materialized once by run_cartload2_multi) instead of
    re-running tippecanoe. The cheap tsv/png copies are still made locally."""
    if not umap:
        return None

    umap_tsv = umap.get("tsv", None)
    umap_png = umap.get("png", None)
    umap_idv_png = umap.get("ind_png", None)
    for f in (umap_tsv, umap_png, umap_idv_png):
        assert f is not None, f"UMAP entry incomplete for model {model_id} in FICTURE params {fic_jsonf} (provided by --fic-dir and --in-fic-params)"
        assert os.path.exists(f), f"UMAP file not found: {f} for model {model_id} in FICTURE params {fic_jsonf} (provided by --fic-dir and --in-fic-params)"

    cmds = cmd_separator([], f"Converting UMAP for {model_id} into PMTiles and copying relevant files..")
    prerequisites = [umap_tsv, umap_png, umap_idv_png]
    outfiles=[]

    umap_tsv_out = f"{out_prefix}-umap.tsv.gz"
    if umap_tsv.endswith(".gz"):
        cmds.append(f"cp {umap_tsv} {umap_tsv_out}")
    else:
        cmds.append(f"{args.gzip} -c '{umap_tsv}' > '{umap_tsv_out}'")
    outfiles.append(umap_tsv_out)

    cmds.append(f"cp {umap_png} {out_prefix}.umap.png")
    outfiles.append(f"{out_prefix}.umap.png")

    cmds.append(f"cp {umap_idv_png} {out_prefix}.umap.single.prob.png")
    outfiles.append(f"{out_prefix}.umap.single.prob.png")

    umap_ndjson = f"{out_prefix}-umap.ndjson"
    umap_pmtiles = f"{out_prefix}-umap.pmtiles"
    if reuse_pmtiles is not None:
        # Reuse the shared UMAP PMTiles built once upstream instead of re-tippecanoe-ing.
        cmds.append(f"cp {reuse_pmtiles} {umap_pmtiles}")
        prerequisites.append(reuse_pmtiles)
    else:
        cmds.append(render_umap_cmd(umap_tsv_out, umap_ndjson,
                                    args.umap_colname_factor, args.umap_colname_x, args.umap_colname_y))
        cmds.append(umap_tippecanoe_cmd(umap_pmtiles, umap_ndjson, args.tippecanoe, args.tmp_dir,
                                        threads=args.threads, min_zoom=args.umap_min_zoom,
                                        max_zoom=args.umap_max_zoom,
                                        preserve_thres=args.preserve_point_density_thres))
        if not args.keep_intermediate_files:
            cmds.append(f"rm -f {umap_ndjson}")
    outfiles.append(umap_pmtiles)

    touch_flag_cmd=valid_and_touch_cmd(outfiles, f"{out_prefix}-umap.done") # this only touch the flag file when all output files exist
    cmds.append(touch_flag_cmd)
    target = f"{out_prefix}-umap.done"
    mm.add_target(target, prerequisites, cmds)
    return target

def run_cartload2(_args):
    """
    Build resources for CartoScope
    """

    # parse argument
    args=parse_arguments(_args)

    logger = create_custom_logger(__name__, args.out_dir + "_cartload" + args.log_suffix if args.log else None)
    logger.info("Analysis started")

    ficture2bin = os.path.join(args.ficture2, "bin/punkst")
    assert os.path.exists(ficture2bin), f"File not found: {ficture2bin}. FICTURE2 Directory should include bin/punkst (--ficture2)"

    # start mm
    mm = minimake()

    # create output directory if needed
    os.makedirs(args.out_dir, exist_ok=True)
    os.makedirs(args.tmp_dir, exist_ok=True)

    # output files/prefix
    out_catalog_f = os.path.join(args.out_dir,args.out_catalog)
    out_assets_f = os.path.join(args.out_dir, args.out_fic_assets)
    out_molecules_prefix=os.path.join(args.out_dir,args.out_molecules_id)

    # 1. Load SGE metadata or FICTURE metadata to define and

    #in_molecules, in_features, in_minmax, src_hint = pick_sge_inputs(args)
    in_tiled, in_features, in_minmax, src_hint = pick_sge_inputs(args)
    assert os.path.exists(f"{in_tiled}.tsv"), f"File not found: {in_tiled}.tsv (tiled transcript) {src_hint}"
    assert os.path.exists(f"{in_tiled}.index"), f"File not found: {in_tiled}.index (tiled transcript) {src_hint}"
    assert os.path.exists(in_features), f"File not found: {in_features} (feature) {src_hint}"
    assert os.path.exists(in_minmax), f"File not found: {in_minmax} (minmax) {src_hint}"

    # 2. deploy SGE
    if not args.skip_raster:
        ## create raster mono pmtiles for SGE
        cmds = cmd_separator([], f"Converting SGE counts into PMTiles")
        if args.use_image_png2pmtiles:
            cmd = " ".join([
                "cartloader", "run_tsv2mono",
                "--in-tsv", f"{in_tiled}.tsv",
                "--in-minmax", in_minmax,
                "--out-prefix", f"{args.out_dir}/sge-mono",
                "--colname-count", args.colname_count,
                "--main",
                "--units-per-pixel", str(args.sge_scale),
                f"--pmtiles '{args.pmtiles}'",
                f"--gdal_translate '{args.gdal_translate}'",
                f"--gdaladdo '{args.gdaladdo}'",
                f"--spatula '{args.spatula}'",
                "--keep-intermediate-files" if args.keep_intermediate_files else "",
                "--use-gdal",
            ])
        else:
            cmd = " ".join([
                "cartloader", "run_tsv2mono",
                "--in-tsv", f"{in_tiled}.tsv",
                "--in-minmax", in_minmax,
                "--out-prefix", f"{args.out_dir}/sge-mono",
                "--colname-count", args.colname_count,
                "--main",
                "--units-per-pixel", str(args.sge_scale),
                f"--spatula '{args.spatula}'",
                f"--ficture2 '{args.ficture2}'",
                "--keep-intermediate-files" if args.keep_intermediate_files else "",
            ])

        cmds.append(cmd)
        # Use a flag to make sure both light and dark pmtiles are done
        tsv2mono_flag = f"{args.out_dir}/sge-mono.done"
        cmds.append(f"[ -f {args.out_dir}/sge-mono-dark.pmtiles.done ] && [ -f {args.out_dir}/sge-mono-light.pmtiles.done ] && touch {tsv2mono_flag}")
        mm.add_target(tsv2mono_flag, [f"{in_tiled}.tsv", in_minmax], cmds)

    ## load cell parameters
    in_cell_params = []
    for cell_param_f in args.in_cell_params:
        assert os.path.exists(cell_param_f), f"File not found: {cell_param_f} (in-cell-params)"
        cell_param_data = load_file_to_dict(cell_param_f)
        in_cell_params.append(cell_param_data["cell_params"])

    ## 3. deploy FICTURE results
    join_pixel_bins = []
    join_pixel_ids = []
    join_pixel_res = []
    if args.fic_dir is not None:
        fic_jsonf = os.path.join(args.fic_dir, args.in_fic_params)
        fic_data = load_file_to_dict(fic_jsonf)
        in_fic_params = fic_data.get("train_params", [])
        if len(in_fic_params) == 0:
            # Expected for a manifest written by run_ficture2_multi --prepare-only: the
            # dataset is packaged with no factor layers (transcripts + raster + images).
            logger.warning(f"FICTURE 'train_params' is empty in {fic_jsonf} (provided by --fic-dir and "
                           f"--in-fic-params); packaging without any factor layers")

        # create the output assets json
        out_fic_assets = ficture2_params_to_factor_assets(in_fic_params, args.skip_raster, in_cell_params)

        train_targets = []

        minmax = read_minmax(in_minmax, "row")
        xmin = minmax["xmin"]
        xmax = minmax["xmax"]
        ymin = minmax["ymin"]
        ymax = minmax["ymax"]

        for cell_param in in_cell_params:
            model_id = cell_param["model_id"]
            model_rgb = cell_param["cmap"]
            cell_xy_f = cell_param.get("cell_xy_path", None)
            cell_boundaries_f = cell_param.get("cell_boundaries_path", None)
            cell_clust_f = cell_param.get("cluster_path", None)
            # set by run_ficture2_multi_cells --drop-unclustered-cells
            cell_drop_unclustered = bool(cell_param.get("drop_unclustered_cells", False))
            # --cell-fit: the manifest of an analysis run with run_ficture2_multi_cells
            # --cell-fit names the cell-point table with the fitted cluster and the
            # per-cluster weights attached, and the sample's cell fit table (fitted cluster
            # and weight per cell). The cell-point layer is then built from the former and
            # the boundaries get maxK/maxP from the latter; topK stays the assigned cluster
            # in both. The keys are read only on request: a manifest may carry them from a
            # fit that was planned but never built.
            cell_fit_xy_f = cell_fit_f = None
            if args.cell_fit:
                cell_fit_xy_f = cell_param.get("cell_fit_xy_path", None) if cell_xy_f is not None else None
                cell_fit_f = cell_param.get("cell_fit_path", None) if cell_boundaries_f is not None else None
                if (cell_xy_f is not None and cell_fit_xy_f is None) or (cell_boundaries_f is not None and cell_fit_f is None):
                    logger.warning(f"--cell-fit: the manifest of cell analysis {model_id} names no cell fit for "
                                   f"{' and '.join(n for n, m in (('the cell points', cell_xy_f is not None and cell_fit_xy_f is None), ('the cell boundaries', cell_boundaries_f is not None and cell_fit_f is None)) if m)} "
                                   f"(run run_ficture2_multi_cells --cell-fit on it first); packaged without maxK/maxP there")
            model_manifolds = cell_param.get("manifolds", {})
            out_id = model_id.replace("_", "-")
            out_prefix = f"{args.out_dir}/{out_id}"
            sample_umap_ndjson = f"{out_prefix}-umap.ndjson"
            sample_umap_pmtiles = f"{out_prefix}-umap.pmtiles"
            shared_umap_ndjson = f"{out_prefix}-shared-umap.ndjson"
            shared_umap_pmtiles = f"{out_prefix}-shared-umap.pmtiles"

            if not args.skip_umap and "sample" in model_manifolds:
                sample_manifold = model_manifolds["sample"]
                if "umap" in sample_manifold:
                    cmds = cmd_separator([], f"Converting sample UMAP for {model_id} into PMTiles and copying relevant files..")
                    umap_tsv = sample_manifold["umap"]["tsv"]
                    umap_png = sample_manifold["umap"]["png"]

                    prerequisites = [umap_tsv, umap_png]
                    outfiles=[]

                    convert_cmd = " ".join([
                        "cartloader", "render_umap",
                        f"--input {umap_tsv}",
                        f"--out {sample_umap_ndjson}",
                        f"--colname-factor {args.umap_colname_factor}",
                        f"--colname-x {args.umap_colname_x}",
                        f"--colname-y {args.umap_colname_y}"
                    ])
                    cmds.append(convert_cmd)

                    # 2) ndjson to pmtiles
                    tippecanoe_cmd = " ".join([
                        f"TIPPECANOE_MAX_THREADS={args.threads}",
                        f"'{args.tippecanoe}'",
                        f"-t {args.tmp_dir}",
                        f"-o {sample_umap_pmtiles}",
                        "-Z", str(args.umap_min_zoom),
                        "-z", str(args.umap_max_zoom),
                        "-l", "umap",
                        "--force",
                        "--drop-densest-as-needed",
                        "--extend-zooms-if-still-dropping",
                        "--no-duplication",
                        f"--preserve-point-density-threshold={args.preserve_point_density_thres}",
                        sample_umap_ndjson
                    ])
                    cmds.append(tippecanoe_cmd)
                    if not args.keep_intermediate_files:
                        cmds.append(f"rm -f {sample_umap_ndjson}")
                    outfiles.append(sample_umap_pmtiles)

                    cmds.append(f"cp {umap_tsv} {out_prefix}-umap.tsv.gz")
                    cmds.append(f"cp {umap_png} {out_prefix}.umap.png")
                    outfiles.append(f"{out_prefix}-umap.tsv.gz")
                    outfiles.append(f"{out_prefix}.umap.png")

                    touch_flag_cmd=valid_and_touch_cmd(outfiles, f"{out_prefix}-umap.done") # this only touch the flag file when all output files exist
                    cmds.append(touch_flag_cmd)
                    mm.add_target(f"{out_prefix}-umap.done", prerequisites, cmds)

            if not args.skip_umap and "shared" in model_manifolds:
                if "analysis_type" in cell_param and cell_param["analysis_type"] == "multi-sample":
                    shared_manifold = model_manifolds["shared"]
                    if "umap" in shared_manifold:
                        cmds = cmd_separator([], f"Converting shared UMAP for {model_id} into PMTiles and copying relevant files..")
                        umap_tsv = shared_manifold["umap"]["tsv"]
                        umap_png = shared_manifold["umap"]["png"]

                        prerequisites = [umap_tsv, umap_png]
                        outfiles=[]

                        if args.reuse_shared_umap_dir:
                            # Reuse the shared UMAP PMTiles built once by run_cartload2_multi
                            # instead of re-running tippecanoe for every sample.
                            reuse_pmtiles = os.path.join(args.reuse_shared_umap_dir, f"{out_id}-umap.pmtiles")
                            cmds.append(f"cp {reuse_pmtiles} {shared_umap_pmtiles}")
                            prerequisites.append(reuse_pmtiles)
                        else:
                            convert_cmd = " ".join([
                                "cartloader", "render_umap",
                                f"--input {umap_tsv}",
                                f"--out {shared_umap_ndjson}",
                                f"--colname-factor {args.umap_colname_factor}",
                                f"--colname-x {args.umap_colname_x}",
                                f"--colname-y {args.umap_colname_y}"
                            ])
                            cmds.append(convert_cmd)

                            # 2) ndjson to pmtiles
                            tippecanoe_cmd = " ".join([
                                f"TIPPECANOE_MAX_THREADS={args.threads}",
                                f"'{args.tippecanoe}'",
                                f"-t {args.tmp_dir}",
                                f"-o {shared_umap_pmtiles}",
                                "-Z", str(args.umap_min_zoom),
                                "-z", str(args.umap_max_zoom),
                                "-l", "umap",
                                "--force",
                                "--drop-densest-as-needed",
                                "--extend-zooms-if-still-dropping",
                                "--no-duplication",
                                f"--preserve-point-density-threshold={args.preserve_point_density_thres}",
                                shared_umap_ndjson
                            ])
                            cmds.append(tippecanoe_cmd)
                            if not args.keep_intermediate_files:
                                cmds.append(f"rm -f {shared_umap_ndjson}")
                        outfiles.append(shared_umap_pmtiles)

                        cmds.append(f"cp {umap_tsv} {out_prefix}-shared-umap.tsv.gz")
                        cmds.append(f"cp {umap_png} {out_prefix}-shared.umap.png")
                        outfiles.append(f"{out_prefix}-shared-umap.tsv.gz")
                        outfiles.append(f"{out_prefix}-shared.umap.png")

                        touch_flag_cmd=valid_and_touch_cmd(outfiles, f"{out_prefix}-shared-umap.done") # this only touch the flag file when all output files exist
                        cmds.append(touch_flag_cmd)
                        mm.add_target(f"{out_prefix}-shared-umap.done", prerequisites, cmds)

            if cell_xy_f is not None:
                cmds = cmd_separator([], f"Creating cell PMTiles for {model_id}..")
                prerequisites = [cell_xy_f]
                outfiles=[]
                if not os.path.exists(cell_xy_f):
                    raise FileNotFoundError(f"Cell XY file not found: {cell_xy_f} for model {model_id} in cell parameters (provided by --in-cell-params)")
                if cell_fit_xy_f is not None:
                    if not os.path.exists(cell_fit_xy_f):
                        raise FileNotFoundError(f"Cell fit XY file not found: {cell_fit_xy_f} for model {model_id} in cell parameters (provided by --in-cell-params). It is written by run_ficture2_multi_cells --cell-fit, which has to be run before packaging")
                cmd = " ".join([
                    "cartloader", "run_cells2pmtiles",
                    "--in-tsv", cell_xy_f if cell_fit_xy_f is None else f"{cell_fit_xy_f} --weight-cols-after maxP --thres-prob {args.hex_thres_prob}",
                    "--out-prefix", f"{out_prefix}-cells",
                    "--threads", str(args.threads),
                    "--max-tile-bytes", str(args.max_polygon_tile_bytes),
                    "--max-feature-counts", str(args.max_polygon_feature_counts),
                    "--preserve-point-density-thres", str(args.preserve_point_density_thres),
                    f"--tippecanoe '{args.tippecanoe}'",
                    f"--log --log-suffix '{args.log_suffix}'" if args.log else "",
                    f"--tmp-dir '{args.tmp_dir}'",
                    "--keep-intermediate-files" if args.keep_intermediate_files else ""
                ])
                cmds.append(cmd)
                prerequisites.append(cell_xy_f if cell_fit_xy_f is None else cell_fit_xy_f)
                outfiles.append(f"{out_prefix}-cells.pmtiles")
                touch_flag_cmd=valid_and_touch_cmd(outfiles, f"{out_prefix}-cells.done") # this only touch the flag file when all output files exist
                cmds.append(touch_flag_cmd)
                mm.add_target(f"{out_prefix}-cells.done", prerequisites, cmds)

            if cell_boundaries_f is not None:
                cmds = cmd_separator([], f"Creating boundary PMTiles for {model_id}..")
                prerequisites = [cell_boundaries_f, cell_clust_f]
                outfiles=[]
                if not os.path.exists(cell_boundaries_f):
                    raise FileNotFoundError(f"Cell boundaries file not found: {cell_boundaries_f} for model {model_id} in cell parameters (provided by --in-cell-params)")
                if cell_fit_f is not None:
                    if not os.path.exists(cell_fit_f):
                        raise FileNotFoundError(f"Cell fit file not found: {cell_fit_f} for model {model_id} in cell parameters (provided by --in-cell-params). It is written by run_ficture2_multi_cells --cell-fit, which has to be run before packaging")
                    prerequisites.append(cell_fit_f)
                if args.pmtiles_ficture2:
                    # punkst only: single-zoom polygons from the vertex table, then the
                    # lower zooms rebuilt from the same vertices. Polygons are kept whole
                    # in every tile they touch, as with tippecanoe --no-clipping.
                    bnd_geom = os.path.join(args.tmp_dir, f"{out_id}-boundaries.geom.csv")
                    bnd_props = os.path.join(args.tmp_dir, f"{out_id}-boundaries.props.tsv")
                    bnd_z = f"{out_prefix}-boundaries.z{args.polygon_max_zoom}.pmtiles"
                    bnd_layer = re.sub(r"[^A-Za-z0-9_]", "", f"{out_id}boundaries")
                    cmds.append(f"mkdir -p {shlex.quote(args.tmp_dir)}")
                    bnd_fit_arg = "" if cell_fit_f is None else f", in_fit='{cell_fit_f}'"
                    cmds.append(
                        "python3 -c \"from cartloader.utils.cartload_helper import prepare_punkst_boundaries; "
                        f"prepare_punkst_boundaries('{cell_boundaries_f}', '{cell_clust_f}', '{bnd_geom}', '{bnd_props}'{', drop_missing=True' if cell_drop_unclustered else ''}{bnd_fit_arg})\""
                    )
                    cmds.append(" ".join([
                        shlex.quote(ficture2bin), "poly2pmtiles-generic",
                        "--in-tsv", shlex.quote(bnd_props),
                        "--id-col cell_id", "--string-cols topK" if cell_fit_f is None else "--string-cols topK,maxK --float-cols maxP",
                        "--in-geom", shlex.quote(bnd_geom),
                        "--g-icol-id 0 --g-icol-x 1 --g-icol-y 2",
                        "--format MVT",
                        "--pmtiles-zoom", str(args.polygon_max_zoom),
                        "--no-clipping --tile-buffer-px 0",
                        "--layer-name", bnd_layer,
                        "--threads", str(args.threads),
                        "--out", shlex.quote(bnd_z),
                    ]))
                    cmds.append(" ".join([
                        shlex.quote(ficture2bin), "build-pyramid",
                        "--polygon-in", shlex.quote(bnd_z),
                        "--polygon-id-col cell_id",
                        "--polygon-source", shlex.quote(bnd_geom),
                        "--icol-id 0 --icol-x 1 --icol-y 2",
                        "--min-zoom", str(args.polygon_min_zoom),
                        "--max-tile-bytes", str(args.max_polygon_tile_bytes),
                        "--max-tile-features", str(args.max_polygon_feature_counts),
                        "--no-clipping",
                        "--threads", str(args.threads),
                        "--out", shlex.quote(f"{out_prefix}-boundaries.pmtiles"),
                    ]))
                    if not args.keep_intermediate_files:
                        cmds.append(f"rm -f {shlex.quote(bnd_z)} {shlex.quote(bnd_geom)} {shlex.quote(bnd_props)}")
                else:
                    cmd = " ".join([
                        "cartloader", "run_boundaries2pmtiles",
                        "--in-csv", cell_boundaries_f,
                        "--in-format 10x_xenium",
                        "--in-clust", cell_clust_f + (" --drop-unclustered" if cell_drop_unclustered else "") + (f" --in-cell-fit {cell_fit_f}" if cell_fit_f is not None else ""),
                        "--out-prefix", f"{out_prefix}-boundaries",
                        "--threads", str(args.threads),
                        "--max-tile-bytes", str(args.max_polygon_tile_bytes),
                        "--max-feature-counts", str(args.max_polygon_feature_counts),
                        "--preserve-point-density-thres", str(args.preserve_point_density_thres),
                        f"--tippecanoe '{args.tippecanoe}'",
                        f"--log --log-suffix '{args.log_suffix}'" if args.log else "",
                        f"--tmp-dir '{args.tmp_dir}'",
                        "--keep-intermediate-files" if args.keep_intermediate_files else ""
                    ])
                    cmds.append(cmd)
                prerequisites.append(cell_boundaries_f)
                outfiles.append(f"{out_prefix}-boundaries.pmtiles")
                touch_flag_cmd=valid_and_touch_cmd(outfiles, f"{out_prefix}-boundaries.done") # this only touch the flag file when all output files exist
                cmds.append(touch_flag_cmd)
                mm.add_target(f"{out_prefix}-boundaries.done", prerequisites, cmds)

            cmds = cmd_separator([], f"Copying relevant files for {model_id}..")
            cell_de_tsvf = cell_param["cluster_de"]
            cell_info_tsvf = cell_param["cluster_info"]
            cell_post_tsvf = cell_param["cluster_pseudobulk"]
            cell_heatmap_pdf = cell_param["cluster_model_heatmap_pdf"]
            cell_heatmap_tsv = cell_param["cluster_model_heatmap_tsv"]
            #cell_pixel_tsvf = cell_param["pixel_tsv_path"]
            cell_pixel_bin_prefix = cell_param["pixel_bin_prefix"]
            cell_pixel_res = cell_param["pixel_res"]
            cell_pixel_pngf = cell_param["pixel_png_path"]
            copy_rgb_tsv(model_rgb, f"{out_prefix}-rgb.tsv", restart=args.restart)

            cmds.append(f"cp {cell_de_tsvf} {out_prefix}-bulk-de.tsv")
            cmds.append(f"cp {cell_info_tsvf} {out_prefix}-info.tsv")
            cmds.append(f"cp {cell_heatmap_pdf} {out_prefix}-heatmap.pdf")
            cmds.append(f"cp {cell_heatmap_tsv} {out_prefix}-heatmap.tsv")
            cmds.append(f"cat {cell_post_tsvf} | gzip -c > {out_prefix}-pseudobulk.tsv.gz")

            prerequisites = [cell_de_tsvf, cell_info_tsvf, cell_post_tsvf, cell_heatmap_pdf, cell_heatmap_tsv]
            outfiles=[f"{out_prefix}-bulk-de.tsv", f"{out_prefix}-info.tsv", f"{out_prefix}-pseudobulk.tsv.gz", f"{out_prefix}-heatmap.pdf", f"{out_prefix}-heatmap.tsv"]

            if "analysis_type" in cell_param and cell_param["analysis_type"] == "multi-sample":
                # for multi-sample cell analysis, copy additional files
                shared_cell_de_tsvf = cell_param["shared_cluster_de"]
                shared_cell_info_tsvf = cell_param["shared_cluster_info"]
                shared_cell_post_tsvf = cell_param["shared_cluster_pseudobulk"]
                shared_cell_cluster_model_heatmap_pdf = cell_param["shared_cluster_model_heatmap_pdf"]
                shared_cell_cluster_model_heatmap_tsv = cell_param["shared_cluster_model_heatmap_tsv"]
                cmds.append(f"cp {shared_cell_de_tsvf} {out_prefix}-shared-bulk-de.tsv")
                cmds.append(f"cp {shared_cell_info_tsvf} {out_prefix}-shared-info.tsv")
                cmds.append(f"cat {shared_cell_post_tsvf} | gzip -c > {out_prefix}-shared-pseudobulk.tsv.gz")
                cmds.append(f"cp {shared_cell_cluster_model_heatmap_pdf} {out_prefix}-shared-heatmap.pdf")
                cmds.append(f"cp {shared_cell_cluster_model_heatmap_tsv} {out_prefix}-shared-heatmap.tsv")

                prerequisites += [shared_cell_de_tsvf, shared_cell_info_tsvf, shared_cell_post_tsvf, shared_cell_cluster_model_heatmap_pdf, shared_cell_cluster_model_heatmap_tsv]
                outfiles += [f"{out_prefix}-shared-bulk-de.tsv", f"{out_prefix}-shared-info.tsv", f"{out_prefix}-shared-pseudobulk.tsv.gz", f"{out_prefix}-shared-heatmap.pdf", f"{out_prefix}-shared-heatmap.tsv"]

            join_pixel_bins.append(cell_pixel_bin_prefix)
            join_pixel_ids.append(out_id)
            join_pixel_res.append(float(cell_pixel_res))

            if not args.skip_raster:
                if args.use_image_png2pmtiles:
                    cmd = " ".join([
                        "cartloader", "image_png2pmtiles",
                        "--georeference", "--geotif2mbtiles", "--mbtiles2pmtiles",
                        "--in-img", cell_pixel_pngf,
                        f'--georef-bounds="{xmin},{ymin},{xmax},{ymax}"',
                        "--out-prefix", f"{out_prefix}-pixel-raster",
                        f"--pmtiles '{args.pmtiles}'",
                        f"--gdal_translate '{args.gdal_translate}'",
                        f"--gdaladdo '{args.gdaladdo}'",
                        "--keep-intermediate-files" if args.keep_intermediate_files else ""
                    ])
                else:
                    cmd = " ".join([
                        ficture2bin, "image2pmtiles",
                        "--in-image", cell_pixel_pngf,
                        "--id", out_id,
                        "--min-zoom", str(args.raster_min_zoom),
                        "--max-zoom", str(args.raster_max_zoom),
                        "--offset-x-um", str(xmin),
                        "--offset-y-um", str(ymin),
                        "--microns-per-pixel", str(args.sge_scale),
                        "--out-prefix", f"{out_prefix}-pixel-raster", "--overwrite"
                    ])
                cmds.append(cmd)
                prerequisites.append(cell_pixel_pngf)
                outfiles.append(f"{out_prefix}-pixel-raster.pmtiles")

            touch_flag_cmd=valid_and_touch_cmd(outfiles, f"{out_prefix}.done") # this only touch the flag file when all output files exist
            cmds.append(touch_flag_cmd)

            mm.add_target(f"{out_prefix}.done", prerequisites, cmds)

        for train_param in in_fic_params:
            model_id = train_param["model_id"]
            model_rgb = train_param["cmap"]
            train_width = train_param["train_width"]
            in_prefix = f"{args.fic_dir}/{model_id}"

            ## ?? what is factormap?
            factormap_path = train_param.get("factor_map", None)

            out_id = model_id.replace("_", "-")
            out_prefix = f"{args.out_dir}/{out_id}"

            out_train_id = out_id
            out_train_prefix = out_prefix

            train_inout ={
                "model":{
                    "required": True,
                    "in": train_param.get("model_path", f"{in_prefix}.model.tsv"),
                    "out": f"{out_prefix}-model.tsv"
                },
                "rgb":{
                    "required": True,
                    "in":  model_rgb,
                    "out": f"{out_prefix}-rgb.tsv"
                },
                "de":{
                    "required": False,
                    "in": train_param.get("de_path", f"{in_prefix}.bulk_chisq.tsv"),
                    "out": f"{out_prefix}-bulk-de.tsv"
                },
                "info":{
                    "required": False,
                    "in": train_param.get("info_path", f"{in_prefix}.factor.info.tsv"),
                    "out": f"{out_prefix}-info.tsv"
                }
            }

            if factormap_path is not None:
                train_inout["factor_map"] = {
                    "required": False,
                    "in":  factormap_path,
                    "out": f"{out_prefix}-factor-map.tsv"
                }

            # umap
            umap = train_param.get("umap", {})
            # if umap is a dict,
            if not args.skip_umap:
                if train_param.get("analysis_type") == "multi-sample":
                    shared_reuse = (os.path.join(args.reuse_shared_umap_dir, f"{out_id}-umap.pmtiles")
                                    if args.reuse_shared_umap_dir else None)
                    process_umap(umap.get("shared"), mm, args, out_prefix+"-shared", model_id, fic_jsonf,
                                 reuse_pmtiles=shared_reuse)
                    process_umap(umap.get("sample"), mm, args, out_prefix, model_id, fic_jsonf)
                elif "sample" in umap:
                    process_umap(umap.get("sample"), mm, args, out_prefix, model_id, fic_jsonf)
                else:
                    process_umap(umap, mm, args, out_prefix, model_id, fic_jsonf)

            cmds = cmd_separator([], f"Converting LDA-trained factors {model_id} into PMTiles and copying relevant files..")

            prerequisites = []
            outfiles=[]

            # fit_results
            in_fit_tsvf = train_param.get("fit_path", f"{in_prefix}.results.tsv.gz")
            if os.path.exists(in_fit_tsvf):
                if args.pmtiles_ficture2:
                    # punkst only: single-zoom hexagons from the factor table, then the
                    # lower zooms. The layer is named as tippecanoe names it (the file
                    # stem without punctuation).
                    hex_z = f"{out_prefix}.z{args.polygon_max_zoom}.pmtiles"
                    cmds.append(" ".join([
                        shlex.quote(ficture2bin), "poly2pmtiles",
                        "--in-tsv", shlex.quote(in_fit_tsvf),
                        "--x-col", args.rename_x.split(":")[0],
                        "--y-col", args.rename_y.split(":")[0],
                        "--hex-grid-dist", str(train_width),
                        "--pmtiles-zoom", str(args.polygon_max_zoom),
                        "--format MVT",
                        "--prob-thres", str(args.hex_thres_prob),
                        "--layer-name", re.sub(r"[^A-Za-z0-9_]", "", out_id),
                        "--threads", str(args.threads),
                        "--out", shlex.quote(hex_z),
                    ]))
                    cmds.append(" ".join([
                        shlex.quote(ficture2bin), "build-pyramid",
                        "--polygon-in", shlex.quote(hex_z),
                        "--min-zoom", str(args.polygon_min_zoom),
                        "--max-tile-bytes", str(args.max_polygon_tile_bytes),
                        "--max-tile-features", str(args.max_polygon_feature_counts),
                        "--threads", str(args.threads),
                        "--out", shlex.quote(f"{out_prefix}.pmtiles"),
                    ]))
                    if not args.keep_intermediate_files:
                        cmds.append(f"rm -f {shlex.quote(hex_z)}")
                else:
                    cmd = " ".join([
                        "cartloader", "run_hex2pmtiles_compact",
                        "--in-tsv", in_fit_tsvf,
                        "--out-prefix", out_prefix,
                        f"--hex-width {train_width}",
                        "--rename-column", args.rename_x, args.rename_y,
                        "--threads", str(args.threads),
                        "--thres-prob", str(args.hex_thres_prob),
                        "--max-tile-bytes", str(args.max_polygon_tile_bytes),
                        "--max-feature-counts", str(args.max_polygon_feature_counts),
                        "--preserve-point-density-thres", str(args.preserve_point_density_thres),
                        f"--tippecanoe '{args.tippecanoe}'",
                        f"--log --log-suffix '{args.log_suffix}'" if args.log else "",
                        f"--tmp-dir '{args.tmp_dir}'",
                        "--keep-intermediate-files" if args.keep_intermediate_files else ""
                    ])
                    cmds.append(cmd)
                prerequisites.append(in_fit_tsvf)
                outfiles.append(f"{out_prefix}.pmtiles")

            # mode/rgb/de/posterior/info
            for key, val in train_inout.items():
                if val["required"] or os.path.exists(val["in"]):
                    prerequisites.append(val["in"])
                    if key == "rgb":
                        copy_rgb_tsv(val["in"], val["out"], restart=args.restart)
                    else:
                        cmds.append(f"cp {val['in']} {val['out']}")
                    outfiles.append(val["out"])

            touch_flag_cmd=valid_and_touch_cmd(outfiles, f"{out_prefix}.done") # this only touch the flag file when all output files exist
            cmds.append(touch_flag_cmd)

            mm.add_target(f"{out_prefix}.done", prerequisites, cmds)

            ## add to the output asset json
            # out_decode_assets = [] ## NOT USED?

            sources = [f"{out_prefix}.done"]

            for decode_param in train_param["decode_params"]:
                in_id = decode_param["decode_id"]
                in_prefix = f"{args.fic_dir}/{in_id}"
                #in_pixel_tsvf = decode_param.get("pixel_tsv_path", f"{in_prefix}.tsv.gz")
                in_pixel_bin_prefix = decode_param.get("pixel_bin_prefix", f"{in_prefix}")
                in_pixel_res = decode_param.get("pixel_res", 0.5)
                in_pixel_png = decode_param.get("pixel_png_path", f"{in_prefix}.png")
                in_de_tsvf  = decode_param.get("de_tsv_path", f"{in_prefix}.bulk_chisq.tsv")
                in_post_tsvf = decode_param.get("pseudobulk_tsv_path", f"{in_prefix}.pseudobulk.tsv.gz")
                in_info_tsvf = decode_param.get("info_tsv_path", f"{in_prefix}.factor.info.tsv")

                out_id = in_id.replace("_", "-")
                out_prefix = os.path.join(args.out_dir, out_id)

                join_pixel_bins.append(in_pixel_bin_prefix)
                join_pixel_ids.append(out_id)
                join_pixel_res.append(float(in_pixel_res))

                cmds = cmd_separator([], f"Converting decoded factors {in_id} into PMTiles and copying relevant files.")
                outfiles=[]
                if not args.skip_raster:
                    if args.use_image_png2pmtiles:
                        cmd = " ".join([
                            "cartloader", "image_png2pmtiles",
                            "--georeference", "--geotif2mbtiles", "--mbtiles2pmtiles",
                            "--in-img", in_pixel_png,
                            f'--georef-bounds="{xmin},{ymin},{xmax},{ymax}"',
                            "--out-prefix", f"{out_prefix}-pixel-raster",
                            f"--pmtiles '{args.pmtiles}'",
                            f"--gdal_translate '{args.gdal_translate}'",
                            f"--gdaladdo '{args.gdaladdo}'",
                            "--keep-intermediate-files" if args.keep_intermediate_files else ""
                        ])
                    else:
                        cmd = " ".join([
                            ficture2bin, "image2pmtiles",
                            "--in-image", in_pixel_png,
                            "--id", out_id,
                            "--min-zoom", str(args.raster_min_zoom),
                            "--max-zoom", str(args.raster_max_zoom),
                            "--offset-x-um", str(xmin),
                            "--offset-y-um", str(ymin),
                            "--microns-per-pixel", str(args.sge_scale),
                            "--out-prefix", f"{out_prefix}-pixel-raster"
                        ])
                    cmds.append(cmd)
                    outfiles.append(f"{out_prefix}-pixel-raster.pmtiles")

                cmds.append(f"cp {in_de_tsvf} {out_prefix}-bulk-de.tsv")
                cmds.append(f"cp {in_post_tsvf} {out_prefix}-pseudobulk.tsv.gz")
                cmds.append(f"cp {in_info_tsvf} {out_prefix}-info.tsv")

                outfiles.extend([f"{out_prefix}-bulk-de.tsv", f"{out_prefix}-pseudobulk.tsv.gz", f"{out_prefix}-info.tsv"])

                touch_flag_cmd=valid_and_touch_cmd(outfiles, f"{out_prefix}.done") # this only touch the flag file when all output files exist
                cmds.append(touch_flag_cmd)

                mm.add_target(f"{out_prefix}.done", [f"{in_pixel_bin_prefix}.bin", f"{in_pixel_bin_prefix}.index", in_pixel_png, in_de_tsvf, in_post_tsvf, model_rgb, in_info_tsvf], cmds)
                sources.append(f"{out_prefix}.done")

            cmds = cmd_separator([], f"Finishing up for train parameters {out_train_id}")
            cmds.append(f"touch {out_train_prefix}.alldone")
            mm.add_target(f"{out_train_prefix}.alldone", sources, cmds)
            train_targets.append(f"{out_train_prefix}.alldone")

        ## Touch a flag file for all ficture deployment
        cmds = cmd_separator([], f"Finalizing all conversions")
        cmds.append(f"touch {args.out_dir}/ficture.done")
        mm.add_target(f"{args.out_dir}/ficture.done", train_targets, cmds)

        ## Write the output asset json for FICTURE output
        logger.info("Writing a json file for expected FICTURE output assets")
        write_dict_to_file(out_fic_assets, out_assets_f, check_equal=True)

    ## 4. Package transcript/factor molecules into PMTiles
    sge_index_f = f"{out_molecules_prefix}_pmtiles_index.tsv"
    sge_counts_f = f"{out_molecules_prefix}_bin_counts.json"
    molecules_target = sge_index_f
    molecules_f = f"{in_tiled}.tsv"

    ## sort the pixel_bins by resolution (from low to high)
    if len(join_pixel_bins) > 0:
        sorted_indices = sorted(range(len(join_pixel_res)), key=lambda i: join_pixel_res[i])
        join_pixel_bins = [join_pixel_bins[i] for i in sorted_indices]
        join_pixel_ids = [join_pixel_ids[i] for i in sorted_indices]
        join_pixel_res = [join_pixel_res[i] for i in sorted_indices]

    # A shared gene->bin assignment (e.g. from run_cartload2_multi): reuse its gene->bin
    # routing (identical across samples), but refresh each gene's `count` from this
    # sample's own feature totals (in_features) so the per-sample _bin_counts.json reports
    # per-sample counts. Genes absent from this sample get count 0. Used by both the
    # run_tsv2pmtiles path (--in-bin-json) and the direct punkst path (--gene-bin-info).
    point_bin_json = None
    if args.in_bin_json is not None:
        point_bin_json = f"{out_molecules_prefix}.sample_bin_counts.json"
        rebin_cmds = cmd_separator([], "Refreshing shared gene->bin counts with per-sample feature totals")
        rebin_cmds.append(
            "python3 -c \"from cartloader.utils.cartload_helper import update_bin_counts_json; "
            f"update_bin_counts_json('{args.in_bin_json}', '{in_features}', '{point_bin_json}')\""
        )
        mm.add_target(point_bin_json, [args.in_bin_json, in_features], rebin_cmds)

    if args.pmtiles_ficture2:
        # Molecule PMTiles built with punkst alone: tile-op writes the max-zoom archives
        # and build-pyramid the lower zooms (no spatula split, tippecanoe or pmpoint).
        if args.bin_count <= 0:
            raise ValueError("--pmtiles-ficture2 requires positive --bin-count")
        has_factors = len(join_pixel_bins) > 0

        feature_count_tsv = in_features
        if in_features.lower().endswith(".gz"):
            feature_count_tsv = os.path.join(args.tmp_dir, Path(in_features).name[:-3])
            cmds = cmd_separator([], "Preparing plain feature counts for direct punkst PMTiles packaging")
            cmds.append(f"{args.gzip} -dc {shlex.quote(in_features)} > {shlex.quote(feature_count_tsv)}")
            mm.add_target(feature_count_tsv, [in_features], cmds)

        feature_count_nohdr_tsv = feature_count_tsv.replace(".hdr.tsv", ".tsv")

        layout = infer_tiled_query_layout(in_tiled, args.colname_feature, args.colname_count)
        direct_index_f = f"{out_molecules_prefix}.pmtiles_index.tsv"
        direct_counts_f = f"{out_molecules_prefix}.bin_counts.json"
        direct_done_f = f"{out_molecules_prefix}.direct_punkst_pmtiles.done"
        all_pmtiles_f = f"{out_molecules_prefix}_all.pmtiles"

        # By default the gene-bin layers come from the tiled transcripts alone: tile-op
        # annotates them against a dummy factor source (punkst writes point PMTiles only
        # through --annotate-pts), so they carry the tiled columns but no factor columns.
        # The factor-annotated run then only contributes the "all" layer. It still needs
        # gene bins: without them punkst keeps only the genes of the FICTURE model, dropping
        # the molecules of genes excluded from it, so its bin archives are written to the
        # temp directory and discarded. With no decoded factors to join, the dummy run is
        # the only one and there is no "all" layer (as with --skip-original).
        # --bin-pmtiles-from-joined restores one factor-annotated run writing every layer
        # with all columns.
        if not (has_factors and args.bin_pmtiles_from_joined):
            dummy_prefix = os.path.join(args.tmp_dir, "ficture2_dummy", "dummy.tiled")
            cmds = cmd_separator([], "Packaging gene-bin molecules from the tiled transcripts with punkst tile-op")
            cmds.extend(make_dummy_factor_cmds(ficture2bin, dummy_prefix))
            cmds.append(make_compact_pmtiles_cmd(
                args, ficture2bin, out_molecules_prefix, in_tiled, feature_count_nohdr_tsv,
                dummy_prefix, layout, gene_bin_info=point_bin_json
            ))
            if has_factors:
                full_dir = os.path.join(args.tmp_dir, "ficture2_full")
                full_prefix = os.path.join(full_dir, os.path.basename(out_molecules_prefix))
                cmds = cmd_separator(cmds, "Packaging joined transcript-factor molecules (the all layer) with punkst tile-op")
                cmds.append(f"mkdir -p {shlex.quote(full_dir)}")
                cmds.append(make_direct_pmtiles_cmd(
                    args, ficture2bin, full_prefix, in_tiled, feature_count_nohdr_tsv,
                    join_pixel_bins, join_pixel_ids, layout, gene_bin_info=point_bin_json
                ))
                # replaces the dummy run's all layer; this run's gene-bin archives are unused
                cmds.append(f"mv {shlex.quote(full_prefix + '_all.pmtiles')} {shlex.quote(all_pmtiles_f)}")
                cmds.append(f"rm -rf {shlex.quote(full_dir)}")
            else:
                cmds.append(f"rm -f {shlex.quote(all_pmtiles_f)}")
        else:
            cmds = cmd_separator([], "Packaging joined transcript-factor molecules directly with punkst tile-op")
            cmds.append(make_direct_pmtiles_cmd(
                args, ficture2bin, out_molecules_prefix, in_tiled, feature_count_nohdr_tsv,
                join_pixel_bins, join_pixel_ids, layout, gene_bin_info=point_bin_json
            ))
        cmds.append(make_index_filter_cmd(args.out_dir, direct_index_f, drop_all=not has_factors))
        cmds.append(make_direct_pmtiles_pyramid_cmd(args, ficture2bin, args.out_dir, direct_index_f, args.n_jobs))
        cmds.append(f"cp {shlex.quote(direct_index_f)} {shlex.quote(sge_index_f)}")
        cmds.append(f"cp {shlex.quote(direct_counts_f)} {shlex.quote(sge_counts_f)}")
        direct_outputs = [sge_index_f, sge_counts_f] + ([all_pmtiles_f] if has_factors else [])
        cmds.append(valid_and_touch_cmd(direct_outputs, direct_done_f))

        direct_prerequisites = [f"{in_tiled}.tsv", f"{in_tiled}.index", feature_count_tsv]
        for pref in join_pixel_bins:
            direct_prerequisites.extend([f"{pref}.bin", f"{pref}.index"])
        if point_bin_json is not None:
            direct_prerequisites.append(point_bin_json)
        mm.add_target(direct_done_f, direct_prerequisites, cmds)
        molecules_target = direct_done_f
    elif ( len(join_pixel_bins) > 0 ):
        cmds = cmd_separator([], f"Joining pixel-level TSVs")
        out_join_pixel_prefix = f"{args.out_dir}/transcripts_pixel_joined"
        if ( len(join_pixel_bins) > 1):
            cmd = " ".join([
                f"'{ficture2bin}'", "tile-op",
                f"--out {out_join_pixel_prefix}",
                f"--annotate-pts {in_tiled} --icol-x 0 --icol-y 1 --icol-feature 2 --anno-keep-all --null-k NA --null-p NA",
                f"--threads {args.threads}",
                f"--temp-dir '{args.tmp_dir}'",
                " ".join(max_ram_flags(args)),
                f"--in {join_pixel_bins[0]} --binary",
                f"--merge-emb " + " ".join([ join_pixel_bins[i] + ".bin" for i in range(1, len(join_pixel_bins)) ]),
                f"--merge-keep-all",
                f"--emb-prefix " + " ".join([ join_pixel_ids[i] for i in range(0, len(join_pixel_bins)) ])
            ])
            cmds.append(cmd)
        else: ## len(join_pixel_bins) == 1, no need to merge, just annotate
            cmd = " ".join([
                f"'{ficture2bin}'", "tile-op",
                f"--out {out_join_pixel_prefix}",
                f"--annotate-pts {in_tiled} --icol-x 0 --icol-y 1 --icol-feature 2 --anno-keep-all --null-k NA --null-p NA",
                f"--threads {args.threads}",
                f"--temp-dir '{args.tmp_dir}'",
                " ".join(max_ram_flags(args)),
                f"--in {join_pixel_bins[0]} --binary",
                f"--emb-prefix " + join_pixel_ids[0]
            ])
            ## this is not
            cmds.append(cmd)
        #cmds.append(f"{args.gzip} -f {out_join_pixel_prefix}.tsv")
        mm.add_target(f"{out_join_pixel_prefix}.tsv", [f"{in_tiled}.tsv", f"{in_tiled}.index"] + [f"{x}.bin" for x in join_pixel_bins], cmds)
        molecules_f = f"{out_join_pixel_prefix}.tsv"

    ## 5. run tsv2pmtiles to convert the molecules to point PMTiles (pmpoint / tippecanoe)
    if not args.pmtiles_ficture2:
        # By default each batch bins genes using its own feature list, so the same gene
        # can land in a different bin/PMTiles layer across datasets (inconsistent lookups).
        # With --replace-features, use a shared feature list (e.g. FICTURE multi.features.tsv)
        # so every batch bins genes identically.
        features_for_points = in_features
        bin_prereqs = []
        if point_bin_json is not None:
            bin_prereqs.append(point_bin_json)
        if args.replace_features is not None:
            assert os.path.exists(args.replace_features), f"File not found: {args.replace_features} (--replace-features)"
            features_for_points = os.path.join(args.out_dir, "multi.features.rehdr.tsv")
            rehdr_cmds = cmd_separator([], "Normalizing shared feature list header (multi.features.rehdr.tsv) for consistent gene-to-bin assignment")
            # Replace the source header line (e.g. "#feature<TAB>total_count") with the
            # column names run_tsv2pmtiles expects.
            rehdr_cmds.append(f"(printf '{args.colname_feature}\\t{args.colname_count}\\n'; tail -n +2 {shlex.quote(args.replace_features)}) > {shlex.quote(features_for_points)}")
            mm.add_target(features_for_points, [args.replace_features], rehdr_cmds)
            bin_prereqs.append(features_for_points)

        # Both inputs (the tiled transcripts and the factor-joined molecules written from
        # them) carry the punkst header "#X  Y  Feature  count  [extra columns...]". X/Y/
        # count already match split-mol2bin's defaults; the feature column does not (it
        # defaults to "gene"), and split-mol2bin resolves columns by their INPUT name —
        # --col-rename only rewrites the OUTPUT header, where Feature must become gene.
        col_renames = [args.rename_x, args.rename_y,
                       f"feature:{args.colname_feature}", f"ct:{args.colname_count}",
                       f"Feature:{args.colname_feature}"]

        def tsv2pmtiles_cmd(in_molecules, in_feats, out_prefix, extra_flags):
            return " ".join([
                "cartloader", "run_tsv2pmtiles",
                "--in-molecules", in_molecules,
                "--in-features", in_feats,
                "--out-prefix", out_prefix,
                "--threads", str(args.threads),
                "--col-rename"] + col_renames + [
                "--in-colname-feature", "Feature",
                "--colname-feature", args.colname_feature,
                "--colname-count", args.colname_count,
                "--max-tile-bytes", str(args.max_point_tile_bytes),
                "--max-feature-counts", str(args.max_point_feature_counts),
                "--preserve-point-density-thres", str(args.preserve_point_density_thres),
                "--bin-count", str(args.bin_count)] + extra_flags + [
                "--all",
                "--n-jobs", str(args.n_jobs),
                f"--log --log-suffix '{args.log_suffix}'" if args.log else "",
                f"--pmtiles-pmpoint --pmpoint '{args.pmpoint}' --pmpoint-compression-scale {args.pmpoint_compression_scale} --tile-format-pmpoint {args.tile_format}" if args.pmtiles_pmpoint else f"--tippecanoe '{args.tippecanoe}'",
                f"--tmp-dir '{args.tmp_dir}'",
                "--keep-intermediate-files" if args.keep_intermediate_files else ""
            ])

        bin_json_flags = [f"--in-bin-json '{point_bin_json}'"] if point_bin_json is not None else []
        has_factors = len(join_pixel_bins) > 0
        tiled_tsv = f"{in_tiled}.tsv"
        if has_factors and args.bin_pmtiles_from_joined:
            # Legacy: one split of the joined molecules writes every layer, the gene-bin
            # layers included, with all columns.
            cmds = cmd_separator([], "Converting the joined pixel-level TSV to PMTiles")
            cmds.append(tsv2pmtiles_cmd(molecules_f, features_for_points, out_molecules_prefix, bin_json_flags))
            mm.add_target(sge_index_f, [molecules_f] + bin_prereqs, cmds)
        elif not has_factors:
            # --skip-original: the unsplit "all" point layer is not used when no factor
            # layers are packaged. Skipping it also drops its row from the PMTiles index,
            # so the catalog does not advertise a file that was never built.
            cmds = cmd_separator([], "Converting the tiled transcript TSV to PMTiles")
            cmds.append(tsv2pmtiles_cmd(tiled_tsv, features_for_points, out_molecules_prefix, bin_json_flags + ["--skip-original"]))
            mm.add_target(sge_index_f, [tiled_tsv] + bin_prereqs, cmds)
        else:
            # The gene-bin layers come from the tiled transcripts, so they carry its
            # columns (X/Y/feature/count and extra transcript columns such as cell_id) but
            # no factor columns, and do not wait for the join. Only the "all" layer is
            # built from the joined molecules; the two PMTiles indexes are then merged.
            bins_done_f = f"{out_molecules_prefix}.bins.done"
            bins_index_f = f"{out_molecules_prefix}.bins_pmtiles_index.tsv"
            cmds = cmd_separator([], "Converting the tiled transcript TSV to gene-bin PMTiles")
            cmds.append(tsv2pmtiles_cmd(tiled_tsv, features_for_points, out_molecules_prefix, bin_json_flags + ["--skip-original"]))
            cmds.append(f"mv {shlex.quote(sge_index_f)} {shlex.quote(bins_index_f)}")
            cmds.append(f"touch {shlex.quote(bins_done_f)}")
            mm.add_target(bins_done_f, [tiled_tsv] + bin_prereqs, cmds)

            all_dir = os.path.join(args.tmp_dir, "all_only")
            all_prefix = os.path.join(all_dir, os.path.basename(out_molecules_prefix))
            all_index_f = f"{all_prefix}_pmtiles_index.tsv"
            all_pmtiles_f = f"{out_molecules_prefix}_all.pmtiles"
            cmds = cmd_separator([], "Converting the joined pixel-level TSV to the all-gene PMTiles")
            cmds.append(f"mkdir -p {shlex.quote(all_dir)}")
            cmds.append(tsv2pmtiles_cmd(molecules_f, in_features, all_prefix, ["--skip-bins"]))
            cmds.append(f"mv {shlex.quote(all_prefix + '_all.pmtiles')} {shlex.quote(all_pmtiles_f)}")
            # header, the all row, then the gene-bin rows (the order of a single split)
            cmds.append(f"(head -n 1 {shlex.quote(bins_index_f)}; tail -n +2 {shlex.quote(all_index_f)}; tail -n +2 {shlex.quote(bins_index_f)}) > {shlex.quote(sge_index_f)}")
            if not args.keep_intermediate_files:
                cmds.append(f"rm -rf {shlex.quote(all_dir)}")
            mm.add_target(sge_index_f, [molecules_f, bins_done_f], cmds)

    # 6. Create a yaml for all output assets
    cmds = cmd_separator([], f"Writing catalog YAML for all output assets")
    cmd = " ".join([
        "cartloader", "write_catalog_for_assets",
        "--sge-index", f"{sge_index_f}",
        "--sge-counts", f"{sge_counts_f}",
        f"--fic-assets {out_assets_f}" if args.fic_dir else "",
        "--out-catalog", f"{out_catalog_f}",
        f"--log --log-suffix '{args.log_suffix}'" if args.log else ""
        ] + (["--overview", f"sge-mono-dark.pmtiles", "--basemap", f"sge:dark:sge-mono-dark.pmtiles", f"sge:light:sge-mono-light.pmtiles"] if not args.skip_raster else []
        ) + (["--background-assets"] + args.background_assets if args.background_assets else []
        ) + ([f"--cell-assets"] + args.cell_assets if args.cell_assets else []
        ) + ([f"--square-assets"] + args.square_assets if args.square_assets else [])
    )

    if ( args.id is not None ):
        cmd += f" --id {args.id}"

    if ( args.title is None ): ## if title is empty, use ID as title
        cmd += f" --title {args.id}"
    else:
        cmd += f" --title {args.title}"

    if ( args.desc is not None ):
        cmd += f" --desc {args.desc}"

    prerequisites_yaml=[molecules_target]
    if args.fic_dir:
        prerequisites_yaml.append(out_assets_f)
    if not args.skip_raster:
        prerequisites_yaml.append(tsv2mono_flag)
    if args.background_assets:
        prerequisites_yaml.extend(args.background_assets)
    if args.cell_assets:
        prerequisites_yaml.extend(args.cell_assets)
    if args.square_assets:
        prerequisites_yaml.extend(args.square_assets)

    cmds.append(cmd)
    mm.add_target(f"{out_catalog_f}", prerequisites_yaml, cmds)

    if len(mm.targets) == 0:
        logger.error("No tasks were generated. Check inputs and parameters.")
        sys.exit(1)

    ## write makefile
    make_f = os.path.join(args.out_dir, args.makefn)
    mm.write_makefile(make_f)

    execute_makefile(make_f, dry_run=args.dry_run, restart=args.restart, n_jobs=args.n_jobs)


if __name__ == "__main__":
    # Get the base file name without extension
    script_name = os.path.splitext(os.path.basename(__file__))[0]

    # Dynamically get the function based on the script name
    func = getattr(sys.modules[__name__], script_name)

    # Call the function with command line arguments
    func(sys.argv[1:])

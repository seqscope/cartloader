import os, math
from cartloader.utils.utils import flexopen, cmd_separator, factor_id_to_name

repo_dir = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

create_umap_rscript = f"{repo_dir}/cartloader/r/create_umap.r"
draw_umap_rscript = f"{repo_dir}/cartloader/r/draw_umap.r"
draw_umap_single_rscript = f"{repo_dir}/cartloader/r/draw_umap_single.r"

# Tile size (um) for punkst multisample-prepare when none is given. Kept whenever it is
# large enough, so existing outputs are not re-tiled.
DEFAULT_TILE_SIZE = 500
# punkst multisample-prepare rejects a tile smaller than this multiple of the hexagon side
# length (side = flat-to-flat width / sqrt(3)) unless --force-tile-size is given.
PUNKST_MIN_TILE_PER_HEX_SIDE = 20

def min_tile_size(widths):
    """Smallest tile size (um) punkst multisample-prepare accepts for these hexagon widths.
    Every width is checked: the prepare step for each width re-runs punkst's check with
    that width alone, so the largest width sets the bound."""
    ws = [float(w) for w in widths]
    return PUNKST_MIN_TILE_PER_HEX_SIDE * max(ws) / math.sqrt(3) if ws else 0.0

def resolve_tile_size(widths, tile_size=None):
    """The tile size (um) to tile with for these hexagon widths.

    Unset: DEFAULT_TILE_SIZE, raised to punkst's minimum (rounded up to a multiple of 100)
    when a width is too wide for it, e.g. 600 for width 48 and 1200 for width 100. An
    explicit value below the minimum is rejected here, before anything runs, rather than
    by punkst partway through the run."""
    need = min_tile_size(widths)
    if tile_size is None:
        return max(DEFAULT_TILE_SIZE, int(math.ceil(need / 100.0)) * 100)
    if tile_size < need:
        widest = max(widths, key=float)
        raise ValueError(f"--tile-size {tile_size} is too small for hexagon width {widest}: punkst "
                         f"requires at least {PUNKST_MIN_TILE_PER_HEX_SIDE}x the hexagon side length "
                         f"(width/sqrt(3)), i.e. {need:.0f}. Use --tile-size {int(math.ceil(need / 100.0)) * 100} "
                         f"or larger, or leave it unset to choose one automatically.")
    return tile_size

def join_umap_clusters(umap_tsv, clust_tsv, out_tsv, sample_id=None):
    """Join a supplied joint UMAP embedding to cluster assignments, keeping only the cells
    that have a cluster (run_ficture2_multi_cells --umap-tsv).

    ``umap_tsv`` is tab-delimited with the columns sample_id, cell_id, UMAP1, UMAP2.
    Without ``sample_id``, ``clust_tsv`` is the joint cluster file (sample_id, cell_id,
    topK) and the output keeps sample_id, cell_id, UMAP1, UMAP2, topK. With ``sample_id``,
    ``clust_tsv`` is that sample's cluster file (cell_id, topK) and only the UMAP rows
    whose sample_id equals it exactly are used: cell_id, UMAP1, UMAP2, topK. Cluster
    values that are not integers (e.g. NA) count as no cluster.
    """
    key2clust = {}
    with flexopen(clust_tsv, "rt") as rf:
        nkeys = len(rf.readline().rstrip("\r\n").split("\t")) - 1
        for line in rf:
            toks = line.rstrip("\r\n").split("\t")
            if len(toks) > nkeys and toks[nkeys].lstrip("-").isdigit():
                key2clust[tuple(toks[:nkeys])] = toks[nkeys]
    n = 0
    with flexopen(umap_tsv, "rt") as rf, flexopen(out_tsv, "wt") as wf:
        col2idx = {c: i for i, c in enumerate(rf.readline().rstrip("\r\n").split("\t"))}
        i_s, i_c, i_x, i_y = (col2idx[c] for c in ("sample_id", "cell_id", "UMAP1", "UMAP2"))
        out_cols = ([] if sample_id is not None else ["sample_id"]) + ["cell_id", "UMAP1", "UMAP2", "topK"]
        wf.write("\t".join(out_cols) + "\n")
        for line in rf:
            toks = line.rstrip("\r\n").split("\t")
            if sample_id is not None:
                if toks[i_s] != sample_id:
                    continue
                ids = [toks[i_c]]
            else:
                ids = [toks[i_s], toks[i_c]]
            clust = key2clust.get(tuple(ids))
            if clust is None:
                continue
            wf.write("\t".join(ids + [toks[i_x], toks[i_y], clust]) + "\n")
            n += 1
    if n == 0:
        raise ValueError(f"No row of {umap_tsv} matches a clustered cell of {clust_tsv}"
                         + (f" for sample {sample_id}" if sample_id is not None else "")
                         + "; check that the sample and cell ids agree.")
    return n


def _parse_int_csv(value):
    return [int(x) for x in value.split(",")] if value else []


def _fit_widths(args, train_width):
    if hasattr(args, "fit_width") and getattr(args, "fit_width") is not None:
        return _parse_int_csv(getattr(args, "fit_width"))
    return [train_width]


def define_lda_runs(
    args,
    *,
    default_n_factor="12",
    require_init_flag=False,
    allow_pretrained=False,
    width_error_msg=None,
):
    if require_init_flag:
        assert getattr(args, "init_lda"), "--init-lda must be ON when running define_lda_runs()"
    if width_error_msg is None:
        width_error_msg = "When --init-lda is ON, provide at least one train width for LDA training using --width"
    assert args.width is not None, width_error_msg

    train_widths = _parse_int_csv(args.width)

    if allow_pretrained and getattr(args, "pretrained_model", None) is not None:
        if args.n_factor is not None:
            raise ValueError("When --pretrained-model is provided, --n-factor should not be provided.")
        with flexopen(args.pretrained_model) as rf:
            hdrs = rf.readline().rstrip().split("\t")
            n_factor = len(hdrs) - 1
        n_factors = [n_factor]
    else:
        if args.n_factor is None:
            print(f"Warning: --n-factor is not provided for LDA. Using default values: {default_n_factor}")
            args.n_factor = default_n_factor
        n_factors = _parse_int_csv(args.n_factor)

    if args.model_id is not None: ## if model_id is specified, only a single train width and n-factor should be provided
        if len(train_widths) > 1 or len(n_factors) > 1:
            raise ValueError("When --model-id is provided, only a single train width and single n-factor (or pretrained-model) should be provided. Found multiple train widths or n-factors. Please provide a single value for --width and --n-factor, or do not provide --model-id.")
        train_params = [
            {
                "model_type": "lda",
                "train_width": train_widths[0],
                "n_factor": n_factors[0],
                "model_id": args.model_id,
            }
        ]
    else:    
        train_params = [
            {
                "model_type": "lda",
                "train_width": train_width,
                "n_factor": n_factor,
                "model_id": f"t{train_width}_f{n_factor}",
            }
            for train_width in train_widths
            for n_factor in n_factors
        ]
    return train_params


def define_training_runs(args, **kwargs):
    return define_lda_runs(args, **kwargs)

def define_decode_runs(args, **kwargs):
    decode_runs = []
    train_params = define_training_runs(args, **kwargs)
    for train_param in train_params:
        model_type = train_param["model_type"]
        train_width = train_param["train_width"]
        n_factor = train_param["n_factor"]
        model_id = train_param["model_id"]
        model_prefix = os.path.join(args.out_dir, model_id)
        model_path = f"{model_prefix}.model.tsv"
        fit_widths = _fit_widths(args, train_width)
        for fit_width in fit_widths:
            #decode_id = f"{model_id}_p{fit_width}_a{args.anchor_res}"
            decode_id = f"{model_id}_pixel"
            cmap_path = f"{model_prefix}.cmap.tsv"
            decode_runs.append({
                "model_type": model_type,
                "model_id": model_id,
                "model_path": model_path,
                "decode_id": decode_id,
                "n_factor": n_factor,
                "fit_width": fit_width,
                "cmap_path": cmap_path,
                "prerequisite_path": f"{model_prefix}.done",
            })
    return decode_runs

def _append_with_tmpdir(cmds, tmp_dir, cmd):
    """Append `cmd` run with TMPDIR pointed at `tmp_dir`, which is removed afterwards.

    R puts its session tempdir under TMPDIR (default /tmp), and data.table::fread
    decompresses a .gz input there in full before parsing. For large results files
    that can overflow a small /tmp, or lose the file to a /tmp reaper mid-run. R
    silently falls back to /tmp when TMPDIR does not exist, hence the mkdir. Each
    command needs its own directory: targets sharing one could run concurrently under
    make -j, and one's cleanup would delete the other's live session tempdir.
    """
    cmds.append(f"mkdir -p '{tmp_dir}'")
    cmds.append(f"TMPDIR='{tmp_dir}' {cmd}")
    cmds.append(f"rm -rf '{tmp_dir}'")

def add_umap_targets(
    mm,
    input_tsv,
    color_map,
    out_prefix,
    subtitle,
    threads=None
):
    """Add Makefile targets for UMAP generation and visualization for a model.

    `threads` is forwarded to create_umap.r (--threads); when None the R script's
    own default applies.
    """
    umap_tsv = f"{out_prefix}.umap.tsv.gz"
    umap_png = f"{out_prefix}.umap.png"
    umap_single_prob_png = f"{out_prefix}.umap.single.prob.png"

    cmds = cmd_separator([], f"UMAP for ID: {subtitle}...")
    cmd = " ".join([
        f"Rscript '{create_umap_rscript}'",
        f"--input '{input_tsv}'",
        f"--out-prefix '{out_prefix}'"
    ] + ([f"--threads {threads}"] if threads else []))
    _append_with_tmpdir(cmds, f"{out_prefix}_create_umap", cmd)
    mm.add_target(umap_tsv, [f"{out_prefix}.done", color_map], cmds)

    cmds = cmd_separator([], f"UMAP Visualization for ID: {subtitle}...")
    cmd = " ".join([
        f"Rscript '{draw_umap_rscript}'",
        f"--input '{umap_tsv}'",
        f"--out-prefix '{out_prefix}'",
        f"--cmap '{color_map}'",
        f'--subtitle "{subtitle}"'
    ])
    _append_with_tmpdir(cmds, f"{out_prefix}_draw_umap", cmd)
    mm.add_target(umap_png, [f"{out_prefix}.done", color_map, umap_tsv], cmds)

    cmds = cmd_separator([], f"UMAP Visualization (plot for individual factors; colorized by probability) for ID: {subtitle}...")
    cmd = " ".join([
        f"Rscript '{draw_umap_single_rscript}'",
        f"--input '{umap_tsv}'",
        f"--out-prefix '{out_prefix}'",
        f"--cmap '{color_map}'",
        f'--subtitle "{subtitle}"',
        f"--mode prob"
    ])
    _append_with_tmpdir(cmds, f"{out_prefix}_draw_umap_single", cmd)
    mm.add_target(umap_single_prob_png, [f"{out_prefix}.done", color_map, umap_tsv], cmds)

## transform FICTURE parameters to FACTOR assets (new standard)
def ficture2_params_to_factor_assets(params, skip_raster=False, cell_params = None):
    ## model_id
    ## proj_params -> proj_id
    ## proj_params -> decode_params -> decode_id
    suffix_factormap = "-factor-map.tsv"
    suffix_de = "-bulk-de.tsv"
    suffix_info = "-info.tsv"
    suffix_model = "-model.tsv"
    suffix_post = "-pseudobulk.tsv.gz"
    suffix_cells_pmtiles = "-cells.pmtiles"
    suffix_boundaries_pmtiles = "-boundaries.pmtiles"
    suffix_rgb = "-rgb.tsv"
    suffix_hex_coarse = ".pmtiles"
    suffix_raster = "-pixel-raster.pmtiles"
    suffix_umap_tsv = "-umap.tsv.gz"
    suffix_umap_pmtiles = "-umap.pmtiles"
    suffix_umap_png = ".umap.png"
    suffix_umap_ind_png = ".umap.single.prob.png"
    suffix_heatmap_pdf = "-heatmap.pdf"
    suffix_heatmap_tsv = "-heatmap.tsv"

    def _create_decode_asset(decode_param):
        if not "decode_id" in decode_param:
            raise ValueError(f"decode_id is missing from FICTURE parameter for {model_id}")
        decode_id = decode_param["decode_id"].replace("_", "-")

        asset = {
            "id": model_id,
            "name": factor_id_to_name(model_id),
            "model_id": model_id,
            "decode_id": decode_id,
            "de": (decode_id if is_multi_sample else model_id) + suffix_de,
            "info": (decode_id if is_multi_sample else model_id) + suffix_info,
            "model": model_id + suffix_model,
            "post": decode_id + suffix_post,
            "rgb": model_id + suffix_rgb,
            "pmtiles": {
                #"hex_coarse": model_id + suffix_hex_coarse,
                "hex": model_id + suffix_hex_coarse,
                **({"raster": decode_id + suffix_raster} if not skip_raster else {})
            }
        }
        if is_multi_sample:
            asset["shared_de"] = model_id + suffix_de
            asset["shared_post"] = model_id + suffix_model
            asset["shared_info"] = model_id + suffix_info

        if "factor_map" in param:
            asset["factor_map"] = model_id + suffix_factormap
        
        return asset

    out_assets = []
    for param in params: ## train_params is a list of dictionaries
        # print(param)
        # print(param.get("umap", "NO UMAP"))
        if not "model_id" in param:
            raise ValueError(f"model_id is missing from FICTURE parameters")
        model_id = param["model_id"].replace("_", "-")

        len_decode_params = len(param["decode_params"])
        umap_params = param.get("umap",{})
        is_multi_sample = param.get("analysis_type") == "multi-sample"

        # construct out_assets 
        out_asset={}
        if len_decode_params == 0: ## train_param only
            out_asset = {
                "id": model_id,
                "name": factor_id_to_name(model_id),
                "model_id": model_id,
                "de": model_id + suffix_de,
                "info": model_id + suffix_info,
                "model": model_id + suffix_model,
                "rgb": model_id + suffix_rgb,
                "pmtiles": {
                    #"hex_coarse": model_id + suffix_hex_coarse
                    "hex": model_id + suffix_hex_coarse
                }
            }
            if "factor_map" in param:
                out_asset["factor_map"] = model_id + suffix_factormap
        elif len_decode_params == 1:
            decode_param = param["decode_params"][0]
            out_asset = _create_decode_asset(decode_param)
        else: ## multiple decode_params
            for decode_param in param["decode_params"]:
                out_asset = _create_decode_asset(decode_param)
        
        # add analysis info
        if param.get("analysis_type") == "multi-sample":
            out_asset["analysis_type"] = "multi-sample"

        # add umap
        if umap_params:
            if is_multi_sample:
                # Sample-specific UMAP
                out_asset["umap"] = {
                    "tsv": model_id + suffix_umap_tsv,
                    "pmtiles": model_id + suffix_umap_pmtiles,
                    "png": model_id + suffix_umap_png,
                    "ind_png": model_id + suffix_umap_ind_png,
                }
                # Shared UMAP
                out_asset["shared_umap"] = {
                    "tsv": model_id + "-shared" + suffix_umap_tsv,
                    "pmtiles": model_id + "-shared" + suffix_umap_pmtiles,
                    "png": model_id + "-shared" + suffix_umap_png,
                    "ind_png": model_id + "-shared" + suffix_umap_ind_png,
                }
            else:
                out_asset["umap"] = {
                    "tsv": model_id + suffix_umap_tsv,
                    "pmtiles": model_id + suffix_umap_pmtiles,
                    "png": model_id + suffix_umap_png,
                    "ind_png": model_id + suffix_umap_ind_png,
                }
        # append
        out_assets.append(out_asset)

    # process cell_params if provided
    if cell_params is not None:
        for cell_param in cell_params:
            model_id = cell_param["model_id"]
            model_rgb = cell_param["cmap"]
            # cell_xy_path is optional: it is omitted for coordinate-less MEX
            # clustering (e.g. standard Visium HD segmented cells), in which case
            # run_cartload2 skips the cell-point PMTiles. Match that tolerance here
            # instead of failing with a KeyError.
            cell_xy_f = cell_param.get("cell_xy_path", None)
            cell_boundaries_f = cell_param.get("cell_boundaries_path", None)
            cell_clust_f = cell_param.get("cluster_path", None)
            cell_info_f = cell_param.get("cluster_info", None)
            model_manifolds = cell_param.get("manifolds", [])
            cell_de_tsvf = cell_param["cluster_de"]
            cell_post_tsvf = cell_param["cluster_pseudobulk"]
            cell_pixel_bin_prefix = cell_param["pixel_bin_prefix"]
            #cell_pixel_tsvf = cell_param["pixel_tsv_path"]
            cell_pixel_pngf = cell_param["pixel_png_path"]
            cell_heatmap_pdf = cell_param["cluster_model_heatmap_pdf"]
            cell_heatmap_tsv = cell_param["cluster_model_heatmap_tsv"]
            out_asset = {
                "id": model_id,
                "name": factor_id_to_name(model_id),
                "model_id": model_id,
                "decode_id": model_id,
                "cells_id": model_id,
                "de": model_id + suffix_de,
                "info": model_id + suffix_info,
                "post": model_id + suffix_post,
                "rgb": model_id + suffix_rgb,
                "heatmap_pdf": model_id + suffix_heatmap_pdf,
                "heatmap_tsv": model_id + suffix_heatmap_tsv,
                "pmtiles": {
                    # cell-point PMTiles are only built when cell coordinates exist,
                    # so only advertise them here when cell_xy_path was provided
                    # (mirrors the `if cell_xy_f is not None` guard in run_cartload2).
                    **({"cells": model_id + suffix_cells_pmtiles} if cell_xy_f is not None else {}),
                    **({"boundaries": model_id + suffix_boundaries_pmtiles} if cell_boundaries_f is not None else {}),
                    **({"raster": model_id + suffix_raster} if not skip_raster else {})
                }
            }
            if "sample" in model_manifolds and "umap" in model_manifolds["sample"]:
                out_asset["umap"] = {
                    "tsv": model_id + suffix_umap_tsv,
                    "pmtiles": model_id + suffix_umap_pmtiles,
                    "png": model_id + suffix_umap_png,
                }
            if cell_param.get("analysis_type") == "multi-sample":
                out_asset["analysis_type"] = "multi-sample"
                out_asset["shared_de"] = model_id + "-shared" + suffix_de
                out_asset["shared_info"] = model_id + "-shared" + suffix_info
                out_asset["shared_post"] = model_id + "-shared" + suffix_post
                out_asset["shared_heatmap_pdf"] = model_id + "-shared" + suffix_heatmap_pdf
                out_asset["shared_heatmap_tsv"] = model_id + "-shared" + suffix_heatmap_tsv
                if "shared" in model_manifolds and "umap" in model_manifolds["shared"]:
                    out_asset["shared_umap"] = {
                        "tsv": model_id + "-shared" + suffix_umap_tsv,
                        "pmtiles": model_id + "-shared" + suffix_umap_pmtiles,
                        "png": model_id + "-shared" + suffix_umap_png,
                    }
            out_assets.append(out_asset)
    return out_assets

# ## transform FICTURE parameters to FACTOR assets (new standard)
# def ficture2_params_to_factor_assets(params, skip_raster=False):
#     ## model_id
#     ## proj_params -> proj_id
#     ## proj_params -> decode_params -> decode_id
#     suffix_factormap = "-factor-map.tsv"
#     suffix_de = "-bulk-de.tsv"
#     suffix_info = "-info.tsv"
#     suffix_model = "-model.tsv"
#     suffix_post = "-pseudobulk.tsv.gz"
#     suffix_rgb = "-rgb.tsv"
#     suffix_hex_coarse = ".pmtiles"
#     suffix_raster = "-pixel-raster.pmtiles"
#     suffix_umap_tsv = "-umap.tsv.gz"
#     suffix_umap_pmtiles = "-umap.pmtiles"
#     suffix_umap_png = ".umap.png"
#     suffix_umap_ind_png = ".umap.single.prob.png"

#     def _create_decode_asset(decode_param):
#         if not "decode_id" in decode_param:
#             raise ValueError(f"decode_id is missing from FICTURE parameter for {model_id}")
#         decode_id = decode_param["decode_id"].replace("_", "-")

#         asset = {
#             "id": model_id,
#             "name": factor_id_to_name(model_id),
#             "model_id": model_id,
#             "decode_id": decode_id,
#             "de": (decode_id if is_multi_sample else model_id) + suffix_de,
#             "info": (decode_id if is_multi_sample else model_id) + suffix_info,
#             "model": model_id + suffix_model,
#             "post": decode_id + suffix_post,
#             "rgb": model_id + suffix_rgb,
#             "pmtiles": {
#                 "hex_coarse": model_id + suffix_hex_coarse,
#                 **({"raster": decode_id + suffix_raster} if not skip_raster else {})
#             }
#         }
#         if is_multi_sample:
#             asset["shared_de"] = model_id + suffix_de
#             asset["shared_post"] = model_id + suffix_model
#             asset["shared_info"] = model_id + suffix_info

#         if "factor_map" in param:
#             asset["factor_map"] = model_id + suffix_factormap
        
#         return asset

#     out_assets = []
#     for param in params: ## train_params is a list of dictionaries
#         # print(param)
#         # print(param.get("umap", "NO UMAP"))
#         if not "model_id" in param:
#             raise ValueError(f"model_id is missing from FICTURE parameters")
#         model_id = param["model_id"].replace("_", "-")

#         len_decode_params = len(param["decode_params"])
#         umap_params = param.get("umap",{})
#         is_multi_sample = param.get("analysis_type") == "multi-sample"

#         # construct out_assets 
#         out_asset={}
#         if len_decode_params == 0: ## train_param only
#             out_asset = {
#                 "id": model_id,
#                 "name": factor_id_to_name(model_id),
#                 "model_id": model_id,
#                 "de": model_id + suffix_de,
#                 "info": model_id + suffix_info,
#                 "model": model_id + suffix_model,
#                 "rgb": model_id + suffix_rgb,
#                 "pmtiles": {
#                     "hex_coarse": model_id + suffix_hex_coarse
#                 }
#             }
#             if "factor_map" in param:
#                 out_asset["factor_map"] = model_id + suffix_factormap
#         elif len_decode_params == 1:
#             decode_param = param["decode_params"][0]
#             out_asset = _create_decode_asset(decode_param)
#         else: ## multiple decode_params
#             for decode_param in param["decode_params"]:
#                 out_asset = _create_decode_asset(decode_param)
        
#         # add analysis info
#         if param.get("analysis_type") == "multi-sample":
#             out_asset["analysis_type"] = "multi-sample"

#         # add umap
#         if umap_params:
#             if is_multi_sample:
#                 # Sample-specific UMAP
#                 out_asset["umap"] = {
#                     "tsv": model_id + suffix_umap_tsv,
#                     "pmtiles": model_id + suffix_umap_pmtiles,
#                     "png": model_id + suffix_umap_png,
#                     "ind_png": model_id + suffix_umap_ind_png,
#                 }
#                 # Shared UMAP
#                 out_asset["shared_umap"] = {
#                     "tsv": model_id + "-shared" + suffix_umap_tsv,
#                     "pmtiles": model_id + "-shared" + suffix_umap_pmtiles,
#                     "png": model_id + "-shared" + suffix_umap_png,
#                     "ind_png": model_id + "-shared" + suffix_umap_ind_png,
#                 }
#             else:
#                 out_asset["umap"] = {
#                     "tsv": model_id + suffix_umap_tsv,
#                     "pmtiles": model_id + suffix_umap_pmtiles,
#                     "png": model_id + suffix_umap_png,
#                     "ind_png": model_id + suffix_umap_ind_png,
#                 }
#         # append
#         out_assets.append(out_asset)

#     return out_assets


import sys, os, gzip, argparse, hashlib, logging, shutil, subprocess, inspect, json
import pandas as pd
from cartloader.utils.minimake import minimake
from cartloader.utils.utils import cmd_separator, scheck_app, sort_cmd, add_param_to_cmd, read_minmax, flexopen, execute_makefile, write_dict_to_file
from cartloader.utils.ficture2_helper import (
    define_lda_runs,
    define_decode_runs,
    add_umap_targets,
    resolve_tile_size,
    select_cooc_init,
)

repo_dir = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

LDA_CONFIG = {
    "default_n_factor": "12",
    "allow_pretrained": True,
    "width_error_msg": "Provide at least one train width for LDA training using --width",
}

def parse_arguments(_args):
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(prog=f"cartloader {os.path.splitext(os.path.basename(__file__))[0]}", description="Run FICTURE2")

    run_params = parser.add_argument_group("Run Options", "Run options for FICTURE commands")
    run_params.add_argument('--dry-run', action='store_true', default=False, help='Generate the Makefile, and print commands without executing them')
    run_params.add_argument('--restart', action='store_true', default=False, help='Ignore existing outputs and start from the beginning')
    run_params.add_argument('--threads', type=int, default=8, help='Maximum number of threads per job (default: 8)')
    run_params.add_argument('--tmp-dir', type=str, default=None, help='Temporary directory passed to punkst multisample-prepare, cooc-init and pixel-decode as --temp-dir, and to sort as -T unless --sort already sets one (default: <out-dir>/tmp)')
    run_params.add_argument('--max-ram-gb', type=float, default=64, help='Best-effort RAM target (decimal GB) passed to punkst pixel-decode and cooc-init --max-ram-gb; applies per job. Not a hard limit for pixel-decode; cooc-init (--cooc-init) stops with an error when its gene-pair matrix would not fit. Set 0 to disable (default: 64)')
    run_params.add_argument('--n-jobs', type=int, default=2, help='Number of parallel jobs to run (default: 2)')
    run_params.add_argument('--makefn', type=str, default="run_ficture2_multi.mk", help='File name of Makefile to write (default: run_ficture2_multi.mk)')

    inout_params = parser.add_argument_group("Input/Output Parameters", "Input and output parameters for FICTURE")
    inout_params.add_argument('--out-dir', required=True, type=str, help='Output directory')
    inout_params.add_argument('--out-json', type=str, default=None, help="Path to output JSON file to store analysis parameters (default: <out-dir>/ficture.params.json)")
    inout_params.add_argument('--in-list', required=True, type=str, default=None, help='Path to input TSV with one row per sample: sample id and transcript file path')

    key_params = parser.add_argument_group("Key Parameters", "Key parameters that requires user's attention")
    key_params.add_argument('--width', type=str, required=True, help='Comma-separated hexagon flat-to-flat widths (in um) for LDA training')
    key_params.add_argument('--n-factor', type=str, help='Comma-separated list of factor counts for LDA training.')
    key_params.add_argument('--prepare-only', action='store_true', default=False, help='Run only the multi-sample tiling/hexagon step and write the manifests with no models. Produces the tiled TSV/index that packaging (run_cartload2) reads, so a dataset can be hosted without any factor analysis.')
    key_params.add_argument('--segment-10x', action='store_true', default=False, help='Also export the per-sample hexagon files as 10x MEX directories (samples/<sample>/<sample>.hex_<width>.mex/ with barcodes/features/matrix) via spatula sptsv2mex. The MEX is built from the very same hexagon files the factor analysis uses (same --min-ct-per-unit-hexagon filter), so the two stay consistent. Works with --prepare-only.')
    key_params.add_argument('--segment-width-10x', type=str, default=None, help='Comma-separated hexagon flat-to-flat widths (um) to export as 10x MEX with --segment-10x (default: the --width list). Widths not in --width are added to the hexagon step so their hexagon files exist too.')
    key_params.add_argument('--anchor-res', type=int, default=6, help='Anchor resolution for decoding (default: 6)')
    key_params.add_argument('--cmap-file', type=str, default=os.path.join(repo_dir, "assets", "default_color_map.tsv"), help='Path to fixed color map TSV (default: <cartloader_dir>/assets/default_color_map.tsv)')

    # aux params
    aux_params = parser.add_argument_group("Auxiliary Parameters", "Auxiliary parameters (using default is recommended)")
    # input column indexes
    aux_params.add_argument('--colidx-x',  type=int, default=1, help='Column index for X-axis in the --in-transcript (default: 1)')
    aux_params.add_argument('--colidx-y',  type=int, default=2, help='Column index for Y-axis in the --in-transcript (default: 2)')
    aux_params.add_argument('--colidx-feature',  type=int, default=3, help='Column index for feature in the --in-transcript (default: 3)')
    aux_params.add_argument('--colidx-count',  type=int, default=4, help='Column index for intensity in the --in-transcript (default: 4)')
    # tile
    aux_params.add_argument('--tile-size', type=int, default=None, help='Tile size (um) for tiling. Must be at least 20x the hexagon side length (width/sqrt(3)) of the widest hexagon (default: 500, raised automatically as needed for wide hexagons, e.g. 600 for width 48)')
    aux_params.add_argument('--tile-buffer', type=int, default=1000, help='Tile buffer for tiling (default: 1000)')
    aux_params.add_argument('--seed', type=int, default=1, help='Random seed for random number generation (default: 1)')
    # segmentation - ficture
    aux_params.add_argument('--min-ct-per-feature-prepare', type=int, default=1, help='Minimum count a feature must have in every sample to enter the joint hexagon file and the models built on it (punkst multisample-prepare --min-total-count-per-sample; default: 1, i.e. a feature missing from any sample is left out of the joint model. Set 0 to keep every feature seen in any sample). The tiled transcripts and feature lists keep every feature: multi.features.tsv is written by a looser rule (total count over all samples at least this value)')
    aux_params.add_argument('--min-ct-per-feature-hexagon', type=int, default=20, help='Minimum total count (summed over all samples) for a feature to be used when training a model on the hexagons, and hence in pixel decoding (default: 20). The hexagon files, the tiled transcripts and the packaged feature list keep every feature. Not applied when projecting a --pretrained-model, which defines its own features')
    aux_params.add_argument('--min-ct-per-unit-hexagon', type=int, default=50, help='Minimum count per hexagon in hexagon segmentation in FICTURE compatible format (default: 50)')
    aux_params.add_argument('--min-ct-per-unit-train', type=int, default=None, help='Minimum count per hexagon during LDA training/projection, counted over the features the analysis actually uses (default: punkst default). Worth raising/lowering when the feature filters below restrict the analysis to a small panel, since --min-ct-per-unit-hexagon is applied earlier, over all features.')
    # minibatch
    aux_params.add_argument('--minibatch-size', type=int, default=500, help='Batch size used in minibatch processing (default: 500)')
    # train
    aux_params.add_argument('--train-epoch', type=int, default=2, help='Training epoch for LDA model (default: 2)')
    #aux_params.add_argument('--min-ct-per-unit-fit', type=int, default=50, help='Minimum count per hexagon unit during model fitting (default: 20)')
    #aux_params.add_argument('--fit-plot-um-per-pixel', type=float, default=1, help='Image resolution for fit coarse plot (default: 1)')  # in Scopeflow, this is set to 2
    aux_params.add_argument('--skip-umap', action='store_true', default=False, help='Skip creating umap')
    aux_params.add_argument('--skip-umap-png', action='store_true', default=False, help='Build the UMAP tables but draw no UMAP figure: neither <model>.umap.png nor the per-factor grid <model>.umap.single.prob.png, shared or per sample. The manifests then name no figure, so packaging lists and copies none. The grid in particular is slow and large with many factors and many hexagons')
    aux_params.add_argument('--decode-scale', type=int, default=1, help='Decode scale parameter for plotting')
    aux_params.add_argument('--single-molecule', action='store_true', default=False, help='Turn on single-molecule mode for pixel decode')
    aux_params.add_argument('--decode-pixel-res', type=float, default=0.5, help='Decode resolution (default: 0.5)')

    # others parameters shared across steps
    # aux_params.add_argument('--min-count-train', type=int, default=50, help='Minimum count for training (default: 50)') ## disabled due to lack of use
    aux_params.add_argument('--de-min-ct-per-feature', type=int, default=20, help='Minimum count per feature for differential expression (default: 20)')
    aux_params.add_argument('--de-max-pval', type=float, default=1e-3, help='P-value cutoff for differential expression (default: 1e-3)')
    aux_params.add_argument('--de-min-fold', type=float, default=1.5, help='Fold-change cutoff for differential expression (default: 1.5)')
    # project from external model
    aux_params.add_argument('--pretrained-model', type=str, help='Path to a pre-trained model to use for projection. If provided, LDA training will be skipped, and the provided model will be used for projection.')
    aux_params.add_argument('--model-id', type=str, help='Model ID used for naming the output files (works when only one model is trained or projected)')
    # starting point of the LDA training
    aux_params.add_argument('--cooc-init', nargs='?', const='all', default=None, metavar='MODEL_ID[,MODEL_ID...]', help='Start the LDA training from a model built from the co-occurrence of nearby molecules (punkst cooc-init on the tiled transcripts of all samples) instead of a random one. Alone, it applies to every model trained; with a comma-separated list of model ids (e.g. t12_f24,t12_f48), to those only. Changing it for an existing model trains that model again')
    aux_params.add_argument('--cooc-graph', type=str, default=None, choices=['delaunay', 'knn', 'pixel'], help='How --cooc-init pairs nearby molecules: by a graph of molecules (delaunay or knn; single-molecule platforms) or by shared pixel (pixel; platforms with many molecules at each spot, such as Visium HD; needs --cooc-pixel-size) (default: that of punkst, delaunay)')
    aux_params.add_argument('--cooc-pixel-size', type=float, default=None, help='Pixel side length (um) for --cooc-graph pixel, e.g. 2 for Visium HD')
    aux_params.add_argument('--retrain', action='store_true', default=False, help='If set, retain the pre-trained model. Only applicable when --pretrained-model is set.')

    # AUX gene-filtering params
    # The filters below restrict the features that LDA training/projection (and hence pixel
    # decoding, whose model carries only the trained features) uses. They are deliberately NOT
    # passed to multisample-prepare: tiling, the per-sample feature lists and the shared
    # feature list stay complete, so the tiled TSV and everything packaging reads keep all genes.
    aux_ftrfilter_params = parser.add_argument_group( "Feature Customizing Auxiliary Parameters", "Customize features (typically genes) used by FICTURE without altering the original feature TSV") # This ensures the original feature TSV file is retained in the output JSON file for downstream processing
    aux_ftrfilter_params.add_argument('--include-feature-regex', type=str, default=None, help='Regex of feature names to include in the FICTURE analysis')
    aux_ftrfilter_params.add_argument('--exclude-feature-regex', type=str, default=None, help='Regex of feature names to exclude from the FICTURE analysis')
    aux_ftrfilter_params.add_argument('--include-feature-list', type=str, default=None, help='Path to a file listing the feature names (one per line) to include in the FICTURE analysis. Names absent from the data are ignored. Combines with the regexes above.')
    aux_ftrfilter_params.add_argument('--exclude-feature-list', type=str, default=None, help='Path to a file listing the feature names (one per line) to exclude from the FICTURE analysis. Combines with the regexes above.')

    # env params
    env_params = parser.add_argument_group("ENV Parameters", "Environment parameters, e.g., tools.")
    env_params.add_argument('--gzip', type=str, default="gzip", help='Path to gzip binary. For faster processing, use "pigz -p 4"')
    env_params.add_argument('--sort', type=str, default="sort", help='Path to sort binary. For faster processing, you may add arguments like "sort -T /path/to/new/tmpdir --parallel=20 -S 10G"')
    env_params.add_argument('--spatula', type=str, default=f"{repo_dir}/submodules/spatula/bin/spatula",  help='Path to spatula binary (default: "spatula" in the system PATH)') # default=f"{repo_dir}/submodules/spatula/bin/spatula",
    env_params.add_argument('--ficture2', type=str, default=os.path.join(repo_dir, "submodules", "punkst"), help='Path to punkst (ficture2) repository (default: <cartloader_dir>/submodules/punkst)')
    env_params.add_argument('--python', type=str, default="python3",  help='Python3 binary')
    env_params.add_argument('--R', type=str, default="R", help='Path to R binary for UMAP generation (default: R)')


    if len(_args) == 0:
        parser.print_help()
        sys.exit(1)

    return parser.parse_args(_args)

def _split_widths(csv):
    return [w.strip() for w in (csv or "").split(",") if w.strip()]

def hexagon_widths(args):
    """Every hexagon width the prepare step must build: the training widths plus any
    --segment-width-10x width not already among them (order preserved, no duplicates)."""
    widths = _split_widths(args.width)
    if args.segment_10x:
        widths += [w for w in _split_widths(args.segment_width_10x) if w not in widths]
    return widths

def mex_widths(args):
    """Hexagon widths exported as 10x MEX (empty unless --segment-10x)."""
    if not args.segment_10x:
        return []
    return _split_widths(args.segment_width_10x) or _split_widths(args.width)

def tiles_flag(args):
    """Done flag of the tiling step (per-sample tiled transcripts and feature lists)."""
    return f"{args.out_dir}/multi.tiles.done"

def hex_flag(args, width):
    """Done flag of the hexagon step for one width (per-sample and joint hexagon files)."""
    return f"{args.out_dir}/multi.hex_{width}.done"

def predates_prepare_flags(args):
    """True for an output directory last prepared before the per-step done flags existed
    (it has the old single multi.done flag but no settings files yet). Its outputs are
    adopted as up to date instead of being rebuilt; see stamp_settings."""
    return (os.path.exists(f"{args.out_dir}/multi.done")
            and not os.path.exists(f"{args.out_dir}/multi.tiles.params.json"))

def stamp_settings(target, settings_path, settings, outputs, inputs, adopt=False):
    """Write `settings_path`, the settings file the Makefile `target` depends on.

    The file is rewritten only when `settings` change, so its timestamp, and with it the
    need to rerun the step, moves only on a real change. A target whose `outputs` have
    gone missing is removed so that the step reruns.

    With `adopt`, outputs built before settings files existed are marked up to date
    instead, provided none of `inputs` (the target's other prerequisites) is newer than
    them. The target and its settings file are dated to the newest input, the earliest
    date at which the target is up to date, so that nothing built from the outputs
    afterwards looks stale.
    """
    have_outputs = all(os.path.exists(p) for p in outputs)
    if (adopt and have_outputs and not os.path.exists(settings_path)
            and all(os.path.exists(p) for p in inputs)):
        t_out = min(os.stat(p).st_mtime_ns for p in outputs)
        t_in = max((os.stat(p).st_mtime_ns for p in inputs), default=t_out)
        if t_in <= t_out:
            write_dict_to_file(settings, settings_path)
            if not os.path.exists(target):
                open(target, "a").close()
            os.utime(settings_path, ns=(t_in, t_in))
            os.utime(target, ns=(t_in, t_in))
            return
    if os.path.exists(target) and not have_outputs:
        os.remove(target)
    write_dict_to_file(settings, settings_path)

def prepare_cmd(args, ficture2bin, widths=()):
    """The multisample-prepare command. Without widths it only tiles the samples and
    writes the feature lists; with widths it also builds those hexagon widths, reusing
    the existing tiles."""
    parts = [
        f"'{ficture2bin}'", "multisample-prepare",
        f"--in-tsv-list '{args.in_list}'",
        f"--out-dir '{args.out_dir}'",
        f"--out-joint-pref multi",
        f"--icol-x {args.colidx_x-1}",
        f"--icol-y {args.colidx_y-1}",
        f"--icol-feature {args.colidx_feature-1}",
        f"--icol-int {args.colidx_count-1}",
        f"--skip 1 --skip-last-is-header",
        f"--temp-dir '{args.tmp_dir}'",
        f"--tile-size {args.tile_size}",
        f"--tile-buffer {args.tile_buffer}",
        f"--threads {args.threads}",
        f"--min-total-count-per-sample {args.min_ct_per_feature_prepare}",
        # No feature filter here on purpose: this step writes the tiled TSV, the per-sample
        # feature lists and multi.features.tsv, all of which packaging reads and which must
        # therefore keep every gene. Filtering happens at LDA time (see add_feature_select_target).
    ]
    if widths:
        parts += [f"--hex-grid-dist {' '.join(widths)}",
                  f"--min-count {args.min_ct_per_unit_hexagon}"]
    return " ".join(parts)

def add_multisample_prepare_targets(mm, args, ficture2bin, in_samples, sample2tsv, adopt=False):
    """Add the Makefile targets for multi-sample tiling (tiles_flag) and for each hexagon
    width (hex_flag), and return {width: hex_flag}.

    Each step reruns only when needed, so re-invoking this script with unchanged inputs
    leaves the multi.* outputs, and every LDA/decode target downstream of them, alone.
    Each flag depends on a settings file (*.params.json, see stamp_settings) holding
    what determines the step's output, including the contents of --in-list, so a changed
    setting, a changed sample list, a new width or an earlier failed attempt reruns the
    step. The tiling step also depends on the transcript files, so a re-ingested sample
    is re-tiled.

    punkst keeps per-sample outputs that already exist, so each step first removes the
    ones it rebuilds. That matters for correctness, not just freshness: a per-sample
    hexagon file numbers its features by a dictionary built over every listed sample,
    and the joint file reuses those numbers, so one left over from a different sample
    list would silently mislabel features. A changed list thus rebuilds every sample,
    more than strictly needed, which is fine for so rare an event.
    """
    widths = hexagon_widths(args)
    samples_dir = os.path.join(args.out_dir, "samples")
    transcripts = [sample2tsv[s] for s in in_samples]

    # 1) tiling (pts2tiles per sample, then the feature lists)
    tiled = [os.path.join(samples_dir, s, f"{s}.tiled.{ext}") for s in in_samples for ext in ("tsv", "index")]
    settings_path = f"{args.out_dir}/multi.tiles.params.json"
    stamp_settings(tiles_flag(args), settings_path, {
        "samples": sorted([s, sample2tsv[s]] for s in in_samples),  # tiles are per sample; order is irrelevant
        "icol_x": args.colidx_x - 1,
        "icol_y": args.colidx_y - 1,
        "icol_feature": args.colidx_feature - 1,
        "icol_count": args.colidx_count - 1,
        "tile_size": args.tile_size,
        "tile_buffer": args.tile_buffer,
    }, tiled, transcripts, adopt)

    cmds = cmd_separator([], f"Tiling the transcripts listed in {os.path.basename(args.in_list)}...")
    cmds.append(f"touch '{args.out_dir}/multi.begin'")
    cmds.append("rm -f " + " ".join(f"'{p}'" for p in tiled))
    cmds.append(prepare_cmd(args, ficture2bin))
    cmds.append(" && ".join(f"[ -f '{p}' ]" for p in tiled + [f"{args.out_dir}/multi.union_features.tsv"]) + f" && touch '{tiles_flag(args)}'")
    mm.add_target(tiles_flag(args), [settings_path] + transcripts, cmds)

    # 2) hexagons, one width at a time
    flags = {}
    for width in widths:
        per_sample = [os.path.join(samples_dir, s, f"{s}.hex_{width}.{ext}") for s in in_samples for ext in ("txt", "json")]
        joint = [f"{args.out_dir}/multi.hex_{width}.{ext}" for ext in ("txt", "json")]
        settings_path = f"{args.out_dir}/multi.hex_{width}.params.json"
        stamp_settings(hex_flag(args, width), settings_path, {
            "samples": [[s, sample2tsv[s]] for s in in_samples],  # order sets each sample's index in the joint file
            "hex_grid_dist": width,
            "min_ct_per_feature_prepare": args.min_ct_per_feature_prepare,
            "min_ct_per_unit_hexagon": args.min_ct_per_unit_hexagon,
        }, per_sample + joint, [tiles_flag(args)], adopt)

        cmds = cmd_separator([], f"Creating {width}um hexagons for the samples listed in {os.path.basename(args.in_list)}...")
        cmds.append("rm -f " + " ".join(f"'{p}'" for p in per_sample))
        cmds.append(prepare_cmd(args, ficture2bin, [width]))
        cmds.append(" && ".join(f"[ -f '{p}' ]" for p in joint + [f"{args.out_dir}/multi.features.tsv"]) + f" && touch '{hex_flag(args, width)}'")
        # Order-only on the previous width (after "|"): every run rewrites the shared feature
        # lists, so two must not run at once, but one width's rerun must not make the next stale.
        prev = list(flags.values())[-1:]
        mm.add_target(hex_flag(args, width), [settings_path, tiles_flag(args)] + (["|"] + prev if prev else []), cmds)
        flags[width] = hex_flag(args, width)
    return flags

def add_segment_10x_targets(mm, args, in_samples):
    """Add one Makefile target per (sample, width) converting the per-sample hexagon
    file written by multisample-prepare (samples/<s>/<s>.hex_<w>.txt + .json) into a 10x
    MEX directory samples/<s>/<s>.hex_<w>.mex/ with spatula sptsv2mex. The hexagon file
    is used as-is (it is neither re-generated nor deleted), so the MEX holds exactly the
    hexagons the factor analysis sees, after the --min-ct-per-unit-hexagon filter.
    Barcodes are the hexagon centers as "x:y" (the random key is dropped).

    Returns {sample: [(width, mex_dir, done_flag), ...]}.
    """
    out = {}
    for sample in in_samples:
        entries = []
        for width in mex_widths(args):
            hex_prefix = os.path.join(args.out_dir, "samples", sample, f"{sample}.hex_{width}")
            mex_dir = f"{hex_prefix}.mex"
            done = f"{hex_prefix}.mex.done"
            cmds = cmd_separator([], f"Exporting {width}um hexagons of sample {sample} to 10x MEX format...")
            cmds.append(f"mkdir -p '{mex_dir}'")
            cmds.append(" ".join([
                f"'{args.spatula}'", "sptsv2mex",
                f"--tsv '{hex_prefix}.txt'",
                f"--json '{hex_prefix}.json'",
                f"--out-dir '{mex_dir}'",
            ]))
            cmds.append(f"[ -f '{mex_dir}/barcodes.tsv.gz' ] && [ -f '{mex_dir}/features.tsv.gz' ] && [ -f '{mex_dir}/matrix.mtx.gz' ] && touch '{done}'")
            mm.add_target(done, [hex_flag(args, width)], cmds)
            entries.append((width, mex_dir, done))
        out[sample] = entries
    return out

def add_feature_select_target(mm, args, hex_flags, adopt=False):
    """Add the Makefile target resolving the feature filters into one feature list, and
    return its path (None when no filter was requested).

    The list is resolved against multi.union_features.tsv (every feature seen in any
    sample, with counts), which is a superset of both the joint and the per-sample hexagon
    dictionaries, so the same file can be handed to every lda4hex call. Feeding it as
    `--features` restricts the model's feature space, and the pixel decode inherits the
    restriction because it maps pixels through the model's features. Nothing else reads
    it, which is what keeps the tiled TSV and the packaged feature list complete.
    """
    # The total-count threshold only shapes a model trained here; a pretrained model
    # brings its own feature space.
    min_count = args.min_ct_per_feature_hexagon if args.pretrained_model is None else 0
    if min_count <= 0 and not any([args.include_feature_list, args.exclude_feature_list,
                                   args.include_feature_regex, args.exclude_feature_regex]):
        return None

    union_features = f"{args.out_dir}/multi.union_features.tsv"
    selected = f"{args.out_dir}/multi.selected_features.tsv"
    cmds = cmd_separator([], "Selecting the features to use for the FICTURE analysis...")
    parts = ["cartloader", "feature_select", "--mode include",
             f"--in-features '{union_features}'", f"--out '{selected}'"]
    if args.include_feature_list:
        parts.append(f"--include-list '{args.include_feature_list}'")
    if args.exclude_feature_list:
        parts.append(f"--exclude-list '{args.exclude_feature_list}'")
    if args.include_feature_regex:
        parts.append(f"--include-regex '{args.include_feature_regex}'")
    if args.exclude_feature_regex:
        parts.append(f"--exclude-regex '{args.exclude_feature_regex}'")
    if min_count > 0:
        parts.append(f"--min-count {min_count}")
    cmds.append(" ".join(parts))
    # Rerun when the filters change (settings file, list files) or the sample list does
    # (tiling flag). Order-only on the hexagon steps (after "|"): each rewrites the union
    # feature list, which must not be read mid-write.
    settings_path = f"{args.out_dir}/multi.selected_features.params.json"
    list_files = [f for f in (args.include_feature_list, args.exclude_feature_list) if f]
    stamp_settings(selected, settings_path, {"command": " ".join(parts)}, [selected], [tiles_flag(args)] + list_files, adopt)
    mm.add_target(selected, [tiles_flag(args), settings_path] + list_files + ["|"] + list(hex_flags.values()), cmds)
    return selected

def add_cooc_init_target(mm, args, ficture2bin, model_id, n_factor, train_width, in_samples, selected_features=None):
    """Add the Makefile target building the starting model of one LDA training with punkst
    cooc-init (--cooc-init), and return (its done flag, the model TSV).

    cooc-init reads the tiled molecules, not the hexagons, and takes a single input, so the
    samples of a joint run are pooled into a temporary copy first (pool_tiled_samples)."""
    model_prefix = os.path.join(args.out_dir, model_id)
    cooc_prefix = f"{model_prefix}.cooc"
    cooc_model = f"{cooc_prefix}.model.tsv"
    done = f"{cooc_prefix}.done"
    hex_json = f"{args.out_dir}/multi.hex_{train_width}.json"
    features = selected_features or f"{args.out_dir}/multi.features.tsv"
    # named after the output directory too, as runs may share a --tmp-dir
    out_tag = hashlib.md5(os.path.abspath(args.out_dir).encode()).hexdigest()[:8]
    temp_dir = os.path.join(args.tmp_dir, f"{model_id}_cooc_{out_tag}")
    tiled = [os.path.join(args.out_dir, "samples", s, f"{s}.tiled") for s in in_samples]
    pooled = tiled[0] if len(tiled) == 1 else f"{temp_dir}/pooled"

    def helper(func, *func_args):
        return (f"{args.python} -c \"from cartloader.utils.ficture2_helper import {func}; "
                f"{func}({', '.join(repr(a) for a in func_args)})\"")

    cmds = cmd_separator([], f"Building the co-occurrence starting model for {model_id}...")
    cmds.append(f"rm -rf '{temp_dir}' && mkdir -p '{temp_dir}'")
    cmds.append(helper("write_cooc_features", features, hex_json, f"{temp_dir}/features.tsv"))
    if len(tiled) > 1:
        cmds.append(helper("pool_tiled_samples", tiled, pooled))
    cmds.append(" ".join(p for p in [
        f"'{ficture2bin}'", "cooc-init",
        f"--in-tsv '{pooled}.tsv'",
        f"--in-index '{pooled}.index'",
        f"--features '{temp_dir}/features.tsv'",
        f"--icol-x {args.colidx_x-1}",
        f"--icol-y {args.colidx_y-1}",
        "--icol-feature 2",
        "--icol-int 3",
        f"--n-topics {n_factor}",
        f"--cooc-graph {args.cooc_graph}" if args.cooc_graph else "",
        f"--cooc-pixel-size {args.cooc_pixel_size:g}" if args.cooc_pixel_size else "",
        f"--seed {args.seed}",
        f"--threads {args.threads}",
        f"--max-ram-gb {args.max_ram_gb}" if args.max_ram_gb > 0 else "",
        f"--temp-dir '{temp_dir}'",
        f"--out-prefix '{cooc_prefix}'",
    ] if p))
    cmds.append(f"rm -rf '{temp_dir}'")
    cmds.append(f"[ -f '{cooc_model}' ] && touch '{done}'")

    prereqs = [tiles_flag(args), hex_flag(args, train_width)] + ([selected_features] if selected_features else [])
    settings_path = f"{cooc_prefix}.params.json"
    stamp_settings(done, settings_path, {
        "n_topics": n_factor,
        "seed": args.seed,
        "cooc_graph": args.cooc_graph,
        "cooc_pixel_size": args.cooc_pixel_size,
        "features": os.path.basename(features),
    }, [cooc_model], prereqs)
    # Order-only on every hexagon step (after "|"): each rewrites multi.features.tsv, which
    # must not be read mid-write.
    mm.add_target(done, [settings_path] + prereqs + ["|"] + [hex_flag(args, w) for w in hexagon_widths(args)], cmds)
    return done, cooc_model

def lda_init_settings(model_prefix, init):
    """Settings file recording how a model's training starts ("cooc" or "random"), as a list
    of prerequisites of the training target, so that switching --cooc-init on or off trains
    the model again. A model that never used --cooc-init has no such file and needs none,
    which leaves the models of existing output directories up to date."""
    path = f"{model_prefix}.init.params.json"
    if init == "random" and not os.path.exists(path):
        return []
    write_dict_to_file({"init": init}, path)
    return [path]

def add_lda_training_target(mm, args, ficture2bin, n_factor, train_width, model_prefix, hex_prefix, color_map, ficture2report, selected_features=None, cooc_init=None):
    """Add Makefile target for training (or projecting) an LDA model. `cooc_init` is the
    (done flag, model TSV) pair of add_cooc_init_target when the training starts from it."""
    cmds = cmd_separator([], f"LDA training for {train_width}um and {n_factor} factors...")
    cmds.append(f"touch '{model_prefix}.begin'")

    unsorted_prefix = f"{model_prefix}.unsorted"
    lda_model_matrix = f"{model_prefix}.model.tsv"
    lda_fit_tsv = f"{model_prefix}.results.tsv.gz"
    lda_de = f"{model_prefix}.bulk_chisq.tsv"
    # lda4hex spools feature diagnostics to disk; keep them off the (often small) system /tmp
    lda_temp_dir = f"{model_prefix}_lda4hex"

    # copy model
    if args.pretrained_model is not None and not args.retrain:
        cmds.append(f"cp {args.pretrained_model} {unsorted_prefix}.model.tsv")

    # configure parameters
    if args.pretrained_model is not None and args.retrain:
        model_prior_arg = f"--model-prior {args.pretrained_model}"
        projection_only_arg = ""
        n_topics_arg = ""
        sort_topics_arg = ""
    elif args.pretrained_model is not None and not args.retrain:
        model_prior_arg = f"--model-prior {unsorted_prefix}.model.tsv"
        projection_only_arg = "--projection-only"
        n_topics_arg = ""
        sort_topics_arg = ""
    elif cooc_init:
        # The number of factors comes from the starting model. Its topics carry names, so
        # --renumber is needed to number the sorted factors 0..K-1 as a random start does.
        model_prior_arg = f"--model-prior '{cooc_init[1]}'"
        projection_only_arg = ""
        n_topics_arg = ""
        sort_topics_arg = "--sort-topics --renumber"
    else:
        model_prior_arg = ""
        projection_only_arg = ""
        n_topics_arg = f"--n-topics {n_factor}"
        sort_topics_arg = "--sort-topics"

    # 1) train LDA
    train_cmd = " ".join([
        f"'{ficture2bin}'", "lda4hex",
        f"--in-data '{hex_prefix}.txt'",
        f"--in-meta '{hex_prefix}.json'",
        f"--out-prefix '{unsorted_prefix}'",
        model_prior_arg,
        projection_only_arg,
        n_topics_arg,
        sort_topics_arg,
        "--transform",
        "--residuals",
        # "--append-topk",
        # "--drop-random-key",
        f"--features '{selected_features}'" if selected_features else "",
        f"--min-count-train {args.min_ct_per_unit_train}" if args.min_ct_per_unit_train is not None else "",
        f"--temp-dir '{lda_temp_dir}'",
        f"--minibatch-size {args.minibatch_size}",
        f"--seed {args.seed}",
        f"--n-epochs {args.train_epoch}",
        f"--threads {args.threads}",
    ])
    cmds.append(train_cmd)
    cmds.append(f"rm -rf '{lda_temp_dir}'")

#    cmds.append(f"sed '1s/^#//' '{unsorted_prefix}.results.tsv' | {args.gzip} > '{lda_fit_tsv}'")
    # 2) append topk
    append_cmd = " ".join([
        f"'{args.spatula}'", "append-topk-tsv",
        f"--in-model '{unsorted_prefix}.model.tsv'",
        f"--in-json '{hex_prefix}.json'",
        f"--out-model '{lda_model_matrix}'",
#        "--reorder",
        f"--in-tsv '{unsorted_prefix}.results.tsv'",
        f"--out-tsv '{lda_fit_tsv}'",
        "--offset-model 1"
    ])
    cmds.append(append_cmd)
    cmds.append(f"cp '{unsorted_prefix}.model.tsv' '{lda_model_matrix}'")
    cmds.append(f"rm -f '{unsorted_prefix}.model.tsv' '{unsorted_prefix}.results.tsv'")
    cmds.append(f"[ -f '{lda_fit_tsv}' ] && [ -f '{lda_model_matrix}' ] && touch '{model_prefix}.done'")
    prereqs = [hex_flag(args, train_width)] + ([selected_features] if selected_features else [])
    init_settings = lda_init_settings(model_prefix, "cooc" if cooc_init else "random") if args.pretrained_model is None else []
    prereqs += init_settings
    if cooc_init:
        prereqs.append(cooc_init[0])
    mm.add_target(f"{model_prefix}.done", prereqs, cmds)

    # 3) create color table
    cmds = cmd_separator([], f"Generate the color map ")
    cmds.append(f'head -n $(({n_factor} + 1)) "{args.cmap_file}" > "{color_map}"')
    # the settings that train a model of the same name again may also change its factor count
    mm.add_target(color_map, [args.cmap_file] + init_settings + ([f"{model_prefix}.cooc.params.json"] if cooc_init else []), cmds)

    # 4) DE
    cmds = cmd_separator([], f" LDA DE/report for {train_width}um and {n_factor} factors...")
    cmds.append(f"'{args.spatula}' diffexp-model-matrix --tsv1 '{lda_model_matrix}' --out '{lda_de}' --min-count {args.de_min_ct_per_feature} --max-pval {args.de_max_pval} --min-fc {args.de_min_fold}")
    cmds.append(f"({args.gzip} -cd '{lda_de}.de.marginal.tsv.gz' | head -1 | sed 's/^Feature/gene/'; {args.gzip} -cd '{lda_de}.de.marginal.tsv.gz' | tail -n +2 | {sort_cmd(args.sort, args.tmp_dir)} -k 2,2n -k 3,3gr;) > '{lda_de}'")
    cmds.append(f"rm -f '{lda_de}.de.marginal.tsv.gz'")
    #cmds.append(f"{ficture2de} --input {lda_model_matrix} --output {lda_de} --feature_label Feature --min_ct_per_feature {args.min_ct_per_feature} --max_pval_output {args.de_max_pval} --min_fold_output {args.de_min_fold}")
    cmd = " ".join([
        f"{ficture2report}",
        f"--factor_label factor",
        f"--de '{lda_de}'",
        f"--pseudobulk '{lda_model_matrix}'",
        f"--feature_label Feature",
        f"--color_table '{color_map}'",
        f"--output_pref '{model_prefix}.factor'"
        ])
    cmds.append(cmd)
    cmds.append(f"[ -f '{lda_de}' ] && [ -f '{model_prefix}.factor.info.html' ] && touch '{model_prefix}_summary.done'")
    mm.add_target(f"{model_prefix}_summary.done", [f"{model_prefix}.done", color_map], cmds)

def add_projection_target_per_sample(mm, args, ficture2bin, model_prefix, model_id, sample, train_width, selected_features=None):
    """Add Makefile target that projects a trained LDA model onto a single sample."""
    cmds = cmd_separator([], f"Creating projection for sample {sample}...")

    lda_model_matrix = f"{model_prefix}.model.tsv"
    sample_hex_prefix = os.path.join(args.out_dir, "samples", sample, f"{sample}.hex_{train_width}")
    sample_lda_prefix = os.path.join(args.out_dir, "samples", sample, f"{sample}.{model_id}")
    sample_lda_fit_tsv = f"{sample_lda_prefix}.results.tsv.gz"
    sample_lda_temp_dir = f"{sample_lda_prefix}_lda4hex"

    cmds.append(f"touch '{sample_lda_prefix}.begin'")

    cmd = " ".join([
        f"{ficture2bin}", "lda4hex",
        f"--in-data '{sample_hex_prefix}.txt'",
        f"--in-meta '{sample_hex_prefix}.json'",
        "--projection-only",
        f"--model-prior '{lda_model_matrix}'",
        f"--out-prefix '{sample_lda_prefix}.unsorted'",
        "--transform",
        "--residuals",
        # "--append-topk",
        # "--drop-random-key",
        f"--features '{selected_features}'" if selected_features else "",
        f"--min-count-train {args.min_ct_per_unit_train}" if args.min_ct_per_unit_train is not None else "",
        f"--temp-dir '{sample_lda_temp_dir}'",
        f"--minibatch-size {args.minibatch_size}",
        f"--seed {args.seed}",
        f"--n-epochs {args.train_epoch}",
        f"--threads {args.threads}",
    ])
    cmds.append(cmd)
    cmds.append(f"rm -rf '{sample_lda_temp_dir}'")

    # cmd = f"sed '1s/^#//' '{sample_lda_prefix}.unsorted.results.tsv' | {args.gzip} > '{sample_lda_fit_tsv}'"
    # cmds.append(cmd)

    cmd = " ".join([
        f"'{args.spatula}'", "append-topk-tsv",
        f"--in-model '{lda_model_matrix}'",
        f"--out-model '{sample_lda_prefix}.model.tsv'",
        f"--in-tsv '{sample_lda_prefix}.unsorted.results.tsv'",
        f"--out-tsv '{sample_lda_fit_tsv}'",
        "--offset-model 1",
        "--offset-data 3",
        "--icol-random-key 0"
    ])
    cmds.append(cmd)
    
    cmds.append(f"rm -f '{sample_lda_prefix}.unsorted.results.tsv'")
    cmds.append(f"[ -f '{sample_lda_fit_tsv}' ] && touch '{sample_lda_prefix}.done'")
    mm.add_target(f"{sample_lda_prefix}.done",
                  [f"{model_prefix}.done", hex_flag(args, train_width)] + ([selected_features] if selected_features else []), cmds)
    return f"{sample_lda_prefix}.done"

def add_pixel_decode_target_per_sample(mm, args, ficture2bin, ficture2report, model_prefix, model_path, cmap_path, decode_id, fit_width, n_factor, fit_n_move, sample):
    """Add Makefile targets to pixel-decode and post-process results for a single sample."""
    decode_prefix = os.path.join(args.out_dir, "samples", sample, f"{sample}.{decode_id}")
    decode_postcount = f"{decode_prefix}.pseudobulk.tsv"
    #decode_fit_bin = f"{decode_prefix}.bin"
    #decode_fit_tsv = f"{decode_prefix}.tsv"
    decode_de = f"{decode_prefix}.bulk_chisq.tsv"
    decode_temp_dir = os.path.join(args.tmp_dir, f"{sample}_{decode_id}")

    cmds = cmd_separator([], f"Performing pixel-decode, ID {decode_id} for sample {sample}...")
    cmds.append(f"touch '{decode_prefix}.bin.begin'")
    cmd = " ".join([
        f"'{ficture2bin}'", "pixel-decode",
        f"--model '{model_path}'",
        f"--in-tsv '{args.out_dir}/samples/{sample}/{sample}.tiled.tsv'",
        f"--in-index '{args.out_dir}/samples/{sample}/{sample}.tiled.index'",
        f"--temp-dir '{decode_temp_dir}'",
        f"--out-pref '{decode_prefix}'",
        f"--icol-x {args.colidx_x-1}",
        f"--icol-y {args.colidx_y-1}",
        f"--icol-feature 2",
        f"--icol-val 3",
        f"--hex-grid-dist {fit_width}",
        f"--n-moves {fit_n_move}",
        f"--single-molecule" if args.single_molecule else f"--pixel-res {args.decode_pixel_res}",
        f"--output-binary",
        f"--threads {args.threads}",
        f"--max-ram-gb {args.max_ram_gb}" if args.max_ram_gb > 0 else "",
        f"--seed {args.seed}"
        #f"--output-original"
    ])
    cmds.append(cmd)

    #cmds.append(f"{args.gzip} -f '{decode_fit_tsv}'")
    cmds.append(f"{args.gzip} -f '{decode_postcount}'")
    #cmds.append(f"[ -f '{decode_fit_tsv}.gz' ] && [ -f '{decode_postcount}.gz' ] && touch '{decode_prefix}.tsv.done'")
    cmds.append(f"[ -f '{decode_prefix}.bin' ] && [ -f '{decode_postcount}.gz' ] && touch '{decode_prefix}.bin.done'")
    mm.add_target(f"{decode_prefix}.bin.done", [cmap_path, tiles_flag(args), f"{model_prefix}.done"], cmds)

    cmds = cmd_separator([], f"Performing post-decode tasks, ID {decode_id} for sample {sample}...")
    cmds.append(f"'{args.spatula}' diffexp-model-matrix --tsv1 '{decode_postcount}.gz' --out '{decode_de}' --min-count {args.de_min_ct_per_feature} --max-pval {args.de_max_pval} --min-fc {args.de_min_fold}")
    cmds.append(f"({args.gzip} -cd '{decode_de}.de.marginal.tsv.gz' | head -1 | sed 's/^Feature/gene/'; {args.gzip} -cd '{decode_de}.de.marginal.tsv.gz' | tail -n +2 | {sort_cmd(args.sort, args.tmp_dir)} -k 2,2n -k 3,3gr;) > '{decode_de}'")
    cmds.append(f"rm -f '{decode_de}.de.marginal.tsv.gz'")

    cmd = " ".join([
        f"{ficture2report}",
        f"--factor_label factor",
        f"--de '{decode_de}'",
        f"--pseudobulk '{decode_postcount}.gz'",
        f"--feature_label Feature",
        f"--color_table '{cmap_path}'",
        f"--output_pref '{decode_prefix}.factor'"
    ])
    cmds.append(cmd)

    #cmds.append(f"{args.gzip} -dc '{decode_fit_tsv}.gz' > '{decode_fit_tsv}'")
    cmd = f"'{ficture2bin}' draw-pixel-factors --in '{decode_prefix}' --binary --in-color '{cmap_path}' --out '{decode_prefix}.png' --scale {args.decode_scale}"
    # cmd = " ".join([
    #     f"'{ficture2bin}'", "draw-pixel-factors",
    #     #f"--in-tsv '{decode_fit_tsv}'",
    #     f"--in-tsv '{decode_fit_tsv}.gz'",
    #     f"--header-json '{decode_prefix}.json'",
    #     f"--in-color '{cmap_path}'",
    #     f"--out '{decode_prefix}.png'",
    #     f"--scale {args.decode_scale}",
    #     f"--range '{args.out_dir}/samples/{sample}/{sample}.tiled.coord_range.tsv'"
    # ])
    cmds.append(cmd)
    #cmds.append(f"rm -f '{decode_fit_tsv}'")

    cmds.append(f"[ -f '{decode_de}' ] && [ -f '{decode_prefix}.factor.info.html' ] && [ -f '{decode_prefix}.png' ] && touch '{decode_prefix}.done'")
    mm.add_target(f"{decode_prefix}.done", [cmap_path, f"{decode_prefix}.bin.done", tiles_flag(args), f"{model_prefix}.done"], cmds)

    return f"{decode_prefix}.done"

def add_sample_json_target(mm, args, sample, sample_transcript, n_samples, sample_tsv_transcript, selected_features=None, mex_entries=None):
    """Add Makefile target to write the output JSON for a single sample."""
    cmds = cmd_separator([], f"Writing output JSON file for sample {sample}...")
    sample_out_dir = os.path.join(args.out_dir, "samples", sample)
    sample_out_json = os.path.join(sample_out_dir, "ficture.params.json")
    sample_tiled_prefix = os.path.join(sample_out_dir, f"{sample}.tiled")
    sample_feature_nohdr = os.path.join(sample_out_dir, f"{sample}.tiled.features.tsv")
    sample_feature_hdr = os.path.join(sample_out_dir, f"{sample}.tiled.features.hdr.tsv")
    sample_minmax = os.path.join(sample_out_dir, f"{sample}.tiled.coord_range.tsv")

    with flexopen(sample_transcript, "rt") as f:
        hdrs = f.readline().strip().split("\t")
        colname_feature = hdrs[args.colidx_feature-1]
        colname_count = hdrs[args.colidx_count-1]

    cmd = f"(printf '{colname_feature}\\t{colname_count}\\n'; cat {sample_feature_nohdr}) > {sample_feature_hdr}"
    cmds.append(cmd)

    summary_aux_args = []
    prerequisities = [tiles_flag(args)] + [hex_flag(args, w) for w in hexagon_widths(args)]
    if selected_features:
        prerequisities.append(selected_features)

    summary_aux_args_models = ["--lda-model"]
    summary_aux_args_umap = ["--umap"] if not args.skip_umap else []
    # --prepare-only stops after tiling: the manifest records only `in_sge` (the tiled
    # transcript, feature, and minmax paths) so packaging can read it, with no models.
    lda_runs = [] if args.prepare_only else define_lda_runs(args, **LDA_CONFIG)
    for lda_params in lda_runs:
        train_width = lda_params["train_width"]
        n_factor = lda_params["n_factor"]
        model_id = lda_params["model_id"]
        model_prefix = os.path.join(args.out_dir, model_id)
        sample_prefix = os.path.join(sample_out_dir, f"{sample}.{model_id}")

        model_arg =",".join([
            "lda",
            model_id,
            str(train_width),
            str(n_factor),
            f"{model_prefix}.cmap.tsv",
            f"{model_prefix}.model.tsv",
            f"{model_prefix}.results.tsv.gz",  # shared fit
            f"{sample_prefix}.results.tsv.gz", # sample specific fit
            f"{model_prefix}.bulk_chisq.tsv",
            f"{model_prefix}.factor.info.tsv"
        ])
        summary_aux_args_models.append(model_arg)
        prerequisities.append(f"{model_prefix}.done")

        if not args.skip_umap:
            umap_tsv = f"{model_prefix}.umap.tsv.gz"
            umap_png = f"{model_prefix}.umap.png"
            umap_single_prob_png = f"{model_prefix}.umap.single.prob.png"

            sample_umap_tsv = f"{sample_prefix}.umap.tsv.gz"
            sample_umap_png = f"{sample_prefix}.umap.png"
            sample_umap_single_prob_png = f"{sample_prefix}.umap.single.prob.png"

            if args.skip_umap_png:   # tables only; an empty field tells write_json there is no figure
                umap_png = umap_single_prob_png = sample_umap_png = sample_umap_single_prob_png = ""
            prerequisities.extend(f for f in [umap_tsv, umap_png, umap_single_prob_png, sample_umap_tsv, sample_umap_png, sample_umap_single_prob_png] if f)
            summary_aux_args_umap.append(f"lda,{model_id},{umap_tsv},{umap_png},{umap_single_prob_png},{sample_umap_tsv},{sample_umap_png},{sample_umap_single_prob_png}")

    if len(summary_aux_args_models) > 1:
        summary_aux_args.append(" ".join(summary_aux_args_models))
    if not args.skip_umap and len(summary_aux_args_umap) > 1:
        summary_aux_args.append(" ".join(summary_aux_args_umap))

    summary_aux_args_decodes = ["--decode"]
    decode_runs = [] if args.prepare_only else define_decode_runs(args, **LDA_CONFIG)
    for decode_params in decode_runs:
        decode_id = decode_params["decode_id"]
        decode_prefix = os.path.join(args.out_dir, "samples", sample, f"{sample}.{decode_id}")

        decode_arg = ",".join([
            decode_params["model_type"],
            decode_params["model_id"],
            decode_id,
            str(decode_params["fit_width"]),
            str(args.anchor_res),
            f"{decode_prefix}",
            f"{decode_prefix}.png",
            f"{decode_prefix}.pseudobulk.tsv.gz",
            f"{decode_prefix}.bulk_chisq.tsv",
            f"{decode_prefix}.factor.info.tsv",
            "0" if args.single_molecule else str(args.decode_pixel_res),
            str(args.decode_scale),
        ])
        summary_aux_args_decodes.append(decode_arg)
        prerequisities.append(f"{decode_prefix}.done")

    if len(summary_aux_args_decodes) > 1:
        summary_aux_args.append(" ".join(summary_aux_args_decodes))

    # Rebuild the per-sample manifest from the current invocation so stale
    # models from older runs in the same output directory do not persist.
    summary_cmd_parts = [
        "cartloader", "write_json_for_ficture2_multi",
        # append merges this invocation's models into any existing manifest; a
        # prepare-only run has none, so it overwrites instead — otherwise models from
        # an earlier full run in the same directory would survive as dangling entries.
        "--mode write" if args.prepare_only else "--mode append",
        f"--in-transcript '{sample_tsv_transcript}'",
        f"--in-tiled '{sample_tiled_prefix}'",
        f"--in-feature '{sample_feature_hdr}'",
        f"--in-minmax '{sample_minmax}'",
        f"--out-dir '{sample_out_dir}'",
        f"--out-json '{sample_out_json}'",
        f"--n-samples {n_samples}"
    ]
    # `in_feature` is the sample's complete feature list (what packaging reads); the
    # ficture feature file records the subset the models were actually trained on, which
    # differs only when a feature filter was applied.
    summary_cmd_parts.append(f"--in-feature-ficture {selected_features or sample_feature_hdr}")
    summary_cmd_parts.extend(arg for arg in summary_aux_args if arg)
    # 10x MEX exports of the hexagon files (--segment-10x), recorded under "mex" by width.
    if mex_entries:
        summary_cmd_parts.append("--mex " + " ".join(f"{w},{d}" for w, d, _ in mex_entries))
        prerequisities.extend(done for _, _, done in mex_entries)
    cmd = " ".join(summary_cmd_parts)
    cmds.append(cmd)
    mm.add_target(sample_out_json, prerequisities, cmds)
    return sample_out_json

def write_multi_params_json(args, in_samples):
    """Write the shared multi-sample manifest (ficture.multi.params.json).

    Points to each per-sample manifest (relative path) and records the shared
    components — shared LDA models, shared UMAPs, and the multi-sample hexagon
    files — as paths relative to --out-dir so the directory is self-contained.

    Merges into an existing manifest by ``model_id`` (mirroring the per-sample
    ``write_json_for_ficture2_multi --mode append`` semantics). This is required
    because projection mode invokes run_ficture2_multi once per model against the
    same --out-dir (each --model-id yields a single define_lda_runs entry); an
    overwrite would leave only the last model in shared.train_params, so
    run_cartload2_multi would materialize shared factors/UMAPs for only that model
    while each per-sample run_cartload2 still expects all of them.
    """
    widths = hexagon_widths(args)
    out_path = os.path.join(args.out_dir, "ficture.multi.params.json")

    # Existing shared train_params, keyed by model_id (order preserved), and existing
    # per-sample MEX exports (kept across invocations the same way).
    shared_train = []
    mex = {}
    if os.path.exists(out_path) and not args.prepare_only:
        with open(out_path, "rt") as f:
            old_manifest = json.load(f)
        shared_train = old_manifest.get("shared", {}).get("train_params", [])
        mex = old_manifest.get("mex", {})
    # --segment-10x: samples/<s>/<s>.hex_<w>.mex/ per sample and width (relative paths)
    for w in mex_widths(args):
        for s in in_samples:
            mex.setdefault(s, {})[w] = os.path.join("samples", s, f"{s}.hex_{w}.mex")
    index = {e["model_id"]: i for i, e in enumerate(shared_train) if "model_id" in e}

    for lda in ([] if args.prepare_only else define_lda_runs(args, **LDA_CONFIG)):
        model_id = lda["model_id"]
        entry = {
            "model_type": lda["model_type"],
            "model_id": model_id,
            "train_width": lda["train_width"],
            "n_factor": lda["n_factor"],
            "cmap": f"{model_id}.cmap.tsv",
            "model_path": f"{model_id}.model.tsv",
            "fit_path": f"{model_id}.results.tsv.gz",   # shared/joint fit
            "de_path": f"{model_id}.bulk_chisq.tsv",
            "info_path": f"{model_id}.factor.info.tsv",
        }
        if not args.skip_umap:
            entry["umap"] = {"tsv": f"{model_id}.umap.tsv.gz"}
            if not args.skip_umap_png:
                entry["umap"]["png"] = f"{model_id}.umap.png"
                entry["umap"]["ind_png"] = f"{model_id}.umap.single.prob.png"
        if model_id in index:
            shared_train[index[model_id]] = entry
        else:
            index[model_id] = len(shared_train)
            shared_train.append(entry)

    manifest = {
        "analysis_type": "multi-sample",
        "n_samples": len(in_samples),
        "samples": {s: os.path.join("samples", s, "ficture.params.json") for s in in_samples},
        "shared": {
            "multi_hexagon": {
                "features": "multi.features.tsv",
                "hex": {w: f"multi.hex_{w}.txt" for w in widths},
                "json": {w: f"multi.hex_{w}.json" for w in widths},
            },
            "train_params": shared_train,
        },
    }
    if mex:
        manifest["mex"] = mex
    with open(out_path, "wt") as f:
        json.dump(manifest, f, indent=4)
    return out_path


def run_ficture2_multi(_args):
    """Run all functions in FICTURE2 with multi-sample pipeline
    This function is meant to be used in a local environment that has sufficient resources to run all functions in FICTURE at once.
    This function performs the following tasks:
    (1) Take the input parameters relevant to the FICTURE runs
    (2) Identify the sequence of commands to run FICTURE
    (3) Create a GNU makefile to run the commands in parallel
    (4) Run the GNU makefile
    """
    # args
    args=parse_arguments(_args)

    # validate args
    if args.n_factor is None and args.pretrained_model is None and not args.prepare_only:
        raise ValueError("When --pretrained-model is not provided, --n-factor is required.")
    if args.prepare_only:
        # No models are trained, so there is nothing to embed — and R is not needed.
        args.skip_umap = True
    if args.segment_width_10x is not None and not args.segment_10x:
        raise ValueError("--segment-width-10x is only meaningful together with --segment-10x.")
    if args.cooc_init is not None and (args.pretrained_model is not None or args.prepare_only):
        raise ValueError("--cooc-init sets the starting point of a model trained from scratch, so it cannot be combined with "
                         + ("--pretrained-model." if args.pretrained_model is not None else "--prepare-only."))
    if (args.cooc_graph is not None or args.cooc_pixel_size is not None) and args.cooc_init is None:
        raise ValueError("--cooc-graph and --cooc-pixel-size are only meaningful together with --cooc-init.")
    if (args.cooc_graph == "pixel") != (args.cooc_pixel_size is not None):
        raise ValueError("--cooc-graph pixel and --cooc-pixel-size must be given together.")
    if args.cooc_pixel_size is not None and not args.cooc_pixel_size > 0:
        raise ValueError(f"--cooc-pixel-size must be positive (got {args.cooc_pixel_size}).")
    args.tile_size = resolve_tile_size(hexagon_widths(args), args.tile_size)
    for flag, path in (("--include-feature-list", args.include_feature_list),
                       ("--exclude-feature-list", args.exclude_feature_list)):
        if path is not None and not os.path.exists(path):
            raise FileNotFoundError(f"File not found: {path} ({flag})")
    if args.model_id is not None: ## model id is specified
        if args.pretrained_model is None: ## pretrained_model is not specified
            if args.n_factor.find(",") != -1 or args.width.find(",") != -1: ## multiple models are being trained
                raise ValueError("When --model-id is provided, only a single width and single n-factor should be provided, or --pretrained-model should be provided. Found comma in --n-factor or --width, which suggests multiple models are being trained. Please provide a single value for --n-factor and --width, or do not provide --model-id.")

    #if "," in args.width:
    #    raise ValueError("In multi-sample pipeline, when --train-width is provided, it should be a single value, not a comma-separated list. Use --width instead.")

    # input/output/other files
    os.makedirs(args.out_dir, exist_ok=True)
    if args.tmp_dir is None:
        args.tmp_dir = os.path.join(args.out_dir, "tmp")
    os.makedirs(args.tmp_dir, exist_ok=True)

    if args.out_json is None:
        args.out_json = os.path.join(args.out_dir, f"ficture.params.json")

    in_samples = []
    in_tsvs = []
    sample2tsv = {}
    with flexopen(args.in_list, "rt") as f:
        for line in f:
            toks = line.strip().split("\t")
            in_samples.append(toks[0])
            in_tsvs.append(toks[1])
            sample2tsv[toks[0]] = toks[1]

    n_samples = len(in_samples)

    assert os.path.exists(args.cmap_file), f"File not found: {args.cmap_file} (--cmap-file)"

    # apps/ficture2
    scheck_app(args.spatula)
    if not args.skip_umap:
        scheck_app(args.R)
    scheck_app(args.sort)
    scheck_app(args.gzip)

    ficture2bin = os.path.join(args.ficture2, "bin/punkst")
    assert os.path.exists(ficture2bin), f"File not found: {ficture2bin}. FICTURE2 Directory should include bin/punkst (--ficture2)"
    ficture2report = args.python + " '" + os.path.join(args.ficture2, "ext/py/factor_report.py") + "'"

    lda_runs = [] if args.prepare_only else define_lda_runs(args, **LDA_CONFIG)
    cooc_models = select_cooc_init(args.cooc_init, [r["model_id"] for r in lda_runs])
    if cooc_models:
        listing = subprocess.run([ficture2bin, "--help"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace").stdout
        if "cooc-init" not in listing:
            raise RuntimeError(f"--cooc-init needs a punkst with the cooc-init command, which {ficture2bin} lacks. Update and rebuild punkst, or point --ficture2 to one that has it.")

    # start mm
    mm = minimake()

    # step 1. multi-sample tiling and hexagon:
    adopt = predates_prepare_flags(args)  # before any settings file is written below
    hex_flags = add_multisample_prepare_targets(mm, args, ficture2bin, in_samples, sample2tsv, adopt)

    # step 1.2. --segment-10x: export the per-sample hexagon files as 10x MEX. Depends only
    # on the hexagon step of its width, so it runs in --prepare-only mode as well.
    mex_by_sample = add_segment_10x_targets(mm, args, in_samples)

    # step 1.5. the feature subset the factor analysis is restricted to (None if unfiltered).
    # A --prepare-only run trains nothing, so there is nothing to restrict.
    selected_features = None if args.prepare_only else add_feature_select_target(mm, args, hex_flags, adopt)

    # step 2. multi-sample LDA training (none in --prepare-only: tiling is the whole run)
    for lda_params in lda_runs:
        # params & prefix
        train_width = lda_params["train_width"]
        n_factor = lda_params["n_factor"]

        model_id = lda_params["model_id"]
        model_prefix = os.path.join(args.out_dir, model_id)
        hex_prefix = os.path.join(args.out_dir, f"multi.hex_{train_width}")

        # files
        color_map=f"{model_prefix}.cmap.tsv"

        # 0) starting model from molecule co-occurrence (--cooc-init)
        cooc_init = None
        if model_id in cooc_models:
            cooc_init = add_cooc_init_target(mm, args, ficture2bin, model_id, n_factor, train_width, in_samples, selected_features)

        # 1) shared lda model
        add_lda_training_target(
            mm=mm,
            args=args,
            ficture2bin=ficture2bin,
            n_factor=n_factor,
            train_width=train_width,
            model_prefix=model_prefix,
            hex_prefix=hex_prefix,
            color_map=color_map,
            ficture2report=ficture2report,
            selected_features=selected_features,
            cooc_init=cooc_init
        )

        # 2) shared UMAP
        if not args.skip_umap:
            add_umap_targets(
                mm=mm,
                input_tsv=f"{model_prefix}.results.tsv.gz",
                color_map=color_map,
                out_prefix=model_prefix,
                subtitle=f"{model_id} - shared",
                threads=args.threads,
                skip_png=args.skip_umap_png
            )

        # 3) Sample-specific LDA projection
        lda_each_targets = []
        for sample in in_samples:
            sample_lda_prefix = os.path.join(args.out_dir, "samples", sample, f"{sample}.{model_id}")
            target = add_projection_target_per_sample(
                mm=mm,
                args=args,
                ficture2bin=ficture2bin,
                model_prefix=model_prefix,
                model_id=model_id,
                sample=sample,
                train_width=train_width,
                selected_features=selected_features,
            )
            lda_each_targets.append(target)

            # 4) Sample-specific UMAP
            if not args.skip_umap:
                add_umap_targets(mm=mm,
                                input_tsv=f"{sample_lda_prefix}.results.tsv.gz",
                                color_map=color_map,
                                out_prefix=sample_lda_prefix,
                                subtitle=f"{model_id} - sample specific ({sample})",
                                threads=args.threads,
                                skip_png=args.skip_umap_png)
        cmds = cmd_separator([], f"Finishing LDA projection for each sample for model {model_id}...")
        cmds.append(f"touch '{model_prefix}_each.done'")
        mm.add_target(f"{model_prefix}_each.done", lda_each_targets, cmds)

    ## step 3. multi-sample pixel-decode (perform pixel-decode for each sample)

    decode_runs = [] if args.prepare_only else define_decode_runs(args, **LDA_CONFIG)
    for decode_params in decode_runs:
        model_prefix = os.path.join(args.out_dir, decode_params["model_id"])
        fit_width = decode_params["fit_width"]
        decode_id = decode_params["decode_id"]

        decode_each_targets = []
        for sample in in_samples:
            target = add_pixel_decode_target_per_sample(
                mm=mm,
                args=args,
                ficture2bin=ficture2bin,
                ficture2report=ficture2report,
                model_prefix=model_prefix,
                model_path=decode_params["model_path"],
                cmap_path=decode_params["cmap_path"],
                decode_id=decode_id,
                fit_width=fit_width,
                n_factor=decode_params["n_factor"],
                fit_n_move=int(fit_width / args.anchor_res),
                sample=sample,
            )
            decode_each_targets.append(target)
        cmds = cmd_separator([], f"Finishing decode, ID: {decode_id}")
        cmds.append(f"touch {args.out_dir}/{decode_id}_each.done")
        mm.add_target(f"{args.out_dir}/{decode_id}_each.done", decode_each_targets, cmds)

    ## step 4. write the output JSON file for each sample
    json_each_targets = []
    for sample, sample_transcript in zip(in_samples, in_tsvs):
        sample_out_json = add_sample_json_target(mm, args, sample, sample_transcript, n_samples, sample2tsv.get(sample),
                                                 selected_features=selected_features,
                                                 mex_entries=mex_by_sample.get(sample))
        json_each_targets.append(sample_out_json)

    cmds=cmd_separator([], f"Finishing writing the JSON file for each sample...")
    cmds.append(f"touch '{args.out_dir}/multi_json_each.done'")
    mm.add_target(f"{args.out_dir}/multi_json_each.done", json_each_targets, cmds)

    ## write the shared multi-sample manifest (points to per-sample JSONs + shared components)
    write_multi_params_json(args, in_samples)

    ## write makefile
    if len(mm.targets) == 0:
        logging.error("There is no target to run. Please make sure that at least one run option was turned on")
        sys.exit(1)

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

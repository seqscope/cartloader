import sys, os, gzip, argparse, logging, shutil, subprocess, inspect, json
from venv import logger
import pandas as pd
from cartloader.utils.minimake import minimake
from cartloader.utils.utils import cmd_separator, scheck_app, sort_cmd, add_param_to_cmd, read_minmax, flexopen, execute_makefile
from cartloader.utils.geometry_helper import iter_geojson_cell_centroids, CENTROID_SUPPORTED_FORMATS
from cartloader.scripts.feature_select import feature_select

repo_dir = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def parse_arguments(_args):
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(prog=f"cartloader {os.path.splitext(os.path.basename(__file__))[0]}", description="Run FICTURE2")

    run_params = parser.add_argument_group("Run Options", "Run options for FICTURE commands")
    run_params.add_argument('--dry-run', action='store_true', default=False, help='Generate the Makefile, and print commands without executing them')
    run_params.add_argument('--restart', action='store_true', default=False, help='Ignore existing outputs and start from the beginning')
    run_params.add_argument('--threads', type=int, default=8, help='Maximum number of threads per job (default: 8)')
    run_params.add_argument('--tmp-dir', type=str, default=None, help='Temporary directory; punkst pixel-decode gets <tmp-dir>/<sample>.<out-prefix>.pixel as --temp-dir, and sort gets it as -T unless --sort already sets one (default: <out-dir>/tmp)')
    run_params.add_argument('--max-ram-gb', type=float, default=64, help='Best-effort RAM target (decimal GB) passed to punkst pixel-decode --max-ram-gb; not a hard limit, applies per pixel-decode job. Set 0 to disable (default: 64)')
    run_params.add_argument('--n-jobs', type=int, default=2, help='Number of parallel jobs to run (default: 2)')
    run_params.add_argument('--makefn', type=str, help='File name of Makefile to write (default: run_ficture2_multi.mk)')

    cmd_params = parser.add_argument_group("Commands", "Commands to run together")
    cmd_params.add_argument('--all', action='store_true', default=False, help='Enable the standard actions: --sptsv, --lda, --leiden, --umap, --pseudobulk, --heatmap, and --decode. TSNE and --cell-fit are not included; add them explicitly.')
    cmd_params.add_argument('--sptsv', action='store_true', default=False, help='Create SPTSV files for LDA clustering')
    cmd_params.add_argument('--lda', action='store_true', default=False, help='Perform LDA factorization')
    cmd_params.add_argument('--leiden', action='store_true', default=False, help='Generate Leiden clusters based on LDA factorization')
    cmd_params.add_argument('--tsne', action='store_true', default=False, help='Generate TSNE manifolds based on LDA factorization. Optional and not part of --all: downstream steps only use UMAP, so TSNE is off by default.')
    cmd_params.add_argument('--umap', action='store_true', default=False, help='Generate UMAP manifolds based on LDA factorization')
    cmd_params.add_argument('--pseudobulk', action='store_true', default=False, help='Generate pseudobulk files based on Leiden clusters')
    cmd_params.add_argument('--heatmap', action='store_true', default=False, help='Generate heamap between LDA factors and Leiden clusters')
    cmd_params.add_argument('--decode', action='store_true', default=False, help='Perform pixel-level decoding based on cell clusters.')
    cmd_params.add_argument('--cell-fit', action='store_true', default=False, help='Fit every cell of the cell matrix against the cluster pseudobulk and write its fitted cluster (topK, topP) next to its assigned cluster (NA for a cell without one), with an agreement table per assigned cluster, and, for packaging, each sample\'s cell-point table with the fitted cluster (maxK), its weight (maxP) and one weight column per cluster attached. run_cartload2 --cell-fit then stores these in the cell-point PMTiles and maxK/maxP in the cell-boundary PMTiles; topK stays the assigned cluster. Opt-in: not part of --all. Needs the cell matrix and the cluster pseudobulk of an earlier or the same invocation. To add it to a finished analysis, repeat that analysis\'s command with --cell-fit added (only the fit is built), then package again with --cell-fit. Given as the only action, it adds its keys to the existing manifests instead of rewriting them.')

    inout_params = parser.add_argument_group("Input/Output Parameters", "Input and output parameters for FICTURE")
    inout_params.add_argument('--out-dir', required=True, type=str, help='Output directory')
    inout_params.add_argument('--out-prefix', type=str, default="cells", help='Prefix for output files (default: cells)')
    inout_params.add_argument('--out-json', type=str, default=None, help="Path to output JSON file to store analysis parameters (default: <out-dir>/ficture.cells.params.json)")
    inout_params.add_argument('--in-dir', type=str, default=None, help='Path to input directory containing FICTURE output files. Same to out_dit if not specified')
    # inout_params.add_argument('--mex-dir', type=str, help='Directory containing MEX files')
    inout_params.add_argument('--mex-bcd', type=str, default="barcodes.tsv.gz", help='Barcode files in MEX format')
    inout_params.add_argument('--mex-ftr', type=str, default="features.tsv.gz", help='Feature files in MEX format')
    inout_params.add_argument('--mex-mtx', type=str, default="matrix.mtx.gz", help='Matrix files in MEX format')
    inout_params.add_argument('--mex-list', type=str, help='TSV file containing sample IDs and paths to MEX files')
    inout_params.add_argument('--tsv-list', type=str, help='TSV file of [SAMPLE_ID] [PIXEL_TSV] naming an external pixel TSV that carries a cell-id column. Use when the cell assignment lives in a separate file that cannot be mapped onto the tiled transcript (e.g. a Stereo-seq cell-bin GEM). Unlike the tiled transcript, this file has a header row and its columns are read by name (X, Y, gene, count, cell_id) so that filter_molecules can be applied to it beforehand.')
    inout_params.add_argument('--sptsv-prefix', type=str, help='Prefix for SPTSV files')

    key_params = parser.add_argument_group("Key Parameters", "Key parameters that requires user's attention")
    key_params.add_argument('--n-factor', type=int, help='Number of factors for LDA training.')
    key_params.add_argument('--leiden-resolution', type=float, default=1.0, help='Resolution for Leiden clustering (default: 1.0)')
    key_params.add_argument('--anchor-resolution', type=int, default=6, help='Anchor resolution for decoding (default: 6)')
    key_params.add_argument('--cmap-file', type=str, default=os.path.join(repo_dir, "assets", "default_color_map.tsv"), help='Path to fixed color map TSV (default: <cartloader_dir>/assets/default_color_map.tsv)')

    # aux params
    aux_params = parser.add_argument_group("Auxiliary Parameters", "Auxiliary parameters (using default is recommended)")
    # input column indexes
    aux_params.add_argument('--colidx-x',  type=int, default=1, help='Column index for X-axis in the --in-transcript (default: 1)')
    aux_params.add_argument('--colidx-y',  type=int, default=2, help='Column index for Y-axis in the --in-transcript (default: 2)')
    aux_params.add_argument('--colidx-feature',  type=int, default=3, help='Column index for feature in the --in-transcript (default: 3)')
    aux_params.add_argument('--colidx-count',  type=int, default=4, help='Column index for intensity in the --in-transcript (default: 4)')
    aux_params.add_argument('--colidx-cell-id', type=int, default=5, help='Column index for cell ID in the --in-transcript (default: 5)')
    aux_params.add_argument('--ignore-ids', type=str, default="UNASSIGNED,NA,0,-1", help='IDs to ignore in pixel file')
    # train
    aux_params.add_argument('--train-epoch', type=int, default=2, help='Training epochs for LDA when no --pretrained-model is given (default: 2)')
    #aux_params.add_argument('--skip-umap', action='store_true', default=False, help='Skip creating umap')
    aux_params.add_argument('--skip-umap-png', action='store_true', default=False, help='Build the UMAP tables (<prefix>.umap.leiden.tsv.gz) but draw no UMAP figure (<prefix>.umap.png), shared or per sample. The manifests then name no UMAP figure, so packaging lists and copies none')
    aux_params.add_argument('--decode-scale', type=int, default=1, help='Decode scale (default: 1)')
    aux_params.add_argument('--seed', type=int, default=1, help='Random seed for random number generation (default: 1)')
    aux_params.add_argument('--single-molecule', action='store_true', default=False, help='Turn on single-molecule mode for pixel decode')
    aux_params.add_argument('--decode-pixel-res', type=float, default=0.5, help='Decode resolution (default: 0.5)')

    # others parameters shared across steps
    aux_params.add_argument('--min-ct-per-feature-cell-sample', type=int, default=0, help='Minimum count a feature must have within a sample to be kept in that sample\'s cell matrix (default: 0, no filter; the projected model already defines the features the analysis uses). Samples are merged over the union of their kept features. Also the minimum count for a feature to enter the pseudobulk')
    aux_params.add_argument('--min-ct-per-unit-cell', type=int, default=50, help='Minimum total count for a cell to be kept in the cell matrix, counted after the feature filters (default: 50; not in effect for cells read from a MEX)')
    aux_params.add_argument('--de-min-ct-per-feature', type=int, default=20, help='Minimum count per feature for differential expression (default: 20)')
    aux_params.add_argument('--de-max-pval', type=float, default=1e-3, help='P-value cutoff for differential expression (default: 1e-3)')
    aux_params.add_argument('--de-min-fold', type=float, default=1.5, help='Fold-change cutoff for differential expression (default: 1.5)')
    aux_params.add_argument('--decode-fit-width', type=int, default=18, help='Fitting width (in microns) for decoding (default: 18)')
    # project from external model
    aux_params.add_argument('--pretrained-model', type=str, help='Path to a pre-trained model to use for projection. If provided, LDA training will be skipped, and the provided model will be used for projection.')
    aux_params.add_argument('--list-samples', type=str, help='Path to a TSV file containing sample IDs and paths to their transcript TSV files for multi-sample analysis. If provided, the samples listed in the file will be used for analysis.')
    aux_params.add_argument('--list-cluster', type=str, help='Path to a existing cluster files to create pseudobulk matrix in the format of [SAMPLE_ID] [CLUSTER_FILE]. If provided, Leiden clustering will be skipped, and the provided cluster files will be used for pseudobulk generation.')
    aux_params.add_argument('--list-xy', type=str, help='Path to a existing file containing X/Y locations of each cell. If provided, X/Y locations will be read from the provided file instead of computing from pixel file.')
    aux_params.add_argument('--list-boundaries', type=str, help='Path to an existing file containing cell boundaries, as [SAMPLE_ID] [BOUNDARIES_FILE] or [SAMPLE_ID] [BOUNDARIES_FILE] [SCALE_JSON]. The path is stored in the output JSON; when a sample has boundaries but no --list-xy entry and --boundaries-format supports it, per-cell centroids are derived from the polygons (rescaled into microns using microns_per_pixel from the optional third-column SCALE_JSON).')
    aux_params.add_argument('--xy-colname-cell-id', type=str, default="cell_id", help='Column name for cell IDs in the metadata file (default: cell_id)')
    aux_params.add_argument('--xy-colname-x', type=str, default="X", help='Column name for X coordinates in the metadata file (default: X)')
    aux_params.add_argument('--xy-colname-y', type=str, default="Y", help='Column name for Y coordinates in the metadata file (default: Y)')
    aux_params.add_argument('--boundaries-format', type=str, default=None, choices=[None, "geojson"], help='Format of the --list-boundaries files. Set (e.g. "geojson") to enable deriving per-cell centroids from the boundary polygons for samples that have boundaries but no --list-xy entry (default: None, i.e. boundaries are pass-through only).')
    aux_params.add_argument('--boundaries-cell-id-format', type=str, default="cellid_{:09d}-1", help='Python format string applied to each boundary feature cell id so the derived centroid id matches the cell barcode convention used for clustering (default: "cellid_{:09d}-1", the Visium HD segmented convention). Use "{}" to keep the raw id.')
    aux_params.add_argument('--boundaries-cell-id-prop', type=str, default="cell_id", help='GeoJSON feature property holding the cell id (default: cell_id)')
    aux_params.add_argument('--boundaries-units-key', type=str, default="microns_per_pixel", help='Key in the third-column SCALE_JSON giving microns per pixel; centroids are rescaled by this value into microns (default: microns_per_pixel)')
    aux_params.add_argument('--zero-based-clust-id', action='store_true', default=False, help='Whether the cluster IDs in the existing cluster files provided by --list-cluster are zero-based. By default, it is assumed that the cluster IDs are one-based and will be converted to zero-based by subtracting 1. If the cluster IDs are already zero-based, please turn on this option to avoid incorrect cluster ID conversion.')

    aux_params.add_argument('--drop-unclustered-cells', action='store_true', default=False, help='Requires --list-cluster. Treat the supplied cluster files as the complete cell set of this analysis: cells without a cluster are left out of the per-cell scatter (cell XY) and the UMAP tables instead of being kept as NA, and the output JSON is flagged so packaging also leaves them out of the cell-boundary layer. A sample with no entry in --list-cluster is an error rather than given a placeholder NA cluster; a sample whose cluster file has no row keeps all its cells with cluster NA and takes the shared cluster summaries, as long as another sample has clusters. Per-sample colour maps cover every cluster of the shared set, and the cluster files become prerequisites so a changed file rebuilds the analysis. The pixel-level decode still labels every pixel.')
    aux_params.add_argument('--umap-tsv', type=str, help='Path to an existing joint UMAP embedding to use instead of computing one: a tab-delimited file (optionally gzipped) with the header sample_id, cell_id, UMAP1, UMAP2. If provided, create_umap.r is not run for any sample count; the rows whose cell has a cluster form the shared UMAP, and each sample\'s UMAP is the subset of the same embedding with that exact sample_id. Coordinates are used as given.')

    # AUX gene-filtering params
    # The filters below restrict the features used to build the per-cell count matrices
    # (SPTSV), and therefore everything derived from them: LDA, Leiden, the pseudobulk
    # matrix and the cell-based pixel decode. The tiled transcript they are read from is
    # left untouched, so packaging still sees every gene.
    # These are COUNT-level (data) filters: a gene removed here is gone from the pseudobulk
    # and DE too. To keep a gene in the counts but out of the factorization only, restrict
    # the model instead (e.g. project onto a --pretrained-model whose feature space is
    # already restricted) rather than dropping it here. run_together drives exactly that:
    # it passes only the ingest (technical-artifact) exclusions here, and lets the projected
    # pixel model carry the FICTURE restriction.
    aux_ftrfilter_params = parser.add_argument_group( "Feature Customizing Auxiliary Parameters", "Customize features (typically genes) used by FICTURE without altering the original feature TSV") # This ensures the original feature TSV file is retained in the output JSON file for downstream processing
    aux_ftrfilter_params.add_argument('--include-feature-regex', type=str, default=None, help='Regex of feature names to include in the cell-based analysis')
    aux_ftrfilter_params.add_argument('--exclude-feature-regex', type=str, default=None, help='Regex of feature names to exclude from the cell-based analysis')
    aux_ftrfilter_params.add_argument('--include-feature-list', type=str, default=None, help='Path to a file listing the feature names (one per line) to include in the cell-based analysis. Combines with the regexes above.')
    aux_ftrfilter_params.add_argument('--exclude-feature-list', type=str, default=None, help='Path to a file listing the feature names (one per line) to exclude from the cell-based analysis. Combines with the regexes above.')

    # env params
    env_params = parser.add_argument_group("ENV Parameters", "Environment parameters, e.g., tools.")
    env_params.add_argument('--gzip', type=str, default="gzip", help='Path to gzip binary. For faster processing, use "pigz -p 4"')
    env_params.add_argument('--sort', type=str, default="sort", help='Path to sort binary. For faster processing, you may add arguments like "sort -T /path/to/new/tmpdir --parallel=20 -S 10G"')
    #env_params.add_argument('--sort-mem', type=str, default="1G", help='Memory size for each process (default: 1G)')
    env_params.add_argument('--spatula', type=str, default=f"{repo_dir}/submodules/spatula/bin/spatula",  help='Path to spatula binary (default: "spatula" in the system PATH)') # default=f"{repo_dir}/submodules/spatula/bin/spatula",
    env_params.add_argument('--ficture2', type=str, default=os.path.join(repo_dir, "submodules", "punkst"), help='Path to punkst (ficture2) repository (default: <cartloader_dir>/submodules/punkst)')
    env_params.add_argument('--python', type=str, default="python3",  help='Python3 binary')
    env_params.add_argument('--R', type=str, default="Rscript", help='Path to R binary for UMAP generation (default: Rscript)')


    if len(_args) == 0:
        parser.print_help()
        sys.exit(1)

    return parser.parse_args(_args)

def cluster_file_has_rows(path):
    """Whether a --list-cluster file ([cell_id, cluster], optional header) assigns any cell."""
    with flexopen(path, "rt") as rf:
        for i, line in enumerate(rf):
            toks = line.strip().replace(",", "\t").replace(" ", "\t").split("\t")
            if len(toks) >= 2 and (i > 0 or toks[-1].replace('"', '').isdigit()):
                return True
    return False


def resolve_feature_filter_flags(args):
    """Build the feature-filter flags shared by mex2sptsv / pixel2sptsv.

    spatula takes at most one include-type and one exclude-type feature filter, so a list
    and a regex of the same polarity cannot both be handed to it. Such a pair is folded
    into a single list first:

      * include list + include regex -> the list filtered by the regex (the list is its
        own universe, so no dataset-wide feature file is needed);
      * exclude list + exclude regex -> the list unioned with the features the regex
        matches in `multi.union_features.tsv` (every feature seen in any sample, written
        by run_ficture2_multi). A feature that exists only in a MEX matrix and never in
        the transcripts is consequently not reachable by the regex half of that pair.

    Both derived files are written into --out-dir, so a run records exactly which features
    it filtered on.
    """
    inc_list, exc_list = args.include_feature_list, args.exclude_feature_list
    inc_regex, exc_regex = args.include_feature_regex, args.exclude_feature_regex

    for flag, path in (("--include-feature-list", inc_list), ("--exclude-feature-list", exc_list)):
        if path is not None and not os.path.exists(path):
            raise FileNotFoundError(f"File not found: {path} ({flag})")

    if inc_list is not None and inc_regex is not None:
        derived = os.path.join(args.out_dir, f"{args.out_prefix}.include_features.tsv")
        feature_select(["--mode", "include", "--in-features", inc_list,
                        "--include-regex", inc_regex, "--out", derived])
        inc_list, inc_regex = derived, None

    if exc_list is not None and exc_regex is not None:
        universe = os.path.join(args.in_dir, "multi.union_features.tsv")
        if not os.path.exists(universe):
            raise FileNotFoundError(
                f"File not found: {universe}. Combining --exclude-feature-list with "
                f"--exclude-feature-regex needs the feature list written by run_ficture2_multi "
                f"to resolve which features the regex matches.")
        derived = os.path.join(args.out_dir, f"{args.out_prefix}.exclude_features.tsv")
        feature_select(["--mode", "exclude", "--in-features", universe,
                        "--exclude-list", exc_list, "--exclude-regex", exc_regex, "--out", derived])
        exc_list, exc_regex = derived, None

    parts = []
    if inc_list is not None:
        parts.append(f"--include-feature-list '{inc_list}'")
    if exc_list is not None:
        parts.append(f"--exclude-feature-list '{exc_list}'")
    if inc_regex is not None:
        parts.append(f"--include-feature-regex '{inc_regex}'")
    if exc_regex is not None:
        parts.append(f"--exclude-feature-regex '{exc_regex}'")
    return (" " + " ".join(parts)) if parts else ""


def run_ficture2_multi_cells(_args):
    """Run all functions in FICTURE2 cell clustering with multi-sample pipeline
    This function is meant to be used in a local environment that has sufficient resources to run all functions in FICTURE at once.
    This function performs the following tasks:
    (1) Take the input parameters relevant to the FICTURE runs
    (2) Identify the sequence of commands to run FICTURE
    (3) Create a GNU makefile to run the commands in parallel
    (4) Run the GNU makefile
    """
    # args
    args=parse_arguments(_args)

    if args.makefn is None:
        args.makefn = f"run_ficture2_multi_cells.{args.out_prefix}.mk"

    # input/output/other files
    # dirs
    os.makedirs(args.out_dir, exist_ok=True)
    if args.tmp_dir is None:
        args.tmp_dir = os.path.join(args.out_dir, "tmp")
    os.makedirs(args.tmp_dir, exist_ok=True)

    # ficture2
    ficture2bin = os.path.join(args.ficture2, "bin/punkst")
    assert os.path.exists(ficture2bin), f"File not found: {ficture2bin}. FICTURE2 Directory should include bin/punkst (--ficture2)"
    
    ficture2report = args.python + " " + os.path.join(args.ficture2, "ext/py/factor_report.py")
    
    # out files
    if args.out_json is None:
        args.out_json = os.path.join(args.out_dir, f"ficture.{args.out_prefix}.params.json")

    if args.in_dir is None:
        args.in_dir = args.out_dir

    ## parse the input list file
    in_samples = []
    if args.list_samples is not None:
        assert os.path.exists(args.list_samples), f"File not found: {args.list_samples} (--list-samples)"
        with flexopen(args.list_samples, "rt") as f:
            for line in f:
                toks = line.strip().split("\t")
                sample_id = toks[0]
                ## make sure that the sample directory exists
                sample_dir = os.path.join(args.in_dir, "samples", sample_id)
                if not os.path.exists(sample_dir):
                    raise FileNotFoundError(f"Sample directory not found: {sample_dir}. Please make sure that the sample directory exists in --in-samples")
                in_samples.append(sample_id)
        logger.info(f"Found {len(in_samples)} samples: {in_samples}") 

    else:     ## list directories in args.in_dir/samples/
        samples_dir = os.path.join(args.in_dir, "samples")
        for entry in os.listdir(samples_dir):
            entry_path = os.path.join(samples_dir, entry)
            if os.path.isdir(entry_path):
                in_samples.append(entry)
        logger.info(f"Found {len(in_samples)} samples in {samples_dir}: {in_samples}") 

    n_samples = len(in_samples)

    ## parse the MEX list (cell x gene matrices) into samp2mex: sample_id -> (bcd, ftr, mtx).
    ## A sample present here is clustered from its MEX counts (mex2sptsv); a sample absent
    ## here is clustered from the tiled transcript's cell_id column (pixel2sptsv). This is
    ## resolved per sample so a mixed run (some samples MEX, some transcript-based) works.
    samp2mex = {}
    if args.mex_list is not None:
        with flexopen(args.mex_list, 'rt') as rf:
            for line in rf:
                toks = line.strip().split("\t")
                if len(toks) == 0 or toks[0] == "":
                    continue
                sample_id = toks[0]
                if len(toks) == 2:
                    mex_dir = toks[1]
                    samp2mex[sample_id] = (os.path.join(mex_dir, args.mex_bcd),
                                           os.path.join(mex_dir, args.mex_ftr),
                                           os.path.join(mex_dir, args.mex_mtx))
                elif len(toks) == 4:
                    samp2mex[sample_id] = (toks[1], toks[2], toks[3])
                else:
                    raise ValueError(f"Each line in --mex-list must have 2 or 4 columns. Found {len(toks)} columns in line: {line}")

    ## parse the external pixel-TSV list into samp2tsv: sample_id -> pixel TSV path.
    ## Such a sample is clustered from that file's cell-id column instead of the tiled
    ## transcript's, for platforms whose cell assignment cannot be mapped back onto the
    ## pixel-level data (Stereo-seq cell bins). --mex-list wins if a sample is in both.
    samp2tsv = {}
    if args.tsv_list is not None:
        with flexopen(args.tsv_list, 'rt') as rf:
            for line in rf:
                toks = line.strip().split("\t")
                if len(toks) == 0 or toks[0] == "":
                    continue
                if len(toks) != 2:
                    raise ValueError(f"Each line in --tsv-list must have exactly 2 columns containing [SAMPLE_ID] [PIXEL_TSV]. Found {len(toks)} columns in line: {line}")
                if not os.path.exists(toks[1]):
                    raise FileNotFoundError(f"File not found: {toks[1]} (from --tsv-list)")
                samp2tsv[toks[0]] = toks[1]

    # cmap
    assert os.path.exists(args.cmap_file), f"File not found: {args.cmap_file} (--cmap-file)"
    
    # start mm
    mm = minimake()

    # assume that multi-sample tiling already exists
    # check the existence of tiled files
    for sample_id in in_samples:
        sample_prefix = f"{args.in_dir}/samples/{sample_id}/{sample_id}.tiled"
        if not os.path.exists(f"{sample_prefix}.tsv"):
            raise FileNotFoundError(f"File not found: {sample_prefix}.tsv. Please run run_ficture2_multi first.")
        if not os.path.exists(f"{sample_prefix}.index"):
            raise FileNotFoundError(f"File not found: {sample_prefix}.index. Please run run_ficture2_multi first.")

    scheck_app(args.spatula)
    scheck_app(args.R)

    if args.all:
        args.sptsv = True
        args.lda = True
        args.leiden = True
        args.pseudobulk = True
        args.umap = True
        args.heatmap = True
        args.decode = True
        # --tsne is deliberately not part of --all: no downstream step consumes the
        # TSNE manifold, and it is expensive on large datasets. Request it explicitly.
        # --cell-fit is not part of it either: it is an opt-in diagnostic.

    # --cell-fit as the only action adds the fit to a finished analysis. The manifests
    # list the outputs of the actions of one invocation, so rewriting them here would
    # drop every other key that packaging reads; the fit keys are merged in instead.
    fit_only = args.cell_fit and not (args.sptsv or args.lda or args.leiden or args.tsne or args.umap
                                      or args.pseudobulk or args.heatmap or args.decode)

    def write_manifest(path, manifest, section):
        if fit_only and os.path.exists(path):
            with flexopen(path, "rt") as rf:
                old = json.load(rf)
            new_keys = {k: v for k, v in manifest[section].items() if "cell_fit" in k}
            merged = dict(old)
            merged[section] = {**old.get(section, {}), **new_keys}
            if merged == old:
                return
            manifest = merged
        tmp_path = f"{path}.tmp"
        with flexopen(tmp_path, "wt") as wf:
            json.dump(manifest, wf, indent=4)
        os.replace(tmp_path, path)

    if args.drop_unclustered_cells and args.list_cluster is None:
        raise ValueError("--drop-unclustered-cells requires --list-cluster.")
    if args.umap_tsv is not None:
        if not os.path.exists(args.umap_tsv):
            raise FileNotFoundError(f"File not found: {args.umap_tsv} (--umap-tsv)")
        with flexopen(args.umap_tsv, "rt") as rf:
            umap_hdrs = rf.readline().rstrip("\r\n").split("\t")
        missing_hdrs = [c for c in ("sample_id", "cell_id", "UMAP1", "UMAP2") if c not in umap_hdrs]
        if missing_hdrs:
            raise ValueError(f"--umap-tsv {args.umap_tsv} lacks the column(s) {', '.join(missing_hdrs)}; expected a tab-delimited header with sample_id, cell_id, UMAP1, UMAP2.")
    # draw_manifold_clust.r left-joins clusters onto the cells; this turns that into
    # "cells with a cluster only".
    drop_flag = " --drop-missing" if args.drop_unclustered_cells else ""
    # Under --drop-unclustered-cells a sample whose cluster file has no row (none of its
    # cells was given a cluster, e.g. a sample the supplied labels do not cover) cannot be
    # "the cells with a cluster": its cells are all kept, with cluster NA, and the
    # summaries made per sample from its clusters are the shared ones instead. --cell-fit
    # still fits every cell of it. The pixel decode is unaffected (it uses the shared model).
    unlabelled_samples = set()
    if args.drop_unclustered_cells:
        with flexopen(args.list_cluster, "rt") as rf:
            for line in rf:
                toks = line.rstrip("\r\n").split("\t")
                if len(toks) == 2 and toks[0] in in_samples and os.path.exists(toks[1]) and not cluster_file_has_rows(toks[1]):
                    unlabelled_samples.add(toks[0])
        if unlabelled_samples:
            if len(unlabelled_samples) == len(in_samples):
                raise ValueError(f"No cluster file in --list-cluster {args.list_cluster} has a row: --drop-unclustered-cells needs a cluster for at least one cell.")
            logger.warning(f"No cell of sample(s) {', '.join(s for s in in_samples if s in unlabelled_samples)} has a cluster in --list-cluster: their cells are kept with cluster NA, and their per-sample cluster summaries (pseudobulk, DE, heatmap) are copies of the shared ones")
    # A supplied embedding (--umap-tsv) may have no row for a sample: that sample then has
    # no UMAP of its own (the shared one still covers the others). A sample without any
    # cluster has none either, as the embedding is joined to the clustered cells.
    no_umap_samples = set(unlabelled_samples)
    if args.umap_tsv is not None:
        with flexopen(args.umap_tsv, "rt") as rf:
            i_s = rf.readline().rstrip("\r\n").split("\t").index("sample_id")
            umap_samples = {line.split("\t", i_s + 1)[i_s].rstrip("\r\n") for line in rf}
        absent = [s for s in in_samples if s not in umap_samples and s not in unlabelled_samples]
        if len(absent) + len(unlabelled_samples) == len(in_samples):
            raise ValueError(f"--umap-tsv {args.umap_tsv} has no row for any sample of this run ({', '.join(in_samples)}).")
        if absent:
            logger.warning(f"--umap-tsv {args.umap_tsv} has no row for sample(s) {', '.join(absent)}: they get no per-sample UMAP")
            no_umap_samples.update(absent)
    def sample_drop_flag(sample_id):
        return "" if sample_id in unlabelled_samples else drop_flag

    ## create cell-based SPTSV files
    if args.sptsv:
        # Feature filtering applies where the per-cell counts are built; a run that reuses
        # an existing --sptsv-prefix inherits whatever the run that built it filtered on.
        cmd_ftr_include_exclude = resolve_feature_filter_flags(args)
        if args.sptsv_prefix is not None:
            raise ValueError("When --sptsv is ON, --sptsv-prefix should not be provided.")
        sptsv_prefix = os.path.join(args.out_dir, args.out_prefix) + ".sptsv"
        cmds = cmd_separator([], f"Creating cell-based SPTSV files...")
        cmds.append(f"touch '{sptsv_prefix}.begin'")
        samp2sptsv = {} ## sample ID to SPTSV file mapping
        deps = []
        ## Resolve the cell-count source per sample: a sample listed in --mex-list is
        ## clustered from its MEX matrix (mex2sptsv); one listed in --tsv-list from that
        ## external pixel TSV's cell_id column; any other from the tiled transcript's
        ## cell_id column (both via pixel2sptsv). This mix lets a joint run combine
        ## MEX-based samples (e.g. MERSCOPE cell_by_gene without boundaries) with
        ## transcript/boundary-based samples in a single decode. Every branch writes the
        ## same per-sample sptsv prefix, so the steps below are source-agnostic.
        def cmd_pixel2sptsv(pixel_tsv, out_prefix, has_header=False):
            # The tiled transcript is headerless, so its columns are selected by fixed
            # position (--idx-col-*). An external --tsv-list file (e.g. the Stereo-seq
            # cellbin.tsv) carries a X/Y/gene/count/cell_id header row so that
            # filter_molecules can be applied to it beforehand; select those columns by
            # name (pixel2sptsv's --in-col-* defaults already match these names).
            if has_header:
                col_flags = ("--in-col-x X --in-col-y Y --in-col-ftr gene "
                             "--in-col-cnt count --in-col-id cell_id")
            else:
                col_flags = (f"--no-header --idx-col-x {args.colidx_x} --idx-col-y {args.colidx_y} "
                             f"--idx-col-ftr {args.colidx_feature} --idx-col-cnt {args.colidx_count} "
                             f"--idx-col-id {args.colidx_cell_id}")
            return (f"{args.spatula} pixel2sptsv --min-cell-count {args.min_ct_per_unit_cell} --pixel {pixel_tsv} "
                    f"{col_flags} --ignore-ids {args.ignore_ids} "
                    f"--out {out_prefix} --min-feature-count {args.min_ct_per_feature_cell_sample} {cmd_ftr_include_exclude}")

        for sample_id in in_samples:
            sample_sptsv_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}.sptsv"
            if sample_id in samp2mex:
                mex_bcd, mex_ftr, mex_mtx = samp2mex[sample_id]
                cmd = f"{args.spatula} mex2sptsv --bcd {mex_bcd} --ftr {mex_ftr} --mtx {mex_mtx} --out {sample_sptsv_prefix} --min-feature-count {args.min_ct_per_feature_cell_sample} {cmd_ftr_include_exclude}"
                deps.extend([mex_bcd, mex_ftr, mex_mtx])
            elif sample_id in samp2tsv:
                cmd = cmd_pixel2sptsv(samp2tsv[sample_id], sample_sptsv_prefix, has_header=True)
                deps.append(samp2tsv[sample_id])
            else:
                pixelf = f"{args.in_dir}/samples/{sample_id}/{sample_id}.tiled"
                cmd = cmd_pixel2sptsv(f"{pixelf}.tsv", sample_sptsv_prefix)
                deps.append(f"{pixelf}.tsv")
            cmds.append(cmd)
            samp2sptsv[sample_id] = sample_sptsv_prefix
        
        ## merge SPTSV files if needed
        if len(samp2sptsv) > 0:
            ## create a list file
            samp_listf = f"{sptsv_prefix}.list.tsv"
            with flexopen(samp_listf, "wt") as wf:
                for sample_id in samp2sptsv:
                    sample_sptsv_prefix = samp2sptsv[sample_id]
                    wf.write(f"{sample_id}\t{sample_sptsv_prefix}.feature.counts.tsv\t{sample_sptsv_prefix}.tsv\t{sample_sptsv_prefix}.json\n")
            cmd = f"{args.spatula} merge-sptsv --list {samp_listf} --out {sptsv_prefix}"
            cmds.append(cmd)
        ## randomize SPTSV file
        cmd = f"{sort_cmd(args.sort, args.tmp_dir)} -k 1,1 {sptsv_prefix}.tsv > {sptsv_prefix}.randomized.tsv"
        cmds.append(cmd)
        cmds.append(f"[ -f {sptsv_prefix}.randomized.tsv ] && touch {sptsv_prefix}.done" )
        mm.add_target(f"{sptsv_prefix}.done", deps, cmds)
    elif args.sptsv_prefix is not None:
        sptsv_prefix = args.sptsv_prefix
    else:
        raise ValueError("When --sptsv is not provided, --sptsv-prefix must be provided.")

    ## perform LDA training
    if args.lda:
        lda_prefix = os.path.join(args.out_dir, args.out_prefix) + ".lda"
        if args.pretrained_model is None:  ## run LDA to generate model
            cmds = cmd_separator([], f"Performing LDA training/projection...")
            cmds.append(f"touch {lda_prefix}.multi.begin")
            if args.n_factor is None:
                raise ValueError("--n-factor must be specified when --model is not specified with --lda ON.")
            cmd = f"{ficture2bin} lda4hex --in-data {sptsv_prefix}.randomized.tsv --in-meta {sptsv_prefix}.json --out-prefix {lda_prefix} --sort-topics --n-topics {args.n_factor} --transform --residuals --temp-dir {lda_prefix}_lda4hex --minibatch-size 500 --seed {args.seed} --n-epochs {args.train_epoch} --threads {args.threads}"
            cmds.append(cmd)
            cmds.append(f"rm -rf {lda_prefix}_lda4hex")
            cmds.append(f"[ -f {lda_prefix}.model.tsv ] && [ -f {lda_prefix}.results.tsv ] && touch {lda_prefix}.multi.done" )
            mm.add_target(f"{lda_prefix}.multi.done", [f"{sptsv_prefix}.done"], cmds)
        else:  ## use existing model
            cmds = cmd_separator([], f"Projecting existing LDA model...")
            cmds.append(f"touch {lda_prefix}.multi.begin")
            ## copy the pretrained model to lda_prefix
            if args.pretrained_model.endswith(".gz"):
                cmd = f"{args.gzip} -dc {args.pretrained_model} > {lda_prefix}.model.tsv"
            else:
                cmd = f"cp {args.pretrained_model} {lda_prefix}.model.tsv"
            cmds.append(cmd)
            cmd = f"{ficture2bin} lda4hex --model-prior {lda_prefix}.model.tsv --projection-only --in-data {sptsv_prefix}.randomized.tsv --in-meta {sptsv_prefix}.json --out-prefix {lda_prefix} --transform --residuals --temp-dir {lda_prefix}_lda4hex --minibatch-size 500 --seed {args.seed} --n-epochs 2 --threads {args.threads}"
            cmds.append(cmd)
            cmds.append(f"rm -rf {lda_prefix}_lda4hex")
            cmds.append(f"[ -f '{lda_prefix}.results.tsv' ] && touch '{lda_prefix}.multi.done'" )
            mm.add_target(f"{lda_prefix}.multi.done", [f"{sptsv_prefix}.done"], cmds)
        ## project the LDA model to each sample separately
        deps = [f"{lda_prefix}.multi.done"]
        for sample_id in in_samples:
            cmds = cmd_separator([], f"Performing LDA projection for {sample_id}...")
            sample_lda_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}.lda"
            sample_sptsv_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}.sptsv"
            cmds.append(f"touch {sample_lda_prefix}.begin")
            cmd = f"{ficture2bin} lda4hex --model-prior {lda_prefix}.model.tsv --projection-only --in-data {sample_sptsv_prefix}.tsv --in-meta {sample_sptsv_prefix}.json --out-prefix {sample_lda_prefix} --transform --residuals --temp-dir {sample_lda_prefix}_lda4hex --minibatch-size 500 --seed {args.seed} --n-epochs 2 --threads {args.threads}"
            cmds.append(cmd)
            cmds.append(f"rm -rf {sample_lda_prefix}_lda4hex")
            cmds.append(f"[ -f {sample_lda_prefix}.results.tsv ] && touch {sample_lda_prefix}.done" )
            mm.add_target(f"{sample_lda_prefix}.done", [f"{lda_prefix}.multi.done"], cmds)
            deps.append(f"{sample_lda_prefix}.done")
        ## final target
        cmds = cmd_separator([], f"Finalizing LDA projection for all samples...")
        cmds.append(f"touch {lda_prefix}.done")
        mm.add_target(f"{lda_prefix}.done", deps, cmds);

    samp2boundaries = {}
    xy_samples = set()   # sample ids for which a per-cell scatter (cell.xy) was produced
    if args.leiden:
        lda_prefix = os.path.join(args.out_dir, args.out_prefix) + ".lda"
        leiden_prefix = os.path.join(args.out_dir, args.out_prefix) + ".leiden"
        cmds = cmd_separator([], f"Generating Leiden clusters...")
        cmds.append(f"touch '{leiden_prefix}.begin'")
        if args.list_cluster is None:
            cmd = f"cartloader lda_leiden_cluster_fast --offset-data 4 --tsv '{lda_prefix}.results.tsv' --out '{leiden_prefix}.tsv.gz' --resolution {args.leiden_resolution} --colname-cluster topK --key-ids sample_id cell_id"
            cmds.append(cmd)
            for sample_id in in_samples:
                sample_lda_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}.lda"
                sample_leiden_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}.leiden"
                sample_sptsv_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}.sptsv"
                #cmd = f"cartloader lda_leiden_cluster --offset-data 3 --tsv '{sample_lda_prefix}.results.tsv' --out '{sample_leiden_prefix}.tsv.gz' --resolution {args.leiden_resolution} --colname-cluster topK --key-ids cell_id"
                cmd = f"({args.gzip} -cd '{leiden_prefix}.tsv.gz' | head -1 | cut -f 2-; {args.gzip} -cd '{leiden_prefix}.tsv.gz' | grep -w ^{sample_id} | cut -f 2- ;) | {args.gzip} -c > '{sample_leiden_prefix}.tsv.gz'"
                cmds.append(cmd)
        else:
            samp2clust = {}
            with flexopen(args.list_cluster, "rt") as rf:
                for line in rf:
                    toks = line.strip().split("\t")
                    if len(toks) != 2:
                        raise ValueError(f"Each line in --list-cluster must have exactly 2 columns containing [SAMPLE_ID] [CLUSTER_FILE] [METADTA_FILE]")
                    sample_id = toks[0]
                    cluster_file = toks[1]
                    if not os.path.exists(cluster_file):
                        raise FileNotFoundError(f"File not found: {cluster_file} (from --list-cluster)")
                    samp2clust[sample_id] = cluster_file
            with flexopen(f"{leiden_prefix}.tsv.gz", "wt") as wf:
                wf.write("sample_id\tcell_id\ttopK\n")
                for sample_id in in_samples: 
                    sample_leiden_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}.leiden"
                    if sample_id not in samp2clust and args.drop_unclustered_cells:
                        # A placeholder NA cluster would become an extra factor of the
                        # shared pseudobulk, i.e. of the decode model.
                        raise ValueError(f"Sample {sample_id} has no entry in --list-cluster {args.list_cluster}, which --drop-unclustered-cells requires for every sample.")
                    if sample_id not in samp2clust:
                        logger.warning(f"Sample {sample_id} not found in --list-cluster. Writing non-informative file")
                        with flexopen(f"{sample_leiden_prefix}.tsv.gz", "wt") as wf_sample:
                            dummy_cell_id = f"{sample_id}_dummy_cell_id"
                            wf_sample.write("cell_id\ttopK\n")
                            wf_sample.write(f"{dummy_cell_id}\tNA\n")
                            wf.write(f"{sample_id}\t{dummy_cell_id}\tNA\n")
                    else:
                        clustf = samp2clust[sample_id]
                        logger.info(f"Reformatting existing cluster file {clustf} for sample {sample_id}...")
                        with flexopen(clustf, "rt") as rf, flexopen(f"{sample_leiden_prefix}.tsv.gz", "wt") as wf_sample:
                            delim = None
                            nlines = 0
                            wf_sample.write("cell_id\ttopK\n")
                            for line in rf:
                                if delim is None:
                                    if line.find("\t") != -1:
                                        delim = "\t"
                                    elif line.find(",") != -1:
                                        delim = ","
                                    elif line.find(" ") != -1:
                                        delim = " "
                                    else:
                                        raise ValueError(f"Cannot determine delimiter in existing cluster file based on the first line {line}.")
                                toks = line.strip().split(delim)
                                if len(toks) != 2:
                                    raise ValueError(f"Each line in existing cluster file must have exactly 2 columns. Found {len(toks)} columns in line: {line}")
                                cell_id = toks[0].replace('"', '')
                                cluster_id = toks[1].replace('"', '')
                                if nlines > 0 or cluster_id.isdigit():
                                    if args.zero_based_clust_id:
                                        int_cluster_id = int(cluster_id)
                                    else:
                                        int_cluster_id = int(cluster_id)-1 ## convert to 0-based
                                    if int_cluster_id < 0:
                                        raise ValueError(f"Cluster ID must be >= {0 if args.zero_based_clust_id else 1} in existing cluster file. Found {cluster_id} in line: {line}")
                                    wf.write(f"{sample_id}\t{cell_id}\t{int_cluster_id}\n")
                                    wf_sample.write(f"{cell_id}\t{int_cluster_id}\n")
                                nlines += 1
            ## write per-sample metadata file

        ## spatial visualization of leiden clusters
        samp2xy = {}
        if args.list_xy is not None:
            with flexopen(args.list_xy, "rt") as rf:
                for line in rf:
                    toks = line.strip().split("\t")
                    if len(toks) != 2:
                        raise ValueError(f"Each line in --list-xy must have exactly 2 columns containing [SAMPLE_ID] [XY_FILE]")
                    sample_id = toks[0]
                    xy_file = toks[1]
                    if not os.path.exists(xy_file):
                        raise FileNotFoundError(f"File not found: {xy_file} (from --list-xy)")
                    samp2xy[sample_id] = xy_file
        # Boundary files (optional 3rd column = per-sample scale JSON for unit rescaling).
        # Parsed before the scatter loop so that centroids can be derived for samples that
        # have boundaries but no --list-xy entry (e.g. default Visium HD segmentation).
        samp2boundaries_scale = {}
        if args.list_boundaries is not None:
            with flexopen(args.list_boundaries, "rt") as rf:
                for line in rf:
                    toks = line.strip().split("\t")
                    if len(toks) not in (2, 3):
                        raise ValueError("Each line in --list-boundaries must have 2 or 3 columns: [SAMPLE_ID] [BOUNDARIES_FILE] [SCALE_JSON (optional)]")
                    if not os.path.exists(toks[1]):
                        raise FileNotFoundError(f"File not found: {toks[1]} (from --list-boundaries)")
                    samp2boundaries[toks[0]] = toks[1]
                    if len(toks) == 3 and toks[2]:
                        samp2boundaries_scale[toks[0]] = toks[2]

        def _boundary_units_per_um(sid):
            # units_per_um = coordinate units per micron = 1 / microns_per_pixel, so the
            # shared helper rescales polygon coordinates (pixels) into microns. No scale
            # JSON => assume coordinates are already in microns (units_per_um = 1).
            sj = samp2boundaries_scale.get(sid)
            if not sj:
                return 1.0
            with open(sj) as jf:
                mpp = json.load(jf).get(args.boundaries_units_key)
            if not mpp:
                raise ValueError(f"'{args.boundaries_units_key}' missing or zero in scale JSON {sj} (from --list-boundaries)")
            return 1.0 / float(mpp)

        merge_cmd = ""
        for sample_id in in_samples:
            sample_lda_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}.lda"
            sample_leiden_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}.leiden"
            sample_sptsv_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}.sptsv"
            metaf = f"{sample_sptsv_prefix}.cell.metadata.tsv"
            if sample_id in samp2xy:
                xyf = samp2xy[sample_id]
                sample_sptsv_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}.sptsv"
                metaf = f"{sample_sptsv_prefix}.cell.xy.tsv"
                with flexopen(xyf, "rt") as rf, flexopen(metaf, "wt") as wf_sample:
                    delim = None
                    header = None
                    nlines = 0
                    for line in rf:
                        if delim is None:
                            if line.find("\t") != -1:
                                delim = "\t"
                            elif line.find(",") != -1:
                                delim = ","
                            elif line.find(" ") != -1:
                                delim = " "
                            else:
                                raise ValueError(f"Cannot determine delimiter in existing metadata file based on the first line {line}.")
                        toks = line.strip().split(delim)
                        if nlines == 0:
                            col2idx = {colname.replace('"', ''): idx for idx, colname in enumerate(toks)}
                            idx_cell_id = col2idx.get(args.xy_colname_cell_id, None)
                            idx_x = col2idx.get(args.xy_colname_x, None)
                            idx_y = col2idx.get(args.xy_colname_y, None)
                            if idx_cell_id is None or idx_x is None or idx_y is None:
                                raise ValueError(f"Column names {args.xy_colname_cell_id}, {args.xy_colname_x}, {args.xy_colname_y} not found in existing metadata file {metaf}.")
                            wf_sample.write("cell_id\tX\tY\n")
                        else:
                            cell_id = toks[idx_cell_id].replace('"', '')
                            x = toks[idx_x]
                            y = toks[idx_y]
                            wf_sample.write(f"{cell_id}\t{x}\t{y}\n")
                        nlines += 1
            elif sample_id in samp2boundaries and args.boundaries_format in CENTROID_SUPPORTED_FORMATS:
                # No pre-computed cell XY, but boundary polygons are available (e.g. the
                # default Visium HD segmentation, which ships cell polygons but no
                # centroids): derive per-cell centroids from the polygons so the
                # leiden-cluster scatter and cell-point PMTiles can still be produced.
                metaf = f"{sample_sptsv_prefix}.cell.xy.tsv"
                upp = _boundary_units_per_um(sample_id)
                derived_ids = []
                with flexopen(metaf, "wt") as wf_sample:
                    wf_sample.write("cell_id\tX\tY\n")
                    for cid, cx, cy in iter_geojson_cell_centroids(
                            samp2boundaries[sample_id], upp,
                            args.boundaries_cell_id_format, args.boundaries_cell_id_prop):
                        wf_sample.write(f"{cid}\t{cx}\t{cy}\n")
                        derived_ids.append(cid)
                # Sanity check (printed so it is visible in the run log): how many derived
                # centroid ids match the cell barcodes that drive clustering? Leiden ids
                # are a subset of these, so a low/zero match ratio means the cell_id
                # conventions disagree and the cell-point layer will be (near) empty --
                # verify --boundaries-cell-id-format / --boundaries-cell-id-prop.
                msg = (f"[boundaries->centroids] sample {sample_id}: derived "
                       f"{len(derived_ids)} centroids (units_per_um={upp:g})")
                if sample_id in samp2mex:
                    with flexopen(samp2mex[sample_id][0], "rt") as bf:
                        barcodes = {ln.split("\t")[0].strip().strip('"') for ln in bf if ln.strip()}
                    matched = len(set(derived_ids) & barcodes)
                    pct = (100.0 * matched / len(barcodes)) if barcodes else 0.0
                    msg += f"; matched {matched}/{len(barcodes)} MEX barcodes ({pct:.1f}%)"
                    if barcodes and matched == 0:
                        msg += "  <-- WARNING: ZERO matches; cell-point layer will be empty"
                print(msg, file=sys.stderr, flush=True)
            elif sample_id in samp2mex:
                # MEX-based clustering carries no cell coordinates (mex2sptsv writes no
                # per-cell metadata), so a MEX sample without an xy file or boundaries has
                # nothing to place spatially; skip its per-cell leiden-cluster scatter
                # rather than failing on a missing metadata file. A transcript/boundary-
                # based sample (not in samp2mex) still has pixel2sptsv metadata, drawn below.
                continue
            xy_samples.add(sample_id)   # a per-cell scatter (cell.xy) is produced below
            draw_manifold_rscript=f"{repo_dir}/cartloader/r/draw_manifold_clust.r"
            cmd = f"{args.R} '{draw_manifold_rscript}' --tsv-manifold '{metaf}' --tsv-clust '{sample_leiden_prefix}.tsv.gz' --tsv-colname-x X --tsv-colname-y Y --out '{sample_leiden_prefix}.xy.png' --out-tsv '{sample_leiden_prefix}.xy.tsv.gz' --tsv-colname-clust topK{sample_drop_flag(sample_id)}"
            cmds.append(cmd)
            merge_cmd += f"[ -f '{sample_leiden_prefix}.xy.done' ] && "
            cmds.append(f"[ -f '{sample_leiden_prefix}.xy.tsv.gz' ] && [ -f '{sample_leiden_prefix}.xy.png' ] && touch '{sample_leiden_prefix}.xy.done'" )
        merge_cmd += f"[ -f '{leiden_prefix}.tsv.gz' ] && touch '{leiden_prefix}.done'"
        cmds.append(merge_cmd)
        leiden_deps = [f"{lda_prefix}.done"]
        if args.drop_unclustered_cells:
            # The cluster files are this analysis's input data, so every step built on the
            # clusters (all of them depend on this target) follows a change to them.
            leiden_deps += [args.list_cluster] + [samp2clust[s] for s in in_samples]
        mm.add_target(f"{leiden_prefix}.done", leiden_deps, cmds)
    if args.tsne:
        ## generate TSNE manifolds
        lda_prefix = os.path.join(args.out_dir, args.out_prefix) + ".lda"
        leiden_prefix = os.path.join(args.out_dir, args.out_prefix) + ".leiden"
        tsne_prefix = os.path.join(args.out_dir, args.out_prefix) 
        cmds = cmd_separator([], f"Generating TSNE manifolds...")
        cmds.append(f"touch {tsne_prefix}.tsne.begin")
        cmd = f"cartloader lda_tsne --offset-data 4 --tsv '{lda_prefix}.results.tsv' --out '{tsne_prefix}.tsne.tsv.gz' --key-ids sample_id cell_id"
        cmds.append(cmd)

        draw_manifold_rscript=f"{repo_dir}/cartloader/r/draw_manifold_clust.r"
        cmd = f"{args.R} '{draw_manifold_rscript}' --tsv-manifold '{tsne_prefix}.tsne.tsv.gz' --tsv-clust '{leiden_prefix}.tsv.gz' --tsv-colname-x TSNE1 --tsv-colname-y TSNE2 --out '{tsne_prefix}.tsne.png' --tsv-colname-ids sample_id cell_id --out-tsv '{tsne_prefix}.tsne.leiden.tsv.gz' --tsv-colname-clust topK"
        cmds.append(cmd)
        cmds.append(f"[ -f '{tsne_prefix}.tsne.leiden.tsv.gz' ] && [ -f '{tsne_prefix}.tsne.png' ] && touch '{tsne_prefix}.tsne.multi.done'" )
        mm.add_target(f"{tsne_prefix}.tsne.multi.done", [f"{lda_prefix}.done", f"{leiden_prefix}.done"], cmds)

        deps = [f"{tsne_prefix}.tsne.multi.done"]
        for sample_id in in_samples:
            cmds = cmd_separator([], f"Generating TSNE manifolds for sample {sample_id}...")
            sample_lda_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}.lda"
            sample_leiden_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}.leiden"
            sample_tsne_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}"
            if n_samples == 1: ## if sample size is 1, do not rerun TSNE
                cmd = f"{args.gzip} -cd {tsne_prefix}.tsne.tsv.gz | cut -f 2- | {args.gzip} -c > '{sample_tsne_prefix}.tsne.tsv.gz'"
            else:
                cmd = f"cartloader lda_tsne --offset-data 3 --tsv '{sample_lda_prefix}.results.tsv' --out '{sample_tsne_prefix}.tsne.tsv.gz'"
            cmds.append(cmd)

            draw_manifold_rscript=f"{repo_dir}/cartloader/r/draw_manifold_clust.r"
            cmd = f"{args.R} '{draw_manifold_rscript}' --tsv-manifold '{sample_tsne_prefix}.tsne.tsv.gz' --tsv-clust '{sample_leiden_prefix}.tsv.gz' --tsv-colname-x TSNE1 --tsv-colname-y TSNE2 --out '{sample_tsne_prefix}.tsne.png' --out-tsv '{sample_tsne_prefix}.tsne.leiden.tsv.gz' --tsv-colname-clust topK"
            cmds.append(cmd)
            cmds.append(f"[ -f '{sample_tsne_prefix}.tsne.leiden.tsv.gz' ] && [ -f '{sample_tsne_prefix}.tsne.png' ] && touch '{sample_tsne_prefix}.tsne.done'" )
            mm.add_target(f"{sample_tsne_prefix}.tsne.done", [f"{sample_lda_prefix}.done", f"{leiden_prefix}.done", f"{tsne_prefix}.tsne.multi.done"], cmds)
            deps.append(f"{sample_tsne_prefix}.tsne.done")
        ## final target 
        cmds = cmd_separator([], f"Finalizing TSNE manifolds for all samples...")
        cmds.append(f"touch {tsne_prefix}.tsne.done")
        mm.add_target(f"{tsne_prefix}.tsne.done", deps, cmds);

    if args.umap:
        scheck_app(args.R)
        lda_prefix = os.path.join(args.out_dir, args.out_prefix) + ".lda"
        leiden_prefix = os.path.join(args.out_dir, args.out_prefix) + ".leiden"
        umap_prefix = os.path.join(args.out_dir, args.out_prefix) 
        cmds = cmd_separator([], f"Generating UMAP manifolds...")
        cmds.append(f"touch {umap_prefix}.umap.begin")
        create_umap_rscript=f"{repo_dir}/cartloader/r/create_umap.r"
        draw_manifold_rscript=f"{repo_dir}/cartloader/r/draw_manifold_clust.r"
        def umap_out(prefix):
            # the draw_manifold_clust.r figure argument; without it only --out-tsv is written
            return "" if args.skip_umap_png else f" --out '{prefix}.umap.png'"
        def umap_done_cmd(prefix, flag):
            checks = [f"[ -f '{prefix}.umap.leiden.tsv.gz' ]"] + ([] if args.skip_umap_png else [f"[ -f '{prefix}.umap.png' ]"])
            return " && ".join(checks + [f"touch '{flag}'"])
        def cmds_supplied_umap(clust_tsv, out_prefix, sample_id=None):
            # A supplied embedding is joined to the clusters directly into the final
            # <prefix>.umap.leiden.tsv.gz (cells with a cluster only), so the R script is
            # left with drawing the PNG from that one table.
            joined = f"{out_prefix}.umap.leiden.tsv.gz"
            return ([
                f"{args.python} -c \"from cartloader.utils.ficture2_helper import join_umap_clusters; "
                f"join_umap_clusters('{args.umap_tsv}', '{clust_tsv}', '{joined}', {sample_id!r})\"",
                f"{args.R} '{draw_manifold_rscript}' --tsv-manifold '{joined}' --tsv-clust '{joined}' --tsv-colname-x UMAP1 --tsv-colname-y UMAP2 --out '{out_prefix}.umap.png' --tsv-colname-clust topK",
            ])[:1 if args.skip_umap_png else None]
        if args.umap_tsv is not None:
            cmds.extend(cmds_supplied_umap(f"{leiden_prefix}.tsv.gz", umap_prefix))
            umap_multi_deps = [f"{leiden_prefix}.done", args.umap_tsv]
        else:
            cmd = f"{args.R} '{create_umap_rscript}' --input '{lda_prefix}.results.tsv' --out-prefix '{umap_prefix}' --tsv-colname-meta random_key sample_id cell_id --threads {args.threads}"
            cmds.append(cmd)

            ## draw UMAP manifolds
            cmd = f"{args.R} '{draw_manifold_rscript}' --tsv-manifold '{umap_prefix}.umap.tsv.gz' --tsv-clust '{leiden_prefix}.tsv.gz' --tsv-colname-x UMAP1 --tsv-colname-y UMAP2{umap_out(umap_prefix)} --out-tsv '{umap_prefix}.umap.leiden.tsv.gz' --tsv-colname-ids sample_id cell_id --tsv-colname-clust topK{drop_flag}"
            cmds.append(cmd)
            umap_multi_deps = [f"{lda_prefix}.done", f"{leiden_prefix}.done"]
        cmds.append(umap_done_cmd(umap_prefix, f"{umap_prefix}.umap.multi.done"))
        mm.add_target(f"{umap_prefix}.umap.multi.done", umap_multi_deps, cmds)

        deps = [f"{umap_prefix}.umap.multi.done"]
        for sample_id in in_samples:
            cmds = cmd_separator([], f"Generating UMAP manifolds for sample {sample_id}...")
            sample_lda_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}.lda"
            sample_leiden_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}.leiden"
            sample_umap_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}"
            if args.umap_tsv is not None and sample_id in no_umap_samples:
                # the supplied embedding has no clustered cell of this sample: no UMAP for it
                continue
            if args.umap_tsv is not None:
                cmds.extend(cmds_supplied_umap(f"{sample_leiden_prefix}.tsv.gz", sample_umap_prefix, sample_id))
                sample_umap_deps = [f"{leiden_prefix}.done", f"{umap_prefix}.umap.multi.done", args.umap_tsv]
            else:
                if n_samples == 1: ## if sample size is 1, do not rerun TSNE
                    cmd = f"{args.gzip} -cd {umap_prefix}.umap.tsv.gz | cut -f 1,3- | {args.gzip} -c > '{sample_umap_prefix}.umap.tsv.gz'"
                else:
                    cmd = f"{args.R} '{create_umap_rscript}' --input '{sample_lda_prefix}.results.tsv' --out-prefix '{sample_umap_prefix}' --tsv-colname-meta random_key cell_id --threads {args.threads}"
                cmds.append(cmd)

                draw_manifold_rscript=f"{repo_dir}/cartloader/r/draw_manifold_clust.r"
                cmd = f"{args.R} '{draw_manifold_rscript}' --tsv-manifold '{sample_umap_prefix}.umap.tsv.gz' --tsv-clust '{sample_leiden_prefix}.tsv.gz' --tsv-colname-x UMAP1 --tsv-colname-y UMAP2{umap_out(sample_umap_prefix)} --out-tsv '{sample_umap_prefix}.umap.leiden.tsv.gz' --tsv-colname-clust topK{sample_drop_flag(sample_id)}"
                cmds.append(cmd)
                sample_umap_deps = [f"{sample_lda_prefix}.done", f"{leiden_prefix}.done", f"{umap_prefix}.umap.multi.done"]
            cmds.append(umap_done_cmd(sample_umap_prefix, f"{sample_umap_prefix}.umap.done"))
            mm.add_target(f"{sample_umap_prefix}.umap.done", sample_umap_deps, cmds)
            deps.append(f"{sample_umap_prefix}.umap.done")
        ## final target
        cmds = cmd_separator([], f"Finalizing UMAP manifolds for all samples...")
        cmds.append(f"touch {umap_prefix}.umap.done")
        mm.add_target(f"{umap_prefix}.umap.done", deps, cmds);

    if args.pseudobulk:
        sptsv_prefix = os.path.join(args.out_dir, args.out_prefix) + ".sptsv"
        leiden_prefix = os.path.join(args.out_dir, args.out_prefix) + ".leiden"
        pseudobulk_prefix = os.path.join(args.out_dir, args.out_prefix) + ".leiden.pseudobulk"

        cmds = cmd_separator([], f"Generating pseudobulk matrix...")
        cmds.append(f"touch {pseudobulk_prefix}.begin")
        cmd = f"{args.spatula} sptsv2model --min-count {args.min_ct_per_feature_cell_sample} --tsv '{sptsv_prefix}.randomized.tsv' --clust '{leiden_prefix}.tsv.gz' --features '{sptsv_prefix}.feature.counts.tsv' --json '{sptsv_prefix}.json' --out '{pseudobulk_prefix}.tsv'"
        cmds.append(cmd)

        cmd = f"head -n $(head -1 '{pseudobulk_prefix}.tsv' | wc -w) '{args.cmap_file}' > '{pseudobulk_prefix}.cmap.tsv'"
        cmds.append(cmd)

        cmds.append(f"[ -f '{pseudobulk_prefix}.tsv' ] && touch '{pseudobulk_prefix}.multi.done'" )
        mm.add_target(f"{pseudobulk_prefix}.multi.done", [f"{sptsv_prefix}.done", f"{leiden_prefix}.done"], cmds)

        deps = [f"{pseudobulk_prefix}.multi.done"]
        for sample_id in in_samples:
            cmds = cmd_separator([], f"Generating pseudobulk matrix for sample {sample_id}...")
            sample_sptsv_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}.sptsv"
            sample_leiden_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}.leiden"
            sample_pseudobulk_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}.leiden.pseudobulk"
            if sample_id in unlabelled_samples:
                # no cluster to sum this sample's cells by: its pseudobulk is the shared one
                cmd = f"cp '{pseudobulk_prefix}.tsv' '{sample_pseudobulk_prefix}.tsv'"
            else:
                cmd = f"{args.spatula} sptsv2model --min-count {args.min_ct_per_feature_cell_sample} --tsv '{sample_sptsv_prefix}.tsv' --clust '{sample_leiden_prefix}.tsv.gz' --features '{sample_sptsv_prefix}.feature.counts.tsv' --json '{sample_sptsv_prefix}.json' --out '{sample_pseudobulk_prefix}.tsv'"
            cmds.append(cmd)

            sample_pseudobulk_deps = [f"{sptsv_prefix}.done", f"{leiden_prefix}.done"]
            if args.drop_unclustered_cells:
                # Supplied cluster ids are numbered over all samples, and a sample need not
                # contain every cluster; its own pseudobulk header then has fewer columns
                # than its highest cluster id, so the colours are counted on the shared one.
                cmd = f"head -n $(head -1 '{pseudobulk_prefix}.tsv' | wc -w) '{args.cmap_file}' > '{sample_pseudobulk_prefix}.cmap.tsv'"
                sample_pseudobulk_deps.append(f"{pseudobulk_prefix}.multi.done")
            else:
                cmd = f"head -n $(head -1 '{sample_pseudobulk_prefix}.tsv' | wc -w) '{args.cmap_file}' > '{sample_pseudobulk_prefix}.cmap.tsv'"
            cmds.append(cmd)

            cmds.append(f"[ -f '{sample_pseudobulk_prefix}.tsv' ] && touch '{sample_pseudobulk_prefix}.done'" )
            mm.add_target(f"{sample_pseudobulk_prefix}.done", sample_pseudobulk_deps, cmds)
            deps.append(f"{sample_pseudobulk_prefix}.done")
        ## final target
        cmds = cmd_separator([], f"Finalizing pseudobulk matrix for all samples...")
        cmds.append(f"touch {pseudobulk_prefix}.done")
        mm.add_target(f"{pseudobulk_prefix}.done", deps, cmds);

    if args.heatmap:
        lda_prefix = os.path.join(args.out_dir, args.out_prefix) + ".lda"
        leiden_prefix = os.path.join(args.out_dir, args.out_prefix) + ".leiden"
        pseudobulk_prefix = os.path.join(args.out_dir, args.out_prefix) + ".leiden.pseudobulk"
        heatmap_prefix = os.path.join(args.out_dir, args.out_prefix) + ".heatmap"

        cmds = cmd_separator([], f"Generating heatmap between LDA factors and Leiden clusters...")
        cmds.append(f"touch {heatmap_prefix}.begin")
        #model_tsv = args.pretrained_model if args.pretrained_model is not None else f"{lda_prefix}.model.tsv"
        model_tsv = f"{lda_prefix}.model.tsv"
        cmd = f"{args.spatula} diffexp-model-matrix --tsv1 '{model_tsv}' --out '{lda_prefix}.model' --min-count {args.de_min_ct_per_feature} --max-pval {args.de_max_pval} --min-fc {args.de_min_fold}"
        cmds.append(cmd)
        cmds.append(f"({args.gzip} -cd {lda_prefix}.model.de.marginal.tsv.gz | head -1 | sed 's/^Feature/gene/'; {args.gzip} -cd {lda_prefix}.model.de.marginal.tsv.gz | tail -n +2 | {sort_cmd(args.sort, args.tmp_dir)} -k 2,2n -k 3,3gr;) > {lda_prefix}.model.de.tsv")
        cmds.append(f"rm -f '{lda_prefix}.model.de.marginal.tsv.gz'")

        ## perform DE test on the cell pseudobulk matrix
        cmd = f"{args.spatula} diffexp-model-matrix --tsv1 '{pseudobulk_prefix}.tsv' --out '{pseudobulk_prefix}' --min-count {args.de_min_ct_per_feature} --max-pval {args.de_max_pval} --min-fc {args.de_min_fold}"
        cmds.append(cmd)
        cmds.append(f"({args.gzip} -cd {pseudobulk_prefix}.de.marginal.tsv.gz | head -1 | sed 's/^Feature/gene/'; {args.gzip} -cd {pseudobulk_prefix}.de.marginal.tsv.gz | tail -n +2 | {sort_cmd(args.sort, args.tmp_dir)} -k 2,2n -k 3,3gr;) > {pseudobulk_prefix}.de.tsv")
        cmds.append(f"rm -f '{pseudobulk_prefix}.de.marginal.tsv.gz'")

        ## create factor report for cluster annotation
        cmd = " ".join([
            ficture2report,
            f"--factor_label factor",
            f"--de '{pseudobulk_prefix}.de.tsv'",
            f"--pseudobulk '{pseudobulk_prefix}.tsv'",
            f"--feature_label Feature",
            f"--color_table '{pseudobulk_prefix}.cmap.tsv'",
            f"--output_pref '{pseudobulk_prefix}.factor'",
            ])
        cmds.append(cmd)

        ## create heatmap
        heatmap_rscript=f"{repo_dir}/cartloader/r/create_heatmap.r"
        cmd = f"{args.R} '{heatmap_rscript}' --results '{lda_prefix}.results.tsv' --clust '{leiden_prefix}.tsv.gz' --de-results '{lda_prefix}.model.de.tsv' --de-clust '{pseudobulk_prefix}.de.tsv' --offset-data 3 --out '{heatmap_prefix}' --colname-clust topK --cell-clust sample_id cell_id --draw"
        cmds.append(cmd)
        cmds.append(f"[ -f '{heatmap_prefix}.pdf' ] && touch '{heatmap_prefix}.multi.done'" )
        mm.add_target(f"{heatmap_prefix}.multi.done", [f"{lda_prefix}.done", f"{leiden_prefix}.done", f"{pseudobulk_prefix}.done"], cmds)
        deps = [f"{heatmap_prefix}.multi.done"]
        for sample_id in in_samples:
            cmds = cmd_separator([], f"Generating heatmap between LDA factors and Leiden clusters for sample {sample_id}...")
            sample_lda_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}.lda"
            sample_leiden_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}.leiden"
            sample_pseudobulk_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}.leiden.pseudobulk"
            sample_heatmap_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}.heatmap"
            if sample_id in unlabelled_samples:
                # No cluster of its own: the DE table, the cluster report and the heatmap
                # of this sample are the shared ones (its pseudobulk already is).
                for ext in (".de.tsv", ".factor.info.tsv"):
                    cmds.append(f"cp '{pseudobulk_prefix}{ext}' '{sample_pseudobulk_prefix}{ext}'")
                for ext in (".pdf", ".normfrac.tsv", ".counts.tsv"):
                    cmds.append(f"cp '{heatmap_prefix}{ext}' '{sample_heatmap_prefix}{ext}'")
                cmds.append(f"[ -f '{sample_heatmap_prefix}.pdf' ] && touch '{sample_heatmap_prefix}.done'" )
                mm.add_target(f"{sample_heatmap_prefix}.done", [f"{sample_lda_prefix}.done", f"{leiden_prefix}.done", f"{sample_pseudobulk_prefix}.done", f"{heatmap_prefix}.multi.done"], cmds)
                deps.append(f"{sample_heatmap_prefix}.done")
                continue

            ## perform DE test on the cell pseudobulk matrix
            cmd = f"{args.spatula} diffexp-model-matrix --tsv1 '{sample_pseudobulk_prefix}.tsv' --out '{sample_pseudobulk_prefix}' --min-count {args.de_min_ct_per_feature} --max-pval {args.de_max_pval} --min-fc {args.de_min_fold}"
            cmds.append(cmd)

            cmds.append(f"({args.gzip} -cd {sample_pseudobulk_prefix}.de.marginal.tsv.gz | head -1 | sed 's/^Feature/gene/'; {args.gzip} -cd {sample_pseudobulk_prefix}.de.marginal.tsv.gz | tail -n +2 | {sort_cmd(args.sort, args.tmp_dir)} -k 2,2n -k 3,3gr;) > {sample_pseudobulk_prefix}.de.tsv")
            cmds.append(f"rm -f '{sample_pseudobulk_prefix}.de.marginal.tsv.gz'")

            sample_color_table = f"{sample_pseudobulk_prefix}.cmap.tsv"
            if args.drop_unclustered_cells:
                # The factor report pairs colours with pseudobulk columns by position, and
                # a sample that lacks one of the shared clusters has no column for it:
                # give the report the colours of this sample's own columns, in their order.
                sample_color_table = f"{sample_pseudobulk_prefix}.factor.cmap.tsv"
                cmds.append("awk -F'\\t' 'NR==FNR { if (FNR==1) hdr=$0; else row[$NF]=$0; next } "
                            "{ print hdr; for (i=2; i<=NF; i++) if ($i in row) print row[$i]; exit }' "
                            f"'{sample_pseudobulk_prefix}.cmap.tsv' '{sample_pseudobulk_prefix}.tsv' > '{sample_color_table}'")
            cmd = " ".join([
                ficture2report,
                f"--factor_label factor",
                f"--de '{sample_pseudobulk_prefix}.de.tsv'",
                f"--pseudobulk '{sample_pseudobulk_prefix}.tsv'",
                f"--feature_label Feature",
                f"--color_table '{sample_color_table}'",
                f"--output_pref '{sample_pseudobulk_prefix}.factor'",
                ])
            cmds.append(cmd)

            ## create heatmap
            heatmap_rscript=f"{repo_dir}/cartloader/r/create_heatmap.r"
            cmd = f"{args.R} '{heatmap_rscript}' --results '{sample_lda_prefix}.results.tsv' --clust '{sample_leiden_prefix}.tsv.gz' --de-results '{lda_prefix}.model.de.tsv' --de-clust '{sample_pseudobulk_prefix}.de.tsv' --offset-data 2 --out '{sample_heatmap_prefix}' --colname-clust topK --cell-clust cell_id --draw"
            cmds.append(cmd)
            cmds.append(f"[ -f '{sample_heatmap_prefix}.pdf' ] && touch '{sample_heatmap_prefix}.done'" )
            mm.add_target(f"{sample_heatmap_prefix}.done", [f"{sample_lda_prefix}.done", f"{leiden_prefix}.done", f"{sample_pseudobulk_prefix}.done", f"{heatmap_prefix}.multi.done"], cmds)
            deps.append(f"{sample_heatmap_prefix}.done")
        ## final target
        cmds = cmd_separator([], f"Finalizing heatmap for all samples...")
        cmds.append(f"touch {heatmap_prefix}.done")
        mm.add_target(f"{heatmap_prefix}.done", deps, cmds);

    if args.decode:
        pseudobulk_prefix = os.path.join(args.out_dir, args.out_prefix) + ".leiden.pseudobulk"
        decode_all_prefix = os.path.join(args.out_dir, args.out_prefix) + ".decode"
        modelf = f"{pseudobulk_prefix}.tsv"
        modelf_done = f"{pseudobulk_prefix}.done"
        sample_decode_done_files = []
        for sample_id in in_samples:
            cmds = cmd_separator([], f"Performing pixel-level decoding for sample {sample_id}...")
            sample_prefix = f"{args.in_dir}/samples/{sample_id}/{sample_id}.tiled"
            decode_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}.pixel"
            cmds.append(f"touch '{decode_prefix}.begin'")
            fit_width = args.decode_fit_width  ## e.g., 18um
            fit_n_move = int(fit_width / args.anchor_resolution)  ## as in run_ficture2_multi's pixel decode
            decode_id = f"p{fit_width}_a{args.anchor_resolution}"
            model_path= modelf
            decode_temp_dir = os.path.join(args.tmp_dir, f"{sample_id}.{args.out_prefix}.pixel")
            cmd = " ".join([
                ficture2bin, "pixel-decode",
                f"--model '{model_path}'",
                f"--in-tsv '{sample_prefix}.tsv'",
                f"--in-index '{sample_prefix}.index'",
                f"--temp-dir '{decode_temp_dir}'",
                f"--out '{decode_prefix}.tsv'",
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
            cmd = f"'{ficture2bin}' draw-pixel-factors --in '{decode_prefix}' --binary --in-color '{args.cmap_file}' --out '{decode_prefix}.png' --scale {args.decode_scale} --range '{sample_prefix}.coord_range.tsv'"
            # cmd = " ".join([
            #     ficture2bin, "draw-pixel-factors",
            #     f"--in-tsv '{decode_prefix}.tsv'",
            #     f"--header-json '{decode_prefix}.json'",
            #     f"--in-color '{args.cmap_file}'",
            #     f"--out '{decode_prefix}.png'",
            #     f"--scale {args.decode_scale}",
            #     f"--range '{sample_prefix}.coord_range.tsv'"
            #     ])
            cmds.append(cmd)
            # cmd = f"{args.gzip} -f '{decode_prefix}.tsv'"
            # cmds.append(cmd)
            #cmd = f"[ -f '{decode_prefix}.tsv.gz' ] && touch '{decode_prefix}.done'"
            cmd = f"[ -f '{decode_prefix}.bin' ] && touch '{decode_prefix}.done'"
            cmds.append(cmd)
            mm.add_target(f"{decode_prefix}.done", [modelf_done], cmds)
            sample_decode_done_files.append(f"{decode_prefix}.done")
        cmds = cmd_separator([], f"Finishing pixel-level decoding for all samples...")
        cmd = ""
        for sample_donef in sample_decode_done_files:
            cmd += f"[ -f '{sample_donef}' ] && "
        cmd += f"touch {decode_all_prefix}.done"
        cmds.append(cmd)
        mm.add_target(f"{decode_all_prefix}.done", sample_decode_done_files, cmds)

    cellfit_xy_samples = []   # sample ids that get a cell-point table with the fit attached
    if args.cell_fit:
        ## Fit each cell against the cluster pseudobulk. The LDA above places the cells on
        ## the LDA factors, and the clusters are assigned (Leiden or --list-cluster); this
        ## step asks which cluster's expression profile each cell's own counts fit best, so
        ## that assigned and fitted labels can be compared cell by cell. It reads the cell
        ## matrix, hence covers the cells without a cluster too (which
        ## --drop-unclustered-cells leaves out of the cluster table). It is opt-in and no
        ## other step of this script depends on it; its targets come last, so in a serial
        ## run a failure here cannot keep another step from being built. Packaging
        ## (run_cartload2) reads its per-sample tables, so the fit has to be built first.
        if args.sptsv_prefix is not None:
            sptsv_prefix = args.sptsv_prefix
        else:
            sptsv_prefix = os.path.join(args.out_dir, args.out_prefix) + ".sptsv"
        leiden_prefix = os.path.join(args.out_dir, args.out_prefix) + ".leiden"
        pseudobulk_prefix = os.path.join(args.out_dir, args.out_prefix) + ".leiden.pseudobulk"
        cellfit_prefix = os.path.join(args.out_dir, args.out_prefix) + ".cellfit"
        helper = f"{args.python} -c \"from cartloader.utils.ficture2_helper import "

        # A fit made before the per-cluster weights were kept (lda4hex --topk-only) holds
        # the two best clusters only: fit again.
        if os.path.exists(f"{cellfit_prefix}.multi.done") and os.path.exists(f"{cellfit_prefix}.results.tsv"):
            with flexopen(f"{cellfit_prefix}.results.tsv", "rt") as rf:
                old_fit = "K1" in rf.readline().rstrip("\r\n").split("\t")
            if old_fit:
                logger.warning(f"{cellfit_prefix}.results.tsv holds the best clusters only (an earlier --cell-fit); the cells are fitted again to keep the weight of every cluster")
                if not args.dry_run:
                    os.remove(f"{cellfit_prefix}.multi.done")

        cmds = cmd_separator([], f"Fitting cells against the cluster pseudobulk...")
        cmds.append(f"touch '{cellfit_prefix}.begin'")
        # The model of the fit is the pseudobulk without a column named NA (the
        # placeholder cluster of a sample that --list-cluster does not cover): NA must
        # keep meaning "no cluster" in the tables below.
        cmds.append(f"{helper}write_cell_fit_model; "
                    f"write_cell_fit_model('{pseudobulk_prefix}.tsv', '{cellfit_prefix}.model.tsv')\"")
        # The result has one weight column per model column, named by its 0-based
        # position; join_cell_fit and join_cell_fit_xy translate the positions through
        # the model header and take the best clusters from the row.
        cmd = f"{ficture2bin} lda4hex --model-prior '{cellfit_prefix}.model.tsv' --projection-only --in-data '{sptsv_prefix}.randomized.tsv' --in-meta '{sptsv_prefix}.json' --out-prefix '{cellfit_prefix}' --transform --residuals --temp-dir '{cellfit_prefix}_lda4hex' --seed {args.seed} --threads {args.threads}"
        cmds.append(cmd)
        cmds.append(f"rm -rf '{cellfit_prefix}_lda4hex'")
        cmds.append(f"{helper}join_cell_fit; "
                    f"join_cell_fit('{cellfit_prefix}.results.tsv', '{cellfit_prefix}.unit_stats.tsv', '{leiden_prefix}.tsv.gz', "
                    f"'{cellfit_prefix}.model.tsv', '{cellfit_prefix}.tsv.gz', '{cellfit_prefix}.agreement.tsv', '{cellfit_prefix}.confusion.tsv', "
                    f"data_tsv='{sptsv_prefix}.randomized.tsv')\"")
        cmds.append(f"[ -f '{cellfit_prefix}.tsv.gz' ] && [ -f '{cellfit_prefix}.agreement.tsv' ] && [ -f '{cellfit_prefix}.confusion.tsv' ] && touch '{cellfit_prefix}.multi.done'" )
        mm.add_target(f"{cellfit_prefix}.multi.done", [f"{sptsv_prefix}.done", f"{pseudobulk_prefix}.multi.done"], cmds)

        deps = [f"{cellfit_prefix}.multi.done"]
        for sample_id in in_samples:
            ## the sample's rows of the joint table (the fit is always against the joint pseudobulk)
            cmds = cmd_separator([], f"Extracting the cell fit of sample {sample_id}...")
            sample_cellfit_prefix = f"{args.out_dir}/samples/{sample_id}/{sample_id}.{args.out_prefix}.cellfit"
            cmd = f"{args.gzip} -cd '{cellfit_prefix}.tsv.gz' | awk -F'\\t' 'NR==1 || $1==\"{sample_id}\"' | cut -f 2- | {args.gzip} -c > '{sample_cellfit_prefix}.tsv.gz'"
            cmds.append(cmd)
            cmds.append(f"[ -f '{sample_cellfit_prefix}.tsv.gz' ] && touch '{sample_cellfit_prefix}.done'" )
            mm.add_target(f"{sample_cellfit_prefix}.done", [f"{cellfit_prefix}.multi.done"], cmds)
            deps.append(f"{sample_cellfit_prefix}.done")

        ## The cell-point table of each sample with the fit attached: the table behind the
        ## cell-point PMTiles (<sample>.<id>.leiden.xy.tsv.gz: its cells, its columns, topK
        ## the assigned cluster) plus the fitted cluster and weight (maxK, maxP) and the
        ## weight of every cluster. All samples are written in one pass over the fit.
        ## A sample has that table when its per-cell scatter was drawn (see --leiden);
        ## without --leiden in this invocation, when the file is there.
        xy_fmt = f"{args.out_dir}/samples/{{sample}}/{{sample}}.{args.out_prefix}.leiden.xy.tsv.gz"
        cellfit_xy_fmt = f"{args.out_dir}/samples/{{sample}}/{{sample}}.{args.out_prefix}.cellfit.xy.tsv.gz"
        cellfit_xy_samples = [s for s in in_samples
                              if (s in xy_samples if args.leiden else os.path.exists(xy_fmt.replace("{sample}", s)))]
        if cellfit_xy_samples:
            cmds = cmd_separator([], f"Attaching the cell fit to the cell-point tables...")
            cmds.append(f"{helper}join_cell_fit_xy; "
                        f"join_cell_fit_xy('{cellfit_prefix}.results.tsv', '{cellfit_prefix}.model.tsv', {cellfit_xy_samples!r}, "
                        f"'{xy_fmt}', '{cellfit_xy_fmt}', gzip='{args.gzip}')\"")
            cellfit_xy_files = [cellfit_xy_fmt.replace("{sample}", s) for s in cellfit_xy_samples]
            cmds.append(" && ".join(f"[ -f '{f}' ]" for f in cellfit_xy_files) + f" && touch '{cellfit_prefix}.xy.done'")
            mm.add_target(f"{cellfit_prefix}.xy.done", [f"{cellfit_prefix}.multi.done"] + ([f"{leiden_prefix}.done"] if args.leiden else []), cmds)
            deps.append(f"{cellfit_prefix}.xy.done")
        ## final target
        cmds = cmd_separator([], f"Finalizing the cell fit for all samples...")
        cmds.append(f"touch '{cellfit_prefix}.done'")
        mm.add_target(f"{cellfit_prefix}.done", deps, cmds)

    ## step 4. write the output JSON file for each sample
    json_each_targets = []
    for i in range(len(in_samples)):
        sample = in_samples[i]
        #cmds = cmd_separator([], f"Writing output JSON file for sample {sample}...")
        sample_out_dir = os.path.join(args.out_dir, "samples", sample)
        sample_out_json = os.path.join(sample_out_dir, f"ficture.{args.out_prefix}.params.json")
        
        summary_aux_args = []
        prerequisities = [f"{args.out_dir}/multi.done"]

        shared_prefix = os.path.join(args.out_dir, args.out_prefix)
        lda_prefix = os.path.join(args.out_dir, args.out_prefix) + ".lda"
        sample_prefix = f"{sample_out_dir}/{sample}.{args.out_prefix}"

        out_manifolds = {
            "shared": {},
            "sample": {}
        }
        if args.tsne:
            out_manifolds["shared"]["tsne"] = {
                "tsv": f"{shared_prefix}.tsne.leiden.tsv.gz",
                "png": f"{shared_prefix}.tsne.png"
            }
            out_manifolds["sample"]["tsne"] = {
                "tsv": f"{sample_prefix}.tsne.leiden.tsv.gz",
                "png": f"{sample_prefix}.tsne.png"
            }
        
        if args.umap:
            out_manifolds["shared"]["umap"] = {"tsv": f"{shared_prefix}.umap.leiden.tsv.gz"}
            if not args.skip_umap_png:
                out_manifolds["shared"]["umap"]["png"] = f"{shared_prefix}.umap.png"
            if not (args.umap_tsv is not None and sample in no_umap_samples):
                out_manifolds["sample"]["umap"] = {"tsv": f"{sample_prefix}.umap.leiden.tsv.gz"}
                if not args.skip_umap_png:
                    out_manifolds["sample"]["umap"]["png"] = f"{sample_prefix}.umap.png"

        out_cell_params = { 
            "model_type": "lda",
            "model_id": args.out_prefix,
        }
        
        if args.pseudobulk:
            out_cell_params["cmap"] = f"{sample_prefix}.leiden.pseudobulk.cmap.tsv"
            out_cell_params["cluster_pseudobulk"] = f"{sample_prefix}.leiden.pseudobulk.tsv"
            out_cell_params["cluster_de"] = f"{sample_prefix}.leiden.pseudobulk.de.tsv"
            out_cell_params["cluster_info"] = f"{sample_prefix}.leiden.pseudobulk.factor.info.tsv"
            out_cell_params["shared_cluster_pseudobulk"] = f"{shared_prefix}.leiden.pseudobulk.tsv"
            out_cell_params["shared_cluster_de"] = f"{shared_prefix}.leiden.pseudobulk.de.tsv"
            out_cell_params["shared_cluster_info"] = f"{shared_prefix}.leiden.pseudobulk.factor.info.tsv"
            
        if args.lda:
            out_cell_params["model_path"] = f"{lda_prefix}.model.tsv"
            out_cell_params["fit_path"] = f"{sample_prefix}.lda.results.tsv"
            
        if args.sptsv:
            out_cell_params["sptsv_prefix"] = f"{sample_prefix}.sptsv"
            
        if args.leiden:
            # cell_xy_path is only produced when the per-cell scatter actually ran — i.e.
            # the sample had cell XY (--list-xy) or centroids derived from its boundary
            # polygons. Coordinate-less MEX clustering produces none, so run_cartload2
            # skips cell-point PMTiles instead of failing on a missing file.
            if sample in xy_samples:
                out_cell_params["cell_xy_path"] = f"{sample_prefix}.leiden.xy.tsv.gz"
            out_cell_params["cluster_path"] = f"{sample_prefix}.leiden.tsv.gz"
            if args.drop_unclustered_cells and sample not in unlabelled_samples:
                # read by run_cartload2 to leave clusterless cells out of the boundary layer
                out_cell_params["drop_unclustered_cells"] = True
            
        if args.heatmap:
            out_cell_params["cluster_model_heatmap_pdf"] = f"{sample_prefix}.heatmap.pdf"
            out_cell_params["cluster_model_heatmap_tsv"] = f"{sample_prefix}.heatmap.normfrac.tsv"
            out_cell_params["shared_cluster_model_heatmap_pdf"] = f"{shared_prefix}.heatmap.pdf"
            out_cell_params["shared_cluster_model_heatmap_tsv"] = f"{shared_prefix}.heatmap.normfrac.tsv"
            
        if args.decode:
            out_cell_params["pixel_png_path"] = f"{sample_prefix}.pixel.png"
            out_cell_params["pixel_bin_prefix"] = f"{sample_prefix}.pixel"
            out_cell_params["pixel_res"] = "0" if args.single_molecule else str(args.decode_pixel_res) ## use 0 to indicate single-molecule decoding
            out_cell_params["decode_scale"] = str(args.decode_scale)
            #out_cell_params["pixel_tsv_path"] = f"{sample_prefix}.pixel.tsv.gz"

        if args.cell_fit:
            out_cell_params["cell_fit_path"] = f"{sample_prefix}.cellfit.tsv.gz"
            if sample in cellfit_xy_samples:
                # read by run_cartload2 --cell-fit in place of cell_xy_path for the cell-point PMTiles
                out_cell_params["cell_fit_xy_path"] = f"{sample_prefix}.cellfit.xy.tsv.gz"
            out_cell_params["shared_cell_fit_path"] = f"{shared_prefix}.cellfit.tsv.gz"
            out_cell_params["cell_fit_agreement_path"] = f"{shared_prefix}.cellfit.agreement.tsv"

        if args.tsne or args.umap:
            out_cell_params["manifolds"] = out_manifolds
        if n_samples > 1:
            out_cell_params["analysis_type"] = "multi-sample"
        # Advertise the boundary path for the cell-boundaries PMTiles layer only for
        # formats run_cartload2 can tile (vertex CSV). A geojson consumed here is used
        # solely to derive centroids (its boundaries layer is produced separately, e.g.
        # by import_visiumhd_cell), so it must not be passed on as cell_boundaries_path.
        if sample in samp2boundaries and args.boundaries_format not in CENTROID_SUPPORTED_FORMATS:
            out_cell_params["cell_boundaries_path"] = samp2boundaries[sample]
        out_json = { "cell_params": out_cell_params }

        write_manifest(sample_out_json, out_json, "cell_params")

    ## write the shared multi-sample cell manifest (points to per-sample JSONs + shared cell components)
    sp = args.out_prefix   # paths relative to --out-dir
    shared = {"model_type": "lda", "model_id": args.out_prefix}
    if args.lda:
        shared["shared_model_path"] = f"{sp}.lda.model.tsv"
    if args.pseudobulk:
        shared["shared_cmap"] = f"{sp}.leiden.pseudobulk.cmap.tsv"
        shared["shared_cluster_pseudobulk"] = f"{sp}.leiden.pseudobulk.tsv"
        shared["shared_cluster_de"] = f"{sp}.leiden.pseudobulk.de.tsv"
        shared["shared_cluster_info"] = f"{sp}.leiden.pseudobulk.factor.info.tsv"
    if args.heatmap:
        shared["shared_cluster_model_heatmap_pdf"] = f"{sp}.heatmap.pdf"
        shared["shared_cluster_model_heatmap_tsv"] = f"{sp}.heatmap.normfrac.tsv"
    if args.cell_fit:
        shared["shared_cell_fit_path"] = f"{sp}.cellfit.tsv.gz"
        shared["cell_fit_agreement_path"] = f"{sp}.cellfit.agreement.tsv"
    shared_manifolds = {}
    if args.tsne:
        shared_manifolds["tsne"] = {"tsv": f"{sp}.tsne.leiden.tsv.gz", "png": f"{sp}.tsne.png"}
    if args.umap:
        shared_manifolds["umap"] = {"tsv": f"{sp}.umap.leiden.tsv.gz"}
        if not args.skip_umap_png:
            shared_manifolds["umap"]["png"] = f"{sp}.umap.png"
    if shared_manifolds:
        shared["manifolds"] = shared_manifolds

    multi_manifest = {
        "analysis_type": "multi-sample",
        "n_samples": n_samples,
        "out_prefix": args.out_prefix,
        "samples": {s: os.path.join("samples", s, f"ficture.{args.out_prefix}.params.json") for s in in_samples},
        "shared": shared,
    }
    multi_json_path = os.path.join(args.out_dir, f"ficture.multi.{args.out_prefix}.params.json")
    write_manifest(multi_json_path, multi_manifest, "shared")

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

import sys, os, argparse, logging, inspect, json, glob
import yaml

from cartloader.utils.minimake import minimake
from cartloader.utils.utils import cmd_separator, add_param_to_cmd, execute_makefile
from cartloader.utils.cartload_helper import render_umap_cmd, umap_tippecanoe_cmd

repo_dir = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


# run_cartload2 options forwarded to each per-sample invocation
aux_args = {
    "params": [
        "in_fic_params", "out_fic_assets", "out_catalog",
        "rename_x", "rename_y", "colname_feature", "colname_count",
        "out_molecules_id", "bin_count",
        "max_point_tile_bytes", "max_point_feature_counts", "point_max_zoom",
        "preserve_point_density_thres",
        "umap_colname_factor", "umap_colname_x", "umap_colname_y", "umap_min_zoom", "umap_max_zoom",
        "sge_scale", "pmtiles_pmpoint", "pmtiles_tippecanoe", "tile_format", "tile_format_pmpoint", "pmtiles_ficture2",
        "bin_pmtiles_from_joined",
        "skip_umap", "skip_umap_png", "skip_raster",
        "keep_intermediate_files",
        "cell_fit",
    ],
    "env": ["gzip", "pmtiles", "gdal_translate", "gdaladdo", "tippecanoe", "spatula", "pmpoint", "ficture2"],
    "run": ["restart", "threads", "max_ram_gb", "log", "log_suffix", "n_jobs"],
}


def parse_arguments(_args):
    parser = argparse.ArgumentParser(
        prog=f"cartloader {os.path.splitext(os.path.basename(__file__))[0]}",
        description="Package a multi-sample FICTURE run into per-sample PMTiles (one run_cartload2 per sample, "
                    "in parallel) plus a shared multi-catalog YAML.")

    run_params = parser.add_argument_group("Run Options")
    run_params.add_argument('--dry-run', action='store_true', default=False, help='Generate the Makefile but do not execute it')
    run_params.add_argument('--restart', action='store_true', default=False, help='Ignore existing outputs and re-run all steps')
    run_params.add_argument('--makefn', type=str, default="run_cartload2_multi.mk", help='Name of the generated Makefile')
    run_params.add_argument('-j', '--n-jobs', type=int, default=1, help='Parallel jobs, applied to both samples (outer) and each per-sample run_cartload2 (inner, e.g. parallel bins in run_tsv2pmtiles); lower it if this oversubscribes (default: 1)')
    run_params.add_argument('--threads', type=int, default=None, help='Threads per job (forwarded to run_cartload2)')
    run_params.add_argument('--max-ram-gb', type=float, default=None, help='Best-effort RAM target (decimal GB) for each punkst tile-op job and, with --pmtiles-ficture2, each point build-pyramid job (forwarded to run_cartload2). Not a hard limit; with -j N several jobs may run at once. Unset or 0 leaves them without a target')
    run_params.add_argument('--log', action='store_true', default=False, help='Write logs to a file under the output directory')
    run_params.add_argument('--log-suffix', type=str, default=None, help='Suffix for the log filename')

    inout_params = parser.add_argument_group("Input/Output Parameters")
    inout_params.add_argument('--out-dir', type=str, required=True, help='Output directory. Holds one self-contained sub-directory per sample plus the multi-catalog YAML')
    inout_params.add_argument('--fic-dir', type=str, required=True, help='Multi-sample FICTURE directory produced by run_ficture2_multi; must contain the multi manifest (see --in-multi-params)')
    inout_params.add_argument('--id', type=str, default=None, help='Identifier for the multi-sample run; per-sample directories are named <id>-<sample_id> (default: basename of --out-dir)')
    inout_params.add_argument('--in-multi-params', type=str, default="ficture.multi.params.json", help='File name of the shared multi manifest under --fic-dir (default: ficture.multi.params.json)')
    inout_params.add_argument('--multi-catalog', type=str, default="multi-catalog.yaml", help='File name of the output multi-sample catalog under --out-dir (default: multi-catalog.yaml)')

    aux_params = parser.add_argument_group("Auxiliary Parameters", "Forwarded to each per-sample run_cartload2; defaults work for most cases")
    aux_params.add_argument('--cell-fit', action='store_true', default=False, help='Package the cell fit of the cell analyses that have one (run_ficture2_multi_cells --cell-fit): maxK, maxP and the per-cluster weights in the cell-point PMTiles, maxK and maxP in the cell-boundary PMTiles (forwarded to run_cartload2). A sample that is already packaged gets these layers rebuilt, and nothing else, when its fit tables are newer')
    aux_params.add_argument('--cell-fit-only', action='store_true', default=False, help='With --cell-fit (implied): only re-package the cell layers of samples whose fit tables are newer than their packaged cell fit. Nothing else is planned or written; in particular multi-catalog.yaml and the per-sample catalogs, to which later steps add, are left as they are. Every sample must have been packaged before. The Makefile is written as <--makefn minus .mk>.cellfit.mk')
    aux_params.add_argument('--in-fic-params', type=str, help='FICTURE params JSON under each sample dir (default: ficture.params.json)')
    aux_params.add_argument('--out-fic-assets', type=str, help='Output FICTURE assets JSON name')
    aux_params.add_argument('--out-catalog', type=str, default="catalog.yaml", help='Per-sample catalog YAML name (default: catalog.yaml)')
    aux_params.add_argument('--colname-feature', type=str, help='Column name for feature/gene')
    aux_params.add_argument('--colname-count', type=str, help='Column name for molecule counts')
    aux_params.add_argument('--rename-x', type=str, help='Column rename mapping for X (old:new)')
    aux_params.add_argument('--rename-y', type=str, help='Column rename mapping for Y (old:new)')
    aux_params.add_argument('--out-molecules-id', type=str, help='Base name for output molecules PMTiles')
    aux_params.add_argument('--bin-count', type=int, help='Number of bins when splitting input molecules')
    aux_params.add_argument('--max-point-tile-bytes', type=int, help='Maximum tile size of points in bytes for the molecule PMTiles (run_cartload2 default: 3000000)')
    aux_params.add_argument('--max-point-feature-counts', type=int, help='Maximum features of points per tile for the molecule PMTiles (run_cartload2 default: 300000)')
    aux_params.add_argument('--point-max-zoom', type=int, help='Maximum zoom of the molecule PMTiles built with --pmtiles-ficture2 (run_cartload2 default: 18)')
    aux_params.add_argument('--preserve-point-density-thres', type=int, help='Tippecanoe point-density preservation threshold')
    aux_params.add_argument('--sge-scale', type=int, help='Scale factor from input coordinates to output pixels')
    aux_params.add_argument('--pmtiles-pmpoint', action='store_true', default=False, help='Use pmpoint/MLT instead of tippecanoe for point PMTiles')
    aux_params.add_argument('--pmtiles-tippecanoe', action='store_true', default=False, help='Use tippecanoe for point PMTiles (the run_cartload2 default)')
    aux_params.add_argument('--pmtiles-ficture2', action='store_true', default=False, help='Build the molecule, hexagon and cell-boundary PMTiles with punkst (FICTURE2) alone (forwarded to run_cartload2)')
    aux_params.add_argument('--bin-pmtiles-from-joined', action='store_true', default=False, help='Legacy: build the per-bin molecule PMTiles from the factor-joined molecules, so they also carry the factor columns (default: from the tiled transcripts; forwarded to run_cartload2)')
    aux_params.add_argument('--tile-format', choices=['MVT', 'MLT'], help='Tile format of the molecule (point) PMTiles with --pmtiles-pmpoint or --pmtiles-ficture2 (run_cartload2 default: MVT)')
    aux_params.add_argument('--tile-format-pmpoint', choices=['MLT', 'MVT'], help='Deprecated alias of --tile-format')
    aux_params.add_argument('--umap-colname-factor', type=str, help='UMAP dominant-factor column name')
    aux_params.add_argument('--umap-colname-x', type=str, help='UMAP X column name')
    aux_params.add_argument('--umap-colname-y', type=str, help='UMAP Y column name')
    aux_params.add_argument('--umap-min-zoom', type=int, help='Minimum zoom for UMAP PMTiles')
    aux_params.add_argument('--umap-max-zoom', type=int, help='Maximum zoom for UMAP PMTiles')
    aux_params.add_argument('--skip-umap', action='store_true', default=False, help='Skip UMAP PMTiles')
    aux_params.add_argument('--skip-umap-png', action='store_true', default=False, help='Package no UMAP figure (.umap.png, .umap.single.prob.png), shared or per sample, even when the analysis made them (forwarded to run_cartload2)')
    aux_params.add_argument('--skip-raster', action='store_true', default=False, help='Skip raster image generation')
    aux_params.add_argument('--tmp-dir', type=str, help='Temporary directory')
    aux_params.add_argument('--keep-intermediate-files', action='store_true', default=False, help='Keep intermediate files')

    env_params = parser.add_argument_group("Env Parameters")
    env_params.add_argument('--gzip', type=str, help='Path to gzip-compatible binary')
    env_params.add_argument('--pmtiles', type=str, help='Path to pmtiles binary')
    env_params.add_argument('--gdal_translate', type=str, help='Path to gdal_translate binary')
    env_params.add_argument('--gdaladdo', type=str, help='Path to gdaladdo binary')
    env_params.add_argument('--tippecanoe', type=str, help='Path to tippecanoe binary')
    env_params.add_argument('--spatula', type=str, help='Path to spatula binary')
    env_params.add_argument('--pmpoint', type=str, help='Path to pmpoint binary')
    env_params.add_argument('--ficture2', type=str, help='Path to punkst (ficture2) repository')

    if len(_args) == 0:
        parser.print_help()
        sys.exit(1)
    return parser.parse_args(_args)


def build_multi_catalog(mm, args, manifest, cells_manifests, samples, multi_id):
    """Assemble the multi-sample catalog and add targets that materialize the shared
    factor files at the out_dir root, sourced from the FICTURE output (via the
    manifests) with run_cartload2-consistent naming. Returns (catalog, shared_flags)."""
    out_catalog = args.out_catalog
    fic, root = args.fic_dir, args.out_dir
    gzip = args.gzip or "gzip"
    factors = {}
    shared_flags = []

    def cp(src_rel, dst):
        return f'cp -f "{os.path.join(fic, src_rel)}" "{os.path.join(root, dst)}"'

    def rgb(src_rel, dst):   # normalize the FICTURE cmap into an rgb.tsv (as run_cartload2 does)
        s = os.path.join(fic, src_rel); d = os.path.join(root, dst)
        return (f'python3 -c "from cartloader.utils.cartload_helper import copy_rgb_tsv; '
                f"copy_rgb_tsv('{s}', '{d}', restart=True)\"")

    def umap_png_of(u):
        # the figure of a manifest UMAP entry, or None when it was not made or is skipped here
        return None if args.skip_umap_png else u.get("png")
    def umap_entry(u, oid):
        e = {"pmtiles": f"{oid}-umap.pmtiles", "tsv": f"{oid}-umap.tsv.gz"}
        if umap_png_of(u):
            e["png"] = f"{oid}-umap.png"
        return e

    def umap_cmds(src_tsv_rel, src_png_rel, oid):
        tip = args.tippecanoe or f"{repo_dir}/submodules/tippecanoe/tippecanoe"
        ndjson = os.path.join(args.tmp_dir, f"{oid}-umap.ndjson")
        out_tsv = os.path.join(root, f"{oid}-umap.tsv.gz")
        out_pmt = os.path.join(root, f"{oid}-umap.pmtiles")
        return [
            cp(src_tsv_rel, f"{oid}-umap.tsv.gz"),
        ] + ([cp(src_png_rel, f"{oid}-umap.png")] if src_png_rel else []) + [
            render_umap_cmd(out_tsv, ndjson,
                            args.umap_colname_factor or "topK",
                            args.umap_colname_x or "UMAP1",
                            args.umap_colname_y or "UMAP2"),
            umap_tippecanoe_cmd(out_pmt, ndjson, tip, args.tmp_dir,
                                threads=args.threads or 4,
                                min_zoom=args.umap_min_zoom if args.umap_min_zoom is not None else 0,
                                max_zoom=args.umap_max_zoom if args.umap_max_zoom is not None else 18,
                                preserve_thres=args.preserve_point_density_thres or 1024),
            f"rm -f {ndjson}",
        ]

    # --- model-derived factors (from the joint LDA models) ---
    for tp in manifest.get("shared", {}).get("train_params", []):
        oid = tp["model_id"].replace("_", "-")
        cmds = cmd_separator([], f"Materializing shared factor {tp['model_id']}")
        # `post` keeps its provenance suffix: -model.tsv for an LDA model.
        cmds += [cp(tp["model_path"], f"{oid}-model.tsv"),
                 rgb(tp["cmap"], f"{oid}-rgb.tsv"),
                 cp(tp["de_path"], f"{oid}-de.tsv"),
                 cp(tp["info_path"], f"{oid}-info.tsv")]
        entry = {"post": f"{oid}-model.tsv", "rgb": f"{oid}-rgb.tsv",
                 "de": f"{oid}-de.tsv", "info": f"{oid}-info.tsv"}
        u = tp.get("umap")
        if u:
            cmds += umap_cmds(u["tsv"], umap_png_of(u), oid)
            entry["umap"] = umap_entry(u, oid)
        flag = os.path.join(root, f"{oid}.shared.done")
        cmds.append(f"touch {flag}")
        mm.add_target(flag, [os.path.join(fic, tp["model_path"])], cmds)
        shared_flags.append(flag)
        # Key the factor by the hyphenated id (oid) so it matches the file names.
        factors[oid] = entry

    # --- cell-derived factors (same keys) ---
    for cm in cells_manifests:
        prefix = cm.get("out_prefix"); oid = prefix.replace("_", "-")
        csh = cm.get("shared", {})
        cmds = cmd_separator([], f"Materializing shared cell factor {prefix}")
        entry, prereqs = {}, []
        if "shared_cluster_pseudobulk" in csh:
            src = csh["shared_cluster_pseudobulk"]
            # `post` keeps its provenance suffix: -pseudobulk.tsv.gz for cell clusters.
            cmds.append(f'{gzip} -c "{os.path.join(fic, src)}" > "{os.path.join(root, oid + "-pseudobulk.tsv.gz")}"')
            entry["post"] = f"{oid}-pseudobulk.tsv.gz"; prereqs.append(os.path.join(fic, src))
        if "shared_cmap" in csh:
            cmds.append(rgb(csh["shared_cmap"], f"{oid}-rgb.tsv")); entry["rgb"] = f"{oid}-rgb.tsv"
        if "shared_cluster_de" in csh:
            cmds.append(cp(csh["shared_cluster_de"], f"{oid}-de.tsv")); entry["de"] = f"{oid}-de.tsv"
        if "shared_cluster_info" in csh:
            cmds.append(cp(csh["shared_cluster_info"], f"{oid}-info.tsv")); entry["info"] = f"{oid}-info.tsv"
        um = csh.get("manifolds", {}).get("umap")
        if um:
            cmds += umap_cmds(um["tsv"], umap_png_of(um), oid)
            entry["umap"] = umap_entry(um, oid)
        if "shared_cluster_model_heatmap_pdf" in csh:
            cmds.append(cp(csh["shared_cluster_model_heatmap_pdf"], f"{oid}-heatmap.pdf"))
            cmds.append(cp(csh["shared_cluster_model_heatmap_tsv"], f"{oid}-heatmap.tsv"))
            entry["heatmap"] = {"pdf": f"{oid}-heatmap.pdf", "tsv": f"{oid}-heatmap.tsv"}
        flag = os.path.join(root, f"{oid}.shared.done")
        cmds.append(f"touch {flag}")
        mm.add_target(flag, prereqs, cmds)
        shared_flags.append(flag)
        # Key the factor by the hyphenated id (oid) so it matches the file names.
        factors[oid] = entry

    catalog = {
        "id": multi_id,
        "analysis_type": "multi-sample",
        "n_samples": len(samples),
        "samples": {sid: os.path.join(f"{multi_id}-{sid}", out_catalog) for sid in samples},
        # Mirror the per-sample catalog.yaml layout: layers live under "assets"
        # (assets.sge, assets.factors, ...). The unified sge counts are added by
        # run_cartload2_multi once the shared gene->bin assignment path is known.
        "assets": {
            "factors": factors,
        },
    }
    return catalog, shared_flags


def run_cartload2_multi(_args):
    args = parse_arguments(_args)
    if args.cell_fit_only:
        args.cell_fit = True
    if args.tmp_dir is None:
        args.tmp_dir = os.path.join(args.out_dir, "tmp")

    os.makedirs(args.out_dir, exist_ok=True)

    # Read the shared multi manifest written by run_ficture2_multi
    manifest_path = os.path.join(args.fic_dir, args.in_multi_params)
    if not os.path.exists(manifest_path):
        raise FileNotFoundError(
            f"Multi manifest not found: {manifest_path}. Run run_ficture2_multi first (it writes {args.in_multi_params}).")
    with open(manifest_path) as f:
        manifest = json.load(f)
    samples = list(manifest.get("samples", {}).keys())
    if not samples:
        raise ValueError(f"No samples found in {manifest_path}")

    # Any cell-analysis multi manifests (ficture.multi.<prefix>.params.json)
    cells_manifests = []
    for p in sorted(glob.glob(os.path.join(args.fic_dir, "ficture.multi.*.params.json"))):
        if os.path.basename(p) == args.in_multi_params:
            continue
        with open(p) as f:
            cells_manifests.append(json.load(f))

    multi_id = args.id if args.id is not None else os.path.basename(os.path.normpath(args.out_dir))

    mm = minimake()
    # Shared joint feature list from the FICTURE multi output. Its path is recorded in the
    # multi manifest (shared.multi_hexagon.features); passing it to every sample's
    # run_cartload2 keeps point PMTiles gene-to-bin assignment identical across samples.
    multi_features_rel = manifest.get("shared", {}).get("multi_hexagon", {}).get("features")
    multi_features = os.path.join(args.fic_dir, multi_features_rel) if multi_features_rel else None

    os.makedirs(args.tmp_dir, exist_ok=True)

    # Shared gene->bin assignment for the unified counts view. When the FICTURE multi
    # output provides a joint feature list, compute one gene->bin assignment (with the
    # per-gene aggregate counts) once via 'assign-feature2bin'. This single _bin_counts.json
    # is referenced by the multi catalog and handed to every per-sample run_cartload2
    # (--in-bin-json), so all samples share an identical gene-to-bin assignment and one
    # unified per-gene counts view across samples.
    spatula = args.spatula or os.path.join(repo_dir, "submodules", "spatula", "bin", "spatula")
    counts_oid = args.out_molecules_id or "genes"
    shared_bin_json = None
    if multi_features:
        shared_bin_json = os.path.join(args.out_dir, f"{counts_oid}_bin_counts.json")
        bin_count = args.bin_count if args.bin_count is not None else 50
        cmds = cmd_separator([], "Assigning shared gene->bin bins (assign-feature2bin) for the unified counts view")
        cmds.append(f"'{spatula}' assign-feature2bin --feature-tsv {multi_features} "
                    f"--out-json {shared_bin_json} --bin-count {bin_count}")
        mm.add_target(shared_bin_json, [multi_features], cmds)

    # Build the shared factor targets first — this materializes the shared factor files
    # (including the shared UMAP PMTiles) once at the out_dir root. Each per-sample
    # run_cartload2 then depends on these flags and reuses the shared UMAP instead of
    # re-running tippecanoe for every sample.
    multi_catalog, shared_flags = build_multi_catalog(mm, args, manifest, cells_manifests, samples, multi_id)
    if shared_bin_json is not None:
        # The unified per-gene counts / gene->bin assignment for multi-sample CartoScope,
        # placed at assets.sge.counts to match the per-sample catalog.yaml layout. Keep
        # sge ahead of factors, as in the per-sample catalog.
        assets = multi_catalog.get("assets", {})
        multi_catalog["assets"] = {"sge": {"counts": os.path.basename(shared_bin_json)}, **assets}
    # (--cell-fit-only leaves the catalogs as they are: annotation and the display names
    # recorded after packaging live in them)
    if not args.cell_fit_only:
        with open(os.path.join(args.out_dir, args.multi_catalog), "w") as f:
            yaml.safe_dump(multi_catalog, f, sort_keys=False)

    mm_fit = minimake()   # --cell-fit-only: the cell-fit targets alone
    unpackaged = []
    sample_catalogs = {}
    for sid in samples:
        sample_rel = manifest["samples"][sid]                     # e.g. samples/<sid>/ficture.params.json
        sample_fic_dir = os.path.join(args.fic_dir, os.path.dirname(sample_rel))
        out_id = f"{multi_id}-{sid}"
        cart_dir = os.path.join(args.out_dir, out_id)
        catalog_yaml = os.path.join(cart_dir, args.out_catalog)
        sample_catalogs[sid] = catalog_yaml

        # Auto-detect per-sample cell analyses (ficture.<prefix>.params.json, excluding the base)
        cell_params = [p for p in sorted(glob.glob(os.path.join(sample_fic_dir, "ficture.*.params.json")))
                       if os.path.basename(p) != "ficture.params.json"]

        # Depend on the shared factor targets so the shared UMAP PMTiles exist before
        # this sample's run_cartload2 copies (rather than recomputes) them, and on the
        # shared gene->bin assignment so it is materialized before this sample reuses it.
        prereqs = [manifest_path, os.path.join(args.fic_dir, sample_rel)] + shared_flags
        if shared_bin_json:
            prereqs.append(shared_bin_json)

        cmds = cmd_separator([], f"Packaging sample {sid} (run_cartload2)")
        cmd = " ".join([
            "cartloader", "run_cartload2",
            f"--out-dir {cart_dir}",
            f"--fic-dir {sample_fic_dir}",
            f"--id {out_id}",
            (f"--in-bin-json {shared_bin_json}" if shared_bin_json else ""),
            f"--reuse-shared-umap-dir {args.out_dir}",
            ("--in-cell-params " + " ".join(cell_params)) if cell_params else "",
            "--makefn run_cartload2.mk",
        ])
        cmd = add_param_to_cmd(cmd, args, aux_args["params"])
        cmd = add_param_to_cmd(cmd, args, aux_args["env"])
        cmd = add_param_to_cmd(cmd, args, aux_args["run"])
        cmds.append(cmd)

        # --cell-fit: run_cartload2 packages the per-sample fit tables that the manifests
        # of the cell analyses name (run_ficture2_multi_cells --cell-fit) into the
        # cell-point and cell-boundary PMTiles. When the fit is added to a sample that is
        # already packaged, its catalog is up to date and must stay as it is (later steps
        # add to it), so the fit tables get a target of their own, <sample>/cell-fit.done:
        # run_cartload2 once more, whose Makefile rebuilds the layers that read them and
        # nothing else. Packaging the sample from scratch fulfils it too, by touching the
        # flag; make may still run the recipe below in that same run (a target that did
        # not exist when make started is remade), hence the test in it.
        fit_files = []
        if args.cell_fit:
            for cp in cell_params:
                with open(cp) as f:
                    cpd = json.load(f).get("cell_params", {})
                fit_files += [cpd[k] for k in ("cell_fit_xy_path", "cell_fit_path") if k in cpd]
        if fit_files:
            fit_flag = os.path.join(cart_dir, "cell-fit.done")
            newer = " || ".join(f"[ '{f}' -nt '{fit_flag}' ]" for f in fit_files)
            fit_cmds = cmd_separator([], f"Packaging the cell fit of sample {sid} (run_cartload2)")
            fit_cmds.append(f"if [ ! -e '{fit_flag}' ] || {newer}; then {cmd}; fi")
            fit_cmds.append(f"touch '{fit_flag}'")
            mm.add_target(catalog_yaml, prereqs, cmds + [f"touch '{fit_flag}'"])
            mm.add_target(fit_flag, [catalog_yaml] + fit_files, fit_cmds)
            if not os.path.exists(catalog_yaml):
                unpackaged.append(sid)
            # (no catalog among the prerequisites: nothing but the cell layers may be built)
            mm_fit.add_target(fit_flag, fit_files,
                              cmd_separator([], f"Packaging the cell fit of sample {sid} (run_cartload2)") + [cmd, f"touch '{fit_flag}'"])
        else:
            mm.add_target(catalog_yaml, prereqs, cmds)

    if args.cell_fit_only:
        if unpackaged:
            raise ValueError(f"--cell-fit-only: sample(s) {', '.join(unpackaged)} are not packaged yet (no {args.out_catalog}). Run without --cell-fit-only first.")
        make_f = os.path.join(args.out_dir, (args.makefn[:-3] if args.makefn.endswith(".mk") else args.makefn) + ".cellfit.mk")
        if len(mm_fit.targets) == 0:
            print("--cell-fit-only: no cell analysis of any sample has a cell fit (run_ficture2_multi_cells --cell-fit); nothing to package.", file=sys.stderr)
            return
        mm_fit.write_makefile(make_f)
        execute_makefile(make_f, dry_run=args.dry_run, restart=args.restart, n_jobs=args.n_jobs)
        return

    if len(mm.targets) == 0:
        raise ValueError("No tasks were generated. Check inputs and parameters.")

    make_f = os.path.join(args.out_dir, args.makefn)
    mm.write_makefile(make_f)
    # --n-jobs applies to both the outer (samples in parallel) and inner
    # (per-sample run_cartload2) make. Effective concurrency is usually capped
    # by local bottlenecks; if it does oversubscribe, lower --n-jobs.
    execute_makefile(make_f, dry_run=args.dry_run, restart=args.restart, n_jobs=args.n_jobs)


if __name__ == "__main__":
    script_name = os.path.splitext(os.path.basename(__file__))[0]
    func = getattr(sys.modules[__name__], script_name)
    func(sys.argv[1:])

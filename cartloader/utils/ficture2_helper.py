import os, sys, math, json, shutil, struct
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


def write_cell_fit_model(pseudobulk_tsv, out_tsv):
    """Write the model of the cell fit: the cluster pseudobulk without a column named NA.

    A sample that --list-cluster does not cover gets a placeholder cell of cluster NA,
    which spatula sptsv2model turns into a pseudobulk column named NA. As a factor of the
    fit it could not be told apart from "no cluster" in the tables of join_cell_fit, so it
    is left out here; every other column is copied unchanged, in order.

    Returns the cluster ids of the model.
    """
    NA = "NA"
    with flexopen(pseudobulk_tsv, "rt") as rf, flexopen(out_tsv, "wt") as wf:
        hdrs = rf.readline().rstrip("\r\n").split("\t")
        keep = [i for i, h in enumerate(hdrs) if i == 0 or h != NA]
        names = [hdrs[i] for i in keep[1:]]
        if not names:
            raise ValueError(f"No cluster column in the header of {pseudobulk_tsv}")
        if len(set(names)) != len(names):
            raise ValueError(f"Duplicated cluster ids in the header of {pseudobulk_tsv}")
        if len(keep) == len(hdrs):
            wf.write("\t".join(hdrs) + "\n")
            for line in rf:
                wf.write(line)
        else:
            print(f"cell fit: left the placeholder cluster {NA} of {pseudobulk_tsv} out of the model",
                  file=sys.stderr)
            wf.write("\t".join(hdrs[i] for i in keep) + "\n")
            for line in rf:
                toks = line.rstrip("\r\n").split("\t")
                wf.write("\t".join(toks[i] for i in keep) + "\n")
    return names


def _weight_columns(col2idx, n_clusters, fit_tsv, model_tsv):
    """Indices of the per-cluster weight columns of a full lda4hex result (one column per
    model column, named by its 0-based position), and the equivalent slice when they are
    contiguous, which they are in what lda4hex writes."""
    try:
        idx = [col2idx[str(k)] for k in range(n_clusters)]
    except KeyError:
        if "K1" in col2idx and "P1" in col2idx:
            raise ValueError(f"{fit_tsv} holds the best clusters only (lda4hex --topk-only), not "
                             "one weight column per cluster. It was written by an earlier "
                             "version of --cell-fit: run run_ficture2_multi_cells --cell-fit "
                             "again, which notices it and fits the cells again.")
        raise ValueError(f"{fit_tsv} has neither the columns K1 and P1 nor one column per "
                         f"cluster of {model_tsv} (0..{n_clusters - 1}); the fit was not "
                         "made against this model.")
    contiguous = idx == list(range(idx[0], idx[0] + n_clusters))
    return idx, (slice(idx[0], idx[0] + n_clusters) if contiguous else None)


def _top2(wts, path, lineno):
    """Positions of the largest and the second largest of the weights ``wts`` (strings);
    ties go to the earlier position. The second is None when there is one weight."""
    try:
        vals = list(map(float, wts))
    except ValueError:
        raise ValueError(f"Line {lineno} of {path} has a weight that is not a number")
    p1 = max(vals)
    i1 = vals.index(p1)
    if len(vals) < 2:
        return i1, None
    vals[i1] = float("-inf")
    return i1, vals.index(max(vals))


class _TableWriter:
    """Text writer of a table that appears under its name only when complete: it writes
    ``path + '.tmp'`` and renames it on a clean exit. A ``.gz`` path is compressed by
    piping through ``gzip`` (a command line such as ``pigz -p 4``) when one is given,
    which is several times faster than Python's own gzip on a wide table."""

    def __init__(self, path, gzip=None):
        self.path, self.tmp = path, path + ".tmp"
        self.gzip = gzip if path.endswith(".gz") else None
        self.proc = self.raw = self.wf = None

    def __enter__(self):
        if self.gzip:
            import shlex, subprocess
            self.raw = open(self.tmp, "wb")
            self.proc = subprocess.Popen(shlex.split(self.gzip) + ["-c"], stdin=subprocess.PIPE, stdout=self.raw)
            self.wf = open(self.proc.stdin.fileno(), "wt", encoding="utf-8", buffering=1 << 20, closefd=False)
        else:
            if self.path.endswith(".gz"):
                import gzip as _gzip
                self.wf = _gzip.open(self.tmp, "wt", encoding="utf-8", compresslevel=6)
            else:
                self.wf = open(self.tmp, "wt", encoding="utf-8")
        return self.wf

    def __exit__(self, exc_type, exc, tb):
        rc = 0
        try:
            self.wf.close()
        finally:
            if self.proc is not None:
                self.proc.stdin.close()
                rc = self.proc.wait()
                self.raw.close()
        if exc_type is None and rc != 0:
            os.remove(self.tmp)
            raise RuntimeError(f"'{self.gzip} -c' failed with exit status {rc} while writing {self.path}")
        if exc_type is None:
            os.replace(self.tmp, self.path)
        elif os.path.exists(self.tmp):
            os.remove(self.tmp)
        return False


# Columns of the cell-point table of the packaged cell layer (the sample's cell_xy_path
# table, and the names run_cells2pmtiles gives its X/Y/cluster columns) and the two
# columns join_cell_fit_xy adds. A cluster id equal to one of them could not be written
# as a per-cluster weight column.
CELL_FIT_XY_COLUMNS = ("maxK", "maxP")
CELL_XY_RESERVED_COLUMNS = ("lon", "lat", "topK")


def join_cell_fit_xy(fit_tsv, model_tsv, samples, xy_fmt, out_fmt, gzip=None):
    """Write, for each sample, the cell-point table of the packaged cell layer with the
    cell fit attached (run_ficture2_multi_cells --cell-fit; run_cartload2 turns it into
    <id>-cells.pmtiles in place of the sample's cell_xy_path table when the manifest
    names it as cell_fit_xy_path).

    ``fit_tsv`` is the full ``.results.tsv`` of the fit of all samples (sample_id,
    cell_id, then one weight column per column of ``model_tsv``, named by position; see
    join_cell_fit). ``samples`` are the sample ids to write; ``xy_fmt`` and ``out_fmt``
    give a sample's cell-point table (cell_id, X, Y, ..., topK, where topK is the
    ASSIGNED cluster) and its output, with ``{sample}`` standing for the sample id.

    Each output has the rows of the sample's cell-point table - no cell is added or
    dropped - and its columns unchanged, followed by

    * ``maxK``, ``maxP``: the FITTED cluster (the id as in the header of ``model_tsv``,
      i.e. the id space of topK) and its weight; ties go to the earlier model column, as
      in join_cell_fit, so that maxK/maxP equal topK/topP of the cellfit table;
    * one column per cluster, named by the cluster id, in model order: the cell's weight
      on that cluster, as written by lda4hex (not thresholded here).

    A cell that was not fitted has all of these empty. The fitted cells come first, in
    the order of ``fit_tsv``, then the others in the order of the cell-point table.

    One streaming pass over ``fit_tsv`` serves all samples; what is held in memory is
    the cell-point tables (one short line per cell).

    Returns {sample: (number of cells written, number of them fitted)}.
    """
    from contextlib import ExitStack

    with flexopen(model_tsv, "rt") as rf:
        names = rf.readline().rstrip("\r\n").split("\t")[1:]
    if not names:
        raise ValueError(f"No cluster column in the header of {model_tsv}")
    bad = [k for k in names if k == "" or any(ch in k for ch in ',"')]
    if bad:
        raise ValueError(f"Cluster id(s) {bad} of {model_tsv} are empty or contain a comma or quote "
                         "and cannot name a column of the cell-point table.")

    hdrs, lines = {}, {}
    for sample in samples:
        xy_tsv = xy_fmt.replace("{sample}", sample)
        with flexopen(xy_tsv, "rt") as rf:
            xy_hdrs = rf.readline().rstrip("\r\n").split("\t")
            if "cell_id" not in xy_hdrs:
                raise ValueError(f"{xy_tsv} lacks the column cell_id")
            i_c = xy_hdrs.index("cell_id")
            taken = set(xy_hdrs) | set(CELL_XY_RESERVED_COLUMNS) | set(CELL_FIT_XY_COLUMNS)
            clash = [k for k in names if k in taken]
            if clash:
                raise ValueError(f"Cluster id(s) {', '.join(clash)} of {model_tsv} are also column names "
                                 f"of the cell-point table ({', '.join(sorted(taken))}), so their "
                                 "weights cannot be written as columns named by cluster id. "
                                 "Rename the cluster(s), or run without --cell-fit.")
            cell2line = {}
            for line in rf:
                line = line.rstrip("\r\n")
                if line:
                    cell2line[line.split("\t", i_c + 1)[i_c]] = line
        hdrs[sample], lines[sample] = xy_hdrs, cell2line
    n_xy = {sample: len(lines[sample]) for sample in samples}
    n_fit = dict.fromkeys(samples, 0)

    with ExitStack() as stack:
        rf = stack.enter_context(flexopen(fit_tsv, "rt"))
        col2idx = {c.lstrip("#"): i for i, c in enumerate(rf.readline().rstrip("\r\n").split("\t"))}
        for c in ("sample_id", "cell_id"):
            if c not in col2idx:
                raise ValueError(f"{fit_tsv} lacks the column {c}")
        f_s, f_c = col2idx["sample_id"], col2idx["cell_id"]
        f_full, f_slice = _weight_columns(col2idx, len(names), fit_tsv, model_tsv)
        n_key = max(f_c, f_s) + 1   # leading fields that hold the key
        out = {}
        for sample in samples:
            out[sample] = stack.enter_context(_TableWriter(out_fmt.replace("{sample}", sample), gzip))
            out[sample].write("\t".join(hdrs[sample] + list(CELL_FIT_XY_COLUMNS) + names) + "\n")
        for lineno, line in enumerate(rf, 2):
            key = line.split("\t", n_key)
            cell2line = lines.get(key[f_s])
            if cell2line is None:
                continue
            xy_line = cell2line.pop(key[f_c], None)
            if xy_line is None:
                continue
            toks = line.rstrip("\r\n").split("\t")
            wts = [toks[i] for i in f_full] if f_slice is None else toks[f_slice]
            i1, _ = _top2(wts, fit_tsv, lineno)
            out[key[f_s]].write(f"{xy_line}\t{names[i1]}\t{wts[i1]}\t" + "\t".join(wts) + "\n")
            n_fit[key[f_s]] += 1
        empty = "\t" * (len(CELL_FIT_XY_COLUMNS) + len(names))
        for sample in samples:
            for xy_line in lines[sample].values():
                out[sample].write(xy_line + empty + "\n")
    for sample in samples:
        msg = f"cell fit: sample {sample}: {n_xy[sample]} cells in the cell-point table, {n_fit[sample]} of them with a fit"
        if n_fit[sample] < n_xy[sample]:
            msg += (f"; the other {n_xy[sample] - n_fit[sample]} are not among the fitted cells and "
                    "have no maxK, maxP or weights")
        print(msg, file=sys.stderr)
    return {sample: (n_xy[sample], n_fit[sample]) for sample in samples}


def read_cell_fit_max(fit_tsv):
    """cell_id -> (fitted cluster, its weight) from a sample's cellfit table (the
    manifest's cell_fit_path, written by join_cell_fit: its topK/topP columns are the
    FITTED cluster and weight). Cells whose fit is NA are left out. Used for the maxK and
    maxP properties of the cell-boundary layer."""
    cell2fit = {}
    with flexopen(fit_tsv, "rt") as rf:
        col2idx = {c: i for i, c in enumerate(rf.readline().rstrip("\r\n").split("\t"))}
        try:
            i_c, i_k, i_p = (col2idx[c] for c in ("cell_id", "topK", "topP"))
        except KeyError:
            raise ValueError(f"{fit_tsv} lacks one of the columns cell_id, topK, topP")
        for line in rf:
            toks = line.rstrip("\r\n").split("\t")
            if len(toks) <= max(i_c, i_k, i_p) or toks[i_k] in ("", "NA"):
                continue
            try:
                if not math.isfinite(float(toks[i_p])):
                    continue
            except ValueError:
                continue
            cell2fit[toks[i_c]] = (toks[i_k], toks[i_p])
    return cell2fit


def join_cell_fit(fit_tsv, stats_tsv, clust_tsv, model_tsv, out_tsv, out_agreement, out_confusion,
                  data_tsv=None):
    """Attach the assigned cluster to the per-cell fit against the cluster pseudobulk, and
    summarise how the two agree (run_ficture2_multi_cells --cell-fit).

    ``fit_tsv`` and ``stats_tsv`` are the ``.results.tsv`` and ``.unit_stats.tsv`` that
    ``punkst lda4hex --projection-only --residuals`` writes when ``model_tsv``
    (write_cell_fit_model) is its model: one row per fitted cell, in the same order, with
    one weight column per model column, named by its 0-based position. The two best
    clusters are taken from that row (ties go to the earlier column). The layout of
    ``--topk-only 2`` (K1/K2 the positions of the top two model columns, P1/P2 their
    weights) is read as well. The positions are translated through the header of
    ``model_tsv``, so the fitted ids are the cluster ids of the pseudobulk whatever their
    numbering.
    ``clust_tsv`` is the joint cluster table (sample_id, cell_id, topK).

    Writes, streaming over the cells:

    * ``out_tsv``: sample_id, cell_id, cluster (the assigned id as written in
      ``clust_tsv``; NA for a cell that has none), topK, topP, top2K, top2P (the fitted
      cluster, the runner-up and their weights), total_count, residual;
    * ``out_agreement``: one row per assigned cluster, then NA: cluster, n_cells, n_agree,
      frac_agree, median_topP, top_other_topK, n_top_other (the most common fitted cluster
      other than the assigned one, and its cell count);
    * ``out_confusion``: cell counts, assigned cluster (rows, NA last) by fitted cluster
      (columns, in pseudobulk order).

    Cells that cannot be in these tables are counted on stderr: cells of ``clust_tsv``
    that were not fitted (not in the cell matrix), and, when the cell matrix ``data_tsv``
    is given, its cells that lda4hex left out (no count on a gene of the model).

    Returns the number of cells written.
    """
    from array import array

    NA = "NA"
    with flexopen(model_tsv, "rt") as rf:
        names = rf.readline().rstrip("\r\n").split("\t")[1:]
    if not names:
        raise ValueError(f"No cluster column in the header of {model_tsv}")
    if NA in names:
        raise ValueError(f"{model_tsv} has a cluster named {NA}, which stands for 'no cluster' "
                         "here; build the model with write_cell_fit_model.")

    def fitted(tok, path):
        # position in the model -> cluster id; a cell that could not be fitted has none
        if tok is None or not tok.lstrip("-").isdigit():
            return NA
        k = int(tok)
        if k < 0:
            return NA
        if k >= len(names):
            raise ValueError(f"{path} names factor {k}, but {model_tsv} has {len(names)} clusters; "
                             "the fit was not made against this model.")
        return names[k]

    key2clust = {}
    with flexopen(clust_tsv, "rt") as rf:
        col2idx = {c: i for i, c in enumerate(rf.readline().rstrip("\r\n").split("\t"))}
        try:
            i_s, i_c, i_k = (col2idx[c] for c in ("sample_id", "cell_id", "topK"))
        except KeyError:
            raise ValueError(f"{clust_tsv} lacks one of the columns sample_id, cell_id, topK")
        for line in rf:
            toks = line.rstrip("\r\n").split("\t")
            if len(toks) > i_k and toks[i_k] not in ("", NA):
                key2clust[(toks[i_s], toks[i_c])] = toks[i_k]

    def header(rf, path, required):
        col2idx = {c.lstrip("#"): i for i, c in enumerate(rf.readline().rstrip("\r\n").split("\t"))}
        missing = [c for c in required if c not in col2idx]
        if missing:
            raise ValueError(f"{path} lacks the column(s) {', '.join(missing)}")
        return col2idx

    confusion = {}   # assigned -> {fitted: n}
    top_p = {}       # assigned -> topP of its cells
    n = n_assigned = 0
    with flexopen(fit_tsv, "rt") as rf, flexopen(stats_tsv, "rt") as sf, flexopen(out_tsv, "wt") as wf:
        fcol = header(rf, fit_tsv, ("sample_id", "cell_id"))
        scol = header(sf, stats_tsv, ("sample_id", "cell_id", "total_count", "residual"))
        f_s, f_c = fcol["sample_id"], fcol["cell_id"]
        if "K1" in fcol and "P1" in fcol:
            f_k1, f_p1, f_k2, f_p2 = fcol["K1"], fcol["P1"], fcol.get("K2"), fcol.get("P2")
            f_full = None
        else:
            # one weight column per model column, named by its 0-based position
            f_full, f_slice = _weight_columns(fcol, len(names), fit_tsv, model_tsv)
        s_s, s_c, s_n, s_r = (scol[c] for c in ("sample_id", "cell_id", "total_count", "residual"))
        wf.write("sample_id\tcell_id\tcluster\ttopK\ttopP\ttop2K\ttop2P\ttotal_count\tresidual\n")
        for line in rf:
            toks = line.rstrip("\r\n").split("\t")
            stoks = sf.readline().rstrip("\r\n").split("\t")
            key = (toks[f_s], toks[f_c])
            if len(stoks) <= max(s_s, s_c, s_n, s_r) or (stoks[s_s], stoks[s_c]) != key:
                raise ValueError(f"Row {n + 1} of {stats_tsv} is not the cell {key} of {fit_tsv}; "
                                 "the two files must come from the same lda4hex run.")
            clust = key2clust.get(key, NA)
            if clust != NA:
                n_assigned += 1
            if f_full is None:
                k1 = fitted(toks[f_k1], fit_tsv)
                k2 = fitted(toks[f_k2], fit_tsv) if f_k2 is not None else NA
                p1 = toks[f_p1]
                p2 = toks[f_p2] if f_p2 is not None else NA
            else:
                wts = [toks[i] for i in f_full] if f_slice is None else toks[f_slice]
                i1, i2 = _top2(wts, fit_tsv, n + 2)
                k1, p1 = names[i1], wts[i1]
                k2, p2 = (names[i2], wts[i2]) if i2 is not None else (NA, NA)
            wf.write("\t".join([key[0], key[1], clust, k1, p1, k2, p2, stoks[s_n], stoks[s_r]]) + "\n")
            row = confusion.setdefault(clust, {})
            row[k1] = row.get(k1, 0) + 1
            try:
                top_p.setdefault(clust, array("d")).append(float(p1))
            except ValueError:
                pass
            n += 1
        if sf.readline().strip():
            raise ValueError(f"{stats_tsv} has more rows than {fit_tsv}; the two files must come "
                             "from the same lda4hex run.")
    if n == 0:
        raise ValueError(f"No cell in {fit_tsv}")

    # Cells that the tables cannot show. A cell is written once, so the assigned cells
    # that were fitted are n_assigned of the cluster table's.
    n_unfitted = len(key2clust) - n_assigned
    msg = f"cell fit: {n} cells fitted, {n_assigned} of them with an assigned cluster"
    if n_unfitted > 0:
        msg += (f"; {n_unfitted} of the {len(key2clust)} cells of {clust_tsv} are not among the "
                "fitted cells (not in the cell matrix) and are left out of the agreement and "
                "confusion tables")
    print(msg, file=sys.stderr)
    if data_tsv is not None:
        with flexopen(data_tsv, "rt") as rf:
            n_data = sum(1 for line in rf if line.strip() and not line.startswith("#"))
        if n_data != n:
            print(f"cell fit: {n_data - n} of the {n_data} cells of {data_tsv} have no row in "
                  f"{fit_tsv} (lda4hex leaves out a cell with no count on a gene of the model)",
                  file=sys.stderr)

    # assigned clusters in model order, then any the model does not have, then NA
    rows = [c for c in names if c in confusion] \
        + sorted(c for c in confusion if c not in names and c != NA) \
        + ([NA] if NA in confusion else [])
    cols = names + ([NA] if any(NA in r for r in confusion.values()) else [])

    def median(vals):
        if not vals:
            return NA
        v = sorted(vals)
        m = len(v) // 2
        return f"{(v[m] if len(v) % 2 else (v[m - 1] + v[m]) / 2):.4f}"

    with flexopen(out_agreement, "wt") as wf:
        wf.write("cluster\tn_cells\tn_agree\tfrac_agree\tmedian_topP\ttop_other_topK\tn_top_other\n")
        for c in rows:
            row = confusion[c]
            n_cells = sum(row.values())
            n_agree = row.get(c, 0) if c != NA else 0
            others = [(k, row[k]) for k in cols if k != c and row.get(k, 0) > 0]
            other_k, other_n = max(others, key=lambda x: x[1]) if others else (NA, 0)
            frac = NA if c == NA else f"{n_agree / n_cells:.4f}"
            wf.write("\t".join([c, str(n_cells), str(n_agree), frac, median(top_p.get(c)),
                                other_k, str(other_n)]) + "\n")
    with flexopen(out_confusion, "wt") as wf:
        wf.write("\t".join(["cluster"] + cols) + "\n")
        for c in rows:
            wf.write("\t".join([c] + [str(confusion[c].get(k, 0)) for k in cols]) + "\n")
    return n


def _parse_int_csv(value):
    return [int(x) for x in value.split(",")] if value else []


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


def define_decode_runs(args, **kwargs):
    decode_runs = []
    train_params = define_lda_runs(args, **kwargs)
    for train_param in train_params:
        model_type = train_param["model_type"]
        train_width = train_param["train_width"]
        n_factor = train_param["n_factor"]
        model_id = train_param["model_id"]
        model_prefix = os.path.join(args.out_dir, model_id)
        model_path = f"{model_prefix}.model.tsv"
        fit_widths = [train_width]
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

def select_cooc_init(value, model_ids):
    """The models of `model_ids` whose LDA training starts from punkst cooc-init, as a list.

    `value` is run_ficture2_multi --cooc-init: None (none of them), "all", or a
    comma-separated list of model ids. An id that is not being trained is an error, since
    it would otherwise be ignored and the model trained from a random start."""
    if value is None:
        return []
    ids = [t.strip() for t in value.split(",") if t.strip()]
    if ids == ["all"]:
        return list(model_ids)
    unknown = [i for i in ids if i not in model_ids]
    if unknown or not ids:
        raise ValueError(f"--cooc-init names {', '.join(unknown) or 'no model'}, but the models trained by this "
                         f"command are {', '.join(model_ids)}. Give a comma-separated list of those, or "
                         f"--cooc-init alone for all of them.")
    return [m for m in model_ids if m in ids]

# Layout of the tile index punkst pts2tiles / multisample-prepare writes (IndexHeader and
# IndexEntryF of punkst's tile_io.hpp), little-endian: the header, then one entry per tile.
TILE_INDEX_HEADER = struct.Struct("<QIiffIIII4f")   # magic, mode, tileSize, ...
TILE_INDEX_ENTRY = struct.Struct("<QQI4iiiI")       # start, end, n, bounding box, row, col, reserved

def pool_tiled_samples(tiled_prefixes, out_prefix):
    """Concatenate the tiled molecules of several samples (<prefix>.tsv and <prefix>.index)
    into one <out_prefix>.tsv and .index, for punkst cooc-init, which reads a single input.
    TEMPORARY: to be dropped once cooc-init accepts several samples itself.

    cooc-init pairs molecules within a tile only, so all that has to change is the index:
    each sample's tiles point to its part of the file, and get row numbers of their own so
    that no two samples share a tile. The coordinates in the TSV are left as they are, so
    the result is good for tile-by-tile reading only, not as a map."""
    header0, entries, next_row, offset = None, [], 0, 0
    with open(f"{out_prefix}.tsv", "wb") as wf:
        for prefix in tiled_prefixes:
            with open(f"{prefix}.index", "rb") as f:
                raw = f.read()
            body = raw[TILE_INDEX_HEADER.size:]
            if len(raw) <= TILE_INDEX_HEADER.size or len(body) % TILE_INDEX_ENTRY.size:
                raise ValueError(f"{prefix}.index is not a tile index of the expected layout.")
            header = TILE_INDEX_HEADER.unpack_from(raw)
            if header[1] != 0:   # mode: plain TSV, regular grid, 2D, unscaled coordinates
                raise ValueError(f"{prefix}.index is not the index of a plain tiled TSV (mode {header[1]:#x}).")
            if header0 is None:
                header0 = raw[:TILE_INDEX_HEADER.size]
                tile_size = header[2]
            elif header[2] != tile_size:
                raise ValueError(f"{prefix}.index has tile size {header[2]}, the other samples {tile_size}.")
            tiles = list(TILE_INDEX_ENTRY.iter_unpack(body))
            shift = next_row - min(t[7] for t in tiles)
            entries.extend(TILE_INDEX_ENTRY.pack(t[0] + offset, t[1] + offset, *t[2:7], t[7] + shift, *t[8:])
                           for t in tiles)
            next_row = max(t[7] for t in tiles) + shift + 1
            with open(f"{prefix}.tsv", "rb") as f:
                shutil.copyfileobj(f, wf, 1 << 24)
            offset = wf.tell()
    with open(f"{out_prefix}.index", "wb") as wf:
        wf.write(header0 + b"".join(entries))

def write_cooc_features(features_tsv, hex_json, out_tsv):
    """Write the feature list for punkst cooc-init: the lines (name, total count) of
    `features_tsv` whose feature is in the joint hexagon file (its metadata `hex_json`).

    `features_tsv` can list features the joint hexagons leave out, such as a gene missing
    from one of the samples. The LDA never sees those, so they must not shape its start."""
    with open(hex_json) as f:
        known = json.load(f)["dictionary"]
    n = 0
    with flexopen(features_tsv, "rt") as rf, open(out_tsv, "wt") as wf:
        for line in rf:
            toks = line.rstrip("\r\n").split("\t")
            if line.startswith("#") or toks[0] not in known:
                continue
            if len(toks) < 2:
                raise ValueError(f"{features_tsv} has no total count for feature '{toks[0]}'; cooc-init needs one.")
            wf.write(f"{toks[0]}\t{toks[1]}\n")
            n += 1
    if n == 0:
        raise ValueError(f"No feature of {features_tsv} is in {hex_json}.")
    return n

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
    threads=None,
    skip_png=False
):
    """Add Makefile targets for UMAP generation and visualization for a model.

    `threads` is forwarded to create_umap.r (--threads); when None the R script's
    own default applies. With `skip_png` only the UMAP table is built: neither the
    scatter (.umap.png) nor the per-factor grid (.umap.single.prob.png) is drawn.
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
    if skip_png:
        return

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
def _umap_asset(src, prefix, skip_png=False):
    """Catalog entry of one UMAP. The figures are listed only when the manifest entry
    `src` names them (an analysis run with --skip-umap-png names none) and `skip_png`
    is not set."""
    asset = {"tsv": prefix + "-umap.tsv.gz", "pmtiles": prefix + "-umap.pmtiles"}
    if not skip_png:
        if src.get("png"):
            asset["png"] = prefix + ".umap.png"
        if src.get("ind_png"):
            asset["ind_png"] = prefix + ".umap.single.prob.png"
    return asset

def ficture2_params_to_factor_assets(params, skip_raster=False, cell_params = None, skip_umap_png=False):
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
                out_asset["umap"] = _umap_asset(umap_params.get("sample") or {}, model_id, skip_umap_png)
                # Shared UMAP
                out_asset["shared_umap"] = _umap_asset(umap_params.get("shared") or {}, model_id + "-shared", skip_umap_png)
            else:
                out_asset["umap"] = _umap_asset(umap_params.get("sample") or umap_params, model_id, skip_umap_png)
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
                out_asset["umap"] = _umap_asset(model_manifolds["sample"]["umap"], model_id, skip_umap_png)
            if cell_param.get("analysis_type") == "multi-sample":
                out_asset["analysis_type"] = "multi-sample"
                out_asset["shared_de"] = model_id + "-shared" + suffix_de
                out_asset["shared_info"] = model_id + "-shared" + suffix_info
                out_asset["shared_post"] = model_id + "-shared" + suffix_post
                out_asset["shared_heatmap_pdf"] = model_id + "-shared" + suffix_heatmap_pdf
                out_asset["shared_heatmap_tsv"] = model_id + "-shared" + suffix_heatmap_tsv
                if "shared" in model_manifolds and "umap" in model_manifolds["shared"]:
                    out_asset["shared_umap"] = _umap_asset(model_manifolds["shared"]["umap"], model_id + "-shared", skip_umap_png)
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


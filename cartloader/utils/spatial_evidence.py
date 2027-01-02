"""Where the factors of a model lie relative to each other, from the PMTiles that cartloader packages for CartoScope.

Used as evidence by annotate_factors_with_llm --spatial. Per factor:
  neighbors    the factors that are over-represented around the places richest in it, with their enrichment (fold),
               the number of samples in which that holds (at least half), and how many factors have the same neighbor.
               A neighbor that many factors have is common company, not evidence.
  clustering   how much more often these places lie next to each other than expected by chance

Units are the hexagons of a factor model (with the probability of every factor), or the cells or square bins of a
clustering (with one label each). The idea (hotspots, their neighbors, and the count of how often a neighbor is listed)
comes from cartoagent's annotation context; here the surroundings are included as well, and the factor itself is left out
of the composition, so that abundant factors get neighbors too.
"""

import gzip
import json
import logging
import os

import numpy as np

log = logging.getLogger(__name__)

WORLD = 2 * 20037508.342789244        # width of EPSG:3857, whose metres hold the micrometres of a dataset
MAX_LEFT_OUT = 0.005                  # a zoom level may lack this share of the units (tiles round small shapes away)
MIN_SHAPE_ZOOM = 15                   # from here on, tile coordinates are at most 0.3 um apart
HOT_SHARE = 0.01                      # hexagons: the richest 1% for a factor are its places
MIN_PLACES = 10                       # a factor with fewer places has no spatial evidence
CELL_NEIGHBORS, CELL_RADIUS = 10, 50  # cells: up to 10 nearest cells within 50 um
GRID_REACH = 1.5                      # hexagons and squares: units within 1.5 x the spacing are adjacent
MIN_FOLD = 1.5                        # enrichment a listed neighbor needs
MAX_NEIGHBORS = 5
PRIOR = 5.0                           # added to observed and expected neighbors: a fold that rests on a few units shrinks to 1
SAMPLE_MIN_SHARE = 0.05               # a sample counts for a factor when it holds this much of it


def spatial_file(pmtiles):
    """File name to use from the `pmtiles` entry of a model in a catalog, or None."""
    pmtiles = pmtiles or {}
    return next((pmtiles[k] for k in ("hex", "hex_coarse", "hex_fine", "cells", "boundaries") if pmtiles.get(k)), None)


def _value(v):
    found = v.ListFields()
    value = found[0][1] if found else None
    return int(value) if isinstance(value, float) and value.is_integer() else value


def _ring(geometry):
    """Vertices (tile units) of the first ring or point of a feature."""
    out, x, y, i = [], 0, 0, 0
    while i < len(geometry):
        command, count = geometry[i] & 7, geometry[i] >> 3
        i += 1
        if command == 7 or (command == 1 and out):
            break
        for _ in range(count):
            dx, dy = geometry[i], geometry[i + 1]
            x, y = x + ((dx >> 1) ^ -(dx & 1)), y + ((dy >> 1) ^ -(dy & 1))
            out.append((x, y))
            i += 2
    return out


class ZoomLevel:
    """The lowest zoom level of a PMTiles file that still holds every unit, which is a small part of the file (all levels
    hold the same properties). `fetch(offset, length)` returns bytes of the file, so that the rest is never read."""

    def __init__(self, fetch):
        from pmtiles.tile import Compression, deserialize_directory, deserialize_header, tileid_to_zxy
        first = fetch(0, 16384)         # the header and the root directory are always within the first 16 KB
        self.fetch, self.header = fetch, deserialize_header(first[:127])
        h = self.header
        if h["internal_compression"] != Compression.GZIP or h["tile_compression"] not in (Compression.GZIP, Compression.NONE):
            raise ValueError("compression of the PMTiles file is not supported")
        self.metadata = json.loads(gzip.decompress(fetch(h["metadata_offset"], h["metadata_length"])))
        layers = self.metadata.get("vector_layers") or []
        self.fields = {name for layer in layers for name in layer.get("fields", {})}

        def entries(data):
            for e in deserialize_directory(data):
                if e.run_length:
                    yield e
                else:
                    yield from entries(fetch(h["leaf_directory_offset"] + e.offset, e.length))
        levels = {}
        for e in entries(first[h["root_offset"]:h["root_offset"] + h["root_length"]]):
            levels.setdefault(tileid_to_zxy(e.tile_id)[0], []).append(e)
        self.zoom = self.choose(sorted(levels))
        self.entries = levels[self.zoom]
        self.start = min(e.offset for e in self.entries)
        self.length = max(e.offset + e.length for e in self.entries) - self.start

    def choose(self, zooms):
        """tippecanoe records how many units it left out of each level; without that record, only the highest is safe."""
        left_out = self.metadata.get("strategies")
        layers = (self.metadata.get("tilestats") or {}).get("layers") or []
        total = sum(layer.get("count") or 0 for layer in layers)
        if not left_out or not total:
            return zooms[-1]
        placed = {"lat", "lon"} <= self.fields      # else the position comes from the shape, which low levels round
        for z in zooms:
            lost = sum(n for k, n in left_out[z].items() if k.startswith(("dropped", "coalesced", "tiny"))) \
                if z < len(left_out) else 0
            if lost <= MAX_LEFT_OUT * total and (placed or z >= MIN_SHAPE_ZOOM):
                return z
        return zooms[-1]

    def tiles(self):
        """(tile id, data) of the level."""
        data = self.fetch(self.header["tile_data_offset"] + self.start, self.length)
        for e in sorted(self.entries, key=lambda e: e.tile_id):
            for n in range(e.run_length):
                yield e.tile_id + n, data[e.offset - self.start:e.offset - self.start + e.length]

    def save(self, path):
        """Write a PMTiles file that holds this level only."""
        from pmtiles.writer import Writer
        with open(path, "wb") as fh:
            writer = Writer(fh)
            for tile_id, data in self.tiles():
                writer.write_tile(tile_id, data)
            writer.finalize({**self.header, "min_zoom": self.zoom, "max_zoom": self.zoom}, self.metadata)


def read_units(path, factors):
    """(xy [n x 2, um], P [n x factors, sparse], soft, grid) from a hexagon, cell or square-bin PMTiles. soft: P holds
    probabilities; otherwise one label per unit. grid: the units are hexagons or squares, not cells. Units without a
    label of the model are left out."""
    from mapbox_vector_tile.Mapbox import vector_tile_pb2
    from pmtiles.tile import tileid_to_zxy
    from scipy.sparse import csr_matrix
    column = {str(f): j for j, f in enumerate(factors)}
    units = {}      # id -> [bounding box, {factor column: probability}]
    with open(path, "rb") as fh:
        def fetch(offset, length):
            fh.seek(offset)
            return fh.read(length)
        level = ZoomLevel(fetch)
        grid = "cell_id" not in level.fields
        # Hexagons carry the probability of each factor. Cells may carry those of another fit: their label is topK
        soft = grid and "barcode" not in level.fields and bool(level.fields & set(column))
        size = WORLD / 2 ** level.zoom
        for tile_id, data in level.tiles():
            _, tx, ty = tileid_to_zxy(tile_id)
            tile = vector_tile_pb2.tile()
            tile.ParseFromString(gzip.decompress(data) if data[:2] == b"\x1f\x8b" else data)
            for layer in tile.layers:
                names, values = list(layer.keys), [_value(v) for v in layer.values]
                scale = size / (layer.extent or 4096)
                for feature in layer.features:
                    tags = feature.tags
                    prop = {names[tags[i]]: values[tags[i + 1]] for i in range(0, len(tags), 2)}
                    if soft:
                        content = {column[k]: v for k, v in prop.items() if k in column and v}
                    else:
                        label = column.get(str(prop.get("topK")))
                        content = {} if label is None else {label: 1.0}
                    if not content:
                        continue
                    if "lon" in prop and "lat" in prop:
                        box = (prop["lon"], prop["lat"], prop["lon"], prop["lat"])
                        uid = box
                    else:
                        ring = _ring(feature.geometry)
                        px, py = [p[0] for p in ring], [p[1] for p in ring]
                        box = (tx * size - WORLD / 2 + min(px) * scale, WORLD / 2 - ty * size - max(py) * scale,
                               tx * size - WORLD / 2 + max(px) * scale, WORLD / 2 - ty * size - min(py) * scale)
                        uid = prop.get("cell_id") or prop.get("barcode") or (feature.id if feature.id else box)
                    if uid in units:        # a unit on a tile border comes in pieces
                        b = units[uid][0]
                        units[uid][0] = (min(b[0], box[0]), min(b[1], box[1]), max(b[2], box[2]), max(b[3], box[3]))
                    else:
                        units[uid] = [box, content]
    xy = np.array([u[0] for u in units.values()], dtype=float).reshape(len(units), 4)
    xy = (xy[:, :2] + xy[:, 2:]) / 2
    rows = np.repeat(np.arange(len(units)), [len(u[1]) for u in units.values()])
    cols = np.array([j for u in units.values() for j in u[1]], dtype=int)
    vals = np.array([v for u in units.values() for v in u[1].values()], dtype=float)
    order = np.lexsort(xy.T)        # the same whatever the tiles, so that ties between units are always broken alike
    return xy[order], csr_matrix((vals, (rows, cols)), shape=(len(units), len(factors)))[order], soft, grid


def adjacency(xy, grid):
    """Sparse 0/1 matrix of neighboring units. grid: units on a lattice (hexagons, squares)."""
    from scipy.sparse import csr_matrix
    from scipy.spatial import cKDTree
    n, k = len(xy), min(len(xy) - 1, 8 if grid else CELL_NEIGHBORS)
    dist, idx = cKDTree(xy).query(xy, k=k + 1, workers=-1)
    reach = GRID_REACH * np.median(dist[:, 1]) if grid else CELL_RADIUS
    rows = np.repeat(np.arange(n), k + 1)
    keep = (dist.ravel() <= reach) & (idx.ravel() != rows)
    return csr_matrix((np.ones(keep.sum()), (rows[keep], idx.ravel()[keep])), shape=(n, n))


def measure(xy, P, soft, grid):
    """One sample: {"mass": [K], "around": [K x K] number of units of each factor around the places of each factor (one
    unit counts as often as it is next to a place), "overall": [K] the composition everywhere, "together": [K] how often a unit next to a place is a place too, over chance}."""
    n, K = P.shape
    out = {"mass": np.asarray(P.sum(axis=0)).ravel(), "overall": np.asarray(P.mean(axis=0)).ravel(),
           "around": np.zeros((K, K)), "together": np.full(K, np.nan)}
    if n <= MIN_PLACES:
        return out
    near = adjacency(xy, grid)
    degree = np.asarray(near.sum(axis=1)).ravel()
    columns = P.tocsc()
    n_hot = max(MIN_PLACES, int(round(HOT_SHARE * n)))
    for k in range(K):
        a, b = columns.indptr[k], columns.indptr[k + 1]
        places, weight = columns.indices[a:b], columns.data[a:b]
        if len(places) < MIN_PLACES:
            continue
        if soft and len(places) > n_hot:
            places = places[np.argpartition(-weight, n_hot - 1)[:n_hot]]
        here = np.zeros(n)
        here[places] = 1
        reach = np.asarray(near[places].sum(axis=0)).ravel()     # how often each unit is next to a place
        links = reach.sum()
        # hexagons mix cells, so their own content counts as company; a cell has only its own label
        out["around"][k] = np.asarray(P.T @ (reach + (here if soft else 0))).ravel()
        if links > 0:
            by_chance = len(places) / n
            out["together"][k] = (reach @ here) / links / by_chance
    log.debug("%d units, %.1f neighbors each", n, degree.mean())
    return out


def _others(around, overall, k):
    """Observed and expected number of units of every other factor around factor k."""
    seen, share = around.copy(), overall.copy()
    seen[k] = share[k] = 0.0
    return seen, share * seen.sum() / share.sum() if share.sum() > 0 else share


def combine(measured, factors):
    """{factor: {"clustering", "neighbors": [{"factor", "fold", "samples", "listed_by"}]}} from {sample: measure()}.
    Samples count by how much of the factor they hold. Neighbors are ordered by how much closer they are to this factor
    than to the other factors, so that diffuse factors, which are near everything, come last."""
    names, K = list(measured), len(factors)
    mass = np.array([measured[s]["mass"] for s in names])
    fold, held, clustering = np.full((K, K), np.nan), {}, {}
    for k in range(K):
        use = [i for i, s in enumerate(names) if measured[s]["around"][k].any()]
        if not use:
            continue
        w = mass[use, k] / mass[use, k].sum()
        counts = [_others(measured[names[i]]["around"][k], measured[names[i]]["overall"], k) for i in use]
        seen, expected = (len(use) * sum(wi * c[j] for wi, c in zip(w, counts)) for j in (0, 1))
        fold[k] = (seen + PRIOR) / (expected + PRIOR)
        by_sample = np.array([(a + PRIOR) / (b + PRIOR) for wi, (a, b) in zip(w, counts) if wi >= SAMPLE_MIN_SHARE])
        held[k] = (by_sample >= MIN_FOLD).sum(axis=0), len(by_sample)
        together = [(wi, measured[names[i]]["together"][k]) for wi, i in zip(w, use)]
        together = [(wi, v) for wi, v in together if np.isfinite(v)]
        clustering[k] = (round(float(sum(wi * v for wi, v in together) / sum(wi for wi, _ in together)), 1)
                         if together else None)
    if not held:
        return {}
    usual = np.nanmedian(fold, axis=0)
    near = fold >= MIN_FOLD
    for k, (n_held, n_of) in held.items():
        near[k] &= 2 * n_held >= n_of           # and in at least half of the samples
    listed_by = near.sum(axis=0)
    out = {}
    for k in held:
        order = sorted(np.flatnonzero(near[k]), key=lambda j: -fold[k, j] / usual[j])
        out[factors[k]] = {
            "clustering": clustering[k],
            "neighbors": [{"factor": factors[j], "fold": round(float(fold[k, j]), 1), "listed_by": int(listed_by[j]),
                           "samples": [int(held[k][0][j]), held[k][1]]} for j in order[:MAX_NEIGHBORS]]}
    return out


def neighbor_text(nb):
    """A neighbor in one line, e.g. 9 x4.8 (listed by 28; 5/6 samples)."""
    held, of = nb["samples"]
    return f"{nb['factor']} x{nb['fold']} (listed by {nb['listed_by']}" + (f"; {held}/{of} samples)" if of > 1 else ")")


def spatial_evidence(paths, factors):
    """combine() over {sample: PMTiles path}."""
    measured = {}
    for name, path in paths.items():
        xy, P, soft, grid = read_units(path, factors)
        if not P.nnz:
            log.warning("%s has no unit labelled with a factor of the model; not used", path)
            continue
        measured[name] = measure(xy, P, soft, grid)
        log.info("Spatial evidence: %s, %d %s", os.path.basename(path), len(xy),
                 "hexagons" if soft else "square bins" if grid else "cells")
    return combine(measured, factors) if measured else {}

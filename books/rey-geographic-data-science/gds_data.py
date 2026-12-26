"""Data and spatial weights for Rey, Arribas-Bel and Wolf, *Geographic Data Science with Python*.

The book reads its data from the ``data/`` folder of https://github.com/gdsbook/book.
This module downloads a file once, at a fixed commit of that repository, into
``~/.cache/gds-data`` (override with ``GDS_CACHE``). ``python gds_data.py``
downloads every file; run it once before the Stata do-files.

The book builds its spatial weights with geopandas and libpysal. Neither is in
this repository's ``requirements.txt``, so this module does their work with the
standard library, NumPy and SciPy:

* ``read_geojson`` / ``read_gpkg`` / ``read_shp`` parse GeoJSON, GeoPackage
  (SQLite + WKB) and ESRI shapefiles into a ``pandas.DataFrame`` of attributes
  and a list of geometries (a point is an ``(x, y)`` array, a polygon a list
  of rings, a multipolygon a list of polygons);
* ``centroids`` computes area-weighted polygon centroids, as shapely does;
* ``to_web_mercator`` (EPSG:3857), ``to_british_grid`` (EPSG:27700, with the
  Helmert datum shift that PROJ uses when the OSTN15 grid is absent) and
  ``to_california_albers`` (EPSG:3311) project longitude/latitude;
* ``knn``, ``distance_band``, ``contiguity`` and ``block`` build the weights
  as a ``statspai.W``.

``export_w`` and ``export_data`` write a weights matrix (as an edge list) and
a data set to ``$GDS_CACHE/stata/``. The do-files read them, so that StatsPAI
and Stata use one and the same W.
"""

from __future__ import annotations

import json
import os
import sqlite3
import struct
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

import statspai as sp

COMMIT = "6449c5e5bf12b7305881d7af3fe0fefbe078df94"
URL = f"https://raw.githubusercontent.com/gdsbook/book/{COMMIT}/data/"
CACHE = Path(os.environ.get("GDS_CACHE") or Path.home() / ".cache" / "gds-data")
STATA = CACHE / "stata"

FILES = [
    "brexit/brexit_vote.csv",
    "brexit/local_authority_districts.geojson",
    "airbnb/regression_db.geojson",
    "us_county_income/uscountypcincome.gpkg",
    "sandiego/sandiego_tracts.gpkg",
    "mexico/mexicojoin.shp",
    "mexico/mexicojoin.dbf",
    "mexico/mexicojoin.shx",
    "mexico/mexicojoin.prj",
    "tokyo/tokyo_clean.csv",
    "cache/sd_pois.gpkg",
]


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=120) as response:
                return response.read()
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError(url)


def path(name: str) -> Path:
    """The local copy of ``data/<name>``, downloaded on first use."""
    target = CACHE / name
    if not target.exists():
        target.parent.mkdir(parents=True, exist_ok=True)
        tmp = target.with_suffix(target.suffix + ".part")
        tmp.write_bytes(_download(URL + name))
        tmp.replace(target)
    return target


# ----------------------------------------------------------------------------
# Readers
# ----------------------------------------------------------------------------

def _geojson_geometry(g):
    kind, coords = g["type"], g["coordinates"]
    if kind == "Point":
        return np.asarray(coords[:2], dtype=float)
    if kind == "Polygon":
        return [[np.asarray(ring, dtype=float)[:, :2] for ring in coords]]
    if kind == "MultiPolygon":
        return [[np.asarray(ring, dtype=float)[:, :2] for ring in poly] for poly in coords]
    raise ValueError(f"geometry type {kind} not handled")


def read_geojson(name: str):
    """Attributes and geometries of a GeoJSON file (longitude/latitude)."""
    with open(path(name), encoding="utf-8") as fh:
        features = json.load(fh)["features"]
    df = pd.DataFrame([f["properties"] for f in features])
    return df, [_geojson_geometry(f["geometry"]) for f in features]


def _wkb(buf: bytes, pos: int = 0):
    """Parse one WKB geometry; returns (geometry, next position)."""
    order = "<" if buf[pos] == 1 else ">"
    kind = struct.unpack_from(order + "I", buf, pos + 1)[0]
    pos += 5
    dims = 2
    if kind > 1000:                      # ISO Z / M / ZM codes
        dims = {1: 3, 2: 3, 3: 4}[kind // 1000]
        kind %= 1000
    elif kind & 0x80000000:              # EWKB Z flag
        dims, kind = 3, kind & 0xFF

    def ring(p):
        n = struct.unpack_from(order + "I", buf, p)[0]
        pts = np.frombuffer(buf, dtype=order + "f8", count=n * dims, offset=p + 4)
        return pts.reshape(n, dims)[:, :2].copy(), p + 4 + 8 * n * dims

    if kind == 1:
        pts = np.frombuffer(buf, dtype=order + "f8", count=dims, offset=pos)
        return pts[:2].copy(), pos + 8 * dims
    if kind == 3:
        n = struct.unpack_from(order + "I", buf, pos)[0]
        pos += 4
        rings = []
        for _ in range(n):
            r, pos = ring(pos)
            rings.append(r)
        return [rings], pos
    if kind == 6:
        n = struct.unpack_from(order + "I", buf, pos)[0]
        pos += 4
        polys = []
        for _ in range(n):
            g, pos = _wkb(buf, pos)
            polys.extend(g)
        return polys, pos
    raise ValueError(f"WKB type {kind} not handled")


def _gpkg_geometry(blob: bytes):
    flags = blob[3]
    envelope = {0: 0, 1: 32, 2: 48, 3: 48, 4: 64}[(flags >> 1) & 0x07]
    return _wkb(blob, 8 + envelope)[0]


def read_gpkg(name: str):
    """Attributes and geometries of the (single) feature table of a GeoPackage."""
    con = sqlite3.connect(path(name))
    table, geom = con.execute(
        "select table_name, column_name from gpkg_geometry_columns").fetchone()
    df = pd.read_sql_query(f'select * from "{table}"', con)
    con.close()
    geoms = [_gpkg_geometry(b) for b in df.pop(geom)]
    return df, geoms


def _read_dbf(file: Path) -> pd.DataFrame:
    raw = file.read_bytes()
    n, header_len, rec_len = struct.unpack_from("<IHH", raw, 4)
    fields = []
    pos = 32
    while raw[pos] != 0x0D:
        fname = raw[pos:pos + 11].split(b"\0")[0].decode("latin-1")
        ftype = chr(raw[pos + 11])
        flen, fdec = raw[pos + 16], raw[pos + 17]
        fields.append((fname, ftype, flen, fdec))
        pos += 32
    rows = []
    for i in range(n):
        rec = raw[header_len + i * rec_len: header_len + (i + 1) * rec_len]
        off, row = 1, {}
        for fname, ftype, flen, fdec in fields:
            txt = rec[off:off + flen].decode("latin-1").replace("\0", " ").strip()
            off += flen
            if ftype in "NF":
                row[fname] = float(txt) if txt not in ("", "*" * len(txt)) else np.nan
            else:
                row[fname] = txt
        rows.append(row)
    return pd.DataFrame(rows, columns=[f[0] for f in fields])


def _ring_area(r):
    x, y = r[:, 0], r[:, 1]
    return 0.5 * float(np.dot(x[:-1], y[1:]) - np.dot(x[1:], y[:-1]))


def read_shp(name: str):
    """Attributes (.dbf) and polygons (.shp) of an ESRI shapefile.

    A shapefile record lists rings without saying which polygon each belongs
    to: clockwise rings are exteriors, counter-clockwise rings holes.
    """
    stem = name[:-4]
    for ext in (".shx", ".prj"):
        try:
            path(stem + ext)
        except OSError:
            pass
    raw = path(stem + ".shp").read_bytes()
    df = _read_dbf(path(stem + ".dbf"))
    pos, geoms = 100, []
    while pos < len(raw):
        length = struct.unpack_from(">I", raw, pos + 4)[0] * 2
        rec = raw[pos + 8: pos + 8 + length]
        pos += 8 + length
        kind = struct.unpack_from("<i", rec, 0)[0]
        if kind == 1:
            geoms.append(np.array(struct.unpack_from("<2d", rec, 4)))
            continue
        nparts, npts = struct.unpack_from("<2i", rec, 36)
        parts = list(struct.unpack_from(f"<{nparts}i", rec, 44)) + [npts]
        xy = np.frombuffer(rec, dtype="<f8", count=2 * npts, offset=44 + 4 * nparts).reshape(npts, 2)
        polys = []
        for a, b in zip(parts[:-1], parts[1:]):
            r = xy[a:b].copy()
            if _ring_area(r) <= 0 or not polys:   # clockwise: a new exterior
                polys.append([r])
            else:
                polys[-1].append(r)
        geoms.append(polys)
    return df, geoms


# ----------------------------------------------------------------------------
# Geometry
# ----------------------------------------------------------------------------

def _ring_centroid(r):
    x, y = r[:, 0], r[:, 1]
    cross = x[:-1] * y[1:] - x[1:] * y[:-1]
    a = 0.5 * cross.sum()
    if a == 0:
        return 0.0, r[:-1].mean(axis=0)
    cx = ((x[:-1] + x[1:]) * cross).sum() / (6 * a)
    cy = ((y[:-1] + y[1:]) * cross).sum() / (6 * a)
    return abs(a), np.array([cx, cy])


def centroid(geom):
    """Area-weighted centroid of a point, polygon or multipolygon (holes subtracted)."""
    if isinstance(geom, np.ndarray):
        return geom
    total, acc = 0.0, np.zeros(2)
    for poly in geom:
        for k, ring in enumerate(poly):
            a, c = _ring_centroid(ring)
            s = 1.0 if k == 0 else -1.0
            total += s * a
            acc += s * a * c
    return acc / total


def area(geom):
    return sum(abs(_ring_centroid(ring)[0]) * (1 if k == 0 else -1)
               for poly in geom for k, ring in enumerate(poly))


def centroids(geoms) -> np.ndarray:
    return np.vstack([centroid(g) for g in geoms])


def map_coords(geom, f):
    """Apply ``f(xy) -> xy`` to every vertex of a geometry."""
    if isinstance(geom, np.ndarray):
        return f(geom[None, :])[0]
    return [[f(ring) for ring in poly] for poly in geom]


R_WGS84 = 6378137.0


def to_web_mercator(lonlat: np.ndarray) -> np.ndarray:
    """EPSG:4326 -> EPSG:3857."""
    lon, lat = np.radians(lonlat[:, 0]), np.radians(lonlat[:, 1])
    return np.column_stack([R_WGS84 * lon, R_WGS84 * np.log(np.tan(np.pi / 4 + lat / 2))])


def _geodetic_to_cartesian(lat, lon, a, f):
    e2 = f * (2 - f)
    nu = a / np.sqrt(1 - e2 * np.sin(lat) ** 2)
    return (nu * np.cos(lat) * np.cos(lon), nu * np.cos(lat) * np.sin(lon),
            nu * (1 - e2) * np.sin(lat))


def _cartesian_to_geodetic(x, y, z, a, f):
    e2 = f * (2 - f)
    lon = np.arctan2(y, x)
    p = np.hypot(x, y)
    lat = np.arctan2(z, p * (1 - e2))
    for _ in range(10):
        nu = a / np.sqrt(1 - e2 * np.sin(lat) ** 2)
        lat = np.arctan2(z + e2 * nu * np.sin(lat), p)
    return lat, lon


def to_british_grid(lonlat: np.ndarray) -> np.ndarray:
    """EPSG:4326 -> EPSG:27700 (OSGB36 / British National Grid).

    WGS84 -> OSGB36 by the seven-parameter Helmert transformation (EPSG:1314,
    position-vector convention, as PROJ applies it without the OSTN15 grid),
    then the Ordnance Survey transverse Mercator on the Airy 1830 ellipsoid.
    """
    lat, lon = np.radians(lonlat[:, 1]), np.radians(lonlat[:, 0])
    x, y, z = _geodetic_to_cartesian(lat, lon, 6378137.0, 1 / 298.257223563)
    tx, ty, tz = -446.448, 125.157, -542.060
    s = 20.4894e-6
    sec = np.pi / (180 * 3600)
    rx, ry, rz = -0.1502 * sec, -0.2470 * sec, -0.8421 * sec
    x2 = tx + (1 + s) * x - rz * y + ry * z
    y2 = ty + rz * x + (1 + s) * y - rx * z
    z2 = tz - ry * x + rx * y + (1 + s) * z
    a, b = 6377563.396, 6356256.909
    lat, lon = _cartesian_to_geodetic(x2, y2, z2, a, 1 - b / a)
    # Transverse Mercator (Ordnance Survey formulae)
    f0, lat0, lon0, n0, e0 = 0.9996012717, np.radians(49), np.radians(-2), -100000.0, 400000.0
    e2 = 1 - b ** 2 / a ** 2
    n = (a - b) / (a + b)
    sl, cl, tl = np.sin(lat), np.cos(lat), np.tan(lat)
    nu = a * f0 / np.sqrt(1 - e2 * sl ** 2)
    rho = a * f0 * (1 - e2) / (1 - e2 * sl ** 2) ** 1.5
    eta2 = nu / rho - 1
    dl, sl0 = lat - lat0, lat + lat0
    m = b * f0 * ((1 + n + 1.25 * n ** 2 + 1.25 * n ** 3) * dl
                  - (3 * n + 3 * n ** 2 + 21 / 8 * n ** 3) * np.sin(dl) * np.cos(sl0)
                  + (15 / 8 * n ** 2 + 15 / 8 * n ** 3) * np.sin(2 * dl) * np.cos(2 * sl0)
                  - 35 / 24 * n ** 3 * np.sin(3 * dl) * np.cos(3 * sl0))
    i = m + n0
    ii = nu / 2 * sl * cl
    iii = nu / 24 * sl * cl ** 3 * (5 - tl ** 2 + 9 * eta2)
    iiia = nu / 720 * sl * cl ** 5 * (61 - 58 * tl ** 2 + tl ** 4)
    iv = nu * cl
    v = nu / 6 * cl ** 3 * (nu / rho - tl ** 2)
    vi = nu / 120 * cl ** 5 * (5 - 18 * tl ** 2 + tl ** 4 + 14 * eta2 - 58 * tl ** 2 * eta2)
    d = lon - lon0
    north = i + ii * d ** 2 + iii * d ** 4 + iiia * d ** 6
    east = e0 + iv * d + v * d ** 3 + vi * d ** 5
    return np.column_stack([east, north])


def to_california_albers(lonlat: np.ndarray) -> np.ndarray:
    """EPSG:4326 -> EPSG:3311 (NAD83 / California Albers; NAD83 taken as WGS84).

    Albers equal-area conic on GRS80 (Snyder 1987, eqs. 14-3 to 14-12):
    standard parallels 34 and 40.5 N, origin 0 N 120 W, false northing -4,000,000 m.
    """
    a, f = 6378137.0, 1 / 298.257222101
    e2 = f * (2 - f)
    e = np.sqrt(e2)

    def q(phi):
        s = np.sin(phi)
        return (1 - e2) * (s / (1 - e2 * s ** 2) - np.log((1 - e * s) / (1 + e * s)) / (2 * e))

    def m(phi):
        return np.cos(phi) / np.sqrt(1 - e2 * np.sin(phi) ** 2)

    p1, p2, p0, l0 = np.radians(34.0), np.radians(40.5), 0.0, np.radians(-120.0)
    n = (m(p1) ** 2 - m(p2) ** 2) / (q(p2) - q(p1))
    c = m(p1) ** 2 + n * q(p1)
    rho0 = a * np.sqrt(c - n * q(p0)) / n
    lon, lat = np.radians(lonlat[:, 0]), np.radians(lonlat[:, 1])
    rho = a * np.sqrt(c - n * q(lat)) / n
    theta = n * (lon - l0)
    return np.column_stack([rho * np.sin(theta), -4000000.0 + rho0 - rho * np.cos(theta)])


# ----------------------------------------------------------------------------
# Spatial weights
# ----------------------------------------------------------------------------

def _w(neighbors: dict, weights: dict | None = None, n: int | None = None) -> sp.W:
    ids = list(range(n if n is not None else len(neighbors)))
    if weights is None:
        weights = {i: [1.0] * len(neighbors[i]) for i in ids}
    return sp.W({i: list(neighbors[i]) for i in ids}, {i: list(weights[i]) for i in ids}, id_order=ids)


def knn(coords: np.ndarray, k: int) -> sp.W:
    """k nearest neighbours (binary), like ``libpysal.weights.KNN``.

    The query asks for k + 1 points and drops the point itself; a duplicate
    location may stand in its place, as in libpysal.
    """
    tree = cKDTree(coords)
    _, idx = tree.query(coords, k=k + 1)
    nb = {}
    for i, row in enumerate(idx):
        row = [int(j) for j in row if j != i]
        nb[i] = row[:k]
    return _w(nb)


def min_threshold_distance(coords: np.ndarray) -> float:
    """The largest nearest-neighbour distance (every unit keeps a neighbour).

    One pair lies exactly at this distance. Whether it counts as within the
    band would depend on the rounding of the machine, so the distance is
    raised by one part in 10^9.
    """
    d, _ = cKDTree(coords).query(coords, k=2)
    return float(d[:, 1].max()) * (1 + 1e-9)


def distance_band(coords: np.ndarray, threshold: float, binary: bool = True,
                  alpha: float = -1.0) -> sp.W:
    """Neighbours within ``threshold`` (inclusive), like ``libpysal.weights.DistanceBand``."""
    tree = cKDTree(coords)
    pairs = tree.query_ball_point(coords, r=threshold)
    nb, wt = {}, {}
    for i, js in enumerate(pairs):
        js = sorted(j for j in js if j != i)
        nb[i] = js
        if binary:
            wt[i] = [1.0] * len(js)
        else:
            d = np.linalg.norm(coords[js] - coords[i], axis=1)
            wt[i] = list(d ** alpha)
    return _w(nb, wt)


def contiguity(geoms, rook: bool = False, digits: int = 9) -> sp.W:
    """Queen (a shared vertex) or rook (a shared edge) contiguity.

    Vertices are matched after rounding to ``digits`` decimals; libpysal
    matches exact coordinates, which is the same thing for polygons cut from
    one coverage.
    """
    owners: dict = {}
    for i, g in enumerate(geoms):
        keys = set()
        for poly in g:
            for ring in poly:
                r = np.round(ring, digits)
                pts = [tuple(p) for p in r]
                if rook:
                    keys.update(tuple(sorted((pts[k], pts[k + 1]))) for k in range(len(pts) - 1)
                                if pts[k] != pts[k + 1])
                else:
                    keys.update(pts)
        for key in keys:
            owners.setdefault(key, []).append(i)
    nb = {i: set() for i in range(len(geoms))}
    for members in owners.values():
        if len(members) > 1:
            for a in members:
                nb[a].update(m for m in members if m != a)
    return _w({i: sorted(s) for i, s in nb.items()})


def block(regimes) -> sp.W:
    """Units in the same regime are neighbours (``libpysal.weights.block_weights``)."""
    regimes = np.asarray(regimes)
    nb = {i: [int(j) for j in np.flatnonzero(regimes == regimes[i]) if j != i]
          for i in range(len(regimes))}
    return _w(nb)


def union(*ws: sp.W) -> sp.W:
    n = ws[0].n
    nb = {i: sorted(set().union(*(set(w.neighbors[i]) for w in ws))) for i in range(n)}
    return _w(nb)


def dense(w: sp.W) -> np.ndarray:
    return np.asarray(w.sparse.todense(), dtype=float)


def row_standardize(w: sp.W) -> np.ndarray:
    m = dense(w)
    s = m.sum(axis=1, keepdims=True)
    return np.divide(m, s, out=np.zeros_like(m), where=s > 0)


def lag(w: sp.W, y, row: bool = True) -> np.ndarray:
    """The spatial lag W y (row-standardised W by default)."""
    s = w.sparse.tocsr().astype(float)
    y = np.asarray(y, dtype=float)
    if row:
        rs = np.asarray(s.sum(axis=1)).ravel()
        rs[rs == 0] = 1
        return (s @ y) / rs
    return s @ y


def cardinalities(w: sp.W) -> np.ndarray:
    return np.array([len(w.neighbors[i]) for i in range(w.n)])


# ----------------------------------------------------------------------------
# Hand-over to Stata
# ----------------------------------------------------------------------------

def export_w(w: sp.W, name: str) -> Path:
    """Write W as an edge list ``i,j,w`` (1-based) to ``$GDS_CACHE/stata/<name>.csv``."""
    STATA.mkdir(parents=True, exist_ok=True)
    coo = w.sparse.tocoo()
    out = STATA / f"{name}.csv"
    pd.DataFrame({"i": coo.row + 1, "j": coo.col + 1, "w": coo.data.astype(float)}).to_csv(
        out, index=False, float_format="%.17g")
    return out


def export_data(df: pd.DataFrame, name: str) -> Path:
    STATA.mkdir(parents=True, exist_ok=True)
    out = STATA / f"{name}.csv"
    df.to_csv(out, index=False, float_format="%.17g")
    return out


if __name__ == "__main__":
    for f in FILES:
        print(path(f))

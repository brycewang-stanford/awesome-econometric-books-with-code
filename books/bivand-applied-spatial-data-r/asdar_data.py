"""Load the data of Bivand, Pebesma and Gómez-Rubio, *Applied Spatial Data Analysis with R*
(2nd ed., Springer, 2013).

The book's site, https://asdar-book.org/, offers one zip "bundle" per chapter
with the data files and the R script of that chapter. The site is served from
the GitHub repository r-spatial/asdar-book.org; this module downloads the ten
second-edition bundles from that repository, at commit fcbb3cd (pinned
below), once into ``~/.cache/asdar-data`` (override with ``ASDAR_CACHE``) and
unpacks the data files into one folder per bundle (``hello``, ``cm``,
``vis``, ``die``, ``cm2``, ``std``, ``sppa``, ``geos``, ``lat``, ``dismap``).

A data set is named ``"<bundle>/<file>"``, e.g. ``"lat/NY8_utm18.shp"``.

- ``path(name)`` is the raw file, for every data set. Shapefiles, GeoTIFF
  rasters (``.tif``), the R objects saved by the authors (``.RData``: ``sp``
  classes) and the neighbour files (``.gal``, ``.GAL``, ``.GWT``) can only be
  used this way; reading their geometry would need geopandas/rasterio, which
  this repository does not depend on.
- ``read(name)`` returns a pandas DataFrame for the tables: text and CSV files,
  read as the chapter scripts read them; the attribute table (``.dbf``) of a
  shapefile; and ``cm/auckland_mapgen.dat``, the Auckland coastline as
  (line, x, y) rows.

Several examples use data from R packages (``meuse`` from sp, the North
Carolina SIDS data from maptools/spData, and others); those are not in the
bundles and are not downloaded here.

    python asdar_data.py     # downloads everything and lists the data sets
"""

from __future__ import annotations

import io
import os
import struct
import time
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd

COMMIT = "fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a"
BASE = f"https://raw.githubusercontent.com/r-spatial/asdar-book.org/{COMMIT}/docs/bundles2ed/"
CACHE = Path(os.environ.get("ASDAR_CACHE", Path.home() / ".cache" / "asdar-data"))

# bundle -> (chapter of the 2nd edition, data files in the bundle)
BUNDLES = {
    "hello": ("1 Hello World: Introducing Spatial Data", ["data1964al.xy"]),
    "cm": ("2 Classes for Spatial Data in R", [
        "CRAN051001a.txt", "seamap105_mod.csv", "auckland_mapgen.dat", "state.sat.data_mod.txt",
        "high.RData", "auck_el1.RData", "auck_el2.RData", "auck_gshhs.RData", "70042108.tif"]),
    "vis": ("3 Visualising Spatial Data", []),
    "die": ("4 Spatial Data Import and Export", [
        "scotland.dat", "scot.shp", "fires_120104.shp", "buildings.shp", "deaths.shp",
        "b_pump.shp", "nb_pump.shp", "70042108.tif", "osm_bergen_120105.tif", "sohoSG.tif",
        "geohub.RData", "getosm.RData", "RgoogleMaps.RData", "osmar.RData"]),
    "cm2": ("5 Further Methods for Handling Spatial Data", [
        "olinda1.shp", "stream.shp", "L7_ETM8s.tif", "L7_ETMs.tif", "olinda_dem_utm25s.tif"]),
    "std": ("6 Spatio-Temporal Data", ["ECDovelatlon.dat", "ECDoveBBS1986_2003.dat"]),
    "sppa": ("7 Spatial Point Pattern Analysis", ["spasthma.shp", "spbdry.shp", "spsrc.shp", "sproads.shp"]),
    "geos": ("8 Interpolation and Geostatistics", []),
    "lat": ("9 Modelling Areal Data", [
        "NY8_utm18.shp", "NY8cities.shp", "TCE.shp", "NY_nb.gal", "Sy_GeoDa1.GAL", "Sy_GeoDa4.GWT"]),
    "dismap": ("10 Disease Mapping", ["brainNM.RData"]),
}
SHAPE_PARTS = (".shp", ".shx", ".dbf", ".prj")
TABLES = (".txt", ".csv", ".dat", ".xy", ".shp")


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=600) as r:
                return r.read()
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError("unreachable")


def _fetch_bundle(bundle: str) -> None:
    dest = CACHE / bundle
    marker = dest / ".done"
    if marker.exists():
        return
    dest.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(io.BytesIO(_download(f"{BASE}{bundle}_bundle.zip"))) as z:
        for member in z.namelist():
            name = Path(member).name
            if member.endswith("/") or name.endswith(".R") or name == "run.log":
                continue
            (dest / name).write_bytes(z.read(member))
    marker.touch()


def fetch_all() -> None:
    for bundle in BUNDLES:
        _fetch_bundle(bundle)


def names() -> list[str]:
    return [f"{b}/{f}" for b, (_, files) in BUNDLES.items() for f in files]


def path(name: str) -> Path:
    bundle, _, file = name.partition("/")
    if bundle not in BUNDLES or file not in BUNDLES[bundle][1]:
        raise KeyError(f"{name!r} is not a data set; see names()")
    _fetch_bundle(bundle)
    return CACHE / bundle / file


def _read_dbf(p: Path) -> pd.DataFrame:
    """The attribute table of a shapefile (dBase III), as R's readOGR reads it."""
    raw = p.read_bytes()
    nrec, hlen, rlen = struct.unpack("<IHH", raw[4:12])
    fields = []
    for off in range(32, hlen - 1, 32):
        if raw[off] == 0x0D:
            break
        fname = raw[off:off + 11].split(b"\0")[0].decode("latin-1")
        fields.append((fname, chr(raw[off + 11]), raw[off + 16], raw[off + 17]))
    rows = []
    for i in range(nrec):
        rec = raw[hlen + i * rlen: hlen + (i + 1) * rlen]
        if rec[:1] == b"*":       # deleted record
            continue
        pos, row = 1, []
        for _, ftype, flen, _ in fields:
            val = rec[pos:pos + flen].decode("latin-1").strip()
            pos += flen
            if ftype in "NF":
                val = float(val) if val and not set(val) <= {"*"} else float("nan")
            elif ftype == "L":
                val = {"T": True, "Y": True, "F": False, "N": False}.get(val.upper()[:1])
            row.append(val)
        rows.append(row)
    df = pd.DataFrame(rows, columns=[f[0] for f in fields])
    for fname, ftype, _, dec in fields:   # integer fields stay integers, as in R
        if ftype == "N" and dec == 0 and df[fname].notna().all():
            df[fname] = df[fname].astype("int64")
    return df


def _read_mapgen(p: Path) -> pd.DataFrame:
    rows, line = [], 0
    for text in p.read_text().splitlines():
        if text.startswith("#"):
            line += 1
        elif text.strip() and text.strip() != "END":
            x, y = text.split()
            rows.append((line, float(x), float(y)))
    return pd.DataFrame(rows, columns=["line", "x", "y"])


def read(name: str) -> pd.DataFrame:
    p = path(name)
    if p.suffix not in TABLES:
        raise TypeError(f"{name} is a {p.suffix} file, not a table: use path({name!r})")
    if p.suffix == ".shp":
        return _read_dbf(p.with_suffix(".dbf"))
    file = p.name
    if file == "auckland_mapgen.dat":
        return _read_mapgen(p)
    if file == "seamap105_mod.csv":
        return pd.read_csv(p)
    if file == "CRAN051001a.txt":
        return pd.read_csv(p, sep=r"\s+", encoding="latin-1")
    if file == "state.sat.data_mod.txt":          # read.table(row.names=5, header=TRUE)
        return pd.read_csv(p, sep=r"\s+")
    if file == "scotland.dat":                    # read.table(skip=1)
        return pd.read_csv(p, sep=r"\s+", skiprows=1, header=None,
                           names=[f"V{j}" for j in range(1, 7)])
    df = pd.read_csv(p, sep=r"\s+", header=None)  # read.table(header=FALSE)
    df.columns = [f"V{j + 1}" for j in range(df.shape[1])]
    return df


if __name__ == "__main__":
    fetch_all()
    for name in names():
        if path(name).suffix in TABLES:
            print(f"{name:30s} {read(name).shape}")
        else:
            print(f"{name:30s} file only ({path(name).stat().st_size / 1e6:.1f} MB)")
    print(f"data in {CACHE}")

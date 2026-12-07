# Bivand, Pebesma and Gómez-Rubio, *Applied Spatial Data Analysis with R* — data and original code

<img src="cover.jpg" alt="Cover of Applied Spatial Data Analysis with R" width="180" align="right">

Roger S. Bivand, Edzer Pebesma and Virgilio Gómez-Rubio, *Applied Spatial
Data Analysis with R* (2nd ed., Springer, 2013).
<https://link.springer.com/book/10.1007/978-1-4614-7618-4> · book site:
<https://asdar-book.org/>

**Status: groundwork only.** The book's data and the authors' code are in
place; the StatsPAI version of its examples and the check against Stata 18
are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python asdar_data.py     # downloads the data once into ~/.cache/asdar-data
```

```python
from asdar_data import read, path
ny8 = read("lat/NY8_utm18.shp")   # the attribute table of the NY leukemia tracts
tif = path("cm/70042108.tif")     # a raster: the file only
```

The book's site offers one zip bundle of data per chapter. It is served from
the GitHub repository
[r-spatial/asdar-book.org](https://github.com/r-spatial/asdar-book.org);
[`asdar_data.py`](asdar_data.py) downloads the ten second-edition bundles
from it, pinned to commit `fcbb3cd`, and unpacks them into one folder per
chapter. Total download: about 10 MB (25 MB unpacked). A data set is named
`"<bundle>/<file>"`; `names()` lists all 42.

What `read()` returns:

- text and CSV files: a DataFrame, read as the chapter scripts read them;
- shapefiles (`.shp`): the attribute table (`.dbf`), read by a small dBase
  reader in the module (checked against R's `foreign::read.dbf` on
  `NY8_utm18`);
- `cm/auckland_mapgen.dat`: the Auckland coastline as (line, x, y) rows.

Geometry, rasters (`.tif`), the authors' saved R objects (`.RData`, `sp`
classes) and neighbour files (`.gal`, `.GAL`, `.GWT`) are files only: use
`path()`. Reading them would need geopandas/rasterio, which this repository
does not depend on yet.

| Bundle | Chapter | Data |
|---|---|---|
| `hello` | 1 Hello World | `data1964al.xy` (volcanoes, 263 × 2) |
| `cm` | 2 Classes for spatial data | CRAN mirrors, sea turtle track, Auckland coastline (MapGen), SAT scores; `.RData` grids and lines; an Auckland DEM (`.tif`) |
| `vis` | 3 Visualising spatial data | none (uses R package data) |
| `die` | 4 Import and export | Scottish lip cancer, Snow's cholera map (deaths, pumps, buildings), European forest fires (EFFIS); rasters and saved web-map objects |
| `cm2` | 5 Further methods | Olinda census tracts and streams; Landsat and DEM rasters |
| `std` | 6 Spatio-temporal data | Eurasian collared dove, BBS 1986–2003 (253 × 18) and sites |
| `sppa` | 7 Point pattern analysis | North Derbyshire asthma case–control points, boundary, pollution sources, roads |
| `geos` | 8 Interpolation and geostatistics | none (uses `meuse` from sp) |
| `lat` | 9 Modelling areal data | NY leukemia tracts (281 × 17), cities, TCE sites, neighbour lists |
| `dismap` | 10 Disease mapping | `brainNM.RData` (brain cancer in New Mexico, space-time `sp` object) |

## Original code

[`original/`](original/), 23 files: for each chapter the verbatim book script
(`<chapter>.R`) and the authors' updated and simplified one
(`<chapter>_mod.R`), plus `die_snow.R`, `dismap_INLA.R`, `dismap_WinBUGS.R`
and `m1m2.R`. No licence stated.

## Gaps

- Several chapters use data from R packages (`meuse` from sp, the North
  Carolina SIDS data from maptools/spData, and others); those are not in the
  bundles and not downloaded.
- Most of the book is spatial classes, plotting and I/O; the econometric parts
  (spatial autoregressive models, Chapter 9; disease mapping, Chapter 10) are
  what a StatsPAI version could check against Stata's `spregress`, using
  weights built from the shapefiles, which needs a geometry reader.
- `rdata` cannot convert `dismap/brainNM.RData` (an `sp` object).

# Bivand, Pebesma and Gómez-Rubio, *Applied Spatial Data Analysis with R* — in StatsPAI

<img src="cover.jpg" alt="Cover of Applied Spatial Data Analysis with R" width="180" align="right">

Roger S. Bivand, Edzer Pebesma and Virgilio Gómez-Rubio, *Applied Spatial
Data Analysis with R* (2nd ed., Springer, 2013).
<https://link.springer.com/book/10.1007/978-1-4614-7618-4> · book site:
<https://asdar-book.org/>

The book is mostly about R's spatial classes, input/output and maps. This
port takes the parts that estimate something — all of Chapter 9 (areal
data: neighbour weights, Moran's I, spatial regression on the New York
leukaemia tracts) and the few estimates of Chapters 4 and 7 — re-runs them
with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checks
them against Stata 18, one number at a time.

**Parity with Stata: 50 of 57 results identical, 3 within 1e-2, 2 differ
(both explained: a StatsPAI null-deviance problem and a different GM
estimator), 2 Monte Carlo p-values within their simulation error.** Full
report: [`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in
Chinese):
[`StatsPAI问题汇总-bivand-applied-spatial-data-r-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-bivand-applied-spatial-data-r-done.md).

## Run it

```bash
pip install statspai jupytext
python asdar_data.py           # downloads the book's data once
python ch09_areal_data.py      # or open notebooks/ch09_areal_data.ipynb
```

The scripts write the tables and weights matrices that the Stata reference
runs read to `~/.cache/asdar-data/stata` (or `$ASDAR_CACHE/stata`): run a
script before its do-file in [`stata/`](stata/) (`cd stata; stata -b do
ch09.do`). [`asdarfit.py`](asdarfit.py) holds the small helpers: a GeoDa
`.gal` reader, `subset.nb`, dense weights, spdep's S0/S1/S2.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 4 | [Import and export: the SMR of Scottish lip cancer](ch04_import_export.py) | [ipynb](notebooks/ch04_import_export.ipynb) | [do](stata/ch04.do) | 2/2 ✅ |
| 7 | [Point patterns: the asthma logistic regressions](ch07_point_patterns.py) | [ipynb](notebooks/ch07_point_patterns.ipynb) | [do](stata/ch07.do) | 2/2 ✅ |
| 9 | [Modelling areal data](ch09_areal_data.py) | [ipynb](notebooks/ch09_areal_data.ipynb) | [do](stata/ch09.do) | 46 ✅ · 3 ⚠️ · 2 ❌ · 2 🎲 |

Chapters 1–3, 5 and 6 (spatial classes, plotting, raster and vector
operations, spatio-temporal classes) estimate nothing. Chapter 8
(geostatistics) uses `meuse` from the sp package and Chapter 10 (disease
mapping) the North Carolina SIDS data from spData; neither is in the book's
data bundles, and kriging, INLA and WinBUGS have no StatsPAI or Stata
counterpart, so neither chapter is covered (Chapter 10's planned stub was
left out: it would have had no example).

What the differences are:

- ❌ `ex9_30b_dev`: **StatsPAI difference** — the residual deviance of the
  Poisson GLM matches (353.3506), but `sp.glm` computes the null deviance
  from `mean(y)` and ignores the offset `log(POP8)`: 544.146 against 428.255
  in Stata and in R's `glm` (an intercept with the offset).
- ❌ `ex9_27_gmerr_lambda`, ⚠️ `ex9_27_gmerr`: different estimators.
  `sp.sem_gmm` is the Kelejian–Prucha (1999) GM estimator of the book's
  `GMerrorsar` and equals it (λ = 0.19391, coefficients to 1e-6); Stata's
  `spregress, gs2sls errorlag()` is the Drukker–Prucha–Raciborski GS2SLS
  (λ = 0.22004). StatsPAI 1.47.0 gives λ no standard error (NaN; fixed in
  the unreleased version).
- ⚠️ `ex9_26_gmlag`, `ex9_26_gmlag_rho`: estimates identical; standard
  errors larger by √(n/(n−k)) = 1.009 because `sp.sar_gmm` divides σ² by
  n − k, as the book's `stsls` does, and Stata by n.
- 🎲 `ex9_5_moran_mc`, `ex9_7_eb_moran_p`: permutation p-values; each
  program draws its own permutations.

How the check was made, where it needed care:

| Book (R) | StatsPAI | Stata reference | Why |
|---|---|---|---|
| `read.gal("NY_nb.gal")` | `asdarfit.read_gal` → `sp.W(nb)` | the same weights as an edge list, `spmatrix spfrommata, normalize(none)` | StatsPAI has no `.gal` reader; Stata normalises spectrally by default |
| `moran.test`, `sp.correlogram`, `localmoran`, `lm.morantest`, `lm.LMtests` | `sp.moran`, `sp.moran_local`, `sp.moran_residuals`, `sp.lm_tests` | Mata closed forms (Cliff–Ord moments, Anselin et al. 1996) in [`stata/asdar_setup.do`](stata/asdar_setup.do) | Stata has no Moran test on a given matrix besides `estat moran` after `regress` |
| `localmoran` with `style="C"` | `sp.moran_local` with weights `n/S0` | Mata, spdep's scaling `n zᵢ(Wz)ᵢ / z'z` | esda scales by `n − 1`; with C weights the two agree |
| `EBImoran.mc`, `sp.correlogram`, the constant-risk bootstrap and `I_CR` | Marshall's EB rates, lag orders by shortest path, `sp.moran` per draw | the same Poisson draws, read from CSV | StatsPAI has no EB rates, correlogram or constant-risk local Moran |
| `vcovHC(type="HC4")` | `sp.regress(robust="hc4")` | Mata HC4 posted with `ereturn post` | Stata has no HC4 |
| `spautolm`, `errorsarlm`, `lagsarlm`, `type="mixed"` | `sp.sem`, `sp.sar`, `sp.sdm` (`row_normalize=False`) | `spregress, ml`; standard errors from the analytical information matrix at Stata's estimates | Stata reports observed-information (OIM) standard errors, 1–6% away from the analytical ones the book and StatsPAI report (Stata's own are in the log) |
| `errorsarlm(etype="emixed")` | `sp.sdem` | `spregress, ml errorlag() ivarlag()` | `sp.sdem` reports OIM standard errors, as Stata; the book's λ s.e. is the analytical 0.0875 (StatsPAI and Stata 0.0922) |
| `bptest.Sarlm` | `n·R²` of the squared lag-model residuals on X, `sp.regress` | Mata | no StatsPAI function |

**The book's numbers.** The data and the neighbour list are the book's
own, so the deterministic results reproduce the printed values (for example
`nylag`: ρ = 0.22518, log likelihood −274.85; `bptest.Sarlm` 7.7009). The
examples that draw random numbers (the simulated variables on Syracuse,
permutation and bootstrap tests) use NumPy draws that Stata reads from CSV.
The book's `spautolm` reports λ's standard error from a numerical Hessian
(0.0172, as Stata's OIM); `sp.sem` and `errorsarlm` report the analytical
0.0162.

Not covered (no StatsPAI counterpart; listed in the notes on StatsPAI):
the weighted SAR, CAR and SMA models of `spautolm`; the APLE statistic;
saddlepoint and exact Moran tests; the GAMs with `s(x, y)`; McSpatial's
`sarml` and `qregspiv`; `MCMCsamp`; `pgirmess::correlog`; the
empirical-Bayes smooth of Chapter 4 (`DCluster::empbaysmooth`; the SMR and
the Poisson probability map are NumPy/SciPy, as StatsPAI has no
disease-mapping function); the point-pattern methods of Chapter 7 (K and G
functions, envelopes, kernel intensity and relative risk, `ppm`,
`splancs::tribble`); all maps and plots. Chapter 7's second logit
(`ex7_2b_glm_param`) is not in the book: it is the parametric part of the
book's GAM without `s(x1, x2)`, a check of the covariate recodes.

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

- The `meuse` (Chapter 8) and North Carolina SIDS (Chapter 10) data come
  from R packages and are not in the bundles; `dismap/brainNM.RData` (an
  `sp` object) cannot be converted by `rdata`.
- `read()` gives the attribute tables of shapefiles, not their geometry.
  Chapter 9 needs none (the tract centroids are in the table, `Xshift`,
  `Yshift`); the asthma point coordinates of Chapter 7 are only in the
  geometry.

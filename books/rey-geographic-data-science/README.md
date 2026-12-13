# Rey, Arribas-Bel and Wolf, *Geographic Data Science with Python* — in StatsPAI

<img src="cover.jpg" alt="Cover of Geographic Data Science with Python" width="180" align="right">

Sergio J. Rey, Dani Arribas-Bel and Levi John Wolf,
[*Geographic Data Science with Python*](https://geographicdata.science/book/)
(CRC Press, 2023; free online). The book's code uses geopandas, libpysal,
esda, spreg, inequality and scikit-learn. Here the chapters with spatial
statistics are redone with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.51.1): 40 of 42 results identical; 1 more is a permutation
p-value within Monte Carlo error, and 1 differs by a documented convention
(the local Moran scale, 3e-3).**
Compared: spatial lags, join counts, Moran's I and its moments, Geary's C,
Getis–Ord G, local Moran and local G statistics, Gini and Theil indices,
the Theil decomposition and the spatial Gini, Moran's I of regression residuals and the LM tests,
OLS with fixed effects and regimes, the Chow test, SLX, and the spatial lag
and error models by GMM and ML; also contiguity matrices that Stata builds
itself from a shapefile, and distance-based features that Stata recomputes
from the coordinates. Full report: [`parity/PARITY.md`](parity/PARITY.md).

The original code the chapters follow is in [`original/`](original/), copied
unchanged; its [`README.md`](original/README.md) names the sources and the
licence, and each chapter script links the files it follows.

## Run it

```bash
pip install statspai jupytext
python gds_data.py                  # downloads the data once (about 15 MB)
python ch11_regression.py           # or open notebooks/ch11_regression.ipynb
```

**Where the data come from.** The book's data are in the `data/` folder of
[github.com/gdsbook/book](https://github.com/gdsbook/book).
[`gds_data.py`](gds_data.py) downloads the files from a fixed commit of that
repository into `~/.cache/gds-data` (or `$GDS_CACHE`).

**Without geopandas and libpysal.** Neither is in this repository's
requirements, and StatsPAI's `sp.queen_weights` / `sp.rook_weights` need
geopandas. `gds_data.py` therefore parses GeoJSON, GeoPackage (SQLite + WKB)
and shapefiles with the standard library, computes area-weighted polygon
centroids, projects to Web Mercator, British National Grid (with PROJ's
Helmert datum shift) and California Albers, and builds queen and rook
contiguity from shared vertices and edges. The nearest-neighbour,
distance-band and kernel weights come from `sp.knn_weights`,
`sp.distance_band` and `sp.kernel_weights`.

**One W for both programs.** Each chapter script writes its data and its
weights (as an edge list) to `<cache>/stata/`; the do-files in
[`stata/`](stata/) read them, so StatsPAI and Stata compute every statistic
on the identical matrix. Run a chapter script before its do-file. Stata
computes the statistics itself: `regress`, `areg`, `ttest`, `test`,
`spregress` (GS2SLS and ML), `spmatrix create contiguity`, and Mata for the
statistics Stata has no command for (Moran, Geary, Getis–Ord, join counts,
local statistics, LM tests, inequality indices), in
[`stata/gds_setup.do`](stata/gds_setup.do).

## Chapters

| Ch. | Topic | Results | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 4 | [Spatial weights](ch04_spatial_weights.py) | contiguity on a grid, San Diego tracts (queen, rook, kNN, kernel, distance band, union), Mexican states; Stata builds its own queen and rook matrices from the shapefile | [ipynb](notebooks/ch04_spatial_weights.ipynb) | [do](stata/ch04.do) | 3/3 ✅ |
| 6 | [Global spatial autocorrelation](ch06_spatial_autocorrelation.py) | Brexit vote: spatial lag, join counts, Moran plot, Moran's I, residual Moran test, Geary's C, Getis–Ord G | [ipynb](notebooks/ch06_spatial_autocorrelation.ipynb) | [do](stata/ch06.do) | 8/9 ✅ · 1 🎲 |
| 7 | [Local spatial autocorrelation](ch07_local_autocorrelation.py) | LISA, cluster labels, local G and G* | [ipynb](notebooks/ch07_local_autocorrelation.ipynb) | [do](stata/ch07.do) | 2/3 ✅ · 1 ⚠️ |
| 8 | [Point pattern analysis](ch08_point_pattern_analysis.py) | Tokyo photographs: centrography, quadrat test, G function | [ipynb](notebooks/ch08_point_pattern_analysis.ipynb) | — | run only |
| 9 | [Spatial inequality dynamics](ch09_spatial_inequality.py) | US county incomes 1969–2017: Gini, Theil, Moran's I by year, Theil between and within regions, spatial Gini | [ipynb](notebooks/ch09_spatial_inequality.ipynb) | [do](stata/ch09.do) | 6/6 ✅ |
| 10 | [Clustering and regionalization](ch10_clustering_and_regionalization.py) | Moran's I of the clustering variables; k-means and Ward clusters (run only) | [ipynb](notebooks/ch10_clustering_and_regionalization.ipynb) | [do](stata/ch10.do) | 1/1 ✅ |
| 11 | [Spatial regression](ch11_regression.py) | Airbnb prices: OLS, residual Moran and LM tests, fixed effects, regimes and Chow test, SLX, spatial error and lag models by GMM and ML | [ipynb](notebooks/ch11_regression.ipynb) | [do](stata/ch11.do) | 17/17 ✅ |
| 12 | [Spatial feature engineering](ch12_feature_engineering.py) | points of interest within 500 m, distance-band averages of neighbouring listings | [ipynb](notebooks/ch12_feature_engineering.ipynb) | [do](stata/ch12.do) | 3/3 ✅ |

Not ported: Chapters 1–3 (geographic thinking, computational tools,
spatial data) and 5 (choropleth classification) have no statistics to
compare; raster sections (São Paulo, population and elevation GeoTIFFs)
need `rioxarray`; the spatially constrained regionalization, DBSCAN and the
k-nearest-neighbour regression of Chapter 12 need scikit-learn, and the
H3 areal interpolation needs `tobler`.

## What differs, and why

* **Local Moran scale (Ch. 7, 1 ⚠️).** `sp.moran_local` divides by
  $\sum z^2/n$ (Anselin 1995, spdep); the book's esda and the Stata
  reference divide by $\sum z^2/(n-1)$, a factor (n − 1)/n = 0.99737.
* **Options that StatsPAI 1.48.0 needs to match the book.**
  `sp.sem_gmm(robust="het", method="gs2sls")` (Arraiz et al. 2010, as
  `spreg.GM_Error_Het` and `spregress, gs2sls heteroskedastic`),
  `sp.sar_gmm(sig2n_k=False)` (σ² divided by n), `vce="oim"` on `sp.sar` /
  `sp.sem` (`spregress, ml`), `sp.inequality_index("gini",
  gini="population")` (the plug-in Gini of the book) and
  `sp.spatial_gini(x, w)` for the spatial Gini decomposition (Stata: a Mata
  sum over neighbouring pairs). `sp.getis_ord_g` now reports the analytic
  variance.
* Geary's z: `sp.geary` reports $(E[C] - C)/\mathrm{sd}$ (spdep), esda the
  opposite sign; the Stata reference follows StatsPAI.

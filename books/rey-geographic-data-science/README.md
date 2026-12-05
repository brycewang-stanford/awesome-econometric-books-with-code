# Rey, Arribas-Bel and Wolf, *Geographic Data Science with Python* — in StatsPAI

<img src="cover.jpg" alt="Cover of Geographic Data Science with Python" width="180" align="right">

Sergio J. Rey, Dani Arribas-Bel and Levi John Wolf,
[*Geographic Data Science with Python*](https://geographicdata.science/book/)
(CRC Press, 2023; free online). The book's code uses geopandas, libpysal,
esda, spreg, inequality and scikit-learn. Here the chapters with spatial
statistics are redone with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata: 29 of 41 results identical; 1 more is a permutation
p-value within Monte Carlo error, 4 differ by a documented convention or a
degrees-of-freedom factor (≤ 3e-3), and 7 differ.** The 7 are StatsPAI's
spatial error and lag models fitted by maximum likelihood on 6,110
observations, its heteroskedastic GMM spatial error model, and the variance
of its Getis–Ord G (details below and in the notes on StatsPAI).
Compared: spatial lags, join counts, Moran's I and its moments, Geary's C,
Getis–Ord G, local Moran and local G statistics, Gini and Theil indices and
the Theil decomposition, Moran's I of regression residuals and the LM tests,
OLS with fixed effects and regimes, the Chow test, SLX, and the spatial lag
and error models by GMM and ML; also contiguity matrices that Stata builds
itself from a shapefile, and distance-based features that Stata recomputes
from the coordinates. Full report: [`parity/PARITY.md`](parity/PARITY.md);
notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-rey-geographic-data-science-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-rey-geographic-data-science-done.md).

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
| 6 | [Global spatial autocorrelation](ch06_spatial_autocorrelation.py) | Brexit vote: spatial lag, join counts, Moran plot, Moran's I, residual Moran test, Geary's C, Getis–Ord G | [ipynb](notebooks/ch06_spatial_autocorrelation.ipynb) | [do](stata/ch06.do) | 7/9 ✅ · 1 🎲 · 1 ❌ |
| 7 | [Local spatial autocorrelation](ch07_local_autocorrelation.py) | LISA, cluster labels, local G and G* | [ipynb](notebooks/ch07_local_autocorrelation.ipynb) | [do](stata/ch07.do) | 2/3 ✅ · 1 ⚠️ |
| 8 | [Point pattern analysis](ch08_point_pattern_analysis.py) | Tokyo photographs: centrography, quadrat test, G function | [ipynb](notebooks/ch08_point_pattern_analysis.ipynb) | — | run only |
| 9 | [Spatial inequality dynamics](ch09_spatial_inequality.py) | US county incomes 1969–2017: Gini, Theil, Moran's I by year, Theil between and within regions, spatial Gini | [ipynb](notebooks/ch09_spatial_inequality.ipynb) | [do](stata/ch09.do) | 4/5 ✅ · 1 ⚠️ |
| 10 | [Clustering and regionalization](ch10_clustering_and_regionalization.py) | Moran's I of the clustering variables; k-means and Ward clusters (run only) | [ipynb](notebooks/ch10_clustering_and_regionalization.ipynb) | [do](stata/ch10.do) | 1/1 ✅ |
| 11 | [Spatial regression](ch11_regression.py) | Airbnb prices: OLS, residual Moran and LM tests, fixed effects, regimes and Chow test, SLX, spatial error and lag models by GMM and ML | [ipynb](notebooks/ch11_regression.ipynb) | [do](stata/ch11.do) | 9/17 ✅ · 2 ⚠️ · 6 ❌ |
| 12 | [Spatial feature engineering](ch12_feature_engineering.py) | points of interest within 500 m, distance-band averages of neighbouring listings | [ipynb](notebooks/ch12_feature_engineering.ipynb) | [do](stata/ch12.do) | 3/3 ✅ |

Not ported: Chapters 1–3 (geographic thinking, computational tools,
spatial data) and 5 (choropleth classification) have no statistics to
compare; raster sections (São Paulo, population and elevation GeoTIFFs)
need `rioxarray`; the spatially constrained regionalization, DBSCAN and the
k-nearest-neighbour regression of Chapter 12 need scikit-learn, and the
H3 areal interpolation needs `tobler`.

## What differs, and why

* **Spatial lag and error models by maximum likelihood (Ch. 11, 6 ❌).** With
  n = 6,110 > 5,000, `sp.sar` and `sp.sem` replace the exact
  log-determinant by a stochastic approximation, without a warning: ρ is
  0.36232 against the exact maximum 0.36207 (Stata, and a sparse-LU check),
  λ 0.64321 against 0.64142, and the large-n path has no
  information-matrix standard errors (s.e. of ρ 0.0011 against 0.0132).
  Below 5,000 observations the exact path keeps only the real parts of the
  eigenvalues of W, which are complex for non-symmetric weights such as
  kNN, so it is not exact either (a simulated example is in the notes).
* **Heteroskedastic GMM spatial error model (Ch. 11, 2 ❌).**
  `sp.sem_gmm(robust="het")` estimates λ with Kelejian and Prucha's (1999)
  homoskedastic moments in one step, not with the heteroskedasticity-robust
  moments of Arraiz et al. (2010) that `spreg.GM_Error_Het` and Stata's
  `spregress, gs2sls heteroskedastic` use: λ 0.565 against 0.644.
* **Getis–Ord G variance (Ch. 6, 1 ❌).** `sp.getis_ord_g` reports the variance of its
  permutation draws as the variance; Stata (and esda) use the analytic one.
  G itself agrees.
* **Conventions and a degrees-of-freedom factor (4 ⚠️).** `sp.moran_local` scales by $\sum z^2/n$ (Anselin,
  spdep), esda by $\sum z^2/(n-1)$; `sp.inequality_index("gini")` is the
  bias-corrected Gini, the book's the plug-in Gini; `sp.sar_gmm` divides
  σ² by n − k, Stata and spreg by n, so its standard errors are 1.001 times
  larger (2 ⚠️: the coefficients and ρ).
* Geary's z: `sp.geary` reports $(E[C] - C)/\mathrm{sd}$ (spdep), esda the
  opposite sign; the Stata reference follows StatsPAI.

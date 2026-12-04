# ---
# jupyter:
#   jupytext:
#     formats: py:percent,ipynb
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 6 — Global Spatial Autocorrelation
#
# Rey, Arribas-Bel and Wolf, *Geographic Data Science with Python*,
# [Chapter 6](https://geographicdata.science/book/notebooks/06_spatial_autocorrelation.html):
# the share of the Leave vote in the 2016 Brexit referendum across 380 local
# authority districts, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch06.do`](stata/ch06.do).
#
# The book reads the districts with geopandas and builds the weights with
# libpysal; neither is in this repository's requirements, so `gds_data`
# parses the GeoJSON, projects it to Web Mercator (EPSG:3857) and British
# National Grid (EPSG:27700) and computes the polygon centroids by hand. The
# weights themselves come from `sp.knn_weights` and `sp.distance_band`. Each W is written to the
# data cache, and `stata/ch06.do` reads the same W, so the two programs
# compute every statistic on identical weights.
#
# Original code for this chapter:
# [`06_spatial_autocorrelation.qmd`](original/notebooks/06_spatial_autocorrelation.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats

import gds_data as gd
from gdsfit import nums

# %% [markdown]
# ## Data

# %%
ref = pd.read_csv(gd.path("brexit/brexit_vote.csv"), index_col="Area_Code")
lads, geoms = gd.read_geojson("brexit/local_authority_districts.geojson")
lads["geometry"] = geoms
db = (lads.set_index("lad16cd")
          .join(ref[["Pct_Leave"]])[["objectid", "lad16nm", "Pct_Leave", "geometry"]]
          .dropna())
# EPSG:4326 -> EPSG:3857, as db.to_crs(epsg=3857)
db["geometry"] = [gd.map_coords(g, gd.to_web_mercator) for g in db["geometry"]]
xy = gd.centroids(db["geometry"])
print(db.shape)
db.drop(columns="geometry").head()

# %% [markdown]
# ## Spatial lag
#
# `weights.KNN.from_dataframe(db, k=8)` uses the polygon centroids;
# `w.transform = "R"` row-standardises it.

# %%
w = sp.knn_weights(xy, k=8)
assert all(sorted(w.neighbors[i]) == sorted(gd.knn(xy, 8).neighbors[i]) for i in range(w.n))
W = gd.row_standardize(w)
wr = sp.W({i: list(np.flatnonzero(W[i])) for i in range(w.n)},
          {i: list(W[i][W[i] > 0]) for i in range(w.n)}, id_order=list(range(w.n)))
db["Pct_Leave_lag"] = W @ db["Pct_Leave"].to_numpy()
sec6_2_lag = nums(**{
    "E08000012": db.loc["E08000012", "Pct_Leave_lag"],
    "S12000019": db.loc["S12000019", "Pct_Leave_lag"],
})
db.loc[["E08000012", "S12000019"], ["Pct_Leave", "Pct_Leave_lag"]]

# %%
gd.export_data(db[["Pct_Leave"]].reset_index(), "brexit")
gd.export_w(w, "brexit_knn8")

# %% [markdown]
# ## Binary case: join counts
#
# The book switches `w` back to binary weights (`w.transform = "O"`) and
# counts the joins of districts that voted Leave (`Pct_Leave > 50`).

# %%
db["Leave"] = (db["Pct_Leave"] > 50).astype(int)
jc = sp.join_counts(db["Leave"].to_numpy(), w, permutations=999, seed=12345)
sec6_3_joins = nums(bb=jc["BB"], ww=jc["WW"], bw=jc["BW"],
                    J=jc["BB"] + jc["WW"] + jc["BW"])
print({k: jc[k] for k in ("BB", "WW", "BW")}, "J =", jc["BB"] + jc["WW"] + jc["BW"])
print("mean_bb (permutations):", jc["sims_BB"].mean(), " p_sim_bb:", jc["p_sim_BB"])

# %% [markdown]
# ## Continuous case: Moran plot and Moran's I
#
# The slope of the standardised spatial lag on the standardised variable is
# Moran's I.

# %%
db["Pct_Leave_std"] = (db["Pct_Leave"] - db["Pct_Leave"].mean()) / db["Pct_Leave"].std()
db["Pct_Leave_lag_std"] = W @ db["Pct_Leave_std"].to_numpy()
sec6_4_moran_plot = sp.regress("Pct_Leave_lag_std ~ Pct_Leave_std", data=db)
sec6_4_moran_plot.summary()

# %%
fig, ax = plt.subplots(figsize=(6, 6))
ax.scatter(db["Pct_Leave_std"], db["Pct_Leave_lag_std"], s=8)
b = sec6_4_moran_plot.params
grid = np.linspace(db["Pct_Leave_std"].min(), db["Pct_Leave_std"].max(), 2)
ax.plot(grid, b["Intercept"] + b["Pct_Leave_std"] * grid, color="red")
ax.axvline(0, c="k", alpha=0.5)
ax.axhline(0, c="k", alpha=0.5)
ax.set_xlabel("Pct_Leave_std")
ax.set_ylabel("Pct_Leave_lag_std")
plt.show()

# %%
moran = sp.moran(db["Pct_Leave"].to_numpy(), wr, permutations=999, seed=12345)
print(moran.summary())
sec6_4_moran = nums(I=moran.value, EI=moran.expectation, VI=moran.variance, z=moran.z_score)
sec6_4_moran_psim = moran.p_sim

# %% [markdown]
# `variance` is the randomisation variance (esda's `VI_rand`).
#
# The same statistic as a test of the residuals of a regression on a
# constant, Cliff and Ord's version that Stata's `estat moran` reports.

# %%
resid = db["Pct_Leave"].to_numpy() - db["Pct_Leave"].mean()
I_res, p_res = sp.moran_residuals(resid, wr, row_normalize=False, X=np.ones((len(db), 1)))
sec6_4_moran_test = nums(chi2=stats.norm.isf(p_res / 2) ** 2, p=p_res)
print(I_res, p_res)

# %% [markdown]
# ## Geary's C
#
# `sp.geary` reports $z = (E[C] - C)/\mathrm{sd}$, as `spdep::geary.test`:
# positive for positive autocorrelation. `esda.Geary`, which the book uses,
# reports $(C - E[C])/\mathrm{sd}$, the same number with the opposite sign.

# %%
geary = sp.geary(db["Pct_Leave"].to_numpy(), wr, permutations=999, seed=12345)
print(geary.summary())
sec6_4_geary = nums(C=geary.value, VC=geary.variance, z=geary.z_score)

# %% [markdown]
# ## Getis and Ord's G
#
# The book projects the districts to British National Grid, takes the
# centroids and keeps every pair closer than the smallest distance at which
# every district has a neighbour (binary weights).

# %%
lonlat_geoms = (lads.set_index("lad16cd").loc[db.index, "geometry"])
xy_osgb = gd.centroids([gd.map_coords(g, gd.to_british_grid) for g in lonlat_geoms])
min_thr = gd.min_threshold_distance(xy_osgb)
w_db = sp.distance_band(xy_osgb, min_thr)
print("threshold (m):", min_thr, " mean neighbours:", gd.cardinalities(w_db).mean())
gd.export_w(w_db, "brexit_band")

# %%
gao = sp.getis_ord_g(db["Pct_Leave"].to_numpy(), w_db, permutations=999, seed=12345)
print(gao.summary())
sec6_5_getis = nums(G=gao.value, EG=gao.expectation)
sec6_5_getis_var = nums(VG=gao.variance, z=gao.z_score)
print("Getis & Ord G: %.3f | Pseudo P-value: %.3f" % (gao.value, gao.p_sim))

# %%
PARITY_MC = {"sec6_4_moran_psim": 999}
PARITY_NOTES = {
    "sec6_5_getis_var": "sp.getis_ord_g reports the variance of its permutation draws (and a z built on it) "
                        "as `variance`/`z_score`; Stata computes the analytic variance of Getis and Ord (1992), "
                        "as esda's VG/z_norm; G and E[G] agree (sec6_5_getis)",
}

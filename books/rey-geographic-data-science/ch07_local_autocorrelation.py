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
# # Chapter 7 — Local Spatial Autocorrelation
#
# Rey, Arribas-Bel and Wolf, *Geographic Data Science with Python*,
# [Chapter 7](https://geographicdata.science/book/notebooks/07_local_autocorrelation.html):
# local Moran's I (LISA) and the Getis–Ord local statistics of the Leave
# vote, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch07.do`](stata/ch07.do).
#
# The data and the 8-nearest-neighbour weights are those of Chapter 6
# (`gds_data` replaces geopandas and libpysal). The last section of the
# book's chapter, local statistics on a population raster of Sao Paulo, needs
# `rioxarray` and a 39 MB GeoTIFF and is not ported.
#
# Original code for this chapter:
# [`07_local_autocorrelation.qmd`](original/notebooks/07_local_autocorrelation.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import gds_data as gd
from gdsfit import nums

# %%
ref = pd.read_csv(gd.path("brexit/brexit_vote.csv"), index_col="Area_Code")
lads, geoms = gd.read_geojson("brexit/local_authority_districts.geojson")
lads["geometry"] = geoms
db = (lads.set_index("lad16cd")
          .join(ref[["Pct_Leave"]])[["objectid", "lad16nm", "Pct_Leave", "geometry"]]
          .dropna())
db["geometry"] = [gd.map_coords(g, gd.to_web_mercator) for g in db["geometry"]]
xy = gd.centroids(db["geometry"])

w = sp.knn_weights(xy, k=8)            # binary
W = gd.row_standardize(w)              # w.transform = "R"
wr = sp.W({i: list(np.flatnonzero(W[i])) for i in range(w.n)},
          {i: list(W[i][W[i] > 0]) for i in range(w.n)}, id_order=list(range(w.n)))
gd.export_data(db[["Pct_Leave"]].reset_index(), "brexit")
gd.export_w(w, "brexit_knn8")

# %% [markdown]
# ## Moran scatterplot quadrants

# %%
db["Pct_Leave_std"] = db["Pct_Leave"] - db["Pct_Leave"].mean()
db["w_Pct_Leave_std"] = W @ db["Pct_Leave_std"].to_numpy()
fig, ax = plt.subplots(figsize=(6, 6))
ax.scatter(db["Pct_Leave_std"], db["w_Pct_Leave_std"], s=8)
ax.axvline(0, c="k", alpha=0.5)
ax.axhline(0, c="k", alpha=0.5)
for x, y, t in [(20, 5, "HH"), (12, -11, "HL"), (-20, 8, "LH"), (-25, -11, "LL")]:
    ax.text(x, y, t, fontsize=25, c="r")
plt.show()

# %% [markdown]
# ## Local Moran's I
#
# `sp.moran_local` scales $I_i = z_i (Wz)_i / m_2$ with $m_2 = \sum z^2 / n$,
# as Anselin (1995) and `spdep::localmoran` do; `esda.Moran_Local`, which the
# book uses, divides by $\sum z^2 / (n - 1)$. The two differ by the factor
# $(n-1)/n$; the Stata reference follows the book.

# %%
lisa = sp.moran_local(db["Pct_Leave"].to_numpy(), wr, permutations=999, seed=12345)
db["Is"] = lisa["Is"]
z, lz = db["Pct_Leave_std"], db["w_Pct_Leave_std"]
db["q"] = np.select([(z > 0) & (lz > 0), (z <= 0) & (lz > 0), (z <= 0) & (lz <= 0)],
                    [1, 2, 3], 4)       # esda: 1 HH, 2 LH, 3 LL, 4 HL
show = ["E08000012", "S12000019", "E06000001", "E09000001", "W06000015"]
sec7_3_lisa = nums(**{c: db.loc[c, "Is"] for c in show},
                   min=db["Is"].min(), max=db["Is"].max())
db.loc[show, ["lad16nm", "Pct_Leave", "Is", "q"]]

# %%
fig, ax = plt.subplots(figsize=(6, 3))
ax.hist(db["Is"], bins=40)
ax.set_xlabel("local Moran's I")
plt.show()

# %% [markdown]
# Significance at the 5% level from 999 conditional permutations, and the
# cluster labels of the significant districts.

# %%
sig = 1 * (lisa["p_sim"] < 0.05)
labels = pd.Series(sig * db["q"].to_numpy(), index=db.index).map(
    {0: "Non-Significant", 1: "HH", 2: "LH", 3: "LL", 4: "HL"})
print("share significant: %.1f%%" % (100 * sig.mean()))
labels.value_counts()

# %% [markdown]
# ## Getis and Ord's local statistics
#
# `sp.getis_ord_local` returns the standardised statistics (z-values) of
# Ord and Getis (1995). The book's `esda.G_Local` uses the row-standardised
# `w`; with eight neighbours for every district the z-values are those of
# the binary weights, which StatsPAI and Stata use here. $G_i^*$ counts each
# district in its own neighbourhood.

# %%
go_i = sp.getis_ord_local(db["Pct_Leave"].to_numpy(), w, star=False, permutations=0)
go_i_star = sp.getis_ord_local(db["Pct_Leave"].to_numpy(), w, star=True, permutations=0)
db["Gi_z"], db["Gi_star_z"] = go_i["z"], go_i_star["z"]
sec7_4_gi = nums(**{c: db.loc[c, "Gi_z"] for c in show},
                 min=db["Gi_z"].min(), max=db["Gi_z"].max())
sec7_4_gi_star = nums(**{c: db.loc[c, "Gi_star_z"] for c in show},
                      min=db["Gi_star_z"].min(), max=db["Gi_star_z"].max())
db.loc[show, ["lad16nm", "Gi_z", "Gi_star_z"]]

# %%
print("hot spots (z > 1.96):", (db["Gi_star_z"] > 1.96).sum(),
      " cold spots (z < -1.96):", (db["Gi_star_z"] < -1.96).sum())

# %%
PARITY_NOTES = {
    "sec7_3_lisa": "convention: sp.moran_local divides by sum(z^2)/n (Anselin 1995, spdep); the book's "
                   "esda and the Stata reference by sum(z^2)/(n-1), a factor (n-1)/n = 0.99737",
}

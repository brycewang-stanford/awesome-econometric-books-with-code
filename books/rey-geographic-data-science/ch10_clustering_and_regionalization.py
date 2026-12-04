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
# # Chapter 10 — Clustering and Regionalization
#
# Rey, Arribas-Bel and Wolf, *Geographic Data Science with Python*,
# [Chapter 10](https://geographicdata.science/book/notebooks/10_clustering_and_regionalization.html):
# nine socio-economic variables of the 628 census tracts of San Diego, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch10.do`](stata/ch10.do).
#
# The Moran's I of each clustering variable (queen contiguity) is compared
# with Stata. The clusterings themselves are run only: the book uses
# scikit-learn's `KMeans` and `AgglomerativeClustering`, which are not in this
# repository's requirements, so SciPy's `kmeans2` and Ward linkage stand in.
# k-means starts from random centres, so its clusters depend on the seed in
# any program. The spatially constrained Ward regionalization
# (`AgglomerativeClustering(connectivity=w.sparse)`) has no SciPy
# counterpart and is not ported.
#
# Original code for this chapter:
# [`10_clustering_and_regionalization.qmd`](original/notebooks/10_clustering_and_regionalization.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.cluster.vq import kmeans2

import gds_data as gd
from gdsfit import nums

# %%
db, geoms = gd.read_gpkg("sandiego/sandiego_tracts.gpkg")
cluster_variables = [
    "median_house_value", "pct_white", "pct_rented", "pct_hh_female", "pct_bachelor",
    "median_no_rooms", "income_gini", "median_age", "tt_work",
]
db[cluster_variables] = db[cluster_variables].astype(float)
db[cluster_variables].describe().T

# %% [markdown]
# ## Spatial autocorrelation of the clustering variables
#
# Queen contiguity, row-standardised. Tract 103 has no contiguous neighbour
# (an island); its row of W is zero.

# %%
w = gd.contiguity(geoms)
W = gd.row_standardize(w)
wr = sp.W({i: list(np.flatnonzero(W[i])) for i in range(w.n)},
          {i: list(W[i][W[i] > 0]) for i in range(w.n)}, id_order=list(range(w.n)))
print("islands:", np.flatnonzero(gd.cardinalities(w) == 0).tolist())
mi = {v: sp.moran(db[v].to_numpy(), wr, permutations=999, seed=12345) for v in cluster_variables}
mi_results = pd.DataFrame({"Moran's I": {v: m.value for v, m in mi.items()},
                           "P-value": {v: m.p_sim for v, m in mi.items()}})
sec10_2_moran = nums(**{v: m.value for v, m in mi.items()})
mi_results

# %%
gd.export_data(db[["GEOID"] + cluster_variables], "sd_tracts")
gd.export_w(w, "sd_queen")

# %% [markdown]
# ## Geodemographic clusters
#
# `robust_scale`: each variable minus its median, over its interquartile
# range.

# %%
X = db[cluster_variables]
q1, q3 = X.quantile(0.25), X.quantile(0.75)
db_scaled = ((X - X.median()) / (q3 - q1)).to_numpy()

# %%
_, k5 = kmeans2(db_scaled, 5, minit="++", seed=1234)
db["k5cls"] = k5
print(db["k5cls"].value_counts().sort_index().to_dict())
db.groupby("k5cls")[cluster_variables].mean().T.round(2)

# %%
db["ward5"] = fcluster(linkage(db_scaled, method="ward"), t=5, criterion="maxclust")
print(db["ward5"].value_counts().sort_index().to_dict())
db.groupby("ward5")[cluster_variables].mean().T.round(2)

# %%
xy = gd.centroids(geoms)
fig, axs = plt.subplots(1, 2, figsize=(12, 6))
for ax, col in zip(axs, ["k5cls", "ward5"]):
    ax.scatter(xy[:, 0], xy[:, 1], c=db[col], cmap="Set2", s=12)
    ax.set_title(col)
    ax.set_axis_off()
plt.show()

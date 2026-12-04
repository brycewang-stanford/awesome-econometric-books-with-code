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
# # Chapter 4 — Spatial Weights
#
# Rey, Arribas-Bel and Wolf, *Geographic Data Science with Python*,
# [Chapter 4](https://geographicdata.science/book/notebooks/04_spatial_weights.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# The book builds every weights matrix with libpysal from geopandas data.
# Neither package is in this repository's requirements: `gds_data` builds
# contiguity (shared vertices or edges) and block weights from the parsed
# geometries, and `sp.knn_weights`, `sp.distance_band` and
# `sp.kernel_weights` the nearest-neighbour, distance-band and kernel weights (`sp.queen_weights` and
# `sp.rook_weights` need geopandas).
#
# The comparison with Stata is on the Mexican states, the one data set of
# the chapter that comes as a shapefile: `spshape2dta` and
# `spmatrix create contiguity` build Stata's own queen and rook matrices from
# it, independently of the Python code. The raster section (São Paulo,
# `rioxarray`) and the Texas shapefile on the sphere are not ported.
#
# Original code for this chapter:
# [`04_spatial_weights.qmd`](original/notebooks/04_spatial_weights.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import gds_data as gd
from gdsfit import nums


def summary(w):
    card = gd.cardinalities(w)
    return pd.Series({"n": w.n, "links": card.sum(), "min": card.min(), "mean": card.mean(),
                      "max": card.max(), "pct_nonzero": 100 * card.sum() / w.n ** 2,
                      "islands": int((card == 0).sum())})


# %% [markdown]
# ## Contiguity weights on a 3 x 3 grid

# %%
polys = [[[np.array([(x, y), (x + 1, y), (x + 1, y + 1), (x, y + 1), (x, y)], dtype=float)]]
         for y in range(3) for x in range(3)]
ids = ["P-%s" % str(i).zfill(2) for i in range(9)]
wr = gd.contiguity(polys, rook=True)
wq = gd.contiguity(polys)
print("rook :", {ids[i]: [ids[j] for j in wr.neighbors[i]] for i in range(9)})
print("queen:", {ids[i]: [ids[j] for j in wq.neighbors[i]] for i in range(9)})
pd.DataFrame(gd.dense(wr).astype(int), index=ids, columns=ids)

# %%
print("rook nonzero:", gd.cardinalities(wr).sum(), " queen cardinalities:", gd.cardinalities(wq).tolist())
print("queen s0:", gd.dense(wq).sum(), " pct_nonzero:", summary(wq)["pct_nonzero"])

# %% [markdown]
# ## San Diego census tracts
#
# The tracts come in Web Mercator (EPSG:3857), so distances are in metres.

# %%
sd, sd_geoms = gd.read_gpkg("sandiego/sandiego_tracts.gpkg")
sd_xy = gd.centroids(sd_geoms)
w_queen = gd.contiguity(sd_geoms)
w_rook = gd.contiguity(sd_geoms, rook=True)
wk4 = sp.knn_weights(sd_xy, k=4)
pd.DataFrame({"queen": summary(w_queen), "rook": summary(w_rook), "knn4": summary(wk4)})

# %%
fig, axs = plt.subplots(1, 2, figsize=(10, 3))
for ax, (name, w) in zip(axs, [("queen", w_queen), ("rook", w_rook)]):
    s = pd.Series(gd.cardinalities(w))
    s.plot.hist(bins=s.unique().shape[0], ax=ax, title=name)
plt.show()

# %% [markdown]
# ### Distance bands and kernels on the grid
#
# Binary and inverse-distance bands of 1.5 around the centre cell, and
# libpysal's default `Kernel`: triangular, with a fixed bandwidth equal to the
# largest distance from a cell to its second nearest neighbour (here 1).

# %%
grid_xy = gd.centroids(polys)
w_bdb = sp.distance_band(grid_xy, 1.5, binary=True)
w_hy = sp.distance_band(grid_xy, 1.5, binary=False)
print("binary:", gd.dense(w_bdb)[4].round(4), "\ninverse distance:", gd.dense(w_hy)[4].round(4))
w_kernel = sp.kernel_weights(grid_xy, bandwidth=1.0000001, kernel="triangular", fixed=True)
print("triangular kernel, cell 4:", gd.dense(w_kernel)[4])  # 1 - 1/1.0000001 at distance 1

# %% [markdown]
# An adaptive kernel on the tracts with `sub_30` (bandwidth: the distance to
# the 15th nearest neighbour).

# %%
sub_30 = np.flatnonzero(sd["sub_30"].astype(bool).to_numpy())
w_adaptive = sp.kernel_weights(sd_xy[sub_30], bandwidth=15, kernel="gaussian", fixed=False)
print(len(sub_30), "tracts; mean neighbours:", gd.cardinalities(w_adaptive).mean())

# %% [markdown]
# ### Block weights and set operations
#
# Tract 103 has no contiguous neighbour; the union of rook contiguity and
# the nearest neighbour connects it.

# %%
print("islands (queen):", np.flatnonzero(gd.cardinalities(w_queen) == 0).tolist())
wk1 = sp.knn_weights(sd_xy, k=1)
print("nearest neighbour of 103:", wk1.neighbors[103])
w_fixed_sets = gd.union(w_rook, wk1)
print("islands after the union:", int((gd.cardinalities(w_fixed_sets) == 0).sum()))

# %% [markdown]
# ## Mexican states
#
# Queen contiguity, four nearest neighbours, blocks of the INEGI regions and
# the union of blocks and contiguity.

# %%
mx, mx_geoms = gd.read_shp("mexico/mexicojoin.shp")
mx_queen = gd.contiguity(mx_geoms)
mx_rook = gd.contiguity(mx_geoms, rook=True)
mx_knn4 = sp.knn_weights(gd.centroids(mx_geoms), k=4)
mx_bw = gd.block(mx["INEGI2"].to_numpy())
mx_union = gd.union(mx_bw, mx_queen)
table = pd.DataFrame({"queen": summary(mx_queen), "rook": summary(mx_rook), "knn4": summary(mx_knn4),
                      "block": summary(mx_bw), "block + queen": summary(mx_union)})
sec4_5_mx_queen = nums(links=table.loc["links", "queen"], min=table.loc["min", "queen"],
                       mean=table.loc["mean", "queen"], max=table.loc["max", "queen"])
sec4_5_mx_rook = nums(links=table.loc["links", "rook"], min=table.loc["min", "rook"],
                      mean=table.loc["mean", "rook"], max=table.loc["max", "rook"])
table

# %% [markdown]
# Moran's I of 1940 GDP per capita with the row-standardised queen weights,
# a statistic Stata computes with its own contiguity matrix.

# %%
Wmx = gd.row_standardize(mx_queen)
mxr = sp.W({i: list(np.flatnonzero(Wmx[i])) for i in range(mx_queen.n)},
           {i: list(Wmx[i][Wmx[i] > 0]) for i in range(mx_queen.n)}, id_order=list(range(mx_queen.n)))
m = sp.moran(mx["PCGDP1940"].to_numpy(), mxr, permutations=0)
sec4_5_mx_moran = nums(I=m.value, z=m.z_score)
print(m.summary())

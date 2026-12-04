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
# # Chapter 8 — Point Pattern Analysis (run only)
#
# Rey, Arribas-Bel and Wolf, *Geographic Data Science with Python*,
# [Chapter 8](https://geographicdata.science/book/notebooks/08_point_pattern_analysis.html):
# 10,000 geotagged Flickr photographs of Tokyo.
#
# The book uses `pointpats`, which is not in this repository's requirements,
# and StatsPAI has no point-pattern functions; nor does Stata. This chapter
# is therefore run only, with NumPy and SciPy: centrography (mean centre,
# Euclidean median, standard distance), the quadrat test of complete spatial
# randomness and the nearest-neighbour distance function G against a
# simulated Poisson pattern. Nothing is compared with Stata. Not ported:
# the minimum bounding shapes, the alpha shape and DBSCAN (scikit-learn).
#
# Original code for this chapter:
# [`08_point_pattern_analysis.qmd`](original/notebooks/08_point_pattern_analysis.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize
from scipy.spatial import cKDTree

import gds_data as gd

# %%
db = pd.read_csv(gd.path("tokyo/tokyo_clean.csv"))
xy = db[["x", "y"]].to_numpy()       # Web Mercator metres, as in the book
db.head()

# %% [markdown]
# ## Centrography

# %%
mean_center = xy.mean(axis=0)
med_center = minimize(lambda c: np.linalg.norm(xy - c, axis=1).sum(), mean_center,
                      method="Nelder-Mead", options={"xatol": 1e-6, "fatol": 1e-6}).x
std_distance = np.sqrt(((xy - mean_center) ** 2).sum(axis=1).mean())
print("mean centre:", mean_center, "\nEuclidean median:", med_center, "\nstandard distance:", std_distance)

# %%
fig, ax = plt.subplots(figsize=(8, 8))
ax.hexbin(xy[:, 0], xy[:, 1], gridsize=50, cmap="viridis_r", mincnt=1)
ax.scatter(*mean_center, color="red", marker="x", s=80, label="Mean centre")
ax.scatter(*med_center, color="limegreen", marker="o", s=60, label="Median centre")
ax.add_patch(plt.Circle(mean_center, std_distance, fill=False, color="k"))
ax.legend()
ax.set_axis_off()
plt.show()

# %% [markdown]
# ## Quadrat test of complete spatial randomness
#
# Counts in a 3 x 3 grid over the bounding box against equal expected
# counts (`pointpats.QStatistic` default).

# %%
counts, _, _ = np.histogram2d(xy[:, 0], xy[:, 1], bins=3)
chi2, p = stats.chisquare(counts.ravel())
print(counts.astype(int), "\nchi2 = %.1f, p = %.3g" % (chi2, p))

# %% [markdown]
# ## Nearest-neighbour distances: the G function
#
# The share of points whose nearest neighbour is within distance d, for the
# photographs and for a Poisson pattern of the same size in the same box.

# %%
rng = np.random.default_rng(12345)
lo, hi = xy.min(axis=0), xy.max(axis=0)
pois = lo + (hi - lo) * rng.random(xy.shape)
d_obs = cKDTree(xy).query(xy, k=2)[0][:, 1]
d_poi = cKDTree(pois).query(pois, k=2)[0][:, 1]
grid = np.linspace(0, 400, 81)
G_obs = [(d_obs <= d).mean() for d in grid]
G_poi = [(d_poi <= d).mean() for d in grid]
fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(grid, G_obs, label="photographs")
ax.plot(grid, G_poi, label="Poisson")
ax.set_xlabel("distance (m)")
ax.set_ylabel("G(d)")
ax.legend()
plt.show()

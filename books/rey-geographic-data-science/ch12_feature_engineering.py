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
# # Chapter 12 — Spatial Feature Engineering
#
# Rey, Arribas-Bel and Wolf, *Geographic Data Science with Python*,
# [Chapter 12](https://geographicdata.science/book/notebooks/12_feature_engineering.html):
# features of the San Diego Airbnb listings built from their surroundings.
# Stata reference: [`stata/ch12.do`](stata/ch12.do).
#
# Only the deterministic map-matching features are ported: the number of
# restaurants and bars (OpenStreetMap points of interest) within 500 m of
# each listing, and the average number of bedrooms of the listings within
# 500 m and between 500 m and 1 km. They are distances and averages, not
# StatsPAI estimators: `gds_data` computes them with SciPy, and Stata
# recomputes them from the projected coordinates with its own distance
# matrix. Not ported: the elevation raster (`rasterio`, a 39 MB GeoTIFF),
# areal interpolation onto an H3 grid (`tobler`), k-nearest-neighbour
# regression and clustering features (scikit-learn, outside the
# requirements).
#
# Original code for this chapter:
# [`12_feature_engineering.qmd`](original/notebooks/12_feature_engineering.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

import gds_data as gd
from gdsfit import nums

# %% [markdown]
# ## Data, in California Albers (EPSG:3311, metres)

# %%
airbnbs, geoms = gd.read_geojson("airbnb/regression_db.geojson")
pois, poi_geoms = gd.read_gpkg("cache/sd_pois.gpkg")
xy = gd.to_california_albers(np.vstack(geoms))
pxy = gd.centroids([gd.map_coords(g, gd.to_california_albers) for g in poi_geoms])
print("POIs mapped as polygons:", sum(not isinstance(g, np.ndarray) for g in poi_geoms))
print(len(airbnbs), "listings;", pois.groupby("amenity").amenity.count().to_dict())

# %% [markdown]
# ## Counting points of interest within 500 m
#
# The book buffers each listing by 500 m and joins the points that fall in
# the buffer; a buffer is a 64-sided polygon, so a point within a few
# centimetres of the 500 m circle may fall on either side. Here the count is
# the exact number of points at a distance of at most 500 m, and the few
# points of interest mapped as buildings (polygons) count by their centroid
# where the book's join counts any overlap.

# %%
airbnbs["poi_count"] = [len(js) for js in cKDTree(pxy).query_ball_point(xy, r=500)]
sec12_2_poi = nums(sum=airbnbs["poi_count"].sum(), mean=airbnbs["poi_count"].mean(),
                   max=airbnbs["poi_count"].max(), zero=(airbnbs["poi_count"] == 0).sum())
airbnbs["poi_count"].describe()

# %%
fig, ax = plt.subplots(figsize=(6, 6))
sc = ax.scatter(xy[:, 0], xy[:, 1], c=airbnbs["poi_count"], s=2, cmap="viridis")
fig.colorbar(sc, ax=ax, shrink=0.6)
ax.set_axis_off()
plt.show()

# %% [markdown]
# ## Spatial summary features: neighbouring listings
#
# A 500 m distance band (`weights.DistanceBand(..., threshold=500)`),
# row-standardised; a listing with no neighbour gets a lag of 0, as in
# libpysal. The ring between 500 m and 1 km is the 1 km band minus the
# 500 m band (`w_difference`). Some listings have hundreds of neighbours
# within 1 km, so the lags are sums over the list of pairs rather than a
# weights object.

# %%
tree = cKDTree(xy)
pairs = tree.sparse_distance_matrix(tree, 1000, output_type="ndarray")
pairs = pairs[pairs["i"] != pairs["j"]]
n = len(xy)
beds = airbnbs["bedrooms"].to_numpy(float)
near = pairs["v"] <= 500
card = np.bincount(pairs["i"][near], minlength=n)
ring_card = np.bincount(pairs["i"][~near], minlength=n)
sum5 = np.bincount(pairs["i"][near], weights=beds[pairs["j"][near]], minlength=n)
sumr = np.bincount(pairs["i"][~near], weights=beds[pairs["j"][~near]], minlength=n)
airbnbs["avg_bedrooms_500"] = np.divide(sum5, card, out=np.zeros(n), where=card > 0)
airbnbs["avg_bedrooms_500_1k"] = np.divide(sumr, ring_card, out=np.zeros(n), where=ring_card > 0)
sec12_3_band = nums(links=card.sum(), max=card.max(), islands=(card == 0).sum(),
                    ring_links=ring_card.sum())
sec12_3_avg = nums(mean_500=airbnbs["avg_bedrooms_500"].mean(),
                   mean_500_1k=airbnbs["avg_bedrooms_500_1k"].mean(),
                   l0=airbnbs.loc[0, "avg_bedrooms_500"], l1=airbnbs.loc[1, "avg_bedrooms_500"],
                   l2=airbnbs.loc[2, "avg_bedrooms_500"])
airbnbs[["bedrooms", "avg_bedrooms_500", "avg_bedrooms_500_1k"]].head()

# %%
fig, ax = plt.subplots(figsize=(5, 4))
ax.scatter(airbnbs["bedrooms"], airbnbs["avg_bedrooms_500"], s=3, alpha=0.3)
ax.set_xlabel("Number of bedrooms")
ax.set_ylabel("Average of nearby\nlistings' bedrooms")
plt.show()

# %% [markdown]
# The most common number of bedrooms among the neighbours
# (`weights.lag_categorical`), cross-tabulated with the listing's own; ties
# go to the smallest value here.

# %%
nb = pd.DataFrame({"i": pairs["i"][near], "b": beds[pairs["j"][near]]})
counts = nb.groupby(["i", "b"]).size().rename("k").reset_index()
top = counts.sort_values(["i", "k", "b"], ascending=[True, False, True]).drop_duplicates("i")
local_mode = pd.Series(top["b"].to_numpy(), index=top["i"]).reindex(range(n))
pd.crosstab(airbnbs["bedrooms"], local_mode, colnames=["nearby"])

# %%
gd.export_data(pd.DataFrame({"x": xy[:, 0], "y": xy[:, 1], "bedrooms": airbnbs["bedrooms"]}),
               "airbnb_albers")
gd.export_data(pd.DataFrame({"x": pxy[:, 0], "y": pxy[:, 1]}), "pois_albers")

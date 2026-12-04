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
# # Chapter 4 — Time series features
#
# *Forecasting: Principles and Practice, the Pythonic Way*, Chapter 4, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# | Book (tsfeatures) | Stata | StatsPAI |
# |---|---|---|
# | `tsf.acf_features` | `corrgram` of x, Δx, Δ²x | `sp.ts_features(y, 4)` |
# | `tsf.pacf_features` | Yule–Walker PACF (`pacf.ado`, `yw`) | `sp.ts_features(y, 4)` |
# | `tsf.stl_features` | — | `sp.ts_features(y, 4)` (run only) |
#
# The book computes the features of all 304 quarterly tourism series; the
# first ten series (in the book's order) are compared here. The ACF
# features are the first autocorrelation and the sum of squares of the
# first ten, for the series and its first and second differences, plus the
# autocorrelation at the seasonal lag; the PACF features are sums of squares
# of the first five partial autocorrelations and the seasonal PACF.
#
# **Left out.** The STL-based features (trend and seasonal strength,
# spikiness, peaks), the other features of `all_features` (Hurst, entropy,
# ARCH, Holt–Winters parameters), which have no Stata counterpart and are
# shown run-only, and the PCA of the feature matrix.
#
# Original code for this chapter: [`04-features.py`](original/04-features.py)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import fp_data
from fpfit import scalars

# %%
tourism = fp_data.read("aus_tourism", parse_dates=["ds"])
ids = tourism["unique_id"].drop_duplicates().iloc[:10].tolist()
first = tourism.loc[tourism["unique_id"].isin(ids)].copy()
first["g"] = first["unique_id"].map({u: i + 1 for i, u in enumerate(ids)})
fp_data.save("ch04_tourism", first[["g", "ds", "y"]])

acf_names = ["x_acf1", "x_acf10", "diff1_acf1", "diff1_acf10", "diff2_acf1", "diff2_acf10", "seas_acf1"]
pacf_names = ["x_pacf5", "diff1x_pacf5", "diff2x_pacf5", "seas_pacf"]
features = {u: sp.ts_features(first.loc[first["unique_id"] == u, "y"].to_numpy(), 4) for u in ids}
table = pd.DataFrame(features).T
sec4_2_acf_features = scalars(**{f"g{i + 1}_{k}": table.loc[u, k] for i, u in enumerate(ids) for k in acf_names})
sec4_3_pacf_features = scalars(**{f"g{i + 1}_{k}": table.loc[u, k] for i, u in enumerate(ids) for k in pacf_names})
table[acf_names].round(3)

# %% [markdown]
# ## 4.3 STL features (run only)

# %%
table[["trend", "seasonal_strength", "spike", "linearity", "curvature", "peak", "trough"]].round(3)

# %%
fig, ax = plt.subplots()
ax.scatter(table["trend"], table["seasonal_strength"])
ax.set(xlabel="Trend strength", ylabel="Seasonal strength", title="First ten tourism series")
plt.show()

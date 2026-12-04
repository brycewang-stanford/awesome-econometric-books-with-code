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
# # Project 6 — Measuring management practices
#
# CORE Econ, *Doing Economics*, Empirical Project 6, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# The World Management Survey's manufacturing firms (Bloom, Sadun and Van
# Reenen). Part 6.1: average management scores (overall, monitoring,
# targets, incentives) by country and the countries' ranks; the
# distribution of Chile's scores. Part 6.2: means, standard deviations and
# 95% error bars for five countries, and the overall score by ownership and
# firm size in Brazil, Canada and the United States.
#
# Original code for this chapter:
# [`empirical_project_6.ipynb`](original/empirical_project_6.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import ce_data
from cefit import Fit, gstat, scalars, series

df = pd.read_csv(ce_data.path("AMP_graph_manufacturing.csv")).iloc[:, :-2]
df.head()

# %% [markdown]
# ## 6.1 Management scores by country
#
# Number of firms and mean scores per country (alphabetical order), and
# each country's rank on each score (1 the highest, ties averaged).

# %%
scores = ["management", "monitor", "target", "people"]
sec6_1_obs = gstat(df, "management", "country", "count")
parts = [gstat(df, v, "country", "mean", f"{v}_") for v in scores]
sec6_1_means = Fit(pd.concat([p.params for p in parts]), pd.concat([p.std_errors for p in parts]))
table_mean = df.groupby("country")[scores].mean()
ranks = table_mean.rank(ascending=False)
sec6_1_ranks = series(ranks.to_numpy(), "r")
table_mean.assign(rank=ranks["management"]).sort_values("management", ascending=False).round(2).head()

# %% [markdown]
# Chile: the number of firms with overall scores in (0, 0.2], (0.2, 0.4],
# …, (4.6, 4.8] (the book's `pd.cut` with `np.arange(0, 5, 0.2)`).

# %%
chile = pd.cut(df.loc[df["country"] == "Chile", "management"], bins=np.arange(0, 5, 0.2))
sec6_1_chile_hist = series(chile.value_counts(sort=False).to_numpy(), "n")
chile.value_counts(sort=False).head(8)

# %% [markdown]
# ## 6.2 Comparing countries
#
# Mean and standard deviation of the overall score, the number of firms and
# the book's error bar, 1.96 × sqrt(sd² / (n − 1)), for Brazil, Chile,
# Germany, the United Kingdom and the United States (alphabetical order),
# from `sp.sumstats`.

# %%
five = df.loc[df["country"].isin(["Chile", "United States", "Brazil", "Germany", "UK"])]
s = sp.sumstats(five, vars=["management"], by="country", stats=["n", "mean", "sd"], output="numeric")
b = {}
for j, c in enumerate(sorted(five["country"].unique()), 1):
    m, sd, n = (float(s.loc["management", (c, k)]) for k in ("Mean", "Std. Dev.", "N"))
    b.update({f"mean{j}": m, f"sd{j}": sd, f"n{j}": n, f"err{j}": 1.96 * np.sqrt(sd**2 / (n - 1))})
sec6_2_five = Fit(pd.Series(b), pd.Series(0.0, index=list(b)))
s

# %% [markdown]
# Firms are "larger" when log employment exceeds 5.8. Mean, standard
# deviation and number of firms by country (Brazil, Canada, United States),
# ownership type and size; a group with one firm has no standard deviation.
# The book's `pd.Categorical(lemp_firm > 5.8)` would count a missing size as
# smaller; no firm has one.

# %%
three = df.loc[df["country"].isin(["Canada", "United States", "Brazil"])].copy()
three["size"] = (three["lemp_firm"] > 5.8).astype(int)
keys = ["country", "ownership", "size"]
sec6_2_mean = gstat(three, "management", keys, "mean")
sec6_2_sd = gstat(three, "management", keys, "std")
sec6_2_n = gstat(three, "management", keys, "count")
three.groupby(keys)["management"].agg(["mean", "std", "count"]).unstack().round(2).head(6)

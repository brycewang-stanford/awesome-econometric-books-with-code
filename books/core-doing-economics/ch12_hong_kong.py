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
# # Project 12 — Government policies and popularity: Hong Kong cash handout
#
# CORE Econ, *Doing Economics*, Empirical Project 12, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch12.do`](stata/ch12.do).
#
# Part 12.1: Hong Kong's household income percentiles, 2009–2016, and the
# HK$6,000 cash handout of 2011–2012: cumulative income shares with and
# without it, Gini coefficients, and real incomes. Part 12.2 plots public
# satisfaction surveys and has no computed numbers; its Wikipedia scraping
# example is not ported.
#
# The Gini coefficient is the book's (plug-in) formula, as in Project 5:
# `sp.inequality_index(index="gini", gini="population")` (the default,
# `gini="corrected"`, would give 100/99 of the book's value).
#
# Original code for this chapter:
# [`empirical_project_12.ipynb`](original/empirical_project_12.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import ce_data
from cefit import Fit, scalars, series

f = ce_data.path("doing-economics-project-12-datafile.xlsx")
income = pd.read_excel(f, skiprows=12).dropna(axis=0).rename(columns={"Unnamed: 0": "Percentile"})
income

# %% [markdown]
# ## 12.1 Income distribution and the handout
#
# The percentile incomes (real, 2009 dollars) stand for groups of 15, 10,
# 25, 25, 10 and 15 households out of 100 (the lowest group has zero
# income). The cumulative share of income in 2011, and in 2012 with
# HK$6,000 added to every household.

# %%
households = np.array([15, 10, 25, 25, 10, 15])
lev = income.set_index("Percentile").loc[["15th", "25th", "50th", "75th", "85th"]]
v2011 = np.r_[0, lev[2011].to_numpy()]
v2012 = np.r_[0, lev[2012].to_numpy()] + 6000
share = pd.DataFrame({"rel_share_2011": 100 * np.cumsum(v2011 * households) / (v2011 * households).sum(),
                      "rel_share_2012": 100 * np.cumsum(v2012 * households) / (v2012 * households).sum()})
sec12_1_shares = series(share.to_numpy(), "s")
share.round(2)

# %% [markdown]
# Gini coefficients of the 100 households in 2011, 2012 (with the
# handout) and 2013.

# %%
gini = {}
for year in [2011, 2012, 2013]:
    x = np.repeat(np.r_[0, lev[year].to_numpy()], households) + (6000 if year == 2012 else 0)
    gini[f"g{year}"] = sp.inequality_index(x, index="gini", gini="population")
sec12_1_gini = scalars(**gini)
gini

# %% [markdown]
# Real incomes from the nominal table: each year's nominal income over the
# price index (2009 = 1) given in the book.

# %%
nom = pd.read_excel(f, skiprows=2).loc[:4, :].set_index("Percentile")
inflation = [1, 1.024, 1.078, 1.122, 1.171, 1.222, 1.259, 1.289]
real = nom.div(inflation, axis=1)
sec12_1_real = series(real.to_numpy(), "r")
real.round(2)

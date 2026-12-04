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
# # Project 7 — Supply and demand
#
# CORE Econ, *Doing Economics*, Empirical Project 7, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# Suits's (1955) data on the US watermelon market, 1930–1951, in logs.
# Part 7.1 converts the logs of price, crop and harvest back to levels and
# plots them; Part 7.2 draws supply and demand curves from Suits's
# published equations, with no estimation. The numbers to check are the
# levels themselves, summarised here with `sp.sumstats`.
#
# Original code for this chapter:
# [`empirical_project_7.ipynb`](original/empirical_project_7.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import ce_data
from cefit import Fit

df = pd.read_excel(ce_data.path("Project-7-datafile.xlsx"), sheet_name="Sheet1")
df.columns = df.columns.str.replace(r"\s+", "_", regex=True)
for key, value in {"log_q_(Q)": "q", "log_p_(P)": "p", "log_h_(X)": "h"}.items():
    df[value] = np.exp(df[key])
df[["Year", "p", "q", "h"]].head()

# %% [markdown]
# ## 7.1 Price, crop and harvest in levels
#
# N, mean, standard deviation, minimum and maximum of each.

# %%
s = sp.sumstats(df, vars=["p", "q", "h"], stats=["n", "mean", "sd", "min", "max"], output="numeric")
b = {f"{k}_{v}": float(s.loc[v, c]) for v in ["p", "q", "h"]
     for k, c in [("N", "N"), ("mean", "Mean"), ("sd", "Std. Dev."), ("min", "Min"), ("max", "Max")]}
sec7_1_levels = Fit(pd.Series(b), pd.Series(0.0, index=list(b)))
s

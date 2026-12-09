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
# # Chapter 9 — Extreme value theory
#
# Daníelsson, *Financial Risk Forecasting* (Wiley, 2011), Chapter 9, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata reference: [`stata/ch09.do`](stata/ch09.do).
#
# | R (book) | StatsPAI | Stata |
# |---|---|---|
# | Hill estimator, `1/mean(log(ysort[1:CT]/ysort[CT+1]))` | `sp.hill(y, CT, tail="lower").alpha` | `sort`, `summarize` |
#
# The returns are those of Listing 8.1, the index log returns. The Hill
# estimate of the lower tail index uses the CT = 100 most negative returns.
#
# Original code for this chapter: [`ch09.R`](original/ch09.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from frf_data import read

# %% [markdown]
# ## Listing 9.1 — Hill estimator
#
# ```r
# ysort = sort(y); CT = 100; iota = 1/mean(log(ysort[1:CT]/ysort[CT+1])); print(iota)
# ```

# %%
y = np.diff(np.log(read("index")["Index"].to_numpy()))
CT = 100
h = sp.hill(y, CT, tail="lower")   # xi from the CT most negative returns; alpha = 1 / xi
ex9_1_hill = h.alpha
print(ex9_1_hill)

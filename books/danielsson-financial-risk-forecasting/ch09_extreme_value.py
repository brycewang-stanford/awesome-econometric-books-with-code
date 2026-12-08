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
# Python. Stata reference: [`stata/ch09.do`](stata/ch09.do).
#
# | R (book) | Python | Stata |
# |---|---|---|
# | Hill estimator, `1/mean(log(ysort[1:CT]/ysort[CT+1]))` | the same in NumPy (StatsPAI has no Hill estimator) | `sort`, `summarize` |
#
# The returns are those of Listing 8.1, the index log returns. The Hill
# estimate of the lower tail index uses the CT = 100 most negative returns.
#
# Original code for this chapter: [`ch09.R`](original/ch09.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
from frf_data import read

# %% [markdown]
# ## Listing 9.1 — Hill estimator
#
# ```r
# ysort = sort(y); CT = 100; iota = 1/mean(log(ysort[1:CT]/ysort[CT+1])); print(iota)
# ```

# %%
y = np.diff(np.log(read("index")["Index"].to_numpy()))
ysort = np.sort(y)
CT = 100
ex9_1_hill = 1 / np.mean(np.log(ysort[:CT] / ysort[CT]))
print(ex9_1_hill)

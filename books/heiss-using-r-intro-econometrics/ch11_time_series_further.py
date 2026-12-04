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
# # Chapter 11 — Further issues in using OLS with time series data
#
# Heiss and Brunner, *Using R for Introductory Econometrics* (2nd ed.),
# Chapter 11, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch11.do`](stata/ch11.do).
#
# `Example-EffMkts.R` runs the regressions of Example 11.4 on Apple's daily
# returns downloaded from Yahoo Finance; the adjusted prices change
# whenever Yahoo revises them, so that script has no fixed reference and is
# not repeated here.
#
# Original code for this chapter:
# [`URfIE-downloads/11/`](original/URfIE-downloads/11/)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from hr_data import data

# %% [markdown]
# ## 11.1 Asymptotics with time series
#
# ### `Example-11-4.R` — efficient markets hypothesis
#
# Weekly NYSE returns on one, two and three of their own lags.
#
# Stata: `tsset t`, `regress return L.return`, then with `L2.` and `L3.`.

# %%
nyse = data("nyse")
nyse["ret"] = nyse["return"]
for k in (1, 2, 3):
    nyse[f"ret_lag{k}"] = nyse["ret"].shift(k)
ex11_4_m1 = sp.regress("ret ~ ret_lag1", data=nyse)
ex11_4_m2 = sp.regress("ret ~ ret_lag1 + ret_lag2", data=nyse)
ex11_4_m3 = sp.regress("ret ~ ret_lag1 + ret_lag2 + ret_lag3", data=nyse)
print(sp.regtable(ex11_4_m1, ex11_4_m2, ex11_4_m3))

# %% [markdown]
# ## 11.2 The nature of highly persistent time series
#
# ### `Simulate-RandomWalk.R` — thirty random walks of 50 periods
#
# A figure only. The draws are NumPy's with the book's seed, so the paths
# differ from those in the book.

# %%
np.random.seed(348546)
plt.plot([0, 50], [0, 0], color="black", linewidth=2)
for _ in range(30):
    e = stats.norm.rvs(0, 1, size=50)
    plt.plot(np.arange(1, 51), np.cumsum(e), color="0.6")
plt.ylim(-18, 18)
plt.show()

# %% [markdown]
# ## 11.3 Differences of highly persistent time series
#
# ### `Example-11-6.R` — fertility equation in first differences
#
# Stata: `tsset year`, `regress D.gfr D.pe`, `regress D.gfr D.pe LD.pe L2D.pe`.

# %%
fertil3 = data("fertil3")
fertil3.index = pd.date_range(start="1913", periods=len(fertil3), freq="YE").year
fertil3["gfr_diff1"] = fertil3["gfr"].diff()
fertil3["pe_diff1"] = fertil3["pe"].diff()
fertil3["pe_diff1_lag1"] = fertil3["pe_diff1"].shift(1)
fertil3["pe_diff1_lag2"] = fertil3["pe_diff1"].shift(2)
ex11_6_m1 = sp.regress("gfr_diff1 ~ pe_diff1", data=fertil3)
ex11_6_m2 = sp.regress("gfr_diff1 ~ pe_diff1 + pe_diff1_lag1 + pe_diff1_lag2", data=fertil3)
print(sp.regtable(ex11_6_m1, ex11_6_m2))

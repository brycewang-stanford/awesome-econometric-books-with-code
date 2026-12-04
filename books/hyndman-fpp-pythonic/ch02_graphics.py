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
# # Chapter 2 — Time series graphics
#
# *Forecasting: Principles and Practice, the Pythonic Way*, Chapter 2, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch02.do`](stata/ch02.do).
#
# | Book (pandas / statsmodels) | Stata | StatsPAI |
# |---|---|---|
# | `groupby("Month").agg({"Cost": "sum"})` | `collapse (sum) Cost, by(Month)` | pandas |
# | `sm.tsa.acf(y, nlags=k, fft=False)` | `corrgram y, lags(k)` | `sp.corrgram(y, lags=k)` |
#
# The chapter is mostly about plots. What it computes is kept: the monthly
# total cost of the A10 (antidiabetic) prescriptions, and the
# autocorrelations of Section 2.8 and 2.9. The plots themselves (time plots,
# seasonal and subseries plots, scatterplots, lag plots) are drawn with
# matplotlib only where they show one of those numbers.
#
# Original code for this chapter: [`02-graphics.py`](original/02-graphics.py)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import fp_data
from fpfit import vector

# %% [markdown]
# ## Working with time series data frames — the A10 total cost
#
# Stata: `keep if ATC2 == "A10"`, `collapse (sum) Cost, by(Month)`.

# %%
pbs = fp_data.read("PBS_unparsed", parse_dates=["Month"])
a10 = pbs.loc[pbs["ATC2"] == "A10"]
total_cost = a10.groupby("Month", as_index=False).agg(TotalC=("Cost", "sum"))
total_cost["Cost"] = (total_cost["TotalC"] / 1e6).round(2)
fp_data.save("ch02_a10", total_cost)
sec2_1_a10_total = vector("m", total_cost["TotalC"])
total_cost.head()

# %% [markdown]
# ## 2.8 Autocorrelation — quarterly beer production since 2000
#
# Stata: `corrgram Beer, lags(9)`.

# %%
production = fp_data.read("aus_production", parse_dates=["ds"])
beer = production.loc[production["ds"] >= "2000", ["ds", "Beer"]].rename(columns={"Beer": "y"})
fp_data.save("ch02_beer", beer)
acf_beer = sp.corrgram(beer["y"].to_numpy(), lags=16)
sec2_8_beer_acf = vector("ac", acf_beer["AC"])
acf_beer.head(9)

# %%
fig, ax = plt.subplots(figsize=(8, 3))
ax.bar(acf_beer.index, acf_beer["AC"], width=0.2, color="black")
ax.axhline(0, color="grey", lw=0.8)
for s in (-1, 1):
    ax.axhline(s * 1.96 / np.sqrt(len(beer)), color="#2f2fff", ls="--", lw=0.8)
ax.set(title="Autocorrelation function for beer", xlabel="lag [1Q]", ylabel="acf")
plt.show()

# %% [markdown]
# ## Trend and seasonality in ACF plots — antidiabetic drug sales
#
# The book's ACF uses the rounded cost in millions (`Cost`), 48 lags.

# %%
acf_a10 = sp.corrgram(total_cost["Cost"].to_numpy(), lags=48)
sec2_8_a10_acf = vector("ac", acf_a10["AC"])
acf_a10["AC"].head(12).round(3)

# %% [markdown]
# ## 2.9 White noise
#
# The book draws 50 standard normal numbers with
# `np.random.RandomState(30)`; the same draws are written for the do-file.

# %%
random = np.random.RandomState(30)
wn = pd.DataFrame({"y": random.normal(0, 1, 50)})
fp_data.save("ch02_wn", wn)
acf_wn = sp.corrgram(wn["y"].to_numpy(), lags=16)
sec2_9_wn_acf = vector("ac", acf_wn["AC"])
print("bounds ±", round(2 / np.sqrt(50), 3))
acf_wn["AC"].round(3)

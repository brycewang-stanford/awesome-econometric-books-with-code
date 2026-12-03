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
# # Chapter 5 — Generalizing from Data
#
# Békés and Kézdi, *Data Analysis for Business, Economics, and Policy*,
# Chapter 5, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Case study *What likelihood of loss to expect on a stock portfolio?*
# (daily S&P 500, 2006–2016). The authors' code:
# [`ch05-stock-market-loss-generalize.do`](original/ch05-stock-market-loss-generalize/ch05-stock-market-loss-generalize.do).
# Stata reference: [`stata/ch05.do`](stata/ch05.do).
#
# The book repeats the sampling 10,000 times, draws 500 and 1,000 days
# without replacement, and bootstraps the 2,519 days 10,000 times. The row
# numbers of every sample are drawn once in `bk_sim.py` and shared with Stata,
# so the distributions below are the same in both programs.

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read
from bk_sim import draws
from bkfit import describe, scalars, stats

# %% [markdown]
# ## Daily and yearly returns

# %%
sp500 = read("SP500_2006_16_data.dta").sort_values("date").reset_index(drop=True)
sp500["year"] = sp500["date"].dt.year
# Stata: generate pct_return = (value - value[_n-1]) / value[_n-1] * 100
sp500["pct_return"] = sp500["value"].pct_change() * 100
ex5_1_daily = stats(sp500["pct_return"], "N", "mean", "sd", "min", "p50", "max")
# Stata: collapse (mean) value, by(year); generate pct_return = ...
yearly = sp500.groupby("year")["value"].mean().to_frame()
yearly["pct_return"] = yearly["value"].pct_change() * 100
print(yearly)
ex5_1_yearly = scalars(**{f"r{y}": r for y, r in yearly["pct_return"].dropna().items()})
fig, ax = plt.subplots(1, 2, figsize=(10, 3))
ax[0].plot(sp500["date"], sp500["value"])
ax[1].hist(sp500["pct_return"].dropna(), bins=np.arange(-10, 12, 0.25))
plt.show()

# %% [markdown]
# ## The share of days with a loss of more than 5 per cent
#
# A missing return (the first day) counts as no loss, as in Stata, where a
# missing value is never below −5.

# %%
loss = {j: 100.0 * (sp500["pct_return"] < -j).to_numpy() for j in range(1, 11)}
# Stata: summarize loss_5; SE = 1/sqrt(n) * sd
d5 = describe(loss[5])
ex5_2_loss = scalars(mean=d5["mean"], sd=d5["sd"], N=d5["N"], se=d5["sd"] / np.sqrt(d5["N"]))
print(ex5_2_loss.params)

# %% [markdown]
# ## Repeated samples of 500 and 1,000 days
#
# For each of the 10,000 samples, the percentage of days with a loss of more
# than *j* per cent, *j* = 1, ..., 10; then `tabstat loss*, s(mean median min
# max sd n)` over the samples.

# %%
def resample_table(name):
    idx = draws(name).to_numpy() - 1
    out = {}
    for j in range(1, 11):
        share = loss[j][idx].mean(axis=1)
        d = describe(share)
        out.update({f"{s}_loss{j}": d[s] for s in ("mean", "p50", "min", "max", "sd", "N")})
    return scalars(**out)


ex5_3_n500 = resample_table("ch05_samples500")
ex5_3_n1000 = resample_table("ch05_samples1000")
print(pd.DataFrame({"n500": ex5_3_n500.params, "n1000": ex5_3_n1000.params}).filter(like="loss5", axis=0))

# %% [markdown]
# ## The bootstrap

# %%
boot = draws("ch05_bootstrap").to_numpy() - 1
boot_loss5 = loss[5][boot].mean(axis=1)
ex5_4_bootstrap = scalars(**{s: describe(boot_loss5)[s] for s in ("mean", "sd", "p50", "min", "max", "N")})
print(ex5_4_bootstrap.params)
# StatsPAI's bootstrap of the same mean (its own draws, so close but not identical)
print(sp.bootstrap(pd.DataFrame({"loss5": loss[5]}), lambda d: d["loss5"].mean(), n_boot=1000, seed=573164))
fig, ax = plt.subplots(figsize=(5, 3))
ax.hist(boot_loss5, bins=np.arange(0, 1.2, 0.04))
plt.show()

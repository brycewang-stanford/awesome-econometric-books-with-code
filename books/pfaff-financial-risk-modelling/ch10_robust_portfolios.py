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
# # Chapter 10 — Robust portfolio optimisation
#
# Pfaff, *Financial Risk Modelling and Portfolio Optimization with R*
# (2nd ed., 2016), Chapter 10 (listing `C10R5`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch10.do`](stata/ch10.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `summary()` (quantiles of type 7) | `sp.sumstats(stats=["min", "p25", "p50", "mean", "p75", "max"], percentile_method="linear")` | `summarize` + type-7 quantiles in Mata |
# | `PerformanceAnalytics::skewness` | `sp.sumstats(stats=["skewness"])` | `summarize, detail` (`r(skewness)`) |
# | `PerformanceAnalytics::kurtosis` (excess) | `sp.sumstats(stats=["kurtosis"])` − 3 | `r(kurtosis)` − 3 |
#
# The rest of the chapter estimates robust covariance matrices (MCD, M, MM,
# MVE, OGK, Stahel–Donoho, S; `rrcov`, `robustbase`) and builds minimum
# variance and second-order-cone portfolios from them (`quadprog`,
# `cccp`). StatsPAI has neither robust covariance estimators nor a
# portfolio optimiser, and Stata has no quadratic-programming command.
#
# **Not covered.** The Monte Carlo comparison of eight robust covariance
# estimators under three copula designs (`C10R1`–`C10R3`); the
# minimum-variance back tests with robust covariances (`C10R4`, `C10R6`);
# the robust (SOCP) mean–variance portfolios (`C10R7`–`C10R10`). Box plots.
#
# Original code for this chapter:
# [`C10R5.R`](original/inst/BookEx/C10R5.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from frapo_data import read
from pffit import scalars, returnseries

# %% [markdown]
# ## Listing 10.5 — monthly returns of six stock indices: descriptive statistics
#
# ```r
# pzoo <- zoo(StockIndex, order.by = rownames(StockIndex))
# rzoo <- (pzoo / lag(pzoo, k = -1) - 1) * 100
# rstats <- rbind(apply(rzoo, 2, summary), skewness(rzoo), kurtosis(rzoo))
# ```
#
# One example per index: minimum, quartiles, median, mean, maximum,
# skewness and excess kurtosis.

# %%
rzoo = returnseries(read("StockIndex"))
tab = sp.sumstats(rzoo, vars=list(rzoo.columns), output="numeric", percentile_method="linear",
                  stats=["n", "min", "p25", "p50", "mean", "p75", "max", "skewness", "kurtosis"])
stats = {}
for v in rzoo.columns:
    r = tab.loc[v]
    stats[v] = scalars(N=r["N"], min=r["Min"], q1=r["P25"], median=r["Median"], mean=r["Mean"],
                       q3=r["P75"], max=r["Max"], skew=r["Skewness"], exkurt=r["Kurtosis"] - 3)
ex10_5_sp500 = stats["SP500"]
ex10_5_n225 = stats["N225"]
ex10_5_ftse100 = stats["FTSE100"]
ex10_5_cac40 = stats["CAC40"]
ex10_5_gdax = stats["GDAX"]
ex10_5_hsi = stats["HSI"]
print(pd.DataFrame({v: f.params for v, f in stats.items()}).round(3))

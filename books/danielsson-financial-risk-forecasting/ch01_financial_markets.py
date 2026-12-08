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
# # Chapter 1 — Financial markets, prices and risk
#
# Daníelsson, *Financial Risk Forecasting* (Wiley, 2011), Chapter 1, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch01.do`](stata/ch01.do).
#
# | R (book) | StatsPAI | Stata |
# |---|---|---|
# | `mean`, `sd`, `min`, `max`, `moments::skewness`, `kurtosis` | `sp.sumstats(..., output="numeric")` | `summarize y, detail` |
# | `tseries::jarque.bera.test(y)` | the statistic from `sp.sumstats`'s moments | the same formula from `r(skewness)`, `r(kurtosis)` |
# | `acf(y, 20)` | `sp.corrgram(y, lags=20)` | `corrgram y, lags(20)` |
# | `Box.test(y, lag=20, type="Ljung-Box")` | `sp.ljungbox(y, lags=20)` | `wntestq y, lags(20)` |
# | `cor(y)` | `sp.pwcorr(..., output="dataframe")` | `correlate` |
#
# The returns are log returns of the simulated index and stocks the author
# publishes (`y = diff(log(price))`, N = 5676). The skewness and kurtosis are
# moment estimates (the kurtosis is raw, about 3 for a normal), as in
# `moments` and in Stata's `summarize, detail`.
#
# **Not covered.** Plots (Listings 1.1, 1.5 and the QQ plots of Listing 1.7).
#
# Original code for this chapter: [`ch01.R`](original/ch01.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from frf_data import read
from frffit import scalars, vec

# %% [markdown]
# ## Listing 1.3 — Sample statistics and the Jarque–Bera test
#
# ```r
# price = read.csv('index.csv'); y = diff(log(price$Index))
# mean(y); sd(y); min(y); max(y); skewness(y); kurtosis(y); jarque.bera.test(y)
# ```

# %%
price = read("index")
y = np.diff(np.log(price["Index"].to_numpy()))
st = sp.sumstats(pd.DataFrame({"y": y}), vars=["y"], output="numeric",
                 stats=["n", "mean", "sd", "min", "max", "skewness", "kurtosis"]).loc["y"]
ex1_3_stats = scalars(mean=st["Mean"], sd=st["Std. Dev."], min=st["Min"], max=st["Max"],
                      skew=st["Skewness"], kurt=st["Kurtosis"])
n, S, K = len(y), st["Skewness"], st["Kurtosis"]
ex1_3_jb = n * (S ** 2 / 6 + (K - 3) ** 2 / 24)
print(ex1_3_stats)
print("Jarque-Bera:", ex1_3_jb)

# %% [markdown]
# ## Listing 1.5 — Autocorrelations and the Ljung–Box test
#
# ```r
# q = acf(y, 20); q1 = acf(y^2, 20)
# Box.test(y, lag = 20, type = c("Ljung-Box")); Box.test(y^2, lag = 20, type = c("Ljung-Box"))
# ```

# %%
ex1_5_acf = vec("ac", sp.corrgram(y, lags=20)["AC"])
ex1_5_acf2 = vec("ac", sp.corrgram(y ** 2, lags=20)["AC"])
lb = sp.ljungbox(y, lags=20)
ex1_5_lb = scalars(Q=lb["statistic"].iloc[0], p=lb["p_value"].iloc[0])
lb2 = sp.ljungbox(y ** 2, lags=20)
ex1_5_lb2 = scalars(Q=lb2["statistic"].iloc[0], p=lb2["p_value"].iloc[0])
print(pd.DataFrame({"acf y": ex1_5_acf.params.values, "acf y^2": ex1_5_acf2.params.values},
                   index=range(1, 21)))
print(ex1_5_lb, ex1_5_lb2, sep="\n")

# %% [markdown]
# ## Listing 1.9 — Correlations of the three stocks
#
# ```r
# p = read.csv('stocks.csv'); y = apply(log(p), 2, diff); print(cor(y))
# ```

# %%
stocks = np.log(read("stocks")).diff().dropna()
cm = sp.pwcorr(stocks, vars=["A", "B", "C"], output="dataframe")
ex1_9_cor = scalars(AB=cm.loc["B", "A"], AC=cm.loc["C", "A"], BC=cm.loc["C", "B"])
print(cm)

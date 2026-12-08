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
# # Chapter 4 — Forecasting: sample autocorrelations of GNP growth
#
# Hamilton, *Time Series Analysis* (1994), Section 4.8 (p. 112, Figure 4.2):
# the sample autocorrelations [4.8.6] and the sample partial
# autocorrelations of quarterly U.S. real GNP growth, 1947Q2–1988Q4, as
# RcompHam94's `p112.R` computes them, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# | R (RcompHam94) | StatsPAI | Stata |
# |---|---|---|
# | γ̂_j = (1/T) Σ (y_t − ȳ)(y_{t−j} − ȳ), ρ̂_j = γ̂_j/γ̂_0 [4.8.6]; `acf(y, type="correlation")` | `sp.corrgram(y, lags=20)["AC"]` | `corrgram y, lags(20)` |
# | α̂_m: the last element of Γ̂_m⁻¹ γ̂ (Yule–Walker); `acf(y, type="partial")` | `sp.corrgram(y, lags=20, pac="yw")["PAC"]` | `pac y, yw lags(20)` |
#
# **The book's numbers.** RcompHam94 uses the GNP series of its `gnp1996`
# data (chained 1996 dollars), so its numbers differ slightly from the
# book's Figure 4.2, which used the 1982-dollar series of the time.
#
# **Not covered.** The plot itself and its ±2/√T bands.
#
# Original code for this chapter:
# [`p112.R`](original/RcompHam94/demo/p112.R), explained in
# [`p112.H`](original/RcompHam94/doc/p112.H)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from ham_data import read
from hamfit import vector, join

g = read("gnp1996")
date = pd.to_datetime(g.Quarter, unit="D")
sel = g[(date >= "1947-01-01") & (date <= "1988-10-01")]
y = np.diff(np.log(sel.GNPH.to_numpy()))
print(len(y))

# %% [markdown]
# ## Sample autocorrelations and partial autocorrelations, lags 1–20 (Figure 4.2)
#
# ```r
# gammas[j+1] <- 1/T*t((y - mean(y))[(j+1):T]) %*% (y - mean(y))[1:(T-j)]   # [4.8.6]
# alphas[m] <- solve(GAMMA[1:m,1:m], gammas[2:(m+1)])[[m]]
# ```
#
# Stata: `corrgram y, lags(20)`; `pac y, yw lags(20) generate(p)`

# %%
cg = sp.corrgram(y, lags=20, pac="yw")
ex4_112_acf = vector("ac", cg["AC"].to_numpy())
ex4_112_pacf = vector("pac", cg["PAC"].to_numpy())
print(cg[["AC", "PAC"]].round(4).T)

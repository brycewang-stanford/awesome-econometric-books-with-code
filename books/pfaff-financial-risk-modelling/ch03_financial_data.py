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
# # Chapter 3 — Financial market data: stylised facts
#
# Pfaff, *Financial Risk Modelling and Portfolio Optimization with R*
# (2nd ed., 2016), Chapter 3 (listings `C3R1`, `C3R2`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `acf(x, lag.max = 20)` | `sp.corrgram(d, "x", lags=20)["AC"]` | `corrgram x, lags(20)` |
# | `pacf(x, lag.max = 20)` (Durbin–Levinson) | `sp.corrgram(..., pac="yw")["PAC"]` | `corrgram x, lags(20) yw` |
# | `ccf(x, y, lag.max = 20)` | `sp.xcorr(x, y, lags=20)` | `xcorr x y, lags(20) generate()` |
# | `rollapply(r, 250, cor)` | pandas `rolling(250).corr` | Mata loop |
#
# **How the numbers compare with the book's.** The data are the ones the
# book uses (evir's `siemens`, R's `EuStockMarkets`), so the correlograms
# are the book's figures. R's `ccf(x, y)` at lag *k* is the correlation of
# x(t + k) with y(t); `sp.xcorr` uses the same sign, and Stata's `xcorr` the
# opposite one, so the do-file reverses Stata's lags.
#
# **Not covered.** The plots themselves (`seriesPlot`, `boxPlot`,
# `qqnormPlot`, the volatility-clustering bar chart).
#
# Original code for this chapter:
# [`C3R1.R`](original/inst/BookEx/C3R1.R),
# [`C3R2.R`](original/inst/BookEx/C3R2.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from frapo_data import read
from pffit import scalars, vector

# %% [markdown]
# ## Listing 3.1 — Siemens daily returns: autocorrelations
#
# ```r
# SieRet <- timeSeries(siemens * 100, charvec = SieDates)
# acf(SieRet, lag.max = 20); pacf(SieRet, lag.max = 20)
# SieRetAbs <- abs(SieRet); acf(SieRetAbs, lag.max = 20); pacf(SieRetAbs, lag.max = 20)
# ```
#
# Stata: `corrgram SieRet, lags(20) yw` (the `yw` option gives the
# Yule–Walker partial autocorrelations that R's `pacf` computes).

# %%
sie = pd.DataFrame({"SieRet": read("siemens")["siemens"].to_numpy() * 100})
sie["SieAbs"] = sie["SieRet"].abs()
cg = sp.corrgram(sie, "SieRet", lags=20, pac="yw")
cga = sp.corrgram(sie, "SieAbs", lags=20, pac="yw")
ex3_1_acf = vector("ac", cg["AC"])
ex3_1_pacf = vector("pac", cg["PAC"])
ex3_1_acf_abs = vector("ac", cga["AC"])
ex3_1_pacf_abs = vector("pac", cga["PAC"])
print(pd.DataFrame({"AC": cg["AC"], "PAC": cg["PAC"], "AC |r|": cga["AC"], "PAC |r|": cga["PAC"]}).round(4))

# %% [markdown]
# The threshold of the volatility-clustering plot: the 100th largest
# absolute return, `tail(sort(abs(series(SieRet))), 100)[1]`.

# %%
ex3_1_top100 = float(np.sort(sie["SieAbs"].to_numpy())[-100])
print(ex3_1_top100, (sie["SieAbs"] > ex3_1_top100).sum())

# %% [markdown]
# ## Listing 3.2 — DAX, CAC and FTSE: cross-correlations and rolling correlations
#
# ```r
# EuStockRet <- diff(log(EuStockLevel)) * 100
# ccf(EuStockRet[, 1], EuStockRet[, 2], lag.max = 20)          # and abs(), and the other pairs
# rcor <- rollapply(EuStockRet, width = 250, rollc, align = "right", by.column = FALSE)
# ```
#
# Each cross-correlogram is one example with the terms `lm20` … `lm1`,
# `l0`, `l1` … `l20` (lags −20 … 20, R's sign).

# %%
eu = read("EuStockMarkets")[["DAX", "CAC", "FTSE"]]
ret = (np.log(eu).diff() * 100).iloc[1:].reset_index(drop=True)
lagnames = [f"lm{-k}" if k < 0 else f"l{k}" for k in range(-20, 21)]


def ccf(x, y):
    t = sp.xcorr(np.asarray(x), np.asarray(y), lags=20).table
    return scalars(**dict(zip(lagnames, t["xcorr"].to_numpy())))


ex3_2_ccf_dax_cac = ccf(ret.DAX, ret.CAC)
ex3_2_ccf_dax_cac_abs = ccf(ret.DAX.abs(), ret.CAC.abs())
ex3_2_ccf_dax_ftse = ccf(ret.DAX, ret.FTSE)
ex3_2_ccf_dax_ftse_abs = ccf(ret.DAX.abs(), ret.FTSE.abs())
ex3_2_ccf_cac_ftse = ccf(ret.CAC, ret.FTSE)
ex3_2_ccf_cac_ftse_abs = ccf(ret.CAC.abs(), ret.FTSE.abs())
print(pd.DataFrame({"DAX-CAC": ex3_2_ccf_dax_cac.params,
                    "|DAX|-|CAC|": ex3_2_ccf_dax_cac_abs.params}).loc[["lm2", "lm1", "l0", "l1", "l2"]])

# %% [markdown]
# Rolling 250-day correlations (1610 windows): the first and last value and
# the range of each pair.

# %%
roll = {}
for a, b in [("DAX", "CAC"), ("DAX", "FTSE"), ("CAC", "FTSE")]:
    rc = ret[a].rolling(250).corr(ret[b]).dropna()
    key = f"{a}_{b}".lower()
    roll.update({f"{key}_first": rc.iloc[0], f"{key}_last": rc.iloc[-1],
                 f"{key}_min": rc.min(), f"{key}_max": rc.max(), f"{key}_n": len(rc)})
ex3_2_rollcor = scalars(**roll)
print(ex3_2_rollcor)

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
# # Chapter 1 — Return calculations
#
# Zivot, *Introduction to Computational Finance and Financial Econometrics
# with R*, Chapter 1, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch01.do`](stata/ch01.do).
#
# | R | Python / StatsPAI | Stata |
# |---|---|---|
# | arithmetic on prices and rates | NumPy | `scalar` |
# | `mean(msftDailyPrices)` | `sp.sumstats(df, stats=["mean"])` | `summarize` |
# | `to.monthly(x, OHLC=FALSE)` | last trading day of each month (`zcffit.monthly`) | `bysort ym (d): keep if _n == _N` |
# | `Return.calculate(p)`, `log(1 + R)` | `p / p.shift() - 1`, `np.log1p` | `p / L.p - 1`, `ln(1 + R)` |
# | `Return.portfolio(..., rebalance_on="months")` / buy and hold | weights times returns | the same in Stata |
#
# Nothing here is estimated: the chapter is arithmetic on prices, so only
# the mean of the daily prices uses StatsPAI. The numbers are the book's
# own (same data, same formulas).
#
# **Not covered.** `class()`, `head()` and the date look-ups of §1.4.1
# compute nothing; the plots; `Return.portfolio(..., rebalance_on="quarters")`
# (PerformanceAnalytics' rule for the rebalancing dates is not replicated);
# the Yahoo downloads of §1.4.4 (`getSymbols`, live data that change).
#
# Original code for this chapter:
# [`ch01-Return-Calculations.R`](original/ch01-Return-Calculations.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from zcffit import daily, monthly, scalars, simple, vector

# %% [markdown]
# ## 1.1 — Future value, doubling time, compounding and the effective annual rate
#
# ```r
# FV1 = V*(1 + R); FV5 = V*(1 + R)^5; FV10 = V*(1 + R)^10
# nExact = log(2)/log(1 + R)          # R = 0.01, ..., 0.10
# FV = V*(1 + R/m)^(m); RA = FV/V - 1  # m = 1, 2, 4, 356, 10000
# V*exp(R); exp(R) - 1
# ```

# %%
V, R = 1000, 0.03
ex1_1_fv = scalars(fv1=V * (1 + R), fv5=V * (1 + R) ** 5, fv10=V * (1 + R) ** 10,
                   **vector("n", np.log(2) / np.log(1 + np.arange(1, 11) / 100)))
V, R = 1000, 0.1
m = np.array([1, 2, 4, 356, 10000])
FV = V * (1 + R / m) ** m
ex1_1_comp = scalars(**vector("fv", FV), fvcont=V * np.exp(R), **vector("ra", FV / V - 1),
                     racont=np.exp(R) - 1)
ex1_1_comp

# %% [markdown]
# ## 1.2 — Simple and continuously compounded returns
#
# ```r
# P0 = 90; Pm1 = 85; Pm2 = 80; R0 = (P0 - Pm1)/Pm1
# R = (P[2:3] - P[1:2])/P[1:2]; (1 + R[1])*(1 + R[2]) - 1
# log(1 + R0); p = log(P); r = log(1 + R); sum(r); diff(p, 2)
# ```

# %%
P = np.array([80.0, 85.0, 90.0])
Rv = P[1:] / P[:-1] - 1
ex1_2_ret = scalars(R0=Rv[1], R1=Rv[0], R2m=(1 + Rv[0]) * (1 + Rv[1]) - 1,
                    r0=np.log(1 + Rv[1]), r2m=np.log(1 + Rv).sum(), dp2=np.log(P[2]) - np.log(P[0]))
ex1_2_ret

# %% [markdown]
# ## 1.3 — Portfolio returns
#
# Two shares, 10 of each (`R.p = x.msft*R.msft + x.sbux*R.sbux`), then the
# four-period example: no rebalancing (100 shares of A, 50 of B) and constant
# weights (1,000 invested half and half, rebalanced every period).

# %%
Pm, Ps = np.array([85.0, 90.0]), np.array([30.0, 28.0])
V0 = 10 * Pm[0] + 10 * Ps[0]
xm, xs = 10 * Pm[0] / V0, 10 * Ps[0] / V0
Rp = xm * (Pm[1] / Pm[0] - 1) + xs * (Ps[1] / Ps[0] - 1)
ex1_3_two = scalars(Rp=Rp, ctr_msft=xm * (Pm[1] / Pm[0] - 1), ctr_sbux=xs * (Ps[1] / Ps[0] - 1), V1=V0 * (1 + Rp))

VA, VB = 100 * np.array([5.0, 7, 6, 7]), 50 * np.array([10.0, 11, 12, 8])
Vp = VA + VB
RA, RB, RP = VA[1:] / VA[:-1] - 1, VB[1:] / VB[:-1] - 1, Vp[1:] / Vp[:-1] - 1
xA = VA / Vp
ex1_3_norebal = scalars(**vector("RA", RA), **vector("RB", RB), **vector("Rp", RP), **vector("xA", xA))

# constant weights: rebalance to 50/50 at the end of every period
vals = [(500.0, 500.0)]
for t in range(3):
    a, b = vals[-1][0] * (1 + RA[t]), vals[-1][1] * (1 + RB[t])
    vals.append(((a + b) / 2, (a + b) / 2))
vp = np.array([a + b for a, b in vals])
ex1_3_const = scalars(**vector("Vp", vp), **vector("Rp", vp[1:] / vp[:-1] - 1))
ex1_3_const

# %% [markdown]
# ## 1.4 — Prices and returns of MSFT and SBUX
#
# ```r
# mean(msftDailyPrices)
# msftMonthlyPrices = to.monthly(msftDailyPrices, OHLC=FALSE)
# sbuxMonthlyReturns = Return.calculate(sbuxMonthlyPrices); log(1 + R)
# ```
#
# The monthly series keep the last trading day of each month, January 1993
# to December 2014 (264 months, 263 returns).

# %%
d = daily("msft", "sbux")
s = sp.sumstats(d, vars=["MSFT"], stats=["mean"], output="numeric")
ex1_4_mean = float(s.loc["MSFT", "Mean"])

p = monthly("msft", "sbux")
R = simple(p)
r = np.log1p(R)
ex1_4_monthly = scalars(n=len(p), msft1=p["MSFT"].iloc[0], msft2=p["MSFT"].iloc[1], sbux1=p["SBUX"].iloc[0],
                        sbux2=p["SBUX"].iloc[1], msftlast=p["MSFT"].iloc[-1], sbuxlast=p["SBUX"].iloc[-1])
ex1_4_returns = scalars(**vector("Rs", R["SBUX"].iloc[:3].to_numpy()), **vector("rs", r["SBUX"].iloc[:3].to_numpy()),
                        **vector("Rm", R["MSFT"].iloc[:3].to_numpy()), meanRs=R["SBUX"].mean(), meanrs=r["SBUX"].mean())
ex1_4_returns

# %% [markdown]
# ## 1.4.3 — Equally weighted portfolios: rebalanced monthly and buy and hold
#
# ```r
# Return.portfolio(msftSbuxMonthlyReturns, weights=c(0.5, 0.5), rebalance_on="months")
# Return.portfolio(msftSbuxMonthlyReturns, weights=c(0.5, 0.5))   # buy and hold
# ```
#
# Rebalanced every month the portfolio return is 0.5 R_MSFT + 0.5 R_SBUX;
# bought and held, the weights drift with the values of the two positions.

# %%
eq = 0.5 * R["MSFT"] + 0.5 * R["SBUX"]
growth = (1 + R).cumprod()
value = 0.5 * growth["MSFT"] + 0.5 * growth["SBUX"]
bh = value / value.shift(1, fill_value=1.0) - 1
ex1_4_port = scalars(**vector("eq", eq.iloc[:3].to_numpy()), eqmean=eq.mean(),
                     **vector("bh", bh.iloc[:3].to_numpy()), bhmean=bh.mean(), bhlast=bh.iloc[-1])
ex1_4_port

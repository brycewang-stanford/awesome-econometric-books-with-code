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
# # Chapter 17 — Univariate processes with unit roots
#
# Hamilton, *Time Series Analysis* (1994), Chapter 17: the Dickey–Fuller,
# Phillips–Perron and augmented Dickey–Fuller tests of the Treasury bill rate
# and of real GNP (pp. 489–516), as RcompHam94's `p489.R` computes them, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch17.do`](stata/ch17.do).
#
# | R (RcompHam94, urca) | StatsPAI | Stata |
# |---|---|---|
# | `dynlm(i ~ 0 + L(i))` | `sp.regress("i ~ 0 + L_i", d)` | `regress i L.i, noconstant` |
# | `Dickey.Fuller(T, rho, sigma.rho)`: T(ρ̂−1), (ρ̂−1)/σ̂ [17.4.7], [17.4.9] | arithmetic on the fit | `display` after `regress` |
# | `Wald.F.Test(R, b, r, s2, XtX_1)` [8.1.32] | `sp.test(fit, ["Intercept = 0", "L_i = 1"])` | `test (_cons = 0) (L.i = 1)` |
# | `ur.df(x, type="none"/"drift"/"trend", lags=k)` | `sp.unitroot(x, test="adf", trend="n"/"c"/"ct", lags=k)` | `dfuller x, noconstant/—/trend lags(k)` |
# | `Phillips.Perron(...)`, `ur.pp(x, model=..., use.lag=4)` | `sp.unitroot(x, test="pp", trend="c"/"ct", lags=4)` | `pperron x, lags(4)` / `pperron x, trend lags(4)` |
#
# **The book's numbers.** RcompHam94's regressions are the book's: T-bill
# 1947Q2–1989Q1 (T = 168), ρ̂ = 0.99694 (s.e. 0.010592) without a constant,
# 0.96691 (0.019133) with one; T(ρ̂−1) = −5.56 with a constant, and the
# Phillips–Perron Z_ρ = −6.03 and Z_t = −1.80 for the T-bill.
# `ur.df` regresses Δy_t instead of y_t on y_{t−1}: the same test, with
# ρ̂ − 1 in place of ρ̂.
#
# **Not covered.** Plots (Figures 17.2 and 17.3). The one-sided p-value
# `(1 - pt(t, T))/2` at the end of `p489.R` is arithmetic on the printed t.
#
# Original code for this chapter:
# [`p489.R`](original/RcompHam94/demo/p489.R), explained in
# [`p489.H`](original/RcompHam94/doc/p489.H)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from ham_data import read
from hamfit import scalars, window, lag, dickey_fuller

g = window(read("gnptbill"), 1947.0, 1989.0)
d = pd.DataFrame({"i": g.TBILL.to_numpy(), "y": 100 * np.log(g.GNP.to_numpy())})
d["tt"] = np.arange(1, len(d) + 1)
for v in ("i", "y"):
    d[f"L_{v}"] = lag(d[v])
    dv = d[v].diff()
    for k in range(1, 11):
        d[f"LD{k}_{v}"] = lag(dv, k)


# %% [markdown]
# ## Case 1: T-bill, no constant ([17.4.13])
#
# ```r
# case1.lms <- summary(dynlm(i ~ 0 + L(i), dataset))
# ```
#
# Stata: `regress i L.i, noconstant`

# %%
ex17_489_case1 = sp.regress("i ~ 0 + L_i", d)
ex17_489_case1_df = dickey_fuller(ex17_489_case1, "L_i")
print(ex17_489_case1.params, ex17_489_case1_df, sep="\n")

# %% [markdown]
# ## Case 2: T-bill with a constant ([17.4.37]) and the joint F test of (α, ρ) = (0, 1)
#
# Stata: `regress i L.i`; `test (_cons = 0) (L.i = 1)`

# %%
ex17_489_case2 = sp.regress("i ~ L_i", d)
ex17_489_case2_df = dickey_fuller(ex17_489_case2, "L_i")
ex17_489_case2_F = sp.test(ex17_489_case2, ["Intercept = 0", "L_i = 1"])
print(ex17_489_case2.params, ex17_489_case2_df, ex17_489_case2_F["statistic"], sep="\n")

# %% [markdown]
# ## The same tests with `ur.df`
#
# ```r
# ur.df(dataset[,"i"], type="none", lags=0); ur.df(dataset[,"i"], type="drift", lags=0)
# ```
#
# Stata: `dfuller i, noconstant lags(0)`; `dfuller i, lags(0)`

# %%
ex17_489_urdf_none = sp.unitroot(d.i.to_numpy(), test="adf", trend="n", lags=0).statistic
ex17_489_urdf_drift = sp.unitroot(d.i.to_numpy(), test="adf", trend="c", lags=0).statistic
print(ex17_489_urdf_none, ex17_489_urdf_drift)

# %% [markdown]
# ## Case 4: real GNP with a constant and a time trend, F test of (ρ, δ) = (1, 0)
#
# ```r
# case4.lms <- summary(dynlm(y ~ 1 + L(y) + tt, dataset))
# ur.df(dataset[,"y"], type="trend", lags=0)
# ```
#
# Stata: `regress y L.y tt`; `test (L.y = 1) (tt = 0)`; `dfuller y, trend lags(0)`

# %%
ex17_489_case4 = sp.regress("y ~ L_y + tt", d)
ex17_489_case4_df = dickey_fuller(ex17_489_case4, "L_y")
ex17_489_case4_F = sp.test(ex17_489_case4, ["L_y = 1", "tt = 0"])
ex17_489_urdf_trend = sp.unitroot(d.y.to_numpy(), test="adf", trend="ct", lags=0).statistic
print(ex17_489_case4.params, ex17_489_case4_df, ex17_489_case4_F["statistic"], ex17_489_urdf_trend, sep="\n")

# %% [markdown]
# ## Phillips–Perron tests with q = 4 Newey–West lags ([17.6.8], [17.6.12])
#
# ```r
# Phillips.Perron(T, rho, sigma.rho, s, lambda.hat.sq=Newey.West(u, 4), gamma0=mean(u^2))
# ur.pp(dataset[,"i"], type="Z-tau", model="constant", use.lag=4)
# ur.pp(dataset[,"y"], type="Z-tau", model="trend", use.lag=4)
# ```
#
# Stata: `pperron i, lags(4)`; `pperron y, trend lags(4)` (`r(Zrho)`, `r(Zt)`)

# %%
pp_i = sp.unitroot(d.i.to_numpy(), test="pp", trend="c", lags=4)
pp_y = sp.unitroot(d.y.to_numpy(), test="pp", trend="ct", lags=4)
ex17_489_pp_tbill = scalars(Z_rho=pp_i.z_rho, Z_t=pp_i.statistic)
ex17_489_pp_gnp = scalars(Z_rho=pp_y.z_rho, Z_t=pp_y.statistic)
print(ex17_489_pp_tbill, ex17_489_pp_gnp, sep="\n")

# %% [markdown]
# ## Augmented Dickey–Fuller, T-bill: four lagged differences and a constant
#
# ```r
# tbill.lms <- summary(dynlm(i ~ L(d(i), 1:4) + 1 + L(i), dataset))
# Dickey.Fuller(T, rho, sigma.rho, zeta=<coefficients of the lagged differences>)
# ur.df(dataset[,"i"], type="drift", lags=4)
# ```
#
# Stata: `regress i L(1/4)D.i L.i`; `dfuller i, lags(4)`

# %%
lags_i = " + ".join(f"LD{k}_i" for k in range(1, 5))
ex17_489_adf_tbill = sp.regress(f"i ~ {lags_i} + L_i", d)
ex17_489_adf_tbill_df = dickey_fuller(ex17_489_adf_tbill, "L_i", [f"LD{k}_i" for k in range(1, 5)])
ex17_489_adf_tbill_t4 = float(ex17_489_adf_tbill.tvalues["LD4_i"])
ex17_489_urdf4_drift = sp.unitroot(d.i.to_numpy(), test="adf", trend="c", lags=4).statistic
print(ex17_489_adf_tbill.params, ex17_489_adf_tbill_df, ex17_489_adf_tbill_t4, ex17_489_urdf4_drift, sep="\n")

# %% [markdown]
# ## Augmented Dickey–Fuller, GNP: four lagged differences, constant and trend
#
# ```r
# gnp.lms <- summary(dynlm(y ~ L(d(y), 1:4) + 1 + L(y) + tt, dataset))
# Wald.F.Test(R=cbind(rep(0,2) %o% rep(0,5), diag(2)), r=c(1,0), ...)
# ur.df(dataset[,"y"], type="trend", lags=4)
# ```
#
# Stata: `regress y L(1/4)D.y L.y tt`; `test (L.y = 1) (tt = 0)`; `dfuller y, trend lags(4)`

# %%
lags_y = " + ".join(f"LD{k}_y" for k in range(1, 5))
ex17_489_adf_gnp = sp.regress(f"y ~ {lags_y} + L_y + tt", d)
ex17_489_adf_gnp_df = dickey_fuller(ex17_489_adf_gnp, "L_y", [f"LD{k}_y" for k in range(1, 5)])
ex17_489_adf_gnp_F = sp.test(ex17_489_adf_gnp, ["L_y = 1", "tt = 0"])
ex17_489_urdf4_trend = sp.unitroot(d.y.to_numpy(), test="adf", trend="ct", lags=4).statistic
print(ex17_489_adf_gnp.params, ex17_489_adf_gnp_df, ex17_489_adf_gnp_F["statistic"], ex17_489_urdf4_trend, sep="\n")

# %% [markdown]
# ## Choosing the number of lags: general to specific from 10 lags (p. 530)
#
# ```r
# for (lag in 10:1) { gnp.lm <- dynlm(y ~ L(d(y), 1:lag) + 1 + L(y) + tt); if (p of the last lag < .05) break }
# ```
#
# Each regression uses the observations its own lags allow, as `dynlm` does.

# %%
for nlag in range(10, 0, -1):
    terms = " + ".join(f"LD{k}_y" for k in range(1, nlag + 1))
    fit = sp.regress(f"y ~ {terms} + L_y + tt", d)
    if fit.pvalues[f"LD{nlag}_y"] < 0.05:
        break
ex17_489_gts_lag = float(nlag)
print(ex17_489_gts_lag)

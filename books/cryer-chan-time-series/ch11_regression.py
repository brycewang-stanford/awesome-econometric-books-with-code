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
# # Chapter 11 — Time series regression models
#
# Cryer and Chan (2nd ed.), Chapter 11, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch11.do`](stata/ch11.do).
#
# | R (TSA) | Stata | StatsPAI |
# |---|---|---|
# | `arima(y, order=c(1,0,0), xreg=data.frame(AO))` | `arima y ao, ar(1)` | `sp.arima(y, order=(1, 0, 0), exog=ao)` |
# | `ccf(x, y)` | `xcorr x y` (lags reversed: `pccf.ado`) | `sp.xcorr(x, y)` |
# | `prewhiten(x, y)` | `regress x L(1/p).x`, filter both, `xcorr` | `sp.xcorr(x, y, prewhiten="x", ar_order=p)` |
# | `lm(sales ~ price)` | `regress` | `sp.regress` |
# | `arima(sales, order=c(1,0,4), xreg=data.frame(price))` | `arima log_sales price, ar(1) ma(1/4)` | `sp.arima(sales, order=(1, 0, 4), exog=price)` |
# | `arima(lb, order=c(1,0,0), seasonal=list(order=c(1,0,0), period=12), xreg=lp)` | `arima lb lp, ar(1) mar(1,12)` | `sp.arima(lb, order=(1, 0, 0), seasonal_order=(1, 0, 0, 12), exog=lp)` |
# | `arima(..., order=c(1,0,4), fixed=c(NA,0,NA,0,NA,NA,NA))` | `arima log_sales price, ar(1) ma(2 4)` | `sp.arima(sales, order=(1, 0, [2, 4]), exog=price)` |
#
# **Prewhitening.** TSA's `prewhiten` fits `ar.ols` to `x`, with the order
# chosen by AIC, and filters both series with that autoregression. The order
# is fixed here at the one `sp.xcorr` picks by AIC (13), and Stata fits the
# same autoregression by OLS.
#
# **Simulated data.** The series of Exhibits 11.5–11.8 (an ARMA(1,1) with an
# additive outlier at $t = 10$, `set.seed(12345)`) and of Exhibit 11.11
# ($Y_t = X_{t-2} + 0.5\,e_t$) are R draws: they are drawn here with NumPy
# and written to the cache for Stata, so the estimates differ from the book's.
#
# Not covered (no StatsPAI function): the intervention model of the airline
# miles with a transfer function (`arimax` with `xtransf`/`transfer`,
# Exhibits 11.1–11.4), outlier detection (`detectAO`, `detectIO`), the
# innovative outlier in the CO₂ model (`arimax(..., io=)`, Exhibit 11.10),
# and `eacf` (StatsPAI 1.48.0 has `sp.eacf`, but Stata has no counterpart).
# Also left out: the prewhitening of the boardings series by an ARIMA(2,1,0) model of
# the price (`prewhiten(..., x.model=m1)`), the simulated distribution of
# spurious correlations (Exhibit 11.13) and the plots.
#
# Original code for this chapter: [`chap11.R`](original/chap11.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from tsa_data import read, sim_path
from tsafit import Fit, acf_fit, arima_fit, ccf_fit

PARITY_NOTES = {
    "ex11_22_m2": "same log likelihood (158.02343) and estimates within 4e-6; the standard error of the "
                  "MA(3) coefficient differs by 1.5e-4 relative (.147478 vs .147455), numerical second "
                  "derivatives of a flat likelihood",
}

# %% [markdown]
# ## Exhibits 11.5–11.8 — An AR(1) with an additive outlier
#
# ```r
# set.seed(12345); y = arima.sim(model=list(ar=.8, ma=.5), n.start=158, n=100); y[10] = 10
# m1 = arima(y, order=c(1,0,0)); m2 = arima(y, order=c(1,0,0), xreg=data.frame(AO=seq(y)==10))
# m3 = arima(y, order=c(1,0,1), xreg=data.frame(AO=seq(y)==10))
# ```

# %%
rng = np.random.default_rng(12345)
e = rng.standard_normal(158 + 100)
y = np.zeros_like(e)
for t in range(1, len(e)):
    y[t] = 0.8 * y[t - 1] + e[t] + 0.5 * e[t - 1]
y = y[158:].copy()
y[9] = 10.0
ao = (np.arange(1, 101) == 10).astype(float)
pd.DataFrame({"y": y, "ao": ao}).to_csv(sim_path("ex11_5"), index=False, float_format="%.17g")
ex11_6_m1 = arima_fit(sp.arima(y, order=(1, 0, 0), vce="oim"))
ex11_7_m2 = arima_fit(sp.arima(y, order=(1, 0, 0), exog=pd.DataFrame({"ao": ao}), vce="oim"), exog=["ao"])
ex11_8_m3 = arima_fit(sp.arima(y, order=(1, 0, 1), exog=pd.DataFrame({"ao": ao}), vce="oim"), exog=["ao"])
print(ex11_7_m2.summary(), ex11_8_m3.summary(), sep="\n\n")

# %% [markdown]
# ## Exhibit 11.11 — Cross-correlations of $Y_t = X_{t-2} + 0.5 e_t$
#
# ```r
# set.seed(12345); X = rnorm(105); Y = zlag(X, 2) + .5*rnorm(105)
# X = ts(X[-(1:5)]); Y = ts(Y[-(1:5)]); ccf(X, Y)
# ```

# %%
X = rng.standard_normal(105)
Y = np.r_[np.nan, np.nan, X[:-2]] + 0.5 * rng.standard_normal(105)
X, Y = X[5:], Y[5:]
pd.DataFrame({"x": X, "y": Y}).to_csv(sim_path("ex11_11"), index=False, float_format="%.17g")
ex11_11_ccf = ccf_fit(X, Y, 16)
print(ex11_11_ccf.params.loc[["m2", "l0", "p2"]].to_string())

# %% [markdown]
# ## Exhibits 11.15–11.16 — Milk production and electricity, before and after prewhitening
#
# ```r
# milk.electricity = ts.intersect(milk, log(electricity)); ccf(milk.electricity[,1], milk.electricity[,2])
# me.dif = ts.intersect(diff(diff(milk,12)), diff(diff(log(electricity),12))); prewhiten(me.dif[,1], me.dif[,2])
# ```

# %%
milk = read("milk")["milk"].to_numpy(float)
el = read("electricity")
lel = np.log(el.loc[el.index >= 1994 - 1e-9, "electricity"].to_numpy(float))
ex11_15_ccf = ccf_fit(milk, lel, 18)


def dd12(x):
    d = np.diff(x)
    return d[12:] - d[:-12]


pw = sp.xcorr(dd12(milk), dd12(lel), prewhiten="x", ar_order=13, ar_method="ols", lags=17)
names = [f"m{-k}" if k < 0 else (f"p{k}" if k > 0 else "l0") for k in pw.table.index]
ex11_16_prewhite = Fit(pd.Series(pw.table["xcorr"].to_numpy(float), index=names),
                       pd.Series(0.0, index=names))
print(pw.ar_orders, pw.n_obs)

# %% [markdown]
# ## Exhibits 11.17–11.20 — Bluebird potato chips: regression and ARMA errors
#
# ```r
# chip.m1 = lm(sales ~ price, data=bluebird); acf(residuals(chip.m1)); pacf(residuals(chip.m1))
# chip.m2 = arima(sales, order=c(1,0,4), xreg=data.frame(price))
# ```

# %%
bb = read("bluebird").reset_index(drop=True)
bb.columns = ["log_sales", "price"]
ex11_17_lm = sp.regress("log_sales ~ price", data=bb)
ex11_17_resid = acf_fit(np.asarray(ex11_17_lm.residuals(), float), 20, pacf=True)
ex11_20_m2 = arima_fit(sp.arima(bb["log_sales"].to_numpy(), order=(1, 0, 4), exog=bb[["price"]], vce="oim"),
                       exog=["price"])
print(ex11_17_lm.summary(), ex11_20_m2.summary(), sep="\n\n")

# %% [markdown]
# ## Exhibits 11.18–11.19 — The same with MA(1) and MA(3) fixed at zero, then AR(1) too
#
# ```r
# chip.m3 = arima(sales, order=c(1,0,4), xreg=data.frame(price), fixed=c(NA,0,NA,0,NA,NA,NA))
# chip.m4 = arima(sales, order=c(0,0,4), xreg=data.frame(price), fixed=c(0,NA,0,NA,NA,NA))
# ```

# %%
ex11_18_m3 = arima_fit(sp.arima(bb["log_sales"].to_numpy(), order=(1, 0, [2, 4]), exog=bb[["price"]], vce="oim"),
                       exog=["price"])
ex11_19_m4 = arima_fit(sp.arima(bb["log_sales"].to_numpy(), order=(0, 0, [2, 4]), exog=bb[["price"]], vce="oim"),
                       exog=["price"])
print(ex11_18_m3.summary(), ex11_19_m4.summary(), sep="\n\n")

# %% [markdown]
# ## Exhibit 11.21 — Public transportation boardings in Denver
#
# ```r
# boardings.m1 = arima(log.boardings, order=c(1,0,0), seasonal=list(order=c(1,0,0), period=12),
#                      xreg=data.frame(log.price))
# ```

# %%
bd = read("boardings").reset_index(drop=True)
bd.columns = ["log_boardings", "log_price"]
ex11_21_boardings = arima_fit(sp.arima(bd["log_boardings"].to_numpy(), order=(1, 0, 0),
                                       seasonal_order=(1, 0, 0, 12), exog=bd[["log_price"]], vce="oim"),
                              exog=["log_price"])
print(ex11_21_boardings.summary())

# %% [markdown]
# ## Exhibit 11.22 — Boardings: MA(3) with $\theta_1 = \theta_2 = 0$ and an additive outlier at $t = 32$
#
# ```r
# boardings.m2 = arima(log.boardings, order=c(1,0,3), seasonal=list(order=c(1,0,0), period=12),
#                      xreg=data.frame(log.price, outlier=c(rep(0,31),1,rep(0,36))), fixed=c(NA,0,0,rep(NA,5)))
# ```
#
# The outlier at $t = 32$ is the one TSA's `detectAO` finds; outlier
# detection itself is not covered.

# %%
bd["outlier"] = (np.arange(1, len(bd) + 1) == 32).astype(float)
ex11_22_m2 = arima_fit(sp.arima(bd["log_boardings"].to_numpy(), order=(1, 0, [3]), seasonal_order=(1, 0, 0, 12),
                                exog=bd[["log_price", "outlier"]], vce="oim"),
                       exog=["log_price", "outlier"])
print(ex11_22_m2.summary())

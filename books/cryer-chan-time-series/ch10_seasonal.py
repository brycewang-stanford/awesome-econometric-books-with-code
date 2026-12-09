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
# # Chapter 10 — Seasonal models
#
# Cryer and Chan (2nd ed.), Chapter 10, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch10.do`](stata/ch10.do).
#
# | R | Stata | StatsPAI |
# |---|---|---|
# | `acf(as.vector(diff(diff(co2), lag=12)), lag.max=36)` | `corrgram DS12.co2, lags(36)` | `sp.corrgram(..., lags=36)` |
# | `arima(co2, order=c(0,1,1), seasonal=list(order=c(0,1,1), period=12))` | `arima co2, arima(0,1,1) sarima(0,1,1,12) noconstant` | `sp.arima(co2, order=(0, 1, 1), seasonal_order=(0, 1, 1, 12))` |
# | `tsdiag(m1.co2, gof.lag=36)` | `wntestq e, lags(K)`, df $K - 2$ | `sp.ljungbox(e, lags=K, model_df=2)` |
# | `plot(m1.co2, n.ahead=48)` | `predict f, y dynamic(tm(2005m1))` | `.forecast(48)` |
# | `ARMAacf(ar=, ma=, lag.max=K)` | `estat acplot` after `arima` held at the parameters | `sp.arma_acf(ar=, ma=, lag_max=K)` |
#
# The residuals start in February 1995, after the 13 months that the regular
# and the seasonal differences use up (the book's
# `window(rstandard(m1.co2), start=c(1995,2))`; standardizing does not
# change their ACF). Only the point forecasts are compared: after
# differencing, Stata's `predict, mse` is the error variance of the
# differenced series, not of the level.
#
# **Theoretical ACFs.** `ARMAacf` takes the AR and MA polynomials multiplied
# out (the seasonal MA $(1 + 0.5B)(1 + 0.8B^{12})$ is `ma=c(0.5, 0, ..., 0,
# 0.8, 0.4)`), and so does `sp.arma_acf`. Stata computes the same ACF with
# `estat acplot` after an `arima` with the multiplicative seasonal terms held
# at the book's values (`from(..., copy) iterate(0)` on a dummy series;
# `armaat` in [`stata/tsa_setup.do`](stata/tsa_setup.do)). `estat acplot`
# saves the autocorrelations in float precision. For the seasonal ARMA of
# Exhibit 10.4 the comparison is at the lags where the ACF is not zero (1,
# 11–13, 23–25, ..., 59–61, the points the book marks): at the other lags
# the ACF is exactly zero, and Stata returns rounding noise of about 1e-14
# there, which the relative difference of `tools/compare.py` would count as
# a difference of 1e-2.
#
# Not covered: the plots.
#
# Original code for this chapter: [`chap10.R`](original/chap10.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from tsa_data import series
from tsafit import Fit, acf_fit, arima_fit, forecast_fit, lb_fit

co2 = series("co2")

# %% [markdown]
# ## Exhibits 10.3–10.4 — Theoretical ACFs of seasonal MA and ARMA models
#
# ```r
# ARMAacf(ma=c(0.5,rep(0,10),0.8,0.4), lag.max=13); ARMAacf(ma=c(-0.5,rep(0,10),0.8,-0.4), lag.max=13)
# ARMAacf(ar=c(rep(0,11),0.75), ma=0.4, lag.max=61); ARMAacf(ar=c(rep(0,11),0.75), ma=-0.4, lag.max=61)
# ```

# %%
def theo_acf(ar=None, ma=None, lags=13, keep=None):
    """sp.arma_acf at lags 1..K (or the lags in keep), terms ac<k>."""
    acf = sp.arma_acf(ar=ar, ma=ma, lag_max=lags)
    keep = list(range(1, lags + 1)) if keep is None else keep
    return Fit(pd.Series(acf.loc[keep].to_numpy(float), index=[f"ac{k}" for k in keep]),
               pd.Series(0.0, index=[f"ac{k}" for k in keep]))


z10 = [0.0] * 10
nz = [1] + [k for s in range(12, 61, 12) for k in (s - 1, s, s + 1)]   # 1, 11-13, ..., 59-61
ex10_3_acf_a = theo_acf(ma=[0.5] + z10 + [0.8, 0.4])
ex10_3_acf_b = theo_acf(ma=[-0.5] + z10 + [0.8, -0.4])
ex10_4_acf_a = theo_acf(ar=[0.0] * 11 + [0.75], ma=[0.4], lags=61, keep=nz)
ex10_4_acf_b = theo_acf(ar=[0.0] * 11 + [0.75], ma=[-0.4], lags=61, keep=nz)
print(ex10_3_acf_a.params.loc[["ac1", "ac11", "ac12", "ac13"]].round(4).to_dict())

# %% [markdown]
# ## Exhibits 10.10–10.13 — Sample ACFs of CO₂ levels and differences
#
# ```r
# acf(as.vector(co2), lag.max=36); acf(as.vector(diff(co2)), lag.max=36)
# acf(as.vector(diff(diff(co2), lag=12)), lag.max=36)
# ```

# %%
dco2 = np.diff(co2)
ex10_10_acf = acf_fit(co2, 36)
ex10_12_acf_d = acf_fit(dco2, 36)
ex10_13_acf_dd = acf_fit(dco2[12:] - dco2[:-12], 36)

# %% [markdown]
# ## Exhibits 10.14–10.17 — The airline model: fit, residual ACF, Ljung–Box
#
# ```r
# m1.co2 = arima(co2, order=c(0,1,1), seasonal=list(order=c(0,1,1), period=12))
# acf(as.vector(window(rstandard(m1.co2), start=c(1995,2))), lag.max=36); tsdiag(m1.co2, gof.lag=36)
# ```

# %%
m1 = sp.arima(co2, order=(0, 1, 1), seasonal_order=(0, 1, 1, 12), vce="oim")
ex10_14_m1 = arima_fit(m1, lost=13)
e1 = m1.residuals[13:]
ex10_15_resid_acf = acf_fit(e1, 36)
ex10_17_lb = lb_fit(e1, [12, 24, 36], model_df=2)
print(ex10_14_m1.summary(), ex10_17_lb.params.round(4).to_dict(), sep="\n")

# %% [markdown]
# ## Exhibit 10.18 — Overfitting: ARIMA(0,1,2)×(0,1,1)₁₂
#
# ```r
# m2.co2 = arima(co2, order=c(0,1,2), seasonal=list(order=c(0,1,1), period=12))
# ```

# %%
ex10_18_m2 = arima_fit(sp.arima(co2, order=(0, 1, 2), seasonal_order=(0, 1, 1, 12), vce="oim"), lost=13)
print(ex10_18_m2.summary())

# %% [markdown]
# ## Exhibits 10.19–10.20 — Forecasts two and four years ahead
#
# ```r
# plot(m1.co2, n.ahead=48)
# ```

# %%
ex10_20_fc = forecast_fit(m1, 48, se=False)
print(ex10_20_fc.params.head(6).to_string())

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
#
# The residuals start in February 1995, after the 13 months that the regular
# and the seasonal differences use up (the book's
# `window(rstandard(m1.co2), start=c(1995,2))`; standardizing does not
# change their ACF). Only the point forecasts are compared: after
# differencing, Stata's `predict, mse` is the error variance of the
# differenced series, not of the level.
#
# Not covered: the theoretical seasonal ACFs of Exhibits 10.1–10.8
# (`ARMAacf`; no StatsPAI function in 1.47.0) and the plots.
#
# Original code for this chapter: [`chap10.R`](original/chap10.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp

from tsa_data import series
from tsafit import acf_fit, arima_fit, forecast_fit, lb_fit

co2 = series("co2")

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

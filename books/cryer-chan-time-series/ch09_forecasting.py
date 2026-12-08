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
# # Chapter 9 — Forecasting
#
# Cryer and Chan (2nd ed.), Chapter 9, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch09.do`](stata/ch09.do).
#
# | R | Stata | StatsPAI |
# |---|---|---|
# | `arima(x, order=c(p,0,0))`; `predict(m, n.ahead=h)` | `arima x, ar(1/p)`; `predict f, y dynamic()`, `predict m, mse dynamic()` | `sp.arima(...)`, `.forecast(h)` |
# | `arima(tempdub, order=c(0,0,0), xreg=harmonic(tempdub,1))` | `arima tempdub c1 s1` | `sp.arima(y, order=(0, 0, 0), exog=X)` |
#
# The forecast standard errors are those of the 95% limits that
# `.forecast()` returns, and $\sqrt{\text{mse}}$ in Stata. All fits are
# exact maximum likelihood with observed-information standard errors.
#
# Not covered: the plots of the forecasts.
#
# Original code for this chapter: [`chap9.R`](original/chap9.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from tsa_data import read, series
from tsafit import arima_fit, forecast_fit

# %% [markdown]
# ## Exhibits 9.1 and 9.3 — AR(1) for the color property and its forecasts
#
# ```r
# m1.color = arima(color, order=c(1,0,0)); plot(m1.color, n.ahead=12)
# ```

# %%
m1 = sp.arima(series("color"), order=(1, 0, 0), vce="oim")
ex9_1_color_fc = forecast_fit(m1, 12)
print(ex9_1_color_fc.summary())

# %% [markdown]
# ## Exhibit 9.2 — Cosine trend with white-noise errors, and its forecasts
#
# ```r
# m5.tempdub = arima(tempdub, order=c(0,0,0), xreg=har.)
# newhar. = harmonic(ts(rep(1,24), start=c(1976,1), freq=12), 1)
# ```

# %%
td = read("tempdub")


def harmonics(time):
    return pd.DataFrame({"c1": np.cos(2 * np.pi * time), "s1": np.sin(2 * np.pi * time)})


m5 = sp.arima(td["tempdub"].to_numpy(float), order=(0, 0, 0),
              exog=harmonics(td.index.to_numpy(float)), vce="oim")
ex9_2_tempdub = arima_fit(m5, exog=["c1", "s1"])
ex9_2_tempdub_fc = forecast_fit(m5, 24, exog=harmonics(1976 + np.arange(24) / 12))
print(ex9_2_tempdub.summary())

# %% [markdown]
# ## Exhibit 9.4 — Forecasts of the square root of the hare abundance
#
# ```r
# m1.hare = arima(sqrt(hare), order=c(3,0,0)); plot(m1.hare, n.ahead=25)
# ```

# %%
mh = sp.arima(np.sqrt(series("hare")), order=(3, 0, 0), vce="oim")
ex9_4_hare_fc = forecast_fit(mh, 25)
print(ex9_4_hare_fc.params.head().to_string())

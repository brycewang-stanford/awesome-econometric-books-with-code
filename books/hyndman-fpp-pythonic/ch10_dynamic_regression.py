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
# # Chapter 10 — Dynamic regression models
#
# *Forecasting: Principles and Practice, the Pythonic Way*, Chapter 10, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch10.do`](stata/ch10.do).
#
# | Book (statsforecast) | Stata | StatsPAI |
# |---|---|---|
# | `AutoARIMA()` with exogenous columns | `arima y x, arima(p,0,q)` | `sp.arima(y, order, exog=X)` |
# | the same with `d = 1` | `arima D.y D.(x), arima(p,0,q)` | `sp.arima(y, (p,1,q), exog=X)` |
# | `sf.predict(h, X_df=future)` | `predict, y dynamic()` + ψ-weights | `.forecast(h, exog=X_future)` |
# | `acorr_ljungbox(resid, lags=[k], model_df=m)` | `wntestq e, lags(k)` | `sp.ljungbox(e, k, model_df=m)` |
#
# A regression with ARIMA(p,1,q) errors is fitted in Stata on the
# differenced outcome and regressors; a constant there is the drift. As
# in Chapter 9, `sp.arima(auto=True)` chooses the orders and the fixed
# orders are compared.
#
# **Left out.** The comparison of the insurance models with 0–3 lags of
# advertising by AICc (`AutoARIMA` picks a different error model for each
# lag set); only the chosen model with one lag is checked.
#
# Original code for this chapter:
# [`10-dynamic-regression.py`](original/10-dynamic-regression.py)
# ([sources and licence](original/README.md)).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import fp_data
from fpfit import arima_fit, fcast_fit, ic_aicc, join, lb_fit, scalars

warnings.filterwarnings("ignore")

# %% [markdown]
# ## 10.2 Regression with ARIMA errors — US consumption on income
#
# `AutoARIMA` picks ARIMA(1,0,2) errors with an intercept. Ljung–Box at lag
# 8 (3 df) on the innovation residuals; eight quarters ahead with income
# at its mean.

# %%
us_change = fp_data.read("US_change", parse_dates=["ds"]).rename(columns={"y": "Consumption"})
fp_data.save("ch10_us_change", us_change[["ds", "Consumption", "Income"]])
cons, inc = us_change["Consumption"].to_numpy(), us_change[["Income"]].to_numpy()
print("auto:", sp.arima(cons, auto=True, exog=inc).order)
us_fit = sp.arima(cons, order=(1, 0, 2), exog=inc, trend="c")
sec10_2_us_change = arima_fit(us_fit, exog=["x1"])
sec10_2_us_change_ic = ic_aicc(us_fit)
sec10_2_us_change_lb = lb_fit(us_fit.residuals, 8, model_df=3)
sec10_3_us_change_fc = fcast_fit(us_fit, 8, exog=np.full((8, 1), inc.mean()))
us_fit.params

# %% [markdown]
# ## 10.3 Forecasting — daily electricity demand in Victoria, 2014
#
# Demand (GWh) on maximum temperature, its square and a working-day
# dummy, with ARIMA(2,1,2)(2,0,0)₇ errors. Two weeks ahead at 26°C.

# %%
vic = fp_data.read("vic_elec", parse_dates=["ds"])
vic = (vic.loc[vic["ds"] >= "2014"].pivot(index=["ds", "Holiday"], columns="unique_id", values="y")
       .reset_index(level="Holiday"))
daily = vic.resample("D").agg({"Demand": "sum", "Temperature": "max", "Holiday": "first"}).reset_index()
daily["Demand"] /= 1e3
weekend = daily["ds"].dt.dayofweek.isin([5, 6])
daily["Weekday"] = (~daily["Holiday"].astype(bool) & ~weekend).astype(float)
daily["Temp2"] = daily["Temperature"] ** 2
fp_data.save("ch10_vic", daily[["ds", "Demand", "Temperature", "Weekday", "Temp2"]])
X = daily[["Temperature", "Weekday", "Temp2"]].to_numpy()
vic_fit = sp.arima(daily["Demand"].to_numpy(), order=(2, 1, 2), seasonal_order=(2, 0, 0, 7), exog=X)
sec10_3_vic = arima_fit(vic_fit, exog=["x1", "x2", "x3"], lost=1)
sec10_3_vic_lb = lb_fit(vic_fit.residuals[1:], 14, model_df=8)
future_days = pd.date_range(daily["ds"].iloc[-1], periods=15, freq="D")[1:]
Xf = np.column_stack([np.full(14, 26.0), (~future_days.dayofweek.isin([5, 6])).astype(float),
                      np.full(14, 26.0 ** 2)])
fp_data.save("ch10_vic_future", pd.DataFrame({"Temperature": Xf[:, 0], "Weekday": Xf[:, 1], "Temp2": Xf[:, 2]}))
sec10_3_vic_fc = fcast_fit(vic_fit, 14, exog=Xf)
vic_fit.params

# %% [markdown]
# ## 10.4 Stochastic and deterministic trends — air passengers
#
# Deterministic: a linear trend with AR(1) errors (`d = 0, max_p = 1`).
# Stochastic: ARIMA(0,1,1) with drift (`d = 1`). Twenty years ahead.

# %%
air = fp_data.read("aus_airpassengers", index_col=0).rename(columns={"Passengers": "y"})
air["trend"] = np.arange(1, len(air) + 1.0)
fp_data.save("ch10_air", air)
ay = air["y"].to_numpy()
det = sp.arima(ay, order=(1, 0, 0), exog=air[["trend"]].to_numpy(), trend="c")
sec10_4_air_det = arima_fit(det, exog=["x1"])
sec10_4_air_det_fc = fcast_fit(det, 20, exog=(len(ay) + np.arange(1, 21.0))[:, None])
sto = sp.arima(ay, order=(0, 1, 1), trend="c")
sec10_4_air_stoch = arima_fit(sto, lost=1)
sec10_4_air_stoch_fc = fcast_fit(sto, 20)
pd.DataFrame({"deterministic": det.forecast(20, exog=(len(ay) + np.arange(1, 21.0))[:, None])["forecast"], "stochastic": sto.forecast(20)["forecast"]}).iloc[[0, 9, 19]]

# %% [markdown]
# ## 10.5 Dynamic harmonic regression — Australian café spending
#
# Log monthly turnover 2004–2018 with K = 1, …, 6 Fourier pairs and
# non-seasonal ARIMA errors chosen by AICc (all with d = 1 and a drift).

# %%
retail = fp_data.read("aus_retail", parse_dates=["Month"])
industry = "Cafes, restaurants and takeaway food services"
cafe = (retail.loc[retail["Month"].between("2004", "2018-12-01") & (retail["Industry"] == industry)]
        .groupby("Month", as_index=False)["Turnover"].sum())
cafe["y"] = np.log(cafe["Turnover"])
fp_data.save("ch10_cafe", cafe[["Month", "y"]])
cafe_y = cafe["y"].to_numpy()
cafe_orders = {}
for K in range(1, 7):
    F = sp.fourier_terms(len(cafe_y), 12, K).to_numpy()
    auto = sp.arima(cafe_y, auto=True, exog=F)
    cafe_orders[K] = auto.order
    fit = sp.arima(cafe_y, order=auto.order, exog=F, trend="c")
    names = [f"x{j}" for j in range(1, F.shape[1] + 1)]
    globals()[f"sec10_5_cafe_k{K}"] = arima_fit(fit, exog=names, lost=1)
    globals()[f"sec10_5_cafe_k{K}_ic"] = ic_aicc(fit)
cafe_orders

# %% [markdown]
# ## 10.6 Lagged predictors — insurance quotes and TV advertising
#
# Quotes on advertising and its first lag, ARIMA(1,0,2) errors; a year
# ahead with advertising at 8.

# %%
ins = fp_data.read("insurance", parse_dates=["ds"])
ins["TV_1"] = ins["TVadverts"].shift(1)
fp_data.save("ch10_insurance", ins[["ds", "Quotes", "TVadverts", "TV_1"]])
fit_df = ins.dropna()
Xi = fit_df[["TVadverts", "TV_1"]].to_numpy()
ins_fit = sp.arima(fit_df["Quotes"].to_numpy(), order=(1, 0, 2), exog=Xi, trend="c")
sec10_6_insurance = arima_fit(ins_fit, exog=["x1", "x2"])
Xi_f = np.column_stack([np.full(12, 8.0), np.r_[ins["TVadverts"].iloc[-1], np.full(11, 8.0)]])
sec10_6_insurance_fc = fcast_fit(ins_fit, 12, exog=Xi_f)

fc = ins_fit.forecast(12, exog=Xi_f)
fig, ax = plt.subplots(figsize=(8, 3.5))
ax.plot(ins["ds"], ins["Quotes"], color="black", lw=1)
future = pd.date_range(ins["ds"].iloc[-1], periods=13, freq="MS")[1:]
ax.plot(future, fc["forecast"])
ax.fill_between(future, fc["lower"], fc["upper"], alpha=0.3)
ax.set(title="Forecast quotes with future advertising set to 8", ylabel="Quotes")
plt.show()

# %%
PARITY_NOTES = {
    "sec10_5_cafe_k3": "Fourier K = 3 with ARIMA(2,1,4) errors: Stata's arima stops at a local maximum "
                       "(log L 408.44 against StatsPAI's 412.36; one MA standard error is 0, a singular "
                       "Hessian). K = 1, 2, 4, 5, 6 agree.",
    "sec10_5_cafe_k3_ic": "The same local maximum of Stata's fit (see sec10_5_cafe_k3).",
}

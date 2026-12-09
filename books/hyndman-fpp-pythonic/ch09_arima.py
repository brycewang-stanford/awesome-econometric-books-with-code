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
# # Chapter 9 — ARIMA models
#
# *Forecasting: Principles and Practice, the Pythonic Way*, Chapter 9, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch09.do`](stata/ch09.do).
#
# | Book (statsforecast / statsmodels) | Stata | StatsPAI |
# |---|---|---|
# | `acorr_ljungbox(e, lags=[k], model_df=m)` | `wntestq e, lags(k)` | `sp.ljungbox(e, k, model_df=m)` |
# | `kpss(y, nlags=5)` | `kpss y, maxlag(5) notrend` | `sp.unitroot(y, test="kpss", lags=5)` |
# | `ndiffs`, `nsdiffs` | — | `sp.ndiffs`, `sp.nsdiffs` |
# | `ARIMA(order=(p,d,q), seasonal_order=(P,D,Q), season_length=m)` | `arima y, arima(p,d,q) sarima(P,D,Q,m)` | `sp.arima(y, order, seasonal_order)` |
# | `AutoARIMA(...)` | — (the order it picks is fitted) | `sp.arima(y, auto=True, ...)` |
# | `sf.forecast(h, level=[80, 95])` | `predict, y dynamic()` + ψ-weights | `.forecast(h)` |
#
# The book's `AutoARIMA` searches are run with `sp.arima(auto=True)`, which
# ranks the models by AICc as `AutoARIMA` does (`ic="aicc"`); they pick the
# same orders as the book (Egypt ARIMA(2,0,1) with a mean, the CAF search
# ARIMA(3,1,0), leisure ARIMA(2,1,0)(1,1,1)₁₂, cement ARIMA(1,0,1)(2,1,1)₄
# with drift), and those fixed orders are compared with Stata's exact-ML
# `arima`. Stata's N counts the observations left after differencing, which
# is StatsPAI's `n_used`. The forecast standard errors of the do-file come
# from the ψ-weights of the fitted model.
#
# **Left out.** The population example compares `AutoARIMA` with `AutoETS`
# by cross-validation (ETS is not in Stata); the cement comparison with
# ETS is in Chapter 8's notes. The AR(1) simulation at the end draws
# unseeded random numbers.
#
# Original code for this chapter: [`09-arima.py`](original/09-arima.py)
# ([sources and licence](original/README.md)).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import fp_data
from fpfit import arima_fit, fcast_fit, ic_aicc, join, lb_fit, scalars

warnings.filterwarnings("ignore", module="statsmodels")

# %% [markdown]
# ## 9.1 Stationarity and differencing — Google 2015

# %%
gafa = fp_data.read("gafa_stock", parse_dates=["ds"])
google = gafa.loc[(gafa["unique_id"] == "GOOG_Close") & (gafa["ds"].dt.year == 2015), ["ds", "y"]]
google = google.reset_index(drop=True)
fp_data.save("ch09_google", google)
gy = google["y"].to_numpy()
sec9_1_goog_lb = lb_fit(np.diff(gy), 10)
sec9_1_goog_lb.params

# %% [markdown]
# ### Unit root tests — KPSS with 5 lags, and `ndiffs`

# %%
k_level = sp.unitroot(gy, test="kpss", lags=5)
k_diff = sp.unitroot(np.diff(gy), test="kpss", lags=5)
sec9_1_goog_kpss = scalars(level=k_level.statistic, diff=k_diff.statistic)
print(k_level, k_diff, "ndiffs:", sp.ndiffs(gy), sep="\n")

# %% [markdown]
# Total Australian retail turnover (log): `nsdiffs` then `ndiffs` of the
# seasonally differenced series. These are integers from STL-strength and
# KPSS rules that Stata does not have, so they are run only.

# %%
retail = fp_data.read("aus_retail", parse_dates=["Month"]).groupby("Month", as_index=False)["Turnover"].sum()
lt = np.log(retail["Turnover"].to_numpy())
print("nsdiffs:", sp.nsdiffs(lt, 12), " ndiffs after D=1:", sp.ndiffs(lt[12:] - lt[:-12]))

# %% [markdown]
# ## 9.7 ARIMA modelling — Egyptian exports
#
# `AutoARIMA(allowmean=True)` picks ARIMA(2,0,1) with a mean; then the
# AR(4) of the book. Ten-year forecasts of the first.

# %%
econ = fp_data.read("global_economy", parse_dates=[2])
egypt = econ.loc[econ["Code"] == "EGY", ["ds", "Exports"]].rename(columns={"Exports": "y"})
fp_data.save("ch09_egypt", egypt.reset_index(drop=True))
ey = egypt["y"].to_numpy()
auto_egypt = sp.arima(ey, auto=True)
print("auto order:", auto_egypt.order)
egypt201 = sp.arima(ey, order=(2, 0, 1), trend="c")
sec9_7_egypt_201 = arima_fit(egypt201)
sec9_7_egypt_201_ic = ic_aicc(egypt201)
sec9_7_egypt_201_fc = fcast_fit(egypt201, 10)
egypt400 = sp.arima(ey, order=(4, 0, 0), trend="c")
sec9_7_egypt_400 = arima_fit(egypt400)
sec9_7_egypt_400_ic = ic_aicc(egypt400)
pd.DataFrame({"ARIMA(2,0,1)": sec9_7_egypt_201.params, "AR(4)": sec9_7_egypt_400.params})

# %% [markdown]
# ### Central African Republic exports
#
# ARIMA(2,1,0), ARIMA(0,1,3), the stepwise choice ARIMA(2,1,2) and the
# full-search choice ARIMA(3,1,0); Ljung–Box (lag 10, 3 degrees of
# freedom) on the residuals of ARIMA(3,1,0) and its ten-year forecasts.

# %%
caf = econ.loc[econ["Code"] == "CAF", ["ds", "Exports"]].rename(columns={"Exports": "y"})
fp_data.save("ch09_caf", caf.reset_index(drop=True))
cy = caf["y"].to_numpy()
print("stepwise:", sp.arima(cy, auto=True).order)
caf_fits = {o: sp.arima(cy, order=o) for o in [(2, 1, 0), (0, 1, 3), (2, 1, 2), (3, 1, 0)]}
sec9_7_caf_210 = arima_fit(caf_fits[(2, 1, 0)])
sec9_7_caf_013 = arima_fit(caf_fits[(0, 1, 3)])
sec9_7_caf_212 = arima_fit(caf_fits[(2, 1, 2)])
sec9_7_caf_310 = arima_fit(caf_fits[(3, 1, 0)])
sec9_7_caf_ic = join(*[ic_aicc(r).__class__(ic_aicc(r).params.add_prefix(f"m{''.join(map(str, o))}_"),
                                            ic_aicc(r).std_errors.add_prefix(f"m{''.join(map(str, o))}_"))
                       for o, r in caf_fits.items()])
sec9_7_caf_lb = lb_fit(caf_fits[(3, 1, 0)].residuals[1:], 10, model_df=3)
sec9_7_caf_fc = fcast_fit(caf_fits[(3, 1, 0)], 10)
sec9_7_caf_ic.params.round(2)

# %% [markdown]
# ## 9.9 Seasonal ARIMA — US leisure and hospitality employment
#
# Since 2001, in millions. ARIMA(0,1,2)(0,1,1)₁₂, ARIMA(2,1,0)(0,1,1)₁₂ and
# the search choice ARIMA(2,1,0)(1,1,1)₁₂; three years of forecasts from
# the last.

# %%
emp = fp_data.read("us_employment", parse_dates=["ds"])
leisure = emp.loc[(emp["unique_id"] == "Leisure and Hospitality") & (emp["ds"] >= "2001"), ["ds", "y"]]
leisure = leisure.assign(y=leisure["y"] / 1e3).reset_index(drop=True)
fp_data.save("ch09_leisure", leisure)
ly = leisure["y"].to_numpy()
lfits = {name: sp.arima(ly, order=o, seasonal_order=so + (12,))
         for name, o, so in [("012011", (0, 1, 2), (0, 1, 1)), ("210011", (2, 1, 0), (0, 1, 1)),
                             ("210111", (2, 1, 0), (1, 1, 1))]}
sec9_9_leisure_012011 = arima_fit(lfits["012011"])
sec9_9_leisure_210011 = arima_fit(lfits["210011"])
sec9_9_leisure_210111 = arima_fit(lfits["210111"])
sec9_9_leisure_ic = join(*[scalars(**{f"m{k}_{n}": v for n, v in ic_aicc(r).params.items()})
                           for k, r in lfits.items()])
sec9_9_leisure_lb = lb_fit(lfits["210111"].residuals[13:], 24, model_df=4)
sec9_9_leisure_fc = fcast_fit(lfits["210111"], 36)
sec9_9_leisure_ic.params.round(1)

# %% [markdown]
# ### Corticosteroid (H02) drug sales
#
# Log monthly cost in $m. Nine ARIMA(p,0,q)(P,1,Q)₁₂ candidates ranked by
# AICc, the Ljung–Box test (lag 36, 6 df) of ARIMA(3,0,1)(0,1,2)₁₂ and its
# two-year forecasts; then all sixteen candidates fitted without the last
# 24 months and ranked by test RMSE.

# %%
pbs = fp_data.read("PBS_unparsed", parse_dates=["Month"])
h02 = (pbs.loc[pbs["ATC2"] == "H02"].assign(Cost=lambda x: x["Cost"] / 1e6)
       .groupby("Month", as_index=False)["Cost"].sum())
h02["y"] = np.log(h02["Cost"])
fp_data.save("ch09_h02", h02[["Month", "y"]])
hy = h02["y"].to_numpy()

candidates = ["300210", "301210", "302210", "301110", "301011", "301012", "301111", "303011", "302011",
              "210010", "210011", "210110", "211011", "212011", "213011", "214011"]


def orders(code):
    p, d, q, P, D, Q = map(int, code)
    return (p, d, q), (P, D, Q, 12)


h02_fits = {c: sp.arima(hy, order=orders(c)[0], seasonal_order=orders(c)[1]) for c in candidates[:9]}
sec9_9_h02_aicc = scalars(**{f"m{c}": r.aicc for c, r in h02_fits.items()})
sec9_9_h02_301012 = arima_fit(h02_fits["301012"])
sec9_9_h02_lb = lb_fit(h02_fits["301012"].residuals[12:], 36, model_df=6)
sec9_9_h02_fc = fcast_fit(h02_fits["301012"], 24)

train, test = hy[:-24], hy[-24:]
rmse = {}
for c in candidates:
    o, so = orders(c)
    f = sp.arima(train, order=o, seasonal_order=so).forecast(24)["forecast"].to_numpy()
    rmse[c] = np.sqrt(np.mean((f - test) ** 2))
sec9_9_h02_rmse = scalars(**{f"m{c}": v for c, v in rmse.items()})
pd.Series(rmse).sort_values().round(4)

# %%
fc = h02_fits["301012"].forecast(24)
fig, ax = plt.subplots(figsize=(8, 3.5))
ax.plot(h02["Month"], h02["Cost"], color="black", lw=1)
future = pd.date_range(h02["Month"].iloc[-1], periods=25, freq="MS")[1:]
ax.plot(future, np.exp(fc["forecast"]), color="C0")
ax.fill_between(future, np.exp(fc["lower"]), np.exp(fc["upper"]), alpha=0.3)
ax.set(title="Corticosteroid drug sales", ylabel="$AU (millions)")
plt.show()

# %% [markdown]
# ## 9.10 ARIMA vs ETS — quarterly cement production
#
# Training data 1988 Q1 – 2007 Q4; `AutoARIMA(season_length=4)` picks
# ARIMA(1,0,1)(2,1,1)₄ with drift. Ljung–Box at lag 16 with 5 df, and the
# ten-quarter forecasts.

# %%
production = fp_data.read("aus_production", parse_dates=["ds"])
cement = production.loc[production["ds"] >= "1988", ["ds", "Cement"]].rename(columns={"Cement": "y"})
cement = cement.reset_index(drop=True)
fp_data.save("ch09_cement", cement.assign(train=(cement["ds"] < "2008").astype(int)))
cy_train = cement.loc[cement["ds"] < "2008", "y"].to_numpy()
cement_auto = sp.arima(cy_train, auto=True, period=4)
print("auto:", cement_auto.order, cement_auto.seasonal_order)
cement_fit = sp.arima(cy_train, order=(1, 0, 1), seasonal_order=(2, 1, 1, 4), trend="c")
# Stata's constant is the mean of the seasonally differenced series, which
# is 4 x StatsPAI's drift per quarter; the drift is put on that scale.
sec9_10_cement = arima_fit(cement_fit)
sec9_10_cement.params["const"] *= 4
sec9_10_cement.std_errors["const"] *= 4
sec9_10_cement_lb = lb_fit(cement_fit.residuals[4:], 16, model_df=5)
sec9_10_cement_fc = fcast_fit(cement_fit, 10)
cement_fit.params

# %%
PARITY_NOTES = {
    "sec9_9_h02_aicc": "ARIMA(3,0,3)(0,1,1)12: Stata's arima stops at a local maximum (log L 252.198 "
                       "from both starts); Stata's own likelihood at StatsPAI's estimates is 252.954, "
                       "so StatsPAI's fit is the maximum. The other eight candidates agree.",
    "sec9_9_h02_rmse": "Training fits of ARIMA(3,0,3)(0,1,1), (2,1,3)(0,1,1) and (2,1,4)(0,1,1): "
                       "Stata stops at local maxima (e.g. 214011: log L 234.18 against StatsPAI's "
                       "237.78), so their test RMSE differ; the other thirteen agree.",
    "sec9_10_cement_fc": "Point forecasts agree; the forecast standard errors differ by 0.08-0.14% "
                         "(h = 1: 102.868 vs sigma = 102.720). StatsPAI gives the exact finite-sample "
                         "Kalman MSE (R predict.Arima is also above sigma), the do-file the asymptotic "
                         "sigma*(sum psi^2)^(1/2): a convention, not an error.",
}

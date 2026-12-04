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
# # Chapter 13 — Time series models: further topics
#
# Ruppert & Matteson, *SDAFE* 2e, Chapter 13 (`tsII.R`), with StatsPAI.
# Stata reference: [`stata/ch13.do`](stata/ch13.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `arima(x, order, seasonal=list(order, period))` | `sp.arima(order=, seasonal_order=, vce="oim")` | `arima, arima() sarima() vce(oim)` |
# | `predict(fit, n.ahead, se.fit=TRUE)` | `.forecast(h)` | `predict, y dynamic()`; the level's forecast variance from the psi weights (Mata) |
# | `durbinWatsonTest`, `dwtest` | `sp.estat(fit, "dwatson")` | `estat dwatson` |
# | `tseries::adf.test`, `kpss.test` | `sp.unitroot` | `dfuller`, `kpss` (SSC) |
# | `sandwich::NeweyWest(fit, lag, prewhite=F)` | `sp.regress(vce="hac", hac_lags=, hac_small=True)` | `newey, lag()` |
# | `arima(y, order, xreg=X)` | `sp.arima(exog=X)` | `arima y X, ar() / ma()` |
# | `ar(X, order.max=1)` (Yule–Walker) | `sp.var(lags=1)` (OLS) | `var, lags(1)` (OLS) |
#
# **HAC standard errors.** R's `NeweyWest` has no small-sample factor by
# default; Stata's `newey` multiplies by n/(n - k). StatsPAI computes both
# (`hac_small`); `hac_small=True` is compared with Stata, and R's
# numbers are smaller by the factor sqrt((n - k)/n).
#
# **VARs.** R's `ar()` fits a VAR by Yule–Walker; StatsPAI and Stata fit
# it by least squares, so the VAR(1) coefficients below are the OLS ones and
# differ slightly from the book's.
#
# **Not covered.** `auto.arima`, the multivariate Ljung–Box test (the
# book's own `mLjungBox`), fractional differencing (`fracdiff`), the
# simulations (R's random numbers), `IncomeUK`, `FrozenJuice` and
# `MacroVars.csv` (not in the data archive), plots.
#
# Original code for this chapter: [`tsII.R`](original/tsII.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from sd_data import frame
from sdfit import Fit, scalars, arima_fit, fcast_fit, lb

warnings.filterwarnings("ignore")

PARITY_NOTES = {
    k: "estimates and standard errors match; sp.arima's n counts the 168 undifferenced observations, Stata's e(N) "
       "the 163 left after the regular and the seasonal difference"
    for k in ["ex13_1_s111", "ex13_1_s011"]
}


def arima(y, order, **kw):
    return sp.arima(np.asarray(y, float), order=order, vce="oim", **kw)


def var_eq(v, eq):
    """One equation of an sp.var fit, as Stata's var stores it."""
    keys = [k for k in v.params.index if k.startswith(eq + ":")]
    names = [k.split(":", 1)[1] for k in keys]
    return Fit(pd.Series(v.params[keys].to_numpy(float), index=names),
               pd.Series(v.std_errors[keys].to_numpy(float), index=names), nobs=int(v.n_obs))


# %% [markdown]
# ## Housing starts (Hstarts): seasonal ARIMA models and 16-quarter forecasts

# %%
hs = frame("Hstarts").hs.to_numpy(float)
ex13_1_s111 = arima_fit(arima(hs, (1, 1, 1), seasonal_order=(1, 1, 1, 4)))
hs_s011 = arima(hs, (1, 1, 1), seasonal_order=(0, 1, 1, 4))
ex13_1_s011 = arima_fit(hs_s011)
ex13_1_forecast = fcast_fit(hs_s011.forecast(16))
ex13_1_s111, ex13_1_s011, ex13_1_forecast

# %% [markdown]
# ## Weekly interest rates: Durbin–Watson, the regression in levels, Newey–West

# %%
w = frame("WeekInt")
d = w[["cm10", "aaa", "cm30", "ff"]].diff().dropna().add_suffix("_dif")
fit = sp.regress("aaa_dif ~ cm10_dif + cm30_dif", d)
ex13_2_dw = float(sp.estat(fit, "dwatson", print_results=False)["statistic"])
ex13_3_levels = sp.regress("aaa ~ cm10 + cm30", w)
res = pd.Series(np.asarray(ex13_3_levels.residuals(), float))
n = len(res)
ex13_3_adf = float(sp.unitroot(res, test="adf", trend="ct", lags=int((n - 1) ** (1 / 3))).statistic)
ex13_3_kpss = float(sp.unitroot(res, test="kpss", trend="c", lags=int(3 * np.sqrt(n) / 13)).statistic)
ex13_4_nw0 = sp.regress("aaa_dif ~ cm10_dif + cm30_dif", d, vce="hac", hac_lags=0, hac_small=True)
ex13_4_nw3 = sp.regress("aaa_dif ~ cm10_dif + cm30_dif", d, vce="hac", hac_lags=3, hac_small=True)
ex13_2_dw, ex13_3_levels.summary(), ex13_3_adf, ex13_3_kpss, ex13_4_nw3.summary()

# %% [markdown]
# ## Ice cream consumption: regression, Durbin–Watson, AR(1) and MA(1) errors

# %%
ice = frame("Icecream")
ex13_5_ice = sp.regress("cons ~ income + price + temp", ice)
ex13_5_dw = float(sp.estat(ex13_5_ice, "dwatson", print_results=False)["statistic"])
X = ice[["income", "price", "temp"]]
ex13_5_ice_ar1 = arima_fit(arima(ice.cons, (1, 0, 0), exog=X))
ex13_5_ice_ma1 = arima_fit(arima(ice.cons, (0, 0, 1), exog=X))
ex13_5_ice.summary(), ex13_5_dw, ex13_5_ice_ar1, ex13_5_ice_ma1

# %% [markdown]
# ## CPI and industrial production: a VAR(1) of the log changes

# %%
cpi = np.log(frame("CPI.dat").CPI.to_numpy(float)[768:900])
ip = np.log(frame("IP.dat").IP.to_numpy(float)[696:828])
ci = pd.DataFrame({"cpi": np.diff(cpi), "ip": np.diff(ip)})
var_ci = sp.var(ci, lags=1)
ex13_6_var_cpi = var_eq(var_ci, "cpi")
ex13_6_var_ip = var_eq(var_ci, "ip")
ex13_6_var_cpi, ex13_6_var_ip

# %% [markdown]
# ## Treasury bills (Mishkin): Newey–West; unemployment with regressors (USMacroG); VAR(1) of TbGdpPi changes

# %%
mk = frame("Mishkin")
mk_d = pd.DataFrame({"tb1_dif": mk.tb1.diff(), "tb3_dif": mk.tb3.diff()}).dropna()
ex13_7_tb_nw0 = sp.regress("tb1_dif ~ tb3_dif", mk_d, vce="hac", hac_lags=0, hac_small=True)
mac = frame("USMacroG")
ex13_8_unemp = arima_fit(arima(mac.unemp, (1, 0, 0), exog=mac[["invest", "government"]]))
tbd = frame("TbGdpPi").diff().dropna()
var_tb = sp.var(tbd, lags=1)
ex13_9_var_r, ex13_9_var_y, ex13_9_var_pi = (var_eq(var_tb, e) for e in ["r", "y", "pi"])
ex13_7_tb_nw0.summary(), ex13_8_unemp, ex13_9_var_r, ex13_9_var_y, ex13_9_var_pi

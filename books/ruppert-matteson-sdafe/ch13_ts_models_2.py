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
# | `auto.arima(x, ic=)` (forecast) | `sp.arima(auto=True, ic=)` | `arima` at the selected order, `estat ic` |
# | `mLjungBox(X, lag)` (`SDAFE2.R`) | `sp.mq(X, lags=)` | the statistic in Mata |
# | `fracdiff(x, nar=0, nma=0)` | `sp.arfima(x)` (exact ML) | `arfima` |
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
# **New in StatsPAI 1.48.0.** `auto.arima`, the multivariate Ljung–Box
# test and the ARFIMA fit (sections at the end). Stata has no
# `auto.arima`: the search is forecast's stepwise path, which StatsPAI
# repeats (the same model as R); Stata fits the selected model. `fracdiff`
# maximises an approximate likelihood (Haslett–Raftery); StatsPAI and
# Stata's `arfima` maximise the exact Gaussian likelihood, so the book's
# d differs in the third digit.
#
# **Not covered.** `auto.arima` on `diffseries(y, 0.378)` (no fractional
# differencing filter in StatsPAI), the simulations (R's random numbers),
# `IncomeUK`, `FrozenJuice` and `MacroVars.csv` (not in the data
# archive), plots.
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
    "ex13_19_arfima_cpi": "StatsPAI 1.48.0 problem: the estimates agree with Stata's arfima to 1e-7, but "
                          "sp.arfima's standard errors depend on the scale of the data when the variance is "
                          "small (sigma2 = 1.03e-4): SE(sigma2) 1.10e-6 against Stata's 6.56e-6 "
                          "(= sigma2 sqrt(2/n)), SE(d) 0.030724 against 0.030696. With the series times 10 "
                          "StatsPAI gives Stata's SEs; on the inflation rate (ex13_19_arfima) all agree.",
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

# %% [markdown]
# ## Example 13.3: `auto.arima` on the residuals of the differenced regression
#
# ```r
# fit = lm(aaa_dif~cm10_dif+cm30_dif)
# resid = residuals(fit)
# auto.arima(resid,ic="bic")
# auto.arima(resid, ic="aic")
# ```
#
# BIC selects white noise with zero mean, AIC an MA(3) with zero mean (R:
# ma1 −0.0857, ma2 0.0770, ma3 0.0888, AIC −2337.09). StatsPAI picks the
# same models; Stata fits the MA(3) and gives its AIC and BIC.

# %%
res13_3 = np.asarray(fit.residuals(), float)
auto_bic = sp.arima(res13_3, auto=True, ic="bic", vce="oim")
auto_aic = sp.arima(res13_3, auto=True, ic="aic", vce="oim")
print("BIC:", auto_bic.order, " AIC:", auto_aic.order)
ex13_3_auto_aic = arima_fit(auto_aic)
ex13_3_auto_ic = scalars(aic=auto_aic.aic, bic=auto_aic.bic, ll=auto_aic.log_likelihood)
ex13_3_auto_aic, ex13_3_auto_ic

# %% [markdown]
# ## Figure 13.13: the multivariate Ljung–Box test of the CPI and IP changes
#
# ```r
# CPI_IP = cbind(cpi_diff1, ip_diff1)
# source("SDAFE2.R")
# mLjungBox(CPI_IP, lag = 10)
# ```
#
# R prints Q(10) = 532.48 with 40 degrees of freedom. `sp.mq` gives
# Q(m) for m = 1, ..., 10; Stata computes the same sums in Mata.

# %%
mq = sp.mq(ci, lags=10)
ex13_6_mq = scalars(**{f"Q{m}": mq.loc[m, "Q"] for m in mq.index})
mq

# %% [markdown]
# ## Example 13.19 and R lab 13.8.5: long memory (ARFIMA(0, d, 0))
#
# ```r
# y = as.vector(Mishkin[,1])
# fit.frac = fracdiff(y,nar=0,nma=0)
# cpi = as.vector(Mishkin[,5])
# DiffSqrtCpi = diff(sqrt(cpi))
# fit.frac = fracdiff(DiffSqrtCpi,nar=0,nma=0)
# ```
#
# `fracdiff` gives d = 0.3775 for the inflation rate and 0.4104 for the
# differenced square root of the CPI (R 4, fracdiff 1.5); the exact
# maximum likelihood estimates are 0.3769 and 0.4079.

# %%
def arfima_fit(r):
    p, se = r.params, r.se
    names = ["_cons", "d", "sigma2"]
    return Fit(pd.Series([float(p[k]) for k in ("const", "d", "sigma2")], index=names),
               pd.Series([float(se[k]) for k in ("const", "d", "sigma2")], index=names), nobs=int(r.n))


infl = mk.pai1.to_numpy(float)
ex13_19_arfima = arfima_fit(sp.arfima(infl))
ex13_19_arfima_cpi = arfima_fit(sp.arfima(np.diff(np.sqrt(mk.cpi.to_numpy(float)))))
ex13_19_arfima, ex13_19_arfima_cpi

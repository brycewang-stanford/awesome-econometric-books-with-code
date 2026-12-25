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
# # Chapter 12 — Time series models: basics
#
# Ruppert & Matteson, *SDAFE* 2e, Chapter 12 (`univTS.R`), with
# StatsPAI. Stata reference: [`stata/ch12.do`](stata/ch12.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `Box.test(x, lag, type="Ljung", fitdf)` | `sp.ljungbox(x, lags, model_df)` | `wntestq` (p-value with lag - fitdf df) |
# | `arima(x, order=c(p,d,q))` | `sp.arima(x, order=(p, d, q), vce="oim")` | `arima x, arima(p,d,q) vce(oim)` |
# | `logLik` / `AIC` of each order | `.log_likelihood` | `e(ll)` |
# | `predict(fit, n.ahead, se.fit=TRUE)` | `.forecast(h)` | `predict, y dynamic()` and `mse` |
# | `tseries::adf.test` | `sp.unitroot(test="adf", trend="ct", lags=)` | `dfuller, trend lags()` |
# | `tseries::pp.test` (Z(alpha)) | `sp.unitroot(test="pp", trend="ct", lags=)`, `.z_rho` | `pperron, trend lags()`, Z(rho) |
# | `auto.arima(x, max.p, max.q, d, ic)` | `sp.arima(auto=True, max_p=, max_q=, max_d=, ic=)` | `arima` at the selected order, `estat ic` |
# | `Box.test(x, lag, fitdf)` (Box–Pierce) | `sp.ljungbox(x, lags=, model_df=, method="box-pierce")` | `corrgram`: n Σ r_k² |
# | `tseries::kpss.test` | `sp.unitroot(test="kpss", trend="c", lags=)` | `kpss, notrend maxlag()` (SSC) |
#
# Every ARIMA model is fitted by exact maximum likelihood (R's default
# `CSS-ML` ends with it); Stata runs Newton–Raphson with tight tolerances.
# Standard errors are the inverse observed information, as R's `arima`
# reports them. R's `arima` puts no mean in a differenced model
# (`noconstant` in Stata). The lag lengths are those `tseries` chooses:
# `trunc((n - 1)^(1/3))` for `adf.test`, `trunc(4 (n/100)^(1/4))` for
# `pp.test` and `trunc(3 sqrt(n) / 13)` for `kpss.test`.
#
# **New in StatsPAI 1.48.0.** `auto.arima` (`sp.arima(auto=True, ic=)`,
# forecast's stepwise search; Stata has none and fits the selected model)
# and the Box–Pierce test (`sp.ljungbox(method="box-pierce")`; Stata: n
# times the sum of the squared autocorrelations from `corrgram`), at the
# end.
#
# **Not covered.** `polyroot`, the simulated forecast paths (R's random
# numbers), plots.
#
# Original code for this chapter: [`univTS.R`](original/univTS.R)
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
    "ex12_6_rf_grid": "the likelihoods of ARMA(1,2) and ARMA(2,2) have several maxima and Stata's arima stops at a lower "
                    "one from its own start (647.663 and 648.557). The do-file also starts it from 20 random points and "
                    "keeps the highest (stata/arimams.ado)",
}


def arima(y, order, **kw):
    return sp.arima(np.asarray(y, float), order=order, vce="oim", **kw)


# %% [markdown]
# ## Inflation (Mishkin): Ljung–Box test of the changes

# %%
y = frame("Mishkin").pai1.to_numpy(float)
ex12_1_lb = lb(np.diff(y), 10)
ex12_1_lb

# %% [markdown]
# ## BMW daily log returns: AR(1) and Ljung–Box tests of its residuals

# %%
bmw = frame("bmw").bmw.to_numpy(float)
ex12_2_lb = lb(bmw, 5)
bmw_ar1 = arima(bmw, (1, 0, 0))
ex12_2_ar1 = arima_fit(bmw_ar1)
ex12_2_lbres = lb(bmw_ar1.residuals, [5, 10, 15, 20], model_df=1)
ex12_2_lb, ex12_2_ar1, ex12_2_lbres

# %% [markdown]
# ## Inflation: AR(1), and the log likelihoods of AR(1)–AR(20) and MA(1)–MA(9) for the changes

# %%
m_ar1 = arima(y, (1, 0, 0))
ex12_3_ar1 = arima_fit(m_ar1)
ex12_3_lbres = lb(m_ar1.residuals, 24, model_df=1)
dy = np.diff(y)
ex12_4_ar_ll = scalars(**{f"ll{p}": arima(dy, (p, 0, 0)).log_likelihood for p in range(1, 21)})
ex12_4_ar7 = arima_fit(arima(y, (7, 0, 0)))
ex12_4_ma_ll = scalars(**{f"ll{q}": arima(dy, (0, 0, q)).log_likelihood for q in range(1, 10)})
ex12_3_ar1, ex12_3_lbres, ex12_4_ar_ll, ex12_4_ma_ll

# %%
ma3 = arima(dy, (0, 0, 3))
ex12_5_ma3 = arima_fit(ma3)
ex12_5_ma3_lb = lb(ma3.residuals, [5, 10, 15], model_df=3)
ma2 = arima(dy, (0, 0, 2))
ex12_5_ma2 = arima_fit(ma2)
ex12_5_ma2_lb = lb(ma2.residuals, [5, 10, 15], model_df=2)
ex12_5_ma3, ex12_5_ma3_lb, ex12_5_ma2, ex12_5_ma2_lb

# %% [markdown]
# ## Risk-free rate (Capm): ARIMA(2,1,0), ARMA(p,q) for the changes, ARMA(1,1)

# %%
rf = frame("Capm").rf.to_numpy(float)
ex12_6_rf_ari = arima_fit(arima(rf, (2, 1, 0)))
drf = np.diff(rf)
ex12_6_rf_grid = scalars(**{f"ll_p{p}_q{q}": arima(drf, (p, 0, q)).log_likelihood
                            for p in range(3) for q in range(3) if p + q > 0})
ex12_6_rf_arma11 = arima_fit(arima(drf, (1, 0, 1)))
ex12_6_rf_ari, ex12_6_rf_grid, ex12_6_rf_arma11

# %% [markdown]
# ## CPI and industrial production, 1977–1987

# %%
cpi = frame("CPI.dat").CPI.to_numpy(float)[768:900]
cpi_d2 = np.diff(np.log(cpi), n=2)
cpi_ma2 = arima(cpi_d2, (0, 0, 2))
ex12_7_cpi_ma2 = arima_fit(cpi_ma2)
ex12_7_cpi_lb = lb(cpi_ma2.residuals, 20, model_df=2)
ip = frame("IP.dat").IP.to_numpy(float)[696:828]
ex12_7_ip_ar1 = arima_fit(arima(np.diff(np.log(ip)), (1, 0, 0)))
ex12_7_cpi_ma2, ex12_7_cpi_lb, ex12_7_ip_ar1

# %% [markdown]
# ## Inflation: unit-root tests, ARIMA(1,1,1), and 100-step forecasts of the changes from an MA(3)

# %%
n = len(y)
adf = sp.unitroot(pd.Series(y), test="adf", trend="ct", lags=int((n - 1) ** (1 / 3)))
pp = sp.unitroot(pd.Series(y), test="pp", trend="ct", lags=int(4 * (n / 100) ** 0.25))
kp = sp.unitroot(pd.Series(y), test="kpss", trend="c", lags=int(3 * np.sqrt(n) / 13))
ex12_8_adf = float(adf.statistic)
ex12_8_pp = float(pp.z_rho)
ex12_8_kpss = float(kp.statistic)
ex12_8_arima111 = arima_fit(arima(y, (1, 1, 1)))
ex12_8_forecast = fcast_fit(ma3.forecast(100))
ex12_8_adf, ex12_8_pp, ex12_8_kpss, ex12_8_arima111

# %% [markdown]
# ## T-bill rate, GDP growth and inflation (TbGdpPi): ADF tests of levels and changes

# %%
tb = frame("TbGdpPi")
out = {}
for v in ["r", "y", "pi"]:
    for lab, x in (("lev", tb[v].to_numpy(float)), ("dif", np.diff(tb[v].to_numpy(float)))):
        out[f"{lab}_{v}"] = sp.unitroot(pd.Series(x), test="adf", trend="ct",
                                        lags=int((len(x) - 1) ** (1 / 3))).statistic
ex12_9_adf = scalars(**out)
ex12_9_adf

# %% [markdown]
# ## Example 12.6: `auto.arima` for the changes in inflation
#
# ```r
# auto.arima(diff(y), max.p = 20, max.q = 0, d = 0, ic = "aic")
# auto.arima(diff(y), max.p = 20, max.q = 0, d = 0, ic = "bic")
# ```
#
# R selects AR(8) by AIC (2460.4) and AR(6) by BIC (2494.69), both with
# zero mean; so does StatsPAI.

# %%
auto = {ic: sp.arima(dy, auto=True, ic=ic, max_p=20, max_q=0, max_d=0, vce="oim") for ic in ("aic", "bic")}
print({ic: m.order for ic, m in auto.items()})
ex12_4_auto_aic = arima_fit(auto["aic"])
ex12_4_auto_bic = arima_fit(auto["bic"])
ex12_4_auto_ic = scalars(aic8=auto["aic"].aic, bic6=auto["bic"].bic)
ex12_4_auto_aic, ex12_4_auto_bic, ex12_4_auto_ic

# %% [markdown]
# ## The Box–Pierce test on the ARIMA(1,1,1) residuals
#
# ```r
# fitARIMA111 = arima(y, order = c(1,1,1))
# Box.test(fitARIMA111$resid,lag=15,fitdf=2)
# ```
#
# R gives X-squared = 14.442 (df 13, p 0.3435): R's residual series keeps
# the first observation, whose residual is close to 0, so it has 491
# terms; StatsPAI and Stata use the 490 residuals of the differenced
# series (14.495, p 0.3399).

# %%
bp = sp.ljungbox(np.asarray(sp.arima(y, order=(1, 1, 1), vce="oim").residuals, float),
                 lags=15, model_df=2, method="box-pierce")
ex12_8_bp = scalars(Q15=bp["statistic"].iloc[0], p15=bp["p_value"].iloc[0])
ex12_8_bp

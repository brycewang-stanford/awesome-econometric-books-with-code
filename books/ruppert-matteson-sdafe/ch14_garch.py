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
# # Chapter 14 — GARCH models
#
# Ruppert & Matteson, *SDAFE* 2e, Chapter 14 (`garch.R`), with StatsPAI.
# Stata reference: [`stata/ch14.do`](stata/ch14.do).
#
# | R (rugarch) | StatsPAI | Stata |
# |---|---|---|
# | `ugarchspec(mean.model=list(armaOrder=c(1,0)), variance.model=list(garchOrder=c(1,1)))` | `sp.garch(y, ar=1)` | `arch y, ar(1) arch(1) garch(1)` |
# | `distribution.model="std"` | `dist="t"` | `distribution(t)` |
# | `archm=TRUE, archpow=1` | `in_mean="sd"` | `archm archmexp(sqrt(X))` |
# | `arima(y, order=c(0,0,1), xreg=X)` | `sp.arima(exog=X)` | `arima y X, ma(1)` |
#
# Both StatsPAI and Stata start the variance recursion at the sample
# variance of the residuals (`presample="stata"`); rugarch starts it at
# the mean of the squared residuals, so the book's estimates differ in the
# later digits. Stata runs Newton–Raphson with tight tolerances; the
# standard errors on both sides are the inverse observed information. The
# t distribution's degrees of freedom are compared as Stata reports them,
# ln(nu - 2).
#
# **Not covered.** The simulated ARCH and GARCH paths (R's random
# numbers), the APARCH model (`sp.garch` has GARCH, EGARCH, GJR and
# TGARCH, Stata's `arch` has no APARCH with a t distribution of rugarch's
# form), `fitdistr` of the standardized residuals (no t maximum
# likelihood in StatsPAI), the multivariate GARCH functions of the book's
# `SDAFE2.R` (DCC, DOC), forecasts and plots.
#
# Original code for this chapter: [`garch.R`](original/garch.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from sd_data import frame
from sdfit import arima_fit, arch_fit

warnings.filterwarnings("ignore")

PARITY_NOTES = {
    k: "StatsPAI difference: estimates and log likelihood match Stata; the observed-information standard errors of the variance parameters (omega, alpha, beta) are smaller in sp.garch. A central-difference Hessian of the same likelihood, written out independently, reproduces Stata's standard errors (BMW AR(1)-GARCH(1,1): se(beta) 0.01573 against sp.garch's 0.01395); sp.garch agrees with Stata only without ar= and with normal errors"
    for k in ["ex14_1_bmw_norm", "ex14_1_bmw_t", "ex14_5_sp500"]
}
PARITY_NOTES.update({
    "ex14_3_tbill": "StatsPAI difference: Stata's maximum (log likelihood -219.846) has alpha + beta = 1.245 and a "
                    "negative omega, outside the region alpha + beta < 1 that sp.garch (like rugarch) enforces; "
                    "sp.garch stops on the boundary alpha + beta = 1 (log likelihood -224.857) with standard errors "
                    "of alpha and beta of 3e-12, and no warning",
    "ex14_6_irates": "StatsPAI difference: Stata's maximum (log likelihood 630.916) has alpha + beta = 1.065; "
                     "sp.garch stops on the boundary alpha + beta = 1 (log likelihood 630.599) with standard "
                     "errors of alpha and beta of 2e-12, and no warning",
})

# %% [markdown]
# ## BMW daily log returns: AR(1)-GARCH(1,1) with normal and t errors

# %%
bmw = frame("bmw").bmw.to_numpy(float)
ex14_1_bmw_norm = arch_fit(sp.garch(bmw, ar=1))
ex14_1_bmw_t = arch_fit(sp.garch(bmw, ar=1, dist="t"))
ex14_1_bmw_norm, ex14_1_bmw_t

# %% [markdown]
# ## Nelson–Plosser: S&P 500 log returns on industrial production and bond yields with MA(1) errors

# %%
np_ = frame("nelsonplosser").dropna()
nd = pd.DataFrame({"dlsp": np.log(np_.sp).diff(), "dlip": np.log(np_.ip).diff(),
                   "dbnd": np_.bnd.diff()}).dropna()
ex14_2_np_lm = sp.regress("dlsp ~ dlip + dbnd", nd)
ex14_2_np_ma1 = arima_fit(sp.arima(nd.dlsp.to_numpy(float), order=(0, 0, 1), exog=nd[["dlip", "dbnd"]],
                                   vce="oim"))
ex14_2_np_ma1

# %% [markdown]
# ## T-bill rate (TbGdpPi): AR(1)-GARCH(1,1)

# %%
tbill = frame("TbGdpPi").r.to_numpy(float)
ex14_3_tbill = arch_fit(sp.garch(tbill, ar=1))
ex14_3_tbill

# %% [markdown]
# ## GPRO: GARCH(1,1) in mean (the conditional standard deviation enters the mean)

# %%
gpro = frame("GPRO").V1.to_numpy(float)
ex14_4_gpro = arch_fit(sp.garch(gpro, in_mean="sd"))
ex14_4_gpro

# %% [markdown]
# ## S&P 500 daily returns before Black Monday; changes in log interest rates: AR(1)-GARCH(1,1) with t errors

# %%
x = frame("SP500").r500.to_numpy(float)[1804 - 2 * 253:1804]
ex14_5_sp500 = arch_fit(sp.garch(x, ar=1, dist="t"))
r = np.log(frame("Irates").r2.to_numpy(float))
ex14_6_irates = arch_fit(sp.garch(np.diff(r), ar=1, dist="t"))
ex14_5_sp500, ex14_6_irates

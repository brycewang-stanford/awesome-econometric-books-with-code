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
# | `fitdistr(e, "t")` (MASS) | `sp.fit_distribution(e, dist="t")` | `mlexp` with the t log density |
# | `auto.arima(x)` (forecast) | `sp.arima(auto=True)` | `arima` at the selected order |
# | `mLjungBox(Y, lag)` (`SDAFE2.R`) | `sp.mq(Y, lags=)` | [`pmq.ado`](stata/pmq.ado) (Mata) |
# | `variance.model=list(model="apARCH")` | `sp.garch(model="aparch")` | — |
#
# Both StatsPAI and Stata start the variance recursion at the sample
# variance of the residuals (`presample="stata"`); rugarch starts it at
# the mean of the squared residuals, so the book's estimates differ in the
# later digits. Stata runs Newton–Raphson with tight tolerances; the
# standard errors on both sides are the inverse observed information. The
# t distribution's degrees of freedom are compared as Stata reports them,
# ln(nu - 2).
#
# **New in StatsPAI 1.48.0.** The t fit of the standardized residuals
# (`sp.fit_distribution`), `auto.arima` (`sp.arima(auto=True)`), the
# multivariate Ljung–Box test (`sp.mq`) and the APARCH model
# (`sp.garch(model="aparch")`), at the end. The APARCH fit is shown, not
# compared: Stata's `arch, aparch` maximises a likelihood that does not
# equal the sum over its own predicted variances (StatsPAI's notes), so it
# is no reference; the book's rugarch numbers are quoted.
#
# **Not covered.** The simulated ARCH and GARCH paths (R's random
# numbers), the Ljung–Box test of the VAR(1) residuals (R's `ar()` fits by
# Yule–Walker), the multivariate GARCH functions of the book's `SDAFE2.R`
# (DCC, DOC), forecasts and plots.
#
# Original code for this chapter: [`garch.R`](original/garch.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from sd_data import frame
from sdfit import Fit, arima_fit, arch_fit, scalars

warnings.filterwarnings("ignore")

PARITY_NOTES = {
    "ex14_5_sp500": "estimates agree with Stata to 8e-5 and the observed-information standard errors to 1.2e-4 "
                    "(relative; StatsPAI 1.48.0, whose sp.garch standard errors with ar= or t errors are Stata's)",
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

# %% [markdown]
# ## Example 14.2: a t distribution for the standardized residuals
#
# ```r
# e = residuals(bmw.garch.norm, standardize=TRUE)
# fitdistr(e,"t")
# ```
#
# The residuals are those of the AR(1)-GARCH(1,1) fit with normal errors
# above (StatsPAI's and Stata's; rugarch's start the variance recursion
# differently, so the book's m, s, df differ in the later digits).

# %%
e14 = np.asarray(sp.garch(bmw, ar=1).std_residuals, float)
fd = sp.fit_distribution(e14, dist="t")
ex14_1_bmw_fitdistr = Fit(fd.params.rename(None), fd.se.rename(None), nobs=fd.n)
ex14_1_bmw_fitdistr

# %% [markdown]
# ## Example 14.3: AR(1)-APARCH(1,1) with t errors (shown, not compared)
#
# ```r
# arma.aparch.t = ugarchspec(mean.model=list(armaOrder=c(1,0)),
#                 variance.model=list(model="apARCH", garchOrder=c(1,1)),
#                 distribution.model = "std")
# bmw.aparch.t = ugarchfit(data=bmw, spec=arma.aparch.t,solver="hybrid")
# ```
#
# rugarch: mu 0.000048, ar1 0.063665, omega 0.000050, alpha1 0.098818,
# beta1 0.899538, gamma1 0.121969, delta 1.476563, shape 4.073497, log
# likelihood 18160.99. `presample="rugarch"` starts the recursion as
# rugarch does; StatsPAI reaches a log likelihood a little higher.

# %%
ap = sp.garch(bmw, ar=1, model="aparch", dist="t", presample="rugarch")
print(ap.params.round(6), "\nlog likelihood", round(ap.log_likelihood, 3))

# %% [markdown]
# ## Example 14.4: `auto.arima` on the regression residuals
#
# ```r
# fit.lm1 = lm(diff(log(sp)) ~ diff(log(ip)) + diff(bnd))
# resid.lm1 = resid(fit.lm1)
# auto.arima(resid.lm1)
# ```
#
# R selects MA(1) with zero mean (ma1 0.3892, AICc −64.49), the error
# model of `ex14_2_np_ma1`; so does StatsPAI, and Stata fits it.

# %%
np_auto = sp.arima(np.asarray(ex14_2_np_lm.residuals(), float), auto=True, vce="oim")
print(np_auto.order)
ex14_2_np_auto = arima_fit(np_auto)
ex14_2_np_auto

# %% [markdown]
# ## Figure 14.11: the multivariate Ljung–Box test of IBM and CRSP returns
#
# ```r
# ibm   = CRSPday[,5] * 100
# crsp  = CRSPday[,7] * 100
# Y = cbind(ibm, crsp)
# mLjungBox(Y, 5)
# ```
#
# R prints Q(5) = 50.15 with 20 degrees of freedom.

# %%
Y14 = 100 * frame("CRSPday")[["ibm", "crsp"]]
mq14 = sp.mq(Y14, lags=5)
ex14_7_mq = scalars(**{f"Q{m}": mq14.loc[m, "Q"] for m in mq14.index})
mq14

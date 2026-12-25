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
# # Chapter 5 — Applications of volatility models
#
# Tsay, *An Introduction to Analysis of Financial Data with R* (2012),
# Chapter 5 (`ch5rscripts.txt`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# The chapter builds time-varying correlations and betas out of univariate
# GARCH(1,1) models, and models the weekly US regular gasoline price.
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `garchFit(~1+garch(1,1))`, `volatility()` | `sp.garch(x)`, `.sigma2` | `arch x, arch(1) garch(1)`, `predict, variance` |
# | `garchFit(~arma(3,0)+garch(1,1), include.mean=F)` | `sp.garch(x, ar=3, mean=False, constraints="positive_variance")` | `arch x, ar(1/3) arch(1) garch(1) noconstant` |
# | `garchFit(~arma(1,0)+garch(1,1), include.mean=F, cond.dist="sstd")` | `sp.garch(x, ar=1, mean=False, dist="skewt", constraints="positive_variance")` | no skewed t: the likelihood maximised in Mata (`tsml_fit`) |
# | `arima(x, seasonal=list(order=c(2,0,0), period=5))` | `sp.arima(x, seasonal_order=(2,0,0,5))` | `arima x, sarima(2,0,0,5)` |
# | `lm(cat ~ sp5)` | `sp.regress("cat ~ sp5")` | `regress cat sp5` |
#
# Standard errors are from the Hessian (`vce="oim"`, Stata `vce(oim)`), as
# in R. fGarch starts the variance recursion differently from Stata's `arch`
# (whose convention `sp.garch` follows), so the book's GARCH estimates
# differ from these in the third digit.
#
# **Not covered.** The global minimum-variance portfolio and the EWMA
# correlations: the script uses return series (`ba`, `ibm`, `msft`, `pg`,
# `abt`, `wmt`, `rtn`) that it never defines and that are not in the
# chapter's data files. Plots.
#
# Original code for this chapter: [`backtest.r`](original/backtest.r) and
# [`ch5rscripts.txt`](original/ch5rscripts.txt)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from ts_data import read
from tsfit import scalars, arch_fit, arima_fit, named_fit

PARITY_NOTES = {
    "sec5_2_cor": "built from the GARCH volatilities of CSCO, CAT, their sum and their difference (Stata's: see "
                  "sec5_2_csco); 1.4e-4 off with Stata's default difference steps",
}
PARITY_NOTES.update({
    k: "a flat likelihood: with its default difference steps Stata's arch is up to 7e-5 off. The do-file takes the last "
       "Newton steps from Stata's own estimates with smaller difference steps (stata/tsfine.ado)"
    for k in ["sec5_2_csco", "sec5_2_cat", "sec5_2_xp", "sec5_2_xm"]
})
PARITY_NOTES["sec5_4_ar1_garch_sstd"] = (
    "Stata has no skewed t: the reference is the same likelihood in Mata, its last Newton steps and its Hessian from "
    "extrapolated central differences with every shock held on its side of zero, where the second derivative of the "
    "density jumps (stata/tsml.do); optimize() alone gives standard errors 1e-3 off")

# %% [markdown]
# ## 5.2 — Time-varying correlation from GARCH volatilities: CSCO and CAT
#
# ```r
# csco=log(da$CSCO+1); cat=log(da$CAT+1)
# m1=garchFit(~1+garch(1,1),data=csco,trace=F); m2=... cat
# xp=csco+cat; xm=csco-cat; m3=...xp; m4=...xm
# CoV=(vxp^2-vxm^2)/4; COR=CoV/(vcat*vcsco)
# ```
#
# The covariance follows from `Var(x+y) - Var(x-y) = 4 Cov(x, y)`.

# %%
c2c = read("d-c2c-0110")
csco, cat = np.log(c2c.CSCO.to_numpy() + 1), np.log(c2c.CAT.to_numpy() + 1)
fits = {k: sp.garch(v, vce="oim") for k, v in
        (("csco", csco), ("cat", cat), ("xp", csco + cat), ("xm", csco - cat))}
sec5_2_csco = arch_fit(fits["csco"])
sec5_2_cat = arch_fit(fits["cat"])
sec5_2_xp = arch_fit(fits["xp"])
sec5_2_xm = arch_fit(fits["xm"])
for k, f in fits.items():
    print(k, f.summary(), sep="\n")

# %%
h = {k: np.asarray(f.sigma2) for k, f in fits.items()}
cor = (h["xp"] - h["xm"]) / 4 / np.sqrt(h["cat"] * h["csco"])
sec5_2_cor = scalars(mean=cor.mean(), min=cor.min(), max=cor.max(), first=cor[0], last=cor[-1])
print(sec5_2_cor)

# %% [markdown]
# ## 5.3 — Time-varying beta of CAT against the S&P 500 (`d-sp500-0110.txt`)
#
# ```r
# sp5=da[,1]; xp=cat+sp5; xm=cat-sp5
# m1=garchFit(~1+garch(1,1),data=xp); m2=...xm; m3=...sp5
# beta=(vxp^2-vxm^2)/(4*vsp5^2); m4=lm(cat~sp5)
# ```

# %%
sp5 = read("d-sp500-0110", header=False).V1.to_numpy()
bf = {k: sp.garch(v, vce="oim") for k, v in (("xp", cat + sp5), ("xm", cat - sp5), ("sp5", sp5))}
sec5_3_xp = arch_fit(bf["xp"])
sec5_3_xm = arch_fit(bf["xm"])
sec5_3_sp5 = arch_fit(bf["sp5"])
hb = {k: np.asarray(f.sigma2) for k, f in bf.items()}
beta = (hb["xp"] - hb["xm"]) / (4 * hb["sp5"])
sec5_3_beta = scalars(mean=beta.mean(), min=beta.min(), max=beta.max(),
                      argmax=int(np.argmax(beta)) + 1)
sec5_3_capm = sp.regress("cat ~ sp5", data=pd.DataFrame({"cat": cat, "sp5": sp5}))
print(sec5_3_beta, sec5_3_capm.summary(), sep="\n")

# %% [markdown]
# ## 5.4 — Weekly US regular gasoline price (`w-petroprice.txt`)
#
# ```r
# cprice=diff(price)
# m2=arima(cprice,order=c(3,0,0),seasonal=list(order=c(2,0,0),period=5))
# m2=arima(cprice,order=c(3,0,0),seasonal=list(order=c(2,0,0),period=5),include.mean=F)
# m2=arima(cprice,seasonal=list(order=c(2,0,0),period=5),include.mean=F)
# ```
#
# The script's `pet` is the `US` column: the seasonal AR coefficients of the
# last model (0.0983, 0.1152) are the ones the script then uses.

# %%
cprice = np.diff(read("w-petroprice").US.to_numpy())
sec5_4_sar = arima_fit(sp.arima(cprice, order=(3, 0, 0), seasonal_order=(2, 0, 0, 5), vce="oim"))
sec5_4_sar_nomean = arima_fit(sp.arima(cprice, order=(3, 0, 0), seasonal_order=(2, 0, 0, 5), trend="n", vce="oim"))
sec5_4_sar_only = arima_fit(sp.arima(cprice, order=(0, 0, 0), seasonal_order=(2, 0, 0, 5), trend="n", vce="oim"))
print(sec5_4_sar, sec5_4_sar_nomean, sec5_4_sar_only, sep="\n\n")

# %% [markdown]
# ### AR(3)–GARCH(1,1) of the seasonally adjusted changes
#
# ```r
# adjcp=cprice[11:716]-0.0983*cprice[6:711]-0.1152*cprice[1:706]
# m3=garchFit(~arma(3,0)+garch(1,1),data=adjcp,include.mean=F)
# m4=garchFit(~arma(3,0)+garch(1,1),data=adjcp,include.mean=F,cond.dist="std")
# ```

#
# The maximum lies just outside the stationarity region (alpha + beta =
# 1.0005 with normal errors). `sp.garch`'s default keeps alpha + beta < 1 and
# would stop on that boundary; `constraints="positive_variance"` (StatsPAI
# 1.48.0) asks only that every variance be positive, as Stata's `arch` and
# fGarch do.

# %%
adjcp = cprice[10:716] - 0.0983 * cprice[5:711] - 0.1152 * cprice[0:706]
ga = sp.garch(adjcp, ar=3, mean=False, vce="oim", constraints="positive_variance")
sec5_4_ar3_garch = arch_fit(ga)
gat = sp.garch(adjcp, ar=3, mean=False, dist="t", vce="oim", constraints="positive_variance")
sec5_4_ar3_garch_t = arch_fit(gat)
print(ga.summary(), gat.summary(), sep="\n")

# %% [markdown]
# ### AR(1)–GARCH(1,1) with skewed Student-t errors
#
# ```r
# m5=garchFit(~arma(1,0)+garch(1,1),data=adjcp,trace=F,include.mean=F,cond.dist="sstd")
# ```
#
# `sp.garch(adjcp, ar=1, mean=False, dist="skewt")`, again with only
# positive variances required (alpha + beta = 1.014 at the maximum). Stata's
# `arch` has no skewed t; the reference maximises the same likelihood with
# Mata's `optimize()` (`tsml_fit` in [`stata/tsml.do`](stata/tsml.do)).

# %%
gs = sp.garch(adjcp, ar=1, mean=False, dist="skewt", vce="oim", constraints="positive_variance")
SSTD = {"ar[1]": "ar1", "omega": "omega", "alpha[1]": "alpha1", "beta[1]": "beta1", "nu": "nu", "skew": "skew"}
sec5_4_ar1_garch_sstd = named_fit(gs, SSTD)
print(gs.summary())

# %% [markdown]
# ### Back-testing the AR(3) model, origin 650, horizons 1 and 2
#
# ```r
# M3=arima(adjcp,order=c(3,0,0),include.mean=F); M3F=backtest(M3,adjcp,650,2,inc.mean=F)
# ```
#
# The model is refitted at every origin `n = 650, ..., T-1` on the first
# `n` observations, and forecast one and two steps ahead.

# %%
T = len(adjcp)
err = {1: [], 2: []}
for n in range(650, T):
    fc = sp.arima(adjcp[:n], order=(3, 0, 0), trend="n", vce="oim").forecast(2)["forecast"].to_numpy()
    for j in (1, 2):
        if n + j <= T:
            err[j].append(adjcp[n + j - 1] - fc[j - 1])
e1, e2 = np.asarray(err[1]), np.asarray(err[2])
sec5_4_backtest = scalars(rmse1=np.sqrt(np.mean(e1 ** 2)), rmse2=np.sqrt(np.mean(e2 ** 2)),
                          mae1=np.mean(np.abs(e1)), mae2=np.mean(np.abs(e2)))
print(sec5_4_backtest)

# %% [markdown]
# ### Back-testing the AR(1)–GARCH(1,1) skew-t model
#
# ```r
# source("backtestGarch.R"); M4F=backtestGarch(adjcp,650,2,inc.mean=F,cdist="sstd")
# ```
#
# The same refits at every origin, each forecast from `.forecast_mean(2)`.

# %%
errg = {1: [], 2: []}
for n in range(650, T):
    fm = sp.garch(adjcp[:n], ar=1, mean=False, dist="skewt", vce="oim",
                  constraints="positive_variance").forecast_mean(2)
    for j in (1, 2):
        if n + j <= T:
            errg[j].append(adjcp[n + j - 1] - fm[j - 1])
g1e, g2e = np.asarray(errg[1]), np.asarray(errg[2])
sec5_4_backtest_sstd = scalars(rmse1=np.sqrt(np.mean(g1e ** 2)), rmse2=np.sqrt(np.mean(g2e ** 2)),
                               mae1=np.mean(np.abs(g1e)), mae2=np.mean(np.abs(g2e)))
print(sec5_4_backtest_sstd)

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
# | `garchFit(~arma(3,0)+garch(1,1), include.mean=F)` | `sp.garch(x, ar=3, mean=False)` | `arch x, ar(1/3) arch(1) garch(1) noconstant` |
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
# chapter's data files. The skew-t GARCH (`cond.dist="sstd"`) and the GARCH
# back-test that uses it: neither `sp.garch` nor Stata has a skew-t
# distribution. Plots.
#
# Original code for this chapter: [`backtest.r`](original/backtest.r) and
# [`ch5rscripts.txt`](original/ch5rscripts.txt)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from ts_data import read
from tsfit import scalars, arch_fit, arima_fit

PARITY_NOTES = {
    "sec5_2_csco": "StatsPAI difference: sp.garch stops at a lower local maximum (log likelihood 5867.340, "
                   "alpha 0.082, beta 0.895); Stata's arch reaches 5868.173 (alpha 0.030, beta 0.962)",
    "sec5_2_cor": "follows from sec5_2_csco: the CSCO volatility enters the correlation",
    "sec5_4_ar3_garch": "StatsPAI difference: Stata's maximum has alpha + beta = 1.0005, outside the region "
                        "alpha + beta < 1 that sp.garch enforces; sp.garch stops at alpha + beta = 1 with a log "
                        "likelihood of -1270.14 against Stata's -1263.07",
    "sec5_4_ar3_garch_t": "StatsPAI difference: as sec5_4_ar3_garch (log likelihood -1250.75 against -1245.81)",
}
PARITY_NOTES.update({
    k: "same log likelihood to 1e-4 on both sides; the likelihood is flat in these directions, so the estimates "
       "differ by up to 3e-5 (relative) and the numerical-Hessian standard errors by up to 9e-3"
    for k in ["sec5_2_cat", "sec5_2_xm", "sec5_3_xm", "sec5_3_sp5"]
})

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

# %%
adjcp = cprice[10:716] - 0.0983 * cprice[5:711] - 0.1152 * cprice[0:706]
ga = sp.garch(adjcp, ar=3, mean=False, vce="oim")
sec5_4_ar3_garch = arch_fit(ga)
gat = sp.garch(adjcp, ar=3, mean=False, dist="t", vce="oim")
sec5_4_ar3_garch_t = arch_fit(gat)
print(ga.summary(), gat.summary(), sep="\n")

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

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
# # Chapter 4 — Asset volatility and volatility models
#
# Tsay, *An Introduction to Analysis of Financial Data with R* (2012),
# Chapter 4 (`ch4rscripts.txt`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# | R (fGarch, book scripts) | StatsPAI | Stata |
# |---|---|---|
# | `garchFit(~1+garch(q,0))` | `sp.garch(x, p=0, q=q)` | `arch x, arch(1/q)` |
# | `garchFit(~1+garch(1,1))` | `sp.garch(x)` | `arch x, arch(1) garch(1)` |
# | `cond.dist="std"` | `dist="t"` | `distribution(t)` |
# | `garchM(y)` (book script) | `sp.garch(y, in_mean=True)` | `arch y, archm arch(1) garch(1)` |
# | `Egarch(x)` (book script) | `sp.garch(x, model="egarch")` | `arch x, earch(1) egarch(1)` |
# | `Tgarch11(x)` (book script) | `sp.garch(x, model="gjr")` | `arch x, arch(1) tarch(1) garch(1)` |
# | `cond.dist="sstd"` | `dist="skewt"` | no skewed t: the likelihood maximised in Mata (`tsml_fit`) |
# | `Igarch(x)` (book script) | `sp.garch(x, model="igarch", mean=False, fixed={"omega": 0})` | `arch x, noconstant arch(1) garch(1) constraints()` |
# | `garchFit(~1+aparch(1,1))` | `sp.garch(x, model="aparch", presample="rugarch")` | the likelihood maximised in Mata (`tsml_fit`) |
# | `Ngarch(x)` (book script) | `sp.garch(x, model="ngarch", presample="rugarch")` | the likelihood maximised in Mata (`tsml_fit`) |
# | `archTest(x, m)` (book script) | `sp.regress` of the squared demeaned series on its lags | `regress` |
#
# **How the estimates compare with the book's.** fGarch starts the variance
# recursion differently from Stata's `arch` (whose convention `sp.garch`
# follows by default, `presample="stata"`), so the book's estimates differ
# from these in the third or fourth digit. The book's own EGARCH
# script writes the variance as `ln h_t = w + a (|e| + t e) + b ln h_{t-1}`
# with `e` the standardised shock: that is Nelson's EGARCH below with
# `gamma = a`, `theta = a t` and `omega = w + a sqrt(2/pi)`; its recursion
# also starts differently.
#
# Standard errors: the inverse of the observed information (the Hessian),
# as fGarch reports them: `sp.garch(vce="oim")`, Stata `arch, vce(oim)`.
#
# **Not covered.** The GARCH-M of the daily S&P 500 (`sp500.txt` is not
# among the book's data files); `vold2m` (monthly volatility from daily
# returns, a calculation without a model). Plots.
#
# Original code for this chapter:
# [`ch4rscripts.txt`](original/ch4rscripts.txt),
# [`egarch.r`](original/egarch.r) and [`vold2m.r`](original/vold2m.r)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from ts_data import read
from tsfit import Fit, scalars, arch_fit, gjr_fit, arima_fit, ttest_fit, lb, named_fit

PARITY_NOTES = {
    k: "same log likelihood to 1e-4 on both sides; the likelihood is flat in these directions, so the estimates "
       "differ by up to 1e-4 (relative) and the numerical-Hessian standard errors by up to 7e-4"
    for k in ["sec4_7_garchm", "sec4_8_egarch", "sec4_9_gjr"]
}
PARITY_NOTES.update({
    k: "same log likelihood to 1e-10 as the Mata maximisation; the likelihood is flat in beta and the asymmetry "
       "term, so the estimates differ by up to 2e-5 (relative) and the standard errors, from two numerical "
       "Hessians (StatsPAI's and Mata's optimize), by up to 4e-4"
    for k in ["sec4_10_aparch", "sec4_10_aparch_d2", "sec4_10_ngarch"]
})


def arch_test(x, m) -> Fit:
    """The book's ``archTest``: OLS of the squared demeaned series on its m
    lags; the F statistic of the regression and its p-value."""
    y = (np.asarray(x, float) - np.mean(x)) ** 2
    d = pd.DataFrame({"a": y})
    for i in range(1, m + 1):
        d[f"l{i}"] = d.a.shift(i)
    r = sp.regress("a ~ " + " + ".join(f"l{i}" for i in range(1, m + 1)), data=d.dropna())
    return scalars(F=r.diagnostics["F-statistic"], p=r.diagnostics["Prob (F-statistic)"], N=r.nobs)


# %% [markdown]
# ## 4.2 — Characteristics of volatility: monthly Intel returns (`m-intcsp7309.txt`)
#
# ```r
# intc=log(da$intc+1); t.test(intc); Box.test(intc,lag=12,type='Ljung')
# Box.test(abs(intc),lag=12,type='Ljung')
# y=intc-mean(intc); Box.test(y^2,lag=12,type='Ljung'); archTest(y,12)
# ```

# %%
intc = np.log(read("m-intcsp7309").intc.to_numpy() + 1)
sec4_2_ttest = ttest_fit(sp.ttest(pd.DataFrame({"intc": intc}), "intc", mu=0))
sec4_2_lb = lb(intc, 12)
sec4_2_lb_abs = lb(np.abs(intc), 12)
y = intc - intc.mean()
sec4_2_lb_sq = lb(y ** 2, 12)
sec4_2_archtest = arch_test(y, 12)
print(sec4_2_ttest, sec4_2_lb, sec4_2_lb_abs, sec4_2_lb_sq, sec4_2_archtest, sep="\n\n")

# %% [markdown]
# The LM test of Engle (1982) on the residuals of a regression on a constant,
# T R² of the same auxiliary regression (Stata's `estat archlm` after
# `regress intc`).

# %%
fit0 = sp.regress("intc ~ 1", data=pd.DataFrame({"intc": intc}))
a = sp.estat(fit0, "archlm", lags=12, print_results=False)
sec4_2_archlm = scalars(chi2=a["statistic"], p=a["pvalue"])
print(sec4_2_archlm)

# %% [markdown]
# ### Daily US dollar–euro exchange rate (`d-useu9910.txt`)
#
# ```r
# eu=diff(log(fx$rate)); Box.test(eu,lag=20,type='Ljung'); t.test(eu)
# Box.test(eu^2,lag=20,type='Ljung'); archTest(eu,20)
# ```

# %%
eu = np.diff(np.log(read("d-useu9910").rate.to_numpy()))
sec4_2_eu_lb = lb(eu, 20)
sec4_2_eu_ttest = ttest_fit(sp.ttest(pd.DataFrame({"eu": eu}), "eu", mu=0))
sec4_2_eu_lb_sq = lb(eu ** 2, 20)
sec4_2_eu_archtest = arch_test(eu, 20)
print(sec4_2_eu_lb, sec4_2_eu_ttest, sec4_2_eu_lb_sq, sec4_2_eu_archtest, sep="\n\n")

# %% [markdown]
# ## 4.5 — ARCH models of the Intel returns
#
# ```r
# m1=garchFit(~1+garch(3,0),data=intc,trace=F)
# m2=garchFit(~1+garch(1,0),data=intc,trace=F)
# m3=garchFit(~1+garch(1,0),data=intc,trace=F,cond.dist="std")
# mm1=garchFit(~1+garch(11,0),data=eu,trace=F)
# ```
#
# `sp.garch(p, q)` counts the GARCH terms in `p` and the ARCH terms in `q`
# (Stata's `garch(p)` and `arch(q)`), the reverse of fGarch's `garch(q, p)`.

# %%
arch3 = sp.garch(intc, p=0, q=3, vce="oim")
sec4_5_arch3 = arch_fit(arch3)
arch1 = sp.garch(intc, p=0, q=1, vce="oim")
sec4_5_arch1 = arch_fit(arch1)
z1 = np.asarray(arch1.std_residuals)
sec4_5_arch1_lb = lb(z1, [10, 20])
arch1t = sp.garch(intc, p=0, q=1, dist="t", vce="oim")
sec4_5_arch1_t = arch_fit(arch1t)
print(arch3.summary(), arch1.summary(), arch1t.summary(), sep="\n")

# %%
arch11 = sp.garch(eu, p=0, q=11, vce="oim")
sec4_5_eu_arch11 = arch_fit(arch11)
print(arch11.summary())

# %% [markdown]
# ## 4.6 — GARCH(1,1) models of the Intel returns
#
# ```r
# m4=garchFit(~1+garch(1,1),data=intc,trace=F)
# m5=garchFit(~1+garch(1,1),data=intc,trace=F,cond.dist="std")
# ```

# %%
g11 = sp.garch(intc, vce="oim")
sec4_6_garch = arch_fit(g11)
g11t = sp.garch(intc, dist="t", vce="oim")
sec4_6_garch_t = arch_fit(g11t)
print(g11.summary(), g11t.summary(), sep="\n")

# %% [markdown]
# ### Skewed Student-t innovations
#
# ```r
# m6=garchFit(~1+garch(1,1),data=intc,trace=F,cond.dist='sstd')
# tt=(0.8717-1)/0.0629; pv=2*pnorm(tt)   # test of skew = 1
# ```
#
# fGarch's `sstd` is the Fernández–Steel skewed t, rescaled to mean 0 and
# variance 1: `sp.garch(dist="skewt")`, with fGarch's start of the variance
# recursion (pre-sample ε² and σ² equal to the mean of ε², Stata's
# convention). Stata's `arch` has no skewed t; the reference maximises the
# same likelihood with Mata's `optimize()` (`tsml_fit` in
# [`stata/tsml.do`](stata/tsml.do)). The test of symmetry is the book's
# `(skew - 1) / se`.

# %%
g11s = sp.garch(intc, dist="skewt", vce="oim")
sec4_6_garch_sstd = named_fit(g11s, {"mu": "mu", "omega": "omega", "alpha[1]": "alpha1", "beta[1]": "beta1",
                                      "nu": "nu", "skew": "skew"})
tt = (g11s.params["skew"] - 1) / g11s.std_errors["skew"]
sec4_6_sstd_test = scalars(t=tt, p=2 * stats.norm.cdf(-abs(tt)))
print(g11s.summary(), sec4_6_sstd_test, sep="\n")

# %% [markdown]
# Correlation of the two fitted volatility series and the persistence of the
# Gaussian model.

# %%
v1, v2 = np.sqrt(np.asarray(g11.sigma2)), np.sqrt(np.asarray(g11t.sigma2))
sec4_6_vols = scalars(cor=np.corrcoef(v1, v2)[0, 1], v1_first=v1[0], v1_last=v1[-1], v2_last=v2[-1],
                      persistence=g11.params["alpha[1]"] + g11.params["beta[1]"])
print(sec4_6_vols)

# %% [markdown]
# ### Two-pass estimation: an ARMA(1,1) for the squared demeaned returns
#
# ```r
# yt=intc-mean(intc); m1=arima(yt^2,order=c(1,0,1))
# ```

# %%
sec4_6_twopass = arima_fit(sp.arima(y ** 2, order=(1, 0, 1), vce="oim"))
print(sec4_6_twopass)

# %% [markdown]
# ### IGARCH(1,1): the book's `Igarch`
#
# ```r
# source("Igarch.R"); mm=Igarch(intc)   # include.mean=F, volcnt=F
# ```
#
# With its defaults `Igarch` fits `sigma2_t = beta sigma2_{t-1} + (1 - beta)
# a2_{t-1}`: no mean and no constant in the variance, which is RiskMetrics
# (Chapter 7). `sp.garch(model="igarch", mean=False, fixed={"omega": 0})`;
# Stata: `arch intc, noconstant arch(1) garch(1)` with the constraints
# `[ARCH]L.arch + [ARCH]L.garch = 1` and `[ARCH]_cons = 0`. Both start the
# recursion at the mean of a² (the book's script does the same), so the
# estimates are the book's.

# %%
ig = sp.garch(intc, model="igarch", mean=False, fixed={"omega": 0}, vce="oim")
sec4_6_igarch = named_fit(ig, {"alpha[1]": "ARCH_arch1", "beta[1]": "ARCH_garch1"})
sec4_6_igarch_ll = float(ig.log_likelihood)
print(ig.summary())

# %% [markdown]
# ## 4.7 — GARCH-M: Intel returns in percent
#
# ```r
# y=intc*100; source("garchM.R"); garchM(y)
# ```
#
# The variance enters the mean (`type=1` of the book's script, Stata's
# `archm`).

# %%
gm = sp.garch(intc * 100, in_mean=True, vce="oim")
sec4_7_garchm = arch_fit(gm)
print(gm.summary())

# %% [markdown]
# ## 4.8 — EGARCH(1,1): monthly IBM log returns (`m-ibmsp6709.txt`)
#
# ```r
# ibm=log(da$ibm+1); Box.test(ibm,lag=12,type='Ljung'); m1=Egarch(ibm)
# stresi=m1$residuals/m1$volatility
# Box.test(stresi,lag=10,type='Ljung'); Box.test(stresi^2,lag=10,type='Ljung')
# ```

# %%
ibm = np.log(read("m-ibmsp6709").ibm.to_numpy() + 1)
sec4_8_lb = lb(ibm, 12)
eg = sp.garch(ibm, model="egarch", vce="oim")
sec4_8_egarch = arch_fit(eg)
ze = np.asarray(eg.std_residuals)
q = lb(ze, [10, 20]).params
q2 = lb(ze ** 2, [10, 20]).params
sec4_8_egarch_lb = scalars(Q10=q["Q10"], Q20=q["Q20"], Qsq10=q2["Q10"], Qsq20=q2["Q20"])
print(eg.summary(), sec4_8_egarch_lb, sep="\n")

# %% [markdown]
# ## 4.9 — Threshold GARCH (GJR) of the daily dollar–euro returns in percent
#
# ```r
# eu=diff(log(da$rate))*100; m1=Tgarch11(eu)
# resi=m1$residuals/m1$volatility; Box.test(resi,lag=10,type='Ljung'); ...
# ```
#
# The book's model, `sigma2_t = w + (a + g N_{t-1}) a2_{t-1} + b sigma2_{t-1}`
# with `N = 1` after a negative shock, is `sp.garch(model="gjr")`. Stata's
# `tarch` term is on positive shocks, so `alpha = arch + tarch` and
# `gamma = -tarch` (the do-file computes them with `lincom`).

# %%
eu100 = eu * 100
gjr = sp.garch(eu100, model="gjr", vce="oim")
sec4_9_gjr = gjr_fit(gjr)
zg = np.asarray(gjr.std_residuals)
q = lb(zg, [10, 20]).params
q2 = lb(zg ** 2, [10, 20]).params
sec4_9_gjr_lb = scalars(Q10=q["Q10"], Q20=q["Q20"], Qsq10=q2["Q10"], Qsq20=q2["Q20"])
print(gjr.summary(), sec4_9_gjr_lb, sep="\n")

# %% [markdown]
# ## 4.10 — APARCH and NGARCH of the daily dollar–euro returns in percent
#
# ```r
# m1=garchFit(~1+aparch(1,1),data=eu,trace=F)
# m2=garchFit(~1+aparch(1,1),data=eu,delta=2,include.delta=F,trace=F)
# source("Ngarch.R"); m1=Ngarch(eu)
# ```
#
# APARCH: `sigma_t^delta = omega + alpha (|a| - gamma a)^delta + beta
# sigma_{t-1}^delta`, `sp.garch(model="aparch")`, with the power fixed at 2
# by `fixed={"delta": 2}`. NGARCH (Engle and Ng): `sigma2_t = omega + alpha
# (a - theta sigma_{t-1})^2 + beta sigma2_{t-1}`, `sp.garch(model="ngarch")`.
# Both start the recursion as rugarch does (`presample="rugarch"`: the first
# `sigma^delta` is the mean of `|a|^delta`).
#
# Stata's `arch, aparch()` is not used: its reported log likelihood is not
# the sum over its own predicted variances (StatsPAI's notes on `sp.garch`),
# and Stata has no NGARCH. The reference maximises the same likelihoods with
# Mata's `optimize()` (`tsml_fit` in [`stata/tsml.do`](stata/tsml.do)).
#
# How these compare with the book's: fGarch starts its APARCH recursion
# differently, and the book's `Ngarch` script starts from the variance of
# the first 40 returns, drops the first observation from the likelihood and
# stops Nelder–Mead early, so the book's estimates differ in the second or
# third digit.

# %%
ap = sp.garch(eu100, model="aparch", presample="rugarch", vce="oim")
AP = {"mu": "mu", "omega": "omega", "alpha[1]": "alpha1", "gamma[1]": "gamma1", "beta[1]": "beta1"}
sec4_10_aparch = named_fit(ap, {**AP, "delta": "delta"})
ap2 = sp.garch(eu100, model="aparch", presample="rugarch", fixed={"delta": 2}, vce="oim")
sec4_10_aparch_d2 = named_fit(ap2, AP)
ng = sp.garch(eu100, model="ngarch", presample="rugarch", vce="oim")
sec4_10_ngarch = named_fit(ng, {"mu": "mu", "omega": "omega", "alpha[1]": "alpha1", "beta[1]": "beta1",
                                "theta[1]": "theta1"})
print(ap.summary(), ap2.summary(), ng.summary(), sep="\n")

# %% [markdown]
# ## 4.11 — GARCH(1,1) of the monthly S&P 500 log returns (`m-sp56710.txt`)
#
# ```r
# sp=log(da1[,9]); sp5=diff(sp); m3=garchFit(~1+garch(1,1),data=sp5,trace=F)
# ```

# %%
spm = np.diff(np.log(read("m-sp56710").Adjclose.to_numpy()))
gsp = sp.garch(spm, vce="oim")
sec4_11_sp_garch = arch_fit(gsp)
print(gsp.summary())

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
# # Chapter 7 — Value at risk and expected shortfall
#
# Tsay, *An Introduction to Analysis of Financial Data with R* (2012),
# Chapter 7 (`ch7rscripts.txt`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# The loss variable is the negative daily log return of IBM stock,
# 2001–2010 (`d-ibm-0110.txt`).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `garchFit(~garch(1,1))`, `predict(m, h)` | `sp.garch(x)`, `.forecast(h)` | `arch x, arch(1) garch(1)`, `tsappend` + `predict, variance dynamic()` |
# | `RMeasure(mu, sigma)` (book script) | VaR from `.value_at_risk()`, expected shortfall by its formula | the same formulas |
# | `quantreg::rq(y ~ x, tau)` | `sp.qreg(..., quantile=tau)` | `qreg y x, quantile(tau)` |
#
# `RMeasure` gives, for tail probability `p`, `VaR = mu + q_p sigma` and
# `ES = mu + sigma f(q_p) / (1 - p)` (normal), with the corresponding
# expressions for the standardised Student t (`cond.dist="std"`).
#
# Standard errors are from the Hessian (`vce="oim"`, Stata `vce(oim)`), as
# in fGarch; fGarch starts the variance recursion differently from Stata's
# `arch` (whose convention `sp.garch` follows), so the book's estimates
# differ in the third digit.
#
# **Not covered.** RiskMetrics (`RMfit.R`, an IGARCH(1,1) without drift
# fitted by a hand-written likelihood: `sp.garch` has no IGARCH); the
# simulated 15-day VaR (`SimGarcht.R`, Monte Carlo); the Hill estimator,
# GEV, peaks over threshold and the generalised Pareto distribution
# (`Hill.R`, `evir`), which StatsPAI does not have. Plots.
#
# Original code for this chapter:
# [`ch7rscripts.txt`](original/ch7rscripts.txt) and
# [`rmeasure.r`](original/rmeasure.r)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from ts_data import read
from tsfit import scalars, arch_fit

PARITY_NOTES = {
    "sec7_3_garch": "same log likelihood (7114.0659) on both sides; the likelihood is flat, so the estimates differ "
                    "by up to 4e-5 (relative) and the numerical-Hessian standard errors by up to 1e-3",
    "sec7_3_garch_t": "estimates match to 3e-5 (same log likelihood, 7218.6896); StatsPAI difference in the standard "
                      "error of omega (1.9e-6): 6e-14 against Stata's 7.7e-7, the Hessian's difference step "
                      "(1e-7) being larger than omega itself",
}

PROBS = (0.95, 0.99)


def rmeasure(mu, sigma, nu=None):
    """The book's ``RMeasure``: VaR and expected shortfall at 95% and 99%,
    normal or (with ``nu``) standardised Student t innovations."""
    out = {}
    for p in PROBS:
        k = int(round(p * 100))
        if nu is None:
            q = stats.norm.ppf(p)
            out[f"VaR{k}"], out[f"ES{k}"] = mu + q * sigma, mu + stats.norm.pdf(q) * sigma / (1 - p)
        else:
            s = np.sqrt((nu - 2) / nu)
            q = stats.t.ppf(p, nu) * s
            d = stats.t.pdf(q / s, nu) / s
            out[f"VaR{k}"] = mu + q * sigma
            out[f"ES{k}"] = mu + sigma * d / (1 - p) * ((nu - 2) + q ** 2) / (nu - 1)
    return out


# %% [markdown]
# ## 7.3 — VaR from a GARCH(1,1) with Gaussian innovations
#
# ```r
# xt=-log(da$return+1)
# m1=garchFit(~garch(1,1),data=xt,trace=F); predict(m1,3)
# m11=RMeasure(-.000601,.0078243)
# ```

# %%
xt = -np.log(read("d-ibm-0110")["return"].to_numpy() + 1)
g1 = sp.garch(xt, vce="oim")
sec7_3_garch = arch_fit(g1)
h1 = np.asarray(g1.forecast(15))
mu1 = float(g1.params["mu"])
sec7_3_forecast = scalars(sd1=np.sqrt(h1[0]), sd2=np.sqrt(h1[1]), sd3=np.sqrt(h1[2]))
rm = rmeasure(mu1, np.sqrt(h1[0]))
sec7_3_risk = scalars(**rm)
print(g1.summary(), sec7_3_forecast, sec7_3_risk, sep="\n")

# %% [markdown]
# StatsPAI's own one-step VaR: the 95% and 99% quantiles of the forecast
# distribution of the loss.

# %%
sec7_3_var_sp = scalars(VaR95=g1.value_at_risk(0.95), VaR99=g1.value_at_risk(0.99))
print(sec7_3_var_sp)

# %% [markdown]
# ### Standardised Student t innovations
#
# ```r
# m2=garchFit(~garch(1,1),data=xt,trace=F,cond.dist="std"); predict(m2,3)
# m22=RMeasure(-.0004113,.0081009,cond.dist="std",df=5.751)
# ```

# %%
g2 = sp.garch(xt, dist="t", vce="oim")
sec7_3_garch_t = arch_fit(g2)
h2 = np.asarray(g2.forecast(3))
nu = float(g2.params["nu"])
sec7_3_forecast_t = scalars(sd1=np.sqrt(h2[0]), sd2=np.sqrt(h2[1]), sd3=np.sqrt(h2[2]))
sec7_3_risk_t = scalars(**rmeasure(float(g2.params["mu"]), np.sqrt(h2[0]), nu=nu))
print(g2.summary(), sec7_3_forecast_t, sec7_3_risk_t, sep="\n")

# %% [markdown]
# ### Multi-step: the 15-day log return
#
# ```r
# M1=predict(m1,15); pmean=sum(M1$meanForecast); pvar=sum(M1$meanError^2)
# M11=RMeasure(pmean,sqrt(pvar))
# ```
#
# The 15-day return is the sum of the daily ones; with a constant mean its
# forecast variance is the sum of the daily variance forecasts.

# %%
pmean, pvar = 15 * mu1, float(h1.sum())
sec7_3_15day = scalars(pmean=pmean, pvar=pvar, pstd=np.sqrt(pvar), **rmeasure(pmean, np.sqrt(pvar)))
print(sec7_3_15day)

# %% [markdown]
# ## 7.4 — Empirical quantiles and expected shortfall
#
# ```r
# ibm=-log(da[,2]+1); quantile(ibm,c(0.9,0.95,0.99,0.999))
# sibm=sort(ibm); es=sum(sibm[2390:2515])/(2515-2389)
# ```
#
# R's default quantile (type 7) interpolates between order statistics at
# position `1 + (n - 1) p`.

# %%
qs = np.quantile(xt, [0.9, 0.95, 0.99, 0.999])
sec7_4_quantiles = scalars(q90=qs[0], q95=qs[1], q99=qs[2], q999=qs[3],
                           es95=np.sort(xt)[2389:2515].mean())
print(sec7_4_quantiles)

# %% [markdown]
# ## 7.5 — Quantile regression of the loss on volatility and the VIX (`d-ibm-rq.txt`)
#
# ```r
# dd[,3]=dd[,3]/100
# mm=rq(nibm~vol+vix,tau=0.95,data=dd); mm=rq(nibm~vol+vix,tau=0.99,data=dd)
# ```
#
# `vol` is a volatility estimate from the previous day and `vix` the VIX
# index in decimals. `summary.rq` reports its own standard errors (`nid`
# for this sample size); these are Stata's default `qreg` ones.

# %%
rq = read("d-ibm-rq")
rq["vix"] = rq.vix / 100
sec7_5_qreg95 = sp.qreg(rq, formula="nibm ~ vol + vix", quantile=0.95)
sec7_5_qreg99 = sp.qreg(rq, formula="nibm ~ vol + vix", quantile=0.99)
print(sec7_5_qreg95.summary(), sec7_5_qreg99.summary(), sep="\n")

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
# | `RMeasure(mu, sigma)` (book script) | `.value_at_risk(p, horizon=)`, `.expected_shortfall(p, horizon=)` | the same formulas |
# | `RMfit(x)` (book script) | `sp.garch(x, model="igarch", mean=False, fixed={"omega": 0})` | `arch x, noconstant arch(1) garch(1) constraints()` |
# | `quantreg::rq(y ~ x, tau)` | `sp.qreg(..., quantile=tau)` | `qreg y x, quantile(tau)` |
# | `Hill(x, q)` (book script) | `sp.hill(x, q)` | order statistics after `sort` |
# | `gev(x, block)`, `rlevel.gev` (evir) | `sp.gev_fit(x, block)`, `.return_level()`, `.value_at_risk()` | `collapse (max)`, `mlexp`, `nlcom` |
# | `exindex(x, block)` (evir) | `sp.extremal_index(x, u, method="blocks", block=)` | counts after `collapse` |
# | `gpd(x, threshold)`, `riskmeasures` (evir) | `sp.gpd_fit(x, threshold)`, `.risk_measures()` | `mlexp`, `nlcom` |
#
# `RMeasure` gives, for tail probability `p`, `VaR = mu + q_p sigma` and
# `ES = mu + sigma f(q_p) / (1 - p)` (normal), with the corresponding
# expressions for the standardised Student t (`cond.dist="std"`). StatsPAI
# 1.48.0 computes both from the fitted model: `.value_at_risk(p)` and
# `.expected_shortfall(p)` (`p` above 0.5: the upper tail of a loss), with
# `horizon=` for the sum of the next days.
#
# Standard errors are from the Hessian (`vce="oim"`, Stata `vce(oim)`), as
# in fGarch; fGarch starts the variance recursion differently from Stata's
# `arch` (whose convention `sp.garch` follows), so the book's estimates
# differ in the third digit.
#
# **Not covered.** The simulated 15-day VaR (`SimGarcht.R`, a Monte Carlo
# run on R's random numbers); the extremal-index and Hill plots over a range
# of thresholds; the riskmeasures of the GPD fits at thresholds 0.012 and
# 0.008 (`m2`, `m3`), which the script uses without fitting them. Plots.
#
# Original code for this chapter:
# [`ch7rscripts.txt`](original/ch7rscripts.txt) and
# [`rmeasure.r`](original/rmeasure.r)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from ts_data import read
from tsfit import Fit, scalars, arch_fit, named_fit

PARITY_NOTES = {}

PROBS = (0.95, 0.99)


# %% [markdown]
# ## 7.2 — RiskMetrics
#
# ```r
# ibm=log(da[,2]+1)*100; source("RMfit.R"); mm=RMfit(ibm)
# rt=diff(log(da1$rate)); m2=RMfit(rt)       # d-useu0111.txt
# ```
#
# RiskMetrics is an IGARCH(1,1) without mean and without variance constant,
# `sigma2_t = lambda sigma2_{t-1} + (1 - lambda) r2_{t-1}`:
# `sp.garch(model="igarch", mean=False, fixed={"omega": 0})`, whose `beta[1]`
# is `RMfit`'s λ. Stata: `arch r, noconstant arch(1) garch(1)` with the
# constraints `[ARCH]L.arch + [ARCH]L.garch = 1` and `[ARCH]_cons = 0`. Both
# start the recursion at the mean of r², as `RMfit` does, so λ is the book's.
# `RMfit` then reports the one-step volatility forecast and, for the long
# position of one unit, `VaR = z_p sigma` and `ES = phi(z_p) sigma / (1 - p)`
# at p = 0.95, 0.99, 0.999.

# %%
def rm_risk(r):
    """``RMfit``'s risk table from the one-step variance forecast."""
    v = float(np.sqrt(np.asarray(r.forecast(1))[0]))
    out = {"Vpred": v}
    for p in (0.95, 0.99, 0.999):
        k = str(p)[2:]
        out[f"VaR{k}"], out[f"ES{k}"] = r.value_at_risk(p), r.expected_shortfall(p)
    return scalars(**out)


ibm100 = np.log(read("d-ibm-0110")["return"].to_numpy() + 1) * 100
rm_ibm = sp.garch(ibm100, model="igarch", mean=False, fixed={"omega": 0}, vce="oim")
sec7_2_rm_ibm = named_fit(rm_ibm, {"alpha[1]": "ARCH_arch1", "beta[1]": "ARCH_garch1"})
sec7_2_rm_ibm_risk = rm_risk(rm_ibm)
rt = np.diff(np.log(read("d-useu0111").rate.to_numpy()))
rm_eu = sp.garch(rt, model="igarch", mean=False, fixed={"omega": 0}, vce="oim")
sec7_2_rm_eu = named_fit(rm_eu, {"alpha[1]": "ARCH_arch1", "beta[1]": "ARCH_garch1"})
sec7_2_rm_eu_risk = rm_risk(rm_eu)
print(rm_ibm.summary(), sec7_2_rm_ibm_risk, rm_eu.summary(), sec7_2_rm_eu_risk, sep="\n")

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
sec7_3_risk = scalars(**{f"{k}{round(p * 100)}": f(p) for p in PROBS
                          for k, f in (("VaR", g1.value_at_risk), ("ES", g1.expected_shortfall))})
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
sec7_3_forecast_t = scalars(sd1=np.sqrt(h2[0]), sd2=np.sqrt(h2[1]), sd3=np.sqrt(h2[2]))
sec7_3_risk_t = scalars(**{f"{k}{round(p * 100)}": f(p) for p in PROBS
                            for k, f in (("VaR", g2.value_at_risk), ("ES", g2.expected_shortfall))})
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
# forecast variance is the sum of the daily variance forecasts
# (`horizon=15`).

# %%
pmean, pvar = 15 * mu1, float(h1.sum())
sec7_3_15day = scalars(pmean=pmean, pvar=pvar, pstd=np.sqrt(pvar),
                       **{f"{k}{round(p * 100)}": f(p, horizon=15) for p in PROBS
                          for k, f in (("VaR", g1.value_at_risk), ("ES", g1.expected_shortfall))})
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

# %% [markdown]
# ## 7.6 — The Hill estimator of the tail index
#
# ```r
# ibm=log(da$return+1)*100; xt=-ibm
# source("Hill.R"); Hill(ibm,110); Hill(xt,110)
# ```
#
# Tsay's `Hill`: the mean of the logs of the `q` largest order statistics
# minus the log of the (q+1)-th largest, with standard error `xi / sqrt(q)`:
# `sp.hill(x, k=110)` (the upper tail of the returns, then of the losses).
# Stata computes the same order statistics after `sort`. `evir::hill`'s plot
# over `k` is not reproduced.

# %%
h_up = sp.hill(ibm100, 110)
h_lo = sp.hill(-ibm100, 110)
sec7_6_hill_ibm = scalars(xi=h_up.xi, se=h_up.se)
sec7_6_hill_loss = scalars(xi=h_lo.xi, se=h_lo.se)
print(sec7_6_hill_ibm, sec7_6_hill_loss, sep="\n")

# %% [markdown]
# ## 7.7 — Block maxima: the generalised extreme value distribution
#
# ```r
# xt=-log(da[,2]+1)*100; m1=gev(xt,block=21)       # evir
# rl.21.12=rlevel.gev(m1,k.block=12)
# v1=1.966-(1.029/.251)*(1-(-21*.72*log(.99))^(-.251))   # VaR with extremal index 0.72
# ```
#
# `sp.gev_fit(x, block=21)` takes the maximum of each block of 21 days (the
# last block holds the 15 days left over, as in evir: 120 maxima) and fits
# the GEV by maximum likelihood; Stata: `collapse (max)` by block and
# `mlexp` of the GEV log density, Newton–Raphson with tight tolerances.
# evir's own fit stops early (its xi .2514 is close), and its standard
# errors come from a coarse Hessian step.
#
# The 12-block return level, `mu - sigma / xi (1 - (-ln(1 - 1/12))^(-xi))`,
# is compared as a point (`.return_level(12)` also gives the
# profile-likelihood interval, which Stata's `mlexp` does not); the VaR of the
# daily loss at p = 0.01 is Tsay's `evtVaR` with the book's extremal index
# 0.72 (`.value_at_risk(p=0.99, block_size=21, theta=0.72)`, p on the loss scale).

# %%
xt100 = -ibm100
gev = sp.gev_fit(xt100, block=21)
sec7_7_gev = Fit(pd.Series({"xi": gev.xi, "sig": gev.sigma, "mu": gev.mu}),
                 pd.Series({"xi": float(gev.se["xi"]), "sig": float(gev.se["sigma"]), "mu": float(gev.se["mu"])}),
                 nobs=gev.n_blocks)
sec7_7_gev_risk = scalars(rlevel12=gev.return_level(12)["level"],
                          VaR99=gev.value_at_risk(p=0.99, block_size=21, theta=0.72))
print(sec7_7_gev, sec7_7_gev_risk, sep="\n")

# %% [markdown]
# ### The extremal index
#
# ```r
# xt=-log(da[,2]+1); m1=exindex(xt,10)
# ```
#
# `exindex` plots the blocks estimator `ln(1 - K/b) / (10 ln(1 - N/n))`
# (b blocks of 10 days, K of them with an exceedance, N exceedances) over a
# range of thresholds; the book reads 0.72 off it. At the threshold 0.01 of
# the next section: `sp.extremal_index(x, 0.01, method="blocks", block=10)`.

# %%
xt1 = -np.log(read("d-ibm-0110")["return"].to_numpy() + 1)
exi = sp.extremal_index(xt1, 0.01, method="blocks", block=10)
sec7_7_exindex = scalars(theta=exi.theta, N=exi.n_exceed, K=exi.n_blocks_exceed, b=exi.n_blocks)
print(sec7_7_exindex)

# %% [markdown]
# ## 7.8 — Peaks over threshold: the generalised Pareto distribution
#
# ```r
# xt=-log(da[,2]+1); m1gpd=gpd(xt,threshold=0.01)   # evir; pot(xt,threshold=0.01) gives the same xi
# riskmeasures(m1gpd,c(0.95,0.99))
# ```
#
# `sp.gpd_fit(x, threshold=0.01)` fits the GPD to the 504 excesses over 1%
# by maximum likelihood (Stata: `mlexp` of the GPD log density of the
# excesses). `riskmeasures` gives `VaR_p = u + beta/xi ((n/N_u (1 - p))^(-xi)
# - 1)` and `ES_p = VaR_p / (1 - xi) + (beta - xi u) / (1 - xi)`
# (`.risk_measures()`).

# %%
gp = sp.gpd_fit(xt1, threshold=0.01)
sec7_8_gpd = Fit(pd.Series({"xi": gp.xi, "beta": gp.beta}),
                 pd.Series({"xi": float(gp.se["xi"]), "beta": float(gp.se["beta"])}), nobs=gp.n_exceed)
rmg = gp.risk_measures([0.95, 0.99])
sec7_8_gpd_risk = scalars(VaR95=rmg["quantile"][0], VaR99=rmg["quantile"][1], ES95=rmg["sfall"][0], ES99=rmg["sfall"][1])
print(sec7_8_gpd, sec7_8_gpd_risk, sep="\n")

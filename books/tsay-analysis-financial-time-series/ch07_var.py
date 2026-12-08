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
# # Chapter 7 — Extreme values, quantile estimation, and value at risk
#
# Tsay, *Analysis of Financial Time Series*, 3rd ed. (Wiley 2010), Chapter 7,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# | Book (RATS) | StatsPAI | Stata |
# |---|---|---|
# | `example7-3a.rats`: AR-GARCH(1,1), Gaussian | `sp.garch(r, ar=2)` | `arch r, ar(1/2) arch(1) garch(1)` |
# | `example7-3b.rats`: the same with t innovations | `sp.garch(r, ar=2, dist="t")` | `... distribution(t)` |
# | one-step forecasts of the mean and variance | `.forecast_mean(1)`, `.forecast(1)` | `tsappend, add(1)`; `predict` |
# | VaR = μ̂ + σ̂ q_α | `.value_at_risk(alpha)` | from the forecasts |
#
# **How these numbers compare with the book's (Example 7.3).** The daily log
# returns of IBM, July 1962 to December 1998 (9,190 days; `d-ibm6298.txt`,
# whose simple returns give the log returns of the book's `d-ibmln98.dat`).
# The book's RATS programs differ from the models fitted here in three ways:
#
# * the mean has the lag-2 term only (`rt - p0 - p2*rt{2}`); `sp.garch` takes
#   the AR order as an integer and cannot drop lag 1, so both lags are fitted
#   here, on both sides;
# * the t model fixes the degrees of freedom at 5; `sp.garch(dist="t")`
#   estimates them (as Stata's `distribution(t)` does here);
# * RATS starts the recursion at `h = 0` and maximises over observations
#   4 to 9,190; Stata's `arch` and `sp.garch` start from the sample variance.
#
# The VaR is the α quantile of the one-step forecast distribution, in log
# return units; for a long position of $10 million the book multiplies it by
# 10⁷.
#
# **Not covered.** RiskMetrics (an IGARCH(1,1) without drift), which
# `sp.garch` cannot fit with α + β = 1 imposed; the empirical quantiles and
# the quantile regression of Section 7.4; extreme value theory (the
# generalised extreme value distribution of block maxima, the peaks over
# threshold and generalised Pareto models of Sections 7.5–7.7, with and
# without explanatory variables), which neither StatsPAI nor Stata fits.
#
# Original code for this chapter:
# [`example7-3a.rats`](original/example7-3a.rats) and
# [`example7-3b.rats`](original/example7-3b.rats)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from af_data import read
from affit import arch_fit, scalars

PARITY_NOTES = {
    k: "StatsPAI problem, fixed on StatsPAI main but not released (CHANGELOG [Unreleased], 'sp.garch standard "
       "errors when omega is small'): estimates and log likelihood agree with Stata; with omega about 3e-6 the "
       "numerical Hessian's step floor (1e-2 times 1e-4) is a third of omega, so the observed-information "
       "standard errors of omega, alpha and beta are 14-36% too small. On the returns times 100 sp.garch's "
       "standard errors equal Stata's, and StatsPAI main (6bd6a3677) gives Stata's on these returns too"
    for k in ("ex7_3_garch", "ex7_3_garch_t")
}

# %% [markdown]
# ## Example 7.3 — AR(2)-GARCH(1,1) with Gaussian innovations

# %%
r = np.log1p(read("d-ibm6298").rtn.to_numpy())
g = sp.garch(r, ar=2, vce="oim")
ex7_3_garch = arch_fit(g)
print(g.summary())

# %% [markdown]
# One-step forecasts of the mean and the variance at the end of the sample,
# and the 5% and 1% VaR (quantiles of the forecast distribution).

# %%
ex7_3_forecast = scalars(mean=float(g.forecast_mean(1)[0]), var=float(g.forecast(1)[0]),
                         var05=g.value_at_risk(0.05), var01=g.value_at_risk(0.01))
print(ex7_3_forecast)
print("VaR of a $10 million long position at 5% and 1%:",
      round(-1e7 * ex7_3_forecast.params["var05"]), round(-1e7 * ex7_3_forecast.params["var01"]))

# %% [markdown]
# ## Example 7.3 — AR(2)-GARCH(1,1) with Student-t innovations

# %%
gt = sp.garch(r, ar=2, dist="t", vce="oim")
ex7_3_garch_t = arch_fit(gt)
ex7_3_forecast_t = scalars(mean=float(gt.forecast_mean(1)[0]), var=float(gt.forecast(1)[0]),
                           var05=gt.value_at_risk(0.05), var01=gt.value_at_risk(0.01))
print(gt.summary(), ex7_3_forecast_t, sep="\n")

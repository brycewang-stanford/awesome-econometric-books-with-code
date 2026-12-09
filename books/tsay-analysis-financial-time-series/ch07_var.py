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
# | the mean `rt - p0 - p2*rt{2}` (lag 2 only) | `sp.garch(r, ar=2, fixed={"ar[1]": 0})` | `arch r, ar(2) ...` |
# | t with 5 degrees of freedom (`example7-3b.rats`) | `sp.garch(..., dist="t", fixed={"nu": 5})` | `distribution(t 5)` |
# | RiskMetrics: IGARCH(1,1) without drift | `sp.garch(r, model="igarch", mean=False, fixed={"omega": 0})` | `arch r, noconstant arch(1) garch(1)` with α + β = 1 and ω = 0 |
# | one-step forecasts of the mean and variance | `.forecast_mean(1)`, `.forecast(1)` | `tsappend, add(1)`; `predict` |
# | VaR = μ̂ + σ̂ q_α | `.value_at_risk(alpha)` | from the forecasts |
#
# **How these numbers compare with the book's (Example 7.3).** The daily log
# returns of IBM, July 1962 to December 1998 (9,190 days; `d-ibm6298.txt`,
# whose simple returns give the log returns of the book's `d-ibmln98.dat`).
# The book's RATS programs have the lag-2 term only in the mean
# (`rt - p0 - p2*rt{2}`) and fix the t degrees of freedom at 5. Both forms
# are fitted here: first an AR(2) mean with ν estimated (as in the 1.47.0
# port), then the book's models, with lag 1 and ν held fixed by
# `sp.garch(fixed=)` (StatsPAI 1.48.0; Stata `ar(2)` and `distribution(t 5)`).
# RATS starts the recursion at `h = 0` and maximises over observations 4 to
# 9,190; Stata's `arch` and `sp.garch` start from the sample variance, so
# the estimates differ from the book's in the third digit.
#
# The VaR is the α quantile of the one-step forecast distribution, in log
# return units; for a long position of $10 million the book multiplies it by
# 10⁷.
#
# **Not covered.** The empirical quantiles and the quantile regression of
# Section 7.4. Extreme value theory (the generalised extreme value
# distribution of block maxima, the Hill estimator, the peaks over threshold
# and generalised Pareto models of Sections 7.5–7.7): StatsPAI 1.48.0 fits
# them (`sp.gev_fit`, `sp.hill`, `sp.gpd_fit`), but Stata 18 has no command
# for them, so there is no reference to compare with.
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
    "ex7_3_garch_t": "estimates and observed-information standard errors agree with Stata to 1.3e-4 (relative); "
                     "StatsPAI 1.48.0 fixed the standard errors when omega is small (about 3e-6 here)",
    "ex7_3_garch_t5": "the same log likelihood on both sides (ex7_3_garch_t5_ll; StatsPAI's is 4e-8 higher); the likelihood is flat in omega "
                      "(about 2.5e-6) and alpha, so the two optimizers stop at points that differ by up to 6e-5 "
                      "(relative, omega) and the observed-information standard errors by up to 1.9e-4",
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

# %% [markdown]
# ## Example 7.3 — the book's models: lag 2 only in the mean, and t with 5 degrees of freedom
#
# `example7-3a.rats` and `example7-3b.rats` as written: the mean
# `rt − p0 − p2 rt{2}` (lag 1 held at zero) and, in the second, Student-t
# innovations with ν = 5 fixed.

# %%
g2 = sp.garch(r, ar=2, fixed={"ar[1]": 0.0}, vce="oim")
ex7_3_garch_lag2 = arch_fit(g2)
ex7_3_forecast_lag2 = scalars(mean=float(g2.forecast_mean(1)[0]), var=float(g2.forecast(1)[0]),
                              var05=g2.value_at_risk(0.05), var01=g2.value_at_risk(0.01))
gt5 = sp.garch(r, ar=2, dist="t", fixed={"ar[1]": 0.0, "nu": 5.0}, vce="oim")
ex7_3_garch_t5 = arch_fit(gt5)
ex7_3_garch_t5_ll = scalars(ll=gt5.log_likelihood)
ex7_3_forecast_t5 = scalars(mean=float(gt5.forecast_mean(1)[0]), var=float(gt5.forecast(1)[0]),
                            var05=gt5.value_at_risk(0.05), var01=gt5.value_at_risk(0.01))
print(g2.summary(), ex7_3_forecast_lag2, gt5.summary(), ex7_3_forecast_t5, sep="\n")

# %% [markdown]
# ## 7.2 — RiskMetrics
#
# RiskMetrics assumes `r_t = a_t`, `σ²_t = α σ²_{t−1} + (1 − α) a²_{t−1}`: an
# IGARCH(1,1) with no mean and no constant, fitted here to the same daily IBM
# log returns. `sp.garch(model="igarch", mean=False, fixed={"omega": 0})`
# (StatsPAI 1.48.0) is Tsay's `RMfit`; Stata fits `arch` with the
# constraints α + β = 1 and ω = 0. The one-day VaR is the quantile of
# N(0, σ²_{T+1}).

# %%
rm = sp.garch(r, model="igarch", mean=False, fixed={"omega": 0.0}, vce="oim")
sec7_2_riskmetrics = arch_fit(rm)
sec7_2_riskmetrics_forecast = scalars(mean=float(rm.forecast_mean(1)[0]), var=float(rm.forecast(1)[0]),
                                      var05=rm.value_at_risk(0.05), var01=rm.value_at_risk(0.01))
print(rm.summary(), sec7_2_riskmetrics_forecast, sep="\n")
print("RiskMetrics VaR of a $10 million long position at 5% and 1%:",
      round(-1e7 * sec7_2_riskmetrics_forecast.params["var05"]),
      round(-1e7 * sec7_2_riskmetrics_forecast.params["var01"]))

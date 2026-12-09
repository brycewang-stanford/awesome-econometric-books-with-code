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
# # Chapter 19 — Risk management
#
# Ruppert & Matteson, *SDAFE* 2e, Chapter 19 (`risk.R`), with StatsPAI.
# Stata reference: [`stata/ch19.do`](stata/ch19.do).
#
# | R | StatsPAI / Python | Stata |
# |---|---|---|
# | `quantile(x, alpha)` (type 7) | `sp.sample_quantile(x, alpha, type=7)` | type-7 interpolation of the sorted data |
# | `fitdistr(x, "t")` (MASS), VaR and ES | `sp.fit_distribution(x, dist="t")`, `.value_at_risk`, `.expected_shortfall` | `mlexp` with the t log density; `invt`, `tden` |
# | `mean`, `sd` | `sp.sumstats` | `summarize` |
# | `ugarchfit` (GARCH(1,1), t errors) | `sp.garch(dist="t")` | `arch, arch(1) garch(1) distribution(t)` |
#
# Value-at-Risk and expected shortfall of a $20,000 position over one day,
# at alpha = 0.05, from the last 1000 daily S&P 500 returns of the Ecdat
# series (to 1991).
#
# **New in StatsPAI 1.48.0.** The t fit of Example 19.3 and its VaR and
# ES (`sp.fit_distribution`), at the end; `sp.sample_quantile` for R's
# quantile.
#
# **Not covered.** The bootstrap of the t VaR (R's random numbers); the
# multivariate-t portfolio VaR (`cov.trob`); the Hill estimator plots.
#
# Original code for this chapter: [`risk.R`](original/risk.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm
from sdfit import Fit
from sd_data import frame
from sdfit import scalars, arch_fit

warnings.filterwarnings("ignore")

PARITY_NOTES = {}

# %%
r = frame("SP500").r500.to_numpy(float)[2783 - 1000:2783]
alpha = 0.05
q = float(sp.sample_quantile(r, alpha, type=7))
below = r < q
s = sp.sumstats(pd.DataFrame({"r": r}), vars=["r"], output="numeric", stats=["mean", "sd"])
m, sd = s.loc["r", "Mean"], s.loc["r", "Std. Dev."]
ex19_1_var = scalars(q=q, VaR_nonp=-20000 * q, n_below=below.sum(),
                     ES_nonp=-20000 * r[below].sum() / below.sum(),
                     VaR_norm=-20000 * (m + sd * norm.ppf(alpha)))
ex19_1_var

# %% [markdown]
# ## GARCH(1,1) with t errors for the same returns

# %%
ex19_2_garch_t = arch_fit(sp.garch(r, dist="t"))
ex19_2_garch_t

# %% [markdown]
# ## Example 19.3: VaR and ES from a t distribution fitted by maximum likelihood
#
# ```r
# fitt = fitdistr(SPreturn,"t")
# param = as.numeric(fitt$estimate)
# mean = param[1]
# df = param[3]
# lambda = param[2]
# qalpha = qt(alpha,df=df)
# VaR_par = -20000*(mean + lambda*qalpha)
# es1 = dt(qalpha,df=df)/(alpha)
# es2 = (df + qalpha^2) / (df - 1)
# es3 = -mean+lambda*es1*es2
# ES_par = 20000*es3
# ```
#
# R (MASS 7.3) gives m 0.00068871, s 0.0071642, df 2.98373 and VaR_par
# 324.17, ES_par 543.81 dollars: `fitdistr`'s optimizer stops early (df
# 2.98764 at the maximum, where StatsPAI and Stata agree).
# `.value_at_risk(alpha)` is the alpha quantile of the fitted
# distribution and `.expected_shortfall(alpha)` the mean beyond it, as
# returns.

# %%
ft = sp.fit_distribution(r, dist="t")
ex19_3_fitdistr = Fit(ft.params.rename(None), ft.se.rename(None), nobs=ft.n)
ex19_3_var_t = scalars(VaR_par=-20000 * ft.value_at_risk(alpha), ES_par=-20000 * ft.expected_shortfall(alpha))
ex19_3_fitdistr, ex19_3_var_t

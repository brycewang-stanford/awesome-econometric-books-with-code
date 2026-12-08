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
# # Chapter 21 — Statistical analysis with statsmodels
#
# Sheppard, *Introduction to Python for Econometrics, Statistics and Data
# Analysis*, 5th ed. (2021), Chapter 21, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch21.do`](stata/ch21.do).
#
# | Notes (statsmodels) | StatsPAI | Stata |
# |---|---|---|
# | `sm.OLS(endog, sm.add_constant(exog)).fit()` | `sp.regress` | `regress` |
# | `fit(cov_type='HC0')` | `sp.regress(..., robust="hc0")` | `ivregress 2sls` without instruments, `vce(robust)` (HC0: no small-sample factor) |
# | `sm.OLS.from_formula('murder ~ 1 + urban + single', data=df)` | `sp.regress("murder ~ urban + single")` | `regress` |
# | `sm.GLM.from_formula(formula, dta, family=sm.families.Binomial())` | `sp.glm(..., family="binomial")` | `glm ..., family(binomial) link(logit)` |
# | `SARIMAX(activity, order=(1,0,0), seasonal_order=(0,1,0,13))` | `sp.arima(order=(1, 0, 0), seasonal_order=(0, 1, 0, 13))` | `arima S13.SUNACTIVITY, ar(1) noconstant` |
#
# The data sets ship with statsmodels: `statecrime` (US states, 2009),
# `star98` (California school districts, 1998) and `sunspots` (yearly sunspot
# activity, 1700–2008).
#
# **The GLM.** The response is the share of students above the national
# median, a fraction, with one "trial" per district, as the notes write the
# model (`SUCCESS ~ ...`); statsmodels and Stata both fit the binomial
# quasi-likelihood to it.
#
# **Not covered.** §21.3 lists other models without examples; the
# attribute listings and `summary()` text of §21.1.
#
# Original code for this chapter:
# [`statsmodels_basic.py`](original/code_from_notes/statsmodels_basic.py)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from pye_data import read
from pyefit import scalars

statecrime = read("statecrime")
statecrime.head()

# %% [markdown]
# ## 21.1 — OLS of the murder rate on urbanisation, poverty, high-school graduation and single parenthood
#
# ```python
# data = sm.datasets.statecrime.load_pandas()
# mod = sm.OLS(data.endog, sm.add_constant(data.exog))
# res = mod.fit()
# ```

# %%
sec21_1_ols = sp.regress("murder ~ urban + poverty + hs_grad + single", data=statecrime)
sec21_1_ols.summary()

# %% [markdown]
# ## 21.1 — White's heteroskedasticity-robust standard errors (HC0)
#
# ```python
# res_white = mod.fit(cov_type='HC0')
# ```

# %%
sec21_1_ols_hc0 = sp.regress("murder ~ urban + poverty + hs_grad + single", data=statecrime, robust="hc0")
pd.DataFrame({"No option": sec21_1_ols.std_errors, "HC0": sec21_1_ols_hc0.std_errors})

# %% [markdown]
# ## 21.1 — Models written as formulas
#
# ```python
# mod = sm.OLS.from_formula('murder ~ 1 + urban + single', data=df)
# new_mod = sm.OLS.from_formula('murder ~ 1 + urban + single + hs_grad', data=df)
# ```

# %%
sec21_1_formula = sp.regress("murder ~ urban + single", data=statecrime)
sec21_1_formula_hs = sp.regress("murder ~ urban + single + hs_grad", data=statecrime)
sec21_1_formula_hs.summary()

# %% [markdown]
# ## 21.2 — A binomial GLM of the share of students above the median
#
# ```python
# star98 = sm.datasets.star98.load_pandas().data
# formula = 'SUCCESS ~ LOWINC + PERASIAN + PERBLACK + PERHISP + PCTCHRT + PCTYRRND'
# star98['SUCCESS'] = star98['NABOVE'] / (star98['NABOVE'] + star98['NBELOW'])
# mod = sm.GLM.from_formula(formula, dta, family=sm.families.Binomial())
# ```

# %%
star98 = read("star98")
star98["SUCCESS"] = star98["NABOVE"] / (star98["NABOVE"] + star98["NBELOW"])
sec21_2_glm = sp.glm("SUCCESS ~ LOWINC + PERASIAN + PERBLACK + PERHISP + PCTCHRT + PCTYRRND",
                     data=star98, family="binomial")
sec21_2_glm_fit = scalars(deviance=sec21_2_glm.diagnostics["Deviance"],
                          pearson=sec21_2_glm.diagnostics["Pearson chi2"])
sec21_2_glm.summary()

# %% [markdown]
# ## 21.4 — A seasonal autoregression of sunspot activity
#
# ```python
# data = load_pandas().data
# activity = data.SUNACTIVITY
# model = SARIMAX(activity, order=(1,0,0), seasonal_order=(0,1,0,13))
# result = model.fit()
# ```
#
# An AR(1) for the 13-year seasonal difference of sunspot activity, without
# a constant. Stata: `arima S13.SUNACTIVITY, ar(1) noconstant`, which
# reports σ (here squared) with OPG standard errors, as SARIMAX does.

# %%
sunspots = read("sunspots")
sec21_4_sarimax = sp.arima(sunspots["SUNACTIVITY"].to_numpy(), order=(1, 0, 0), seasonal_order=(0, 1, 0, 13))
sec21_4_sarimax_ll = scalars(ll=sec21_4_sarimax.log_likelihood)
sec21_4_sarimax_n = scalars(n=sec21_4_sarimax.n)
sec21_4_sarimax.summary()

# %%
PARITY_NOTES = {
    "sec21_4_sarimax_n": "N convention: sp.arima counts all 309 years (model_info['n_diffuse'] = 13 of them "
                         "only start the seasonal difference and add nothing to the likelihood, as statsmodels' "
                         "nobs); Stata's e(N) counts the 296 seasonal differences. The log likelihood is the same",
}

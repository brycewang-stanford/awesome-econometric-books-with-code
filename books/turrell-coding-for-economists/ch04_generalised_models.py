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
# # Chapter 4 — Generalised regression models
#
# Arthur Turrell, *Coding for Economists*,
# [Generalised regression models](https://aeturrell.github.io/coding-for-economists/econmt-generalised-models.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# | Example | Book (statsmodels) | StatsPAI | Stata |
# |---|---|---|---|
# | `sec4_1_logit`, `sec4_3_probit` | `smf.logit`, `smf.probit` | `sp.logit`, `sp.probit` | `logit`, `probit` |
# | `sec4_2_logit_mem`, `sec4_4_probit_mem` | `get_margeff(at="mean")` | `sp.margins(method="mem")` | `margins, dydx(*) atmeans` |
# | `sec4_5_mixed*` | `smf.mixedlm(re_formula="~Time")` | `sp.mixed(x_random=["Time"])` | `mixed ... \|\| Pig: Time, covariance(unstructured) reml` |
# | `sec4_6_q10` … `sec4_6_q90` | `smf.quantreg(...).fit(q)` | `sp.qreg` | `qreg, quantile()` |
# | `sec4_7_ols` | `smf.ols` | `sp.regress` | `regress` |
# | `sec4_8_rolling_*` | `RollingOLS(window=25)` | `sp.rolling` | `rolling, window(25)` |
# | `sec4_9_recursive_*` | `sm.RecursiveLS` | `sp.rolling(recursive=True)` | `rolling, recursive` |
#
# Original code for this chapter:
# [`econmt-generalised-models.ipynb`](original/econmt-generalised-models.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import tc_data
from tcfit import Fit, series

# %% [markdown]
# ## Logit and probit
#
# Spector and Mazzeo's (1980) data: whether a student's grade improved
# (`GRADE`) on the grade point average, a test score and a new teaching
# method (`PSI`). The marginal effects are evaluated at the means of the
# regressors, treating `PSI` as continuous, as `get_margeff(at="mean")`
# does.

# %%
spector = tc_data.load("spector")
sec4_1_logit = sp.logit("GRADE ~ GPA + TUCE + PSI", spector)
sec4_1_logit.summary()


# %%
def mfx(table):
    t = table.set_index("variable")
    return Fit(t["dy/dx"], t["se"])


me = sp.margins(sec4_1_logit, spector, method="mem")
sec4_2_logit_mem = mfx(me)
me

# %%
sec4_3_probit = sp.probit("GRADE ~ GPA + TUCE + PSI", spector)
me = sp.margins(sec4_3_probit, spector, method="mem")
sec4_4_probit_mem = mfx(me)
me

# %% [markdown]
# ## Mixed effects
#
# The weight of 72 pigs over 12 weeks (`dietox`, from R's `geepack`): a
# common line in time with a random intercept and a random slope for each
# pig, the two effects free to correlate (unstructured), fitted by REML
# as statsmodels' `mixedlm` does by default. The fixed effects, the
# variance components and each pig's predicted random effects (BLUPs)
# are compared.

# %%
dietox = tc_data.load("dietox")
mdf = sp.mixed(dietox, "Weight", ["Time"], "Pig", x_random=["Time"],
               cov_type="unstructured", method="reml")
sec4_5_mixed = mdf
vc, vc_se = mdf.variance_components, mdf.variance_components_se
keys = ["var(_cons)", "var(Time)", "cov(_cons,Time)", "var(Residual)"]
sec4_5_mixed_vc = Fit(pd.Series([vc[k] for k in keys], index=keys),
                      pd.Series([vc_se[k] for k in keys], index=keys))
re = mdf.random_effects.sort_index()
sec4_5_mixed_blup_cons = series(re["_cons"], "pig")
sec4_5_mixed_blup_time = series(re["Time"], "pig")
pd.concat([mdf.fixed_effects.rename("fixed"), pd.Series(vc, name="variance")], axis=1)

# %% [markdown]
# Each pig's own intercept and slope, the fixed effect plus its BLUP (the
# book's `group_time_ests`).

# %%
(re + mdf.fixed_effects[["_cons", "Time"]].to_numpy()).head()

# %% [markdown]
# ## Quantile regression
#
# Engel's food expenditure data: food spending on income at the deciles
# $q = 0.1, \dots, 0.9$. Standard errors: StatsPAI's default is Stata's
# `qreg` default (the i.i.d. sparsity estimate with the Hall–Sheather
# bandwidth); statsmodels' default (a kernel estimate), which the book
# prints for the median, gives other numbers.

# %%
engel = tc_data.load("engel")
for q in range(1, 10):
    globals()[f"sec4_6_q{q}0"] = sp.qreg(engel, "foodexp ~ income", quantile=q / 10)
sec4_7_ols = sp.regress("foodexp ~ income", engel)
pd.DataFrame({f"q={q / 10:.1f}": globals()[f"sec4_6_q{q}0"].params for q in range(1, 10)}).assign(
    OLS=sec4_7_ols.params.to_numpy())

# %% [markdown]
# ## Rolling and recursive regression
#
# 200 observations from scikit-learn's `make_regression` (two features,
# noise 4, `random_state=0`) and the regression of the target on both
# features without a constant over a rolling window of 25 observations
# (176 windows; the book prints windows 21 to 30, whose first four do not
# exist yet).

# %%
roll_df = tc_data.load("rolling_reg")
roll = sp.rolling("target ~ feature0 + feature1 - 1", roll_df, window=25)
sec4_8_rolling_b = series(roll[["feature0", "feature1"]].to_numpy(), "b")
sec4_8_rolling_se = series(roll[["se_feature0", "se_feature1"]].to_numpy(), "se")
roll.loc[20:29, ["start", "end", "feature0", "feature1"]]

# %% [markdown]
# Recursive least squares: the coefficients on an expanding sample. The
# last one is the full-sample OLS fit; the path from the 25th observation
# on is compared with Stata's `rolling, recursive`. (statsmodels'
# `RecursiveLS` reports a state-space likelihood and standard errors from
# the Kalman filter; only the coefficients carry over.)

# %%
rec = sp.rolling("target ~ feature0 + feature1 - 1", roll_df, window=25, recursive=True)
sec4_9_recursive_b = series(rec[["feature0", "feature1"]].to_numpy(), "b")
sec4_9_recursive_final = sp.regress("target ~ feature0 + feature1 - 1", roll_df)
rec.tail(3)[["start", "end", "feature0", "feature1"]], sec4_9_recursive_final.params

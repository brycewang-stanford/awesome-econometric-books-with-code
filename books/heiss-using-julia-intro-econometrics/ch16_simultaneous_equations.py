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
# # Chapter 16 — Simultaneous equations models
#
# Heiss and Brunner, *Using Julia for Introductory Econometrics*,
# Chapter 16, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch16.do`](stata/ch16.do).
#
# Labor supply and wage offer of married working women: `hours` and
# `log(wage)` are determined together. Each equation by 2SLS (`sp.ivreg`,
# Stata `ivregress 2sls ..., small`; the book uses Econometrics.jl in
# `Example-16-5-2SLS-1.jl` and Python's linearmodels through PyCall in
# `Example-16-5-2SLS-2.jl`, with the same results), then the system by three
# stage least squares (`sp.three_sls`, Stata `reg3`; the book calls
# linearmodels' `IV3SLS` through PyCall).
#
# Original code for this chapter: [`16/`](original/JlSource/16/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from hj_data import data
from hjfit import Fit, endog_first, scalars

# %% [markdown]
# ## 16.2 Estimation by 2SLS
#
# ### `Example-16-5-2SLS-1.jl`, `Example-16-5-2SLS-2.jl` — labor supply of married, working women
#
# Stata: `ivregress 2sls hours (lwage = exper expersq) educ age kidslt6 nwifeinc, small`,
# `ivregress 2sls lwage (hours = age kidslt6 nwifeinc) educ exper expersq, small`,
# `correlate u1 u2`.

# %%
mroz = data("mroz").dropna(subset=["lwage"])
mroz["logwage"] = np.log(mroz["wage"])
iv1 = sp.ivreg("hours ~ educ + age + kidslt6 + nwifeinc + (logwage ~ exper + I(exper**2))", data=mroz)
iv2 = sp.ivreg("logwage ~ educ + exper + I(exper**2) + (hours ~ age + kidslt6 + nwifeinc)", data=mroz)
ex16_5_iv1 = endog_first(iv1, "logwage")
ex16_5_iv2 = endog_first(iv2, "hours")
print(sp.regtable(iv1, iv2, model_labels=["hours", "log(wage)"]))
cor_u1u2 = np.corrcoef(iv1.residuals(), iv2.residuals())[0, 1]
ex16_5_cor = scalars(cor_u1u2=cor_u1u2)
print(f"correlation of the two equations' residuals: {cor_u1u2:.4f}")

# %% [markdown]
# ## 16.3 Outlook: estimation by 3SLS
#
# ### `Example-16-5-3SLS.jl` — the same system by 3SLS
#
# `sp.three_sls` takes, per equation, the dependent variable, the
# exogenous regressors and the endogenous ones, and the full instrument
# list. Its constant is named `_cons`, the exogenous regressors come next
# and the endogenous ones last. It estimates the cross-equation covariance
# with divisor n, as Stata's `reg3`. The book passes `debiased=true` to
# linearmodels, which divides by n − k instead (Stata: `reg3, dfk`); the
# book's `nwifeinc` coefficient is −0.1770 instead of −0.1882, the other
# estimates move in the fourth digit or later and the standard errors by
# under 1%. StatsPAI 1.48.0 has that variant too (`dfk=True`), compared
# below with Stata's `reg3, dfk`.
#
# Stata: `reg3 (hours educ age kidslt6 nwifeinc lwage) (lwage educ exper expersq hours)`.

# %%
mroz["expersq"] = mroz["exper"] ** 2
sys3 = sp.three_sls(
    equations={"hours": ("hours", ["educ", "age", "kidslt6", "nwifeinc"], ["logwage"]),
               "logwage": ("logwage", ["educ", "exper", "expersq"], ["hours"])},
    data=mroz, instruments=["educ", "age", "kidslt6", "nwifeinc", "exper", "expersq"])
print(sys3.summary())


def equation(res, eq):
    keep = [k for k in res.params.index if k.startswith(eq + ":")]
    names = [k.split(":", 1)[1] for k in keep]
    return Fit(pd.Series(res.params[keep].to_numpy(), index=names),
               pd.Series(res.std_errors[keep].to_numpy(), index=names), int(res.n_obs))


ex16_5_3sls_hours = equation(sys3, "hours")
ex16_5_3sls_wage = equation(sys3, "logwage")

# %% [markdown]
# The book's `debiased=true`: the cross-equation covariance divided by
# n − k (StatsPAI 1.48.0, `dfk=True`).
#
# Stata: `reg3 (...) (...), dfk`.

# %%
sys3_dfk = sp.three_sls(
    equations={"hours": ("hours", ["educ", "age", "kidslt6", "nwifeinc"], ["logwage"]),
               "logwage": ("logwage", ["educ", "exper", "expersq"], ["hours"])},
    data=mroz, instruments=["educ", "age", "kidslt6", "nwifeinc", "exper", "expersq"], dfk=True)
ex16_5_3sls_dfk_hours = equation(sys3_dfk, "hours")
ex16_5_3sls_dfk_wage = equation(sys3_dfk, "logwage")
ex16_5_3sls_dfk_hours.params

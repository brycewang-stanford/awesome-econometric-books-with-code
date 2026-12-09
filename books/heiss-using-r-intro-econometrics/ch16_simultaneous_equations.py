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
# Heiss and Brunner, *Using R for Introductory Econometrics* (2nd ed.),
# Chapter 16, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch16.do`](stata/ch16.do).
#
# Labor supply and wage offer of married working women: `hours` and
# `log(wage)` are determined together. Each equation by 2SLS (the book's
# `AER::ivreg` and `systemfit(..., method="2SLS")`; here `sp.ivreg`, Stata
# `ivregress 2sls ..., small`), then the system by three stage least squares
# (`systemfit(..., method="3SLS")`; `sp.three_sls`, Stata `reg3`).
#
# Original code for this chapter:
# [`URfIE-downloads/16/`](original/URfIE-downloads/16/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from hr_data import data
from hrfit import Fit, endog_first, scalars

# %% [markdown]
# ## 16.1 Estimation of each equation by 2SLS
#
# ### `Example-16-5-ivreg.R`, `Example-16-5-systemfit-prep.R`, `Example-16-5-systemfit.R` — labor supply of married, working women
#
# `systemfit`'s 2SLS gives the same estimates and standard errors as `ivreg`.
#
# Stata: `ivregress 2sls hours (lwage = exper expersq) educ age kidslt6 nwifeinc, small`,
# `ivregress 2sls lwage (hours = age kidslt6 nwifeinc) educ exper expersq, small`.

# %%
mroz = data("mroz").dropna(subset=["lwage"])
mroz["logwage"] = np.log(mroz["wage"])
iv1 = sp.ivreg("hours ~ educ + age + kidslt6 + nwifeinc + (logwage ~ exper + I(exper**2))", data=mroz)
iv2 = sp.ivreg("logwage ~ educ + exper + I(exper**2) + (hours ~ age + kidslt6 + nwifeinc)", data=mroz)
ex16_5_iv1 = endog_first(iv1, "logwage")
ex16_5_iv2 = endog_first(iv2, "hours")
print(sp.regtable(iv1, iv2, model_labels=["hours", "log(wage)"]))

# %% [markdown]
# ## 16.2 Systems estimation
#
# ### `Example-16-5-3sls.R` — the same system by 3SLS
#
# `sp.three_sls` takes, per equation, the dependent variable, the
# exogenous regressors and the endogenous ones, and the full instrument
# list. Its constant is named `_cons`, the exogenous regressors come next
# and the endogenous ones last.
#
# `systemfit` estimates the error covariance of the two equations with a
# degrees-of-freedom correction, dividing by √((N − K₁)(N − K₂))
# (`methodResidCov="geomean"`); `sp.three_sls` and Stata's `reg3` divide by
# N. So the book's printed 3SLS numbers differ slightly from those below;
# Stata's `reg3 ..., dfk` reproduces the book's (for example, `hours` on
# `log(wage)`: 1781.933 with standard error 439.884), and so does StatsPAI
# 1.48.0's `sp.three_sls(..., dfk=True)`; both variants are compared.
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
# The book's `systemfit` numbers: the error covariance with the
# degrees-of-freedom correction (`dfk=True`).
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

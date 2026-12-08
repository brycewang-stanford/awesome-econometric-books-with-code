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
# # Chapter 14 — Advanced panel data methods
#
# Heiss and Brunner, *Using Julia for Introductory Econometrics*,
# Chapter 14, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch14.do`](stata/ch14.do).
#
# The book's estimators from Econometrics.jl map onto one StatsPAI
# function: a model with `absorb(nr)` is `sp.panel(method="fe")` (Stata
# `xtreg, fe`) and `RandomEffectsEstimator` is `method="re"` (`xtreg, re`);
# pooled OLS is `method="pooled"` (or `sp.regress`).
#
# Original code for this chapter: [`14/`](original/JlSource/14/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from hj_data import data
from hjfit import scalars

# %% [markdown]
# ## 14.2 Fixed effects estimation
#
# ### `Example-14-2.jl` — has the return to education changed over time?
#
# `educ` is constant within a person and drops out with the fixed effects;
# its interactions with the year dummies stay. (The book lists `d81` and
# `d81 & educ` twice; Julia's formula keeps one of each.)
#
# Stata: `xtset nr year`, `xtreg lwage married union i.year##c.educ, fe`.

# %%
wagepan = data("wagepan")
ex14_2 = sp.panel(wagepan, "lwage ~ married + union + C(year)*educ", entity="nr", time="year",
                  method="fe")
print(pd.DataFrame({"b": ex14_2.params, "se": ex14_2.std_errors}).round(4))

# %% [markdown]
# ## 14.3 Random effects models
#
# ### `Example-14-4.jl` — a wage equation using panel data
#
# Pooled OLS, random effects and fixed effects, each with year dummies.
#
# Stata: `regress ...`, `xtreg ..., re`, `xtreg ..., fe`.

# %%
rhs_re = "educ + black + hisp + exper + I(exper**2) + married + union + C(year)"
rhs_fe = "I(exper**2) + married + union + C(year)"
ex14_4_ols = sp.panel(wagepan, "lwage ~ " + rhs_re, entity="nr", time="year", method="pooled")
ex14_4_re = sp.panel(wagepan, "lwage ~ " + rhs_re, entity="nr", time="year", method="re")
ex14_4_fe = sp.panel(wagepan, "lwage ~ " + rhs_fe, entity="nr", time="year", method="fe")
print(sp.regtable(ex14_4_ols, ex14_4_re, ex14_4_fe, model_labels=["OLS", "RE", "FE"]))

# %% [markdown]
# ## 14.4 Dummy variable regression and correlated random effects
#
# ### `Example-Dummy-CRE.jl` — four estimators with the same time-varying coefficients
#
# Within (FE), the dummy variable regression (one dummy per person), and
# the correlated random effects model (RE with the person means of
# `married` and `union`) give the same coefficients on `married`, `union`
# and the year–education interactions; plain RE does not.
#
# Stata: `xtreg ..., fe`, `regress ... i.nr`, `xtreg ... married_b union_b, re`, `xtreg ..., re`.

# %%
wagepan["married_b"] = wagepan.groupby("nr")["married"].transform("mean")
wagepan["union_b"] = wagepan.groupby("nr")["union"].transform("mean")
sec14_3_we = ex14_2
dum_reg = sp.regress("lwage ~ married + union + C(year)*educ + C(nr)", data=wagepan)
sec14_3_cre = sp.panel(wagepan, "lwage ~ married + union + C(year)*educ + married_b + union_b",
                       entity="nr", time="year", method="re")
sec14_3_re = sp.panel(wagepan, "lwage ~ married + union + C(year)*educ", entity="nr", time="year",
                      method="re")
keep = ["married", "union"]
print(pd.DataFrame({"Within": [sec14_3_we.params[k] for k in keep],
                    "Dummies": [dum_reg.params[k] for k in keep],
                    "CRE": [sec14_3_cre.params[k] for k in keep],
                    "RE": [sec14_3_re.params[k] for k in keep]}, index=keep))
sec14_3_dum_coef = scalars(married=dum_reg.params["married"], union=dum_reg.params["union"])

# %% [markdown]
# ### `Example-CRE.jl` — CRE with time-constant regressors
#
# Unlike FE, CRE estimates the coefficients of `educ`, `black` and `hisp`.
#
# Stata: `xtreg lwage married union educ black hisp married_b union_b, re`.

# %%
sec14_5_cre2 = sp.panel(wagepan, "lwage ~ married + union + educ + black + hisp + married_b + union_b",
                        entity="nr", time="year", method="re")
print(sec14_5_cre2.summary())

# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 2 — Continuous predictors: Linear
#
# Mitchell (2021), Chapter 2, with StatsPAI. The book's do-files are not
# public (Stata Press ships only the data), so the examples follow the
# chapter's sections on the book's GSS extract; Stata reference run:
# [`stata/ch02.do`](stata/ch02.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `regress y x` | `sp.regress("y ~ x", data=df)` |
# | `margins, at(x=(8 12 16))` | `sp.margins_at(fit, df, at={"x": [8, 12, 16]})` |
# | `margins, at(...) atmeans` | `sp.margins_at` with the other covariates fixed at their sample means |
# | `margins x` after `regress y i.x` | `sp.margins_at(fit, df, at={"x": levels})` |
# | `testparm` | `sp.test(fit, [...])` |

# %%
import numpy as np
import pandas as pd
import statspai as sp

import ivrm_data
from ivrmfit import mg, order, test_dict

gss = ivrm_data.gss()

# %% [markdown]
# ## 2.2 Simple linear regression
#
# `regress realrinc educ`, then the predicted income at 8, 12, 14 and 16
# years of education (`margins, at(educ=(8 12 14 16))`).

# %%
sec2_2_ols = sp.regress("realrinc ~ educ", data=gss)
print(sec2_2_ols.summary())
m = sp.margins_at(sec2_2_ols, data=gss, at={"educ": [8, 12, 14, 16]})
sec2_2_margins = mg(m)
m

# %% [markdown]
# ## 2.3 Multiple regression and adjusted means
#
# `regress realrinc educ age i.female`; adjusted means at levels of
# education, averaged over the observed age and gender (`margins,
# at(educ=(8 12 16))`), by gender, and with the covariates at their means
# (`atmeans`). In a linear model the last two agree (Section 2.3.2): the
# prediction is linear in age and in the gender indicator.

# %%
fit = sp.regress("realrinc ~ educ + age + C(female)", data=gss)
sec2_3_ols = order(fit, ["educ", "age", "C(female)[T.1]"])
print(fit.summary())

sec2_3_margins = mg(sp.margins_at(fit, data=gss, at={"educ": [8, 12, 16]}))
m = sp.margins_at(fit, data=gss, at={"educ": [8, 12, 16], "female": [0, 1]})
sec2_3_margins_fem = mg(m)
m

# %%
# atmeans: the gender indicator enters as a number so that it can be held
# at its mean (Stata's atmeans holds 1.female at its sample share).
est = gss.dropna(subset=["realrinc", "educ", "age"])
fitn = sp.regress("realrinc ~ educ + age + female", data=est)
m = sp.margins_at(fitn, data=est, at={"educ": [8, 12, 16], "age": [est["age"].mean()],
                                     "female": [est["female"].mean()]})
sec2_3_atmeans = mg(m)
m

# %% [markdown]
# ## 2.4.4 The mean outcome at each level of the predictor
#
# `regress realrinc i.educ` and `margins educ`: the predicted means are the
# mean incomes at each year of schooling.

# %%
fit = sp.regress("realrinc ~ C(educ)", data=gss)
levels = sorted(est["educ"].unique())
m = sp.margins_at(fit, data=gss, at={"educ": levels})
sec2_4_means = mg(m)
m.head()

# %% [markdown]
# ## 2.5 Checking for nonlinearity analytically
#
# 2.5.1 adds power terms (`c.educ##c.educ`, then a cubic, and tests the
# added terms jointly); 2.5.2 adds the education dummies to the linear term
# (`regress realrinc c.educ i.educ age i.female`, `testparm i.educ`): the
# dummies can only capture the departure from linearity.

# %%
fit = sp.regress("realrinc ~ educ + I(educ**2) + age + C(female)", data=gss)
sec2_5_quad = order(fit, ["educ", "I(educ ** 2)", "age", "C(female)[T.1]"])
fit3 = sp.regress("realrinc ~ educ + I(educ**2) + I(educ**3) + age + C(female)", data=gss)
sec2_5_cubic = order(fit3, ["educ", "I(educ ** 2)", "I(educ ** 3)", "age", "C(female)[T.1]"])
sec2_5_cubic_test = test_dict(sp.test(fit3, ["I(educ ** 2) = 0", "I(educ ** 3) = 0"]))

fit = sp.regress("realrinc ~ educ + C(educ) + age + C(female)", data=gss)
dummies = [t for t in fit.params.index if t.startswith("C(educ)") and fit.std_errors[t] > 0]
sec2_5_factor_test = test_dict(sp.test(fit, [f"{t} = 0" for t in dummies]))
len(dummies), sec2_5_factor_test

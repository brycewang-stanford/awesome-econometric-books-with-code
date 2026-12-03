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
# # Chapter 5 — Continuous by continuous interactions
#
# Mitchell (2021), Chapter 5, with StatsPAI: the interaction of age and
# education in an income regression, and of education with a quadratic in
# age. Stata reference run: [`stata/ch05.do`](stata/ch05.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `c.age##c.educ` | `age * educ` |
# | `margins, at(age=(...) educ=(...))` | `sp.margins_at(fit, data=df, at={"age": [...], "educ": [...]})` |
# | `margins, dydx(age) at(educ=(...))` | `sp.margins(fit, data=df, variables=["age"], at={"educ": e})` for each `e` |
# | `testparm c.educ#c.age c.educ#c.age#c.age` | `sp.test(fit, ["educ:age = 0", "educ:I(age ** 2) = 0"])` |

# %%
import statspai as sp

import ivrm_data
from ivrmfit import grid, mg, order, slopes, test_dict

gss = ivrm_data.gss()
est = gss.dropna(subset=["realrinc", "age", "educ"]).copy()
EDUC = [8, 12, 16, 20]
AGE = [30, 40, 50, 60, 70]

# %% [markdown]
# ## 5.2 Linear by linear interactions
#
# `regress realrinc c.age##c.educ i.female`: predicted income on a grid of
# age and education, the slope of age at each level of education and the
# slope of education at each age.

# %%
fit = sp.regress("realrinc ~ age * educ + C(female)", data=est)
sec5_2_ols = order(fit, ["age", "educ", "age:educ", "C(female)[T.1]"])
# Stata lists the grid in the order the variables enter the model (age
# first here), whatever the order inside at(); the dict follows it.
sec5_2_margins = mg(sp.margins_at(fit, data=est, at={"age": AGE, "educ": EDUC}))
sec5_2_age_slopes = mg(slopes(fit, est, "age", grid(educ=EDUC)))
s = slopes(fit, est, "educ", grid(age=AGE))
sec5_2_educ_slopes = mg(s)
s[["age", "dy/dx", "se"]]

# %% [markdown]
# ## 5.3 Linear by quadratic interactions
#
# `regress realrinc c.educ##c.age##c.age i.female`: the effect of
# education changes with age along a curve.

# %%
fit = sp.regress("realrinc ~ educ * (age + I(age**2)) + C(female)", data=est)
sec5_3_ols = order(fit, ["educ", "age", "educ:age", "I(age ** 2)", "educ:I(age ** 2)", "C(female)[T.1]"])
sec5_3_test = test_dict(sp.test(fit, ["educ:age = 0", "educ:I(age ** 2) = 0"]))
sec5_3_margins = mg(sp.margins_at(fit, data=est, at={"educ": EDUC, "age": AGE}))
sec5_3_educ_slopes = mg(slopes(fit, est, "educ", grid(age=AGE)))
sec5_3_age_slopes = mg(slopes(fit, est, "age", grid(educ=EDUC, age=AGE)))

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
# # Chapter 6 — Continuous by continuous by continuous interactions
#
# Mitchell (2021), Chapter 6, with StatsPAI: the three-way interaction of
# education, age and year of interview (`yrint72`, years since 1972).
# Stata reference run: [`stata/ch06.do`](stata/ch06.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `c.educ##c.age##c.yrint72` | `educ * age * yrint72` |
# | `margins, dydx(educ) at(age=(...) yrint72=(...))` | `sp.margins(fit, data=df, variables=["educ"], at={...})` for each point |
# | `margins, at(age=(...) yrint72=(...)) contrast(...)` | slopes from `sp.margins` and their differences with `sp.lincom` |

# %%
import statspai as sp

import ivrm_data
from ivrmfit import grid, lcs, mg, order, slopes, test_dict

gss = ivrm_data.gss()
est = gss.dropna(subset=["realrinc", "age", "educ"]).copy()
AGE = [30, 50, 70]
YR = [0, 10, 20, 30, 38]

# %% [markdown]
# ## 6.2 Linear by linear by linear
#
# `regress realrinc c.educ##c.age##c.yrint72 i.female`.

# %%
fit = sp.regress("realrinc ~ educ * age * yrint72 + C(female)", data=est)
TERMS = ["educ", "age", "educ:age", "yrint72", "educ:yrint72", "age:yrint72",
         "educ:age:yrint72", "C(female)[T.1]"]
sec6_2_ols = order(fit, TERMS)
sec6_2_test = test_dict(sp.test(fit, ["educ:age:yrint72 = 0"]))

# %% [markdown]
# The slope of education at each combination of age and year, and the
# predicted income at a grid of all three predictors.

# %%
s = slopes(fit, est, "educ", grid(age=AGE, yrint72=YR))
sec6_2_educ_slopes = mg(s)
sec6_2_margins = mg(sp.margins_at(fit, data=est, at={"educ": [12, 16], "age": AGE, "yrint72": [0, 38]}))
s[["age", "yrint72", "dy/dx", "se"]]

# %% [markdown]
# The age-by-year change in the education slope is the coefficient of the
# three-way term: how much the age gradient of the return to education
# changes per year of interview. With `lincom`, the education slope at 70
# minus at 30 in 1972 and in 2010:

# %%
sec6_2_diffs = lcs(fit, ["40*educ:age", "40*educ:age + 40*38*educ:age:yrint72"])

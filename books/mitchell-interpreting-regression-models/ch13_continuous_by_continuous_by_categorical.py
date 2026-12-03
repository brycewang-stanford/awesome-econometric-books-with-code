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
# # Chapter 13 — Continuous by continuous by categorical interactions
#
# Mitchell (2021), Chapter 13, with StatsPAI: the age-by-education
# interaction, separately for men and women. Stata reference run:
# [`stata/ch13.do`](stata/ch13.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `i.female##c.educ##c.age` | `C(female) * educ * age` |
# | `margins, dydx(educ) at(female=(0 1) age=(...))` | `sp.margins(..., variables=["educ"], at={...})` for each point |

# %%
import statspai as sp

import ivrm_data
from ivrmfit import grid, lcs, mg, order, slopes, test_dict

gss = ivrm_data.gss()
est = gss.dropna(subset=["realrinc", "age", "educ"]).copy()
AGES = [30, 40, 50, 60, 70]
F = "C(female)[T.1]"

# %% [markdown]
# ## 13.2 Linear by linear by two-level categorical

# %%
fit = sp.regress("realrinc ~ C(female) * educ * age", data=est)
sec13_2_ols = order(fit, [F, "educ", f"{F}:educ", "age", f"{F}:age", "educ:age", f"{F}:educ:age"])
sec13_2_test = test_dict(sp.test(fit, [f"{F}:educ:age = 0"]))
s = slopes(fit, est, "educ", grid(female=[0, 1], age=AGES))
sec13_2_slopes = mg(s)
sec13_2_margins = mg(sp.margins_at(fit, data=est, at={"female": [0, 1], "educ": [12, 16], "age": AGES}))
s[["female", "age", "dy/dx", "se"]]

# %% [markdown]
# How much the slope of education rises per year of age, for men and for
# women.

# %%
sec13_2_rates = lcs(fit, ["educ:age", f"educ:age + {F}:educ:age"])

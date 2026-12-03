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
# # Chapter 10 — Linear by categorical interactions
#
# Mitchell (2021), Chapter 10, with StatsPAI: the return to education by
# gender and by race. Stata reference run: [`stata/ch10.do`](stata/ch10.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `i.female##c.educ` | `C(female) * educ` |
# | `margins female, dydx(educ)` | `sp.margins(fit, data=df, variables=["educ"], at={"female": k})` for each `k` |
# | `margins, dydx(female) at(educ=(...))` | `sp.margins(fit, data=df, variables=["female"], at={"educ": e})` for each `e` |
# | `margins race, dydx(educ) pwcompare` | `sp.lincom` of the interaction coefficients |

# %%
import statspai as sp

import ivrm_data
from ivrmfit import grid, lcs, mg, order, slopes, test_dict

gss = ivrm_data.gss()
est = gss.dropna(subset=["realrinc", "age", "educ"]).copy()
E = [8, 12, 16, 20]

# %% [markdown]
# ## 10.2 Linear by two-level categorical
#
# `regress realrinc i.female##c.educ age`: the slope of education for men
# and women, the gender gap at four levels of education, and the predicted
# incomes. Stata lists the `at()` grid in model order (gender first).

# %%
fit = sp.regress("realrinc ~ C(female) * educ + age", data=est)
sec10_2_ols = order(fit, ["C(female)[T.1]", "educ", "C(female)[T.1]:educ", "age"])
sec10_2_slopes = mg(slopes(fit, est, "educ", grid(female=[0, 1])))
g = slopes(fit, est, "female", grid(educ=E))
sec10_2_gap = mg(g)
sec10_2_margins = mg(sp.margins_at(fit, data=est, at={"female": [0, 1], "educ": E}))
g[["educ", "dy/dx", "se"]]

# %% [markdown]
# ## 10.3 Linear by three-level categorical
#
# `regress realrinc i.race##c.educ age i.female` (race: 1 white, 2 black,
# 3 other): the slope of education by race, the pairwise differences of
# the slopes, the test that the slopes are equal, and the race gaps at 8
# and 16 years of education.

# %%
fit = sp.regress("realrinc ~ C(race) * educ + age + C(female)", data=est)
sec10_3_ols = order(fit, ["C(race)[T.2]", "C(race)[T.3]", "educ", "C(race)[T.2]:educ",
                          "C(race)[T.3]:educ", "age", "C(female)[T.1]"])
sec10_3_slopes = mg(slopes(fit, est, "educ", grid(race=[1, 2, 3])))
sec10_3_slope_pw = lcs(fit, ["C(race)[T.2]:educ", "C(race)[T.3]:educ",
                             "C(race)[T.3]:educ - C(race)[T.2]:educ"])
sec10_3_test = test_dict(sp.test(fit, ["C(race)[T.2]:educ = 0", "C(race)[T.3]:educ = 0"]))
sec10_3_gaps = lcs(fit, [f"C(race)[T.{r}] + {e}*C(race)[T.{r}]:educ" for e in (8, 16) for r in (2, 3)])

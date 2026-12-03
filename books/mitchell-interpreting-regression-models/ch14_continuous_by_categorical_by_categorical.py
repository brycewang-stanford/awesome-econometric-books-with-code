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
# # Chapter 14 — Continuous by categorical by categorical interactions
#
# Mitchell (2021), Chapter 14, with StatsPAI: the return to education in
# each gender-by-race group. Stata reference run:
# [`stata/ch14.do`](stata/ch14.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `c.educ##i.female##i.race` | `educ * C(female) * C(race)` |
# | `margins female#race, dydx(educ)` | `sp.margins(..., variables=["educ"], at={"female": f, "race": r})` for each cell |
# | `testparm c.educ#i.female#i.race` | `sp.test(fit, [...])` |

# %%
import statspai as sp

import ivrm_data
from ivrmfit import grid, lcs, mg, order, slopes, test_dict

gss = ivrm_data.gss()
est = gss.dropna(subset=["realrinc", "age", "educ"]).copy()
F, R2, R3 = "C(female)[T.1]", "C(race)[T.2]", "C(race)[T.3]"

# %% [markdown]
# ## 14.2 Linear by two-level by three-level categorical
#
# `regress realrinc c.educ##i.female##i.race age`.

# %%
fit = sp.regress("realrinc ~ educ * C(female) * C(race) + age", data=est)
sec14_2_ols = order(fit, ["educ", F, f"educ:{F}", R2, R3, f"educ:{R2}", f"educ:{R3}",
                          f"{F}:{R2}", f"{F}:{R3}", f"educ:{F}:{R2}", f"educ:{F}:{R3}", "age"])
sec14_2_test = test_dict(sp.test(fit, [f"educ:{F}:{R2} = 0", f"educ:{F}:{R3} = 0"]))
s = slopes(fit, est, "educ", grid(female=[0, 1], race=[1, 2, 3]))
sec14_2_slopes = mg(s)
s[["female", "race", "dy/dx", "se"]]

# %% [markdown]
# The gender difference in the return to education within each race, and
# how it differs from that among whites.

# %%
sec14_2_gender_diff = lcs(fit, [f"educ:{F}", f"educ:{F} + educ:{F}:{R2}", f"educ:{F} + educ:{F}:{R3}"])

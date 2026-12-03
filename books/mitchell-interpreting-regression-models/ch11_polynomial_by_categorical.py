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
# # Chapter 11 — Polynomial by categorical interactions
#
# Mitchell (2021), Chapter 11, with StatsPAI: a quadratic in age that
# differs for men and women. Stata reference run:
# [`stata/ch11.do`](stata/ch11.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `i.female##c.age##c.age` | `C(female) * (age + I(age**2))` |
# | `margins, dydx(age) at(female=(0 1) age=(...))` | `sp.margins(..., variables=["age"], at={...})` for each point |
# | `nlcom` of the peak | `sp.nlcom(fit, "-(_b[age] + ...)/(2*(...))")` |

# %%
import statspai as sp

import ivrm_data
from ivrmfit import grid, lc, mg, order, slopes, test_dict

gss = ivrm_data.gss()
est = gss.dropna(subset=["realrinc", "age", "educ"]).copy()
AGES = [20, 30, 40, 50, 60, 70]

# %% [markdown]
# ## 11.2 Quadratic by two-level categorical
#
# `regress realrinc i.female##c.age##c.age educ`.

# %%
fit = sp.regress("realrinc ~ C(female) * (age + I(age**2)) + educ", data=est)
F = "C(female)[T.1]"
sec11_2_ols = order(fit, [F, "age", f"{F}:age", "I(age ** 2)", f"{F}:I(age ** 2)", "educ"])
sec11_2_test = test_dict(sp.test(fit, [f"{F}:age = 0", f"{F}:I(age ** 2) = 0"]))
sec11_2_margins = mg(sp.margins_at(fit, data=est, at={"female": [0, 1], "age": AGES}))
sec11_2_slopes = mg(slopes(fit, est, "age", grid(female=[0, 1], age=AGES)))
g = slopes(fit, est, "female", grid(age=AGES))
sec11_2_gap = mg(g)
g[["age", "dy/dx", "se"]]

# %% [markdown]
# The age at which income peaks, for men and for women.

# %%
sec11_2_peak_men = lc(sp.nlcom(fit, "-_b[age]/(2*_b[I(age ** 2)])"))
sec11_2_peak_women = lc(sp.nlcom(
    fit, f"-(_b[age]+_b[{F}:age])/(2*(_b[I(age ** 2)]+_b[{F}:I(age ** 2)]))"))

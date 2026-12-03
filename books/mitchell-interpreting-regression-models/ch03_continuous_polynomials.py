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
# # Chapter 3 — Continuous predictors: Polynomials
#
# Mitchell (2021), Chapter 3, with StatsPAI: quadratic and cubic terms,
# fractional polynomials and centring. Stata reference run:
# [`stata/ch03.do`](stata/ch03.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `c.age##c.age` | `age + I(age**2)` |
# | `margins, dydx(age) at(age=(...))` | `sp.margins(fit, df, variables=["age"], at={"age": a})` for each `a` |
# | `nlcom -_b[age]/(2*_b[c.age#c.age])` | `sp.nlcom(fit, "-_b[age]/(2*_b[I(age ** 2)])")` |
# | `fp <age>: regress ...` | no StatsPAI command: the 44 FP1/FP2 models are fitted with `sp.regress` and the best one by deviance is kept |

# %%
import itertools

import numpy as np
import pandas as pd
import statspai as sp

import ivrm_data
from ivrmfit import Fit, lc, mg, order, scalars, slopes

gss = ivrm_data.gss()
ages = list(range(20, 81, 10))

# %% [markdown]
# ## 3.2 Quadratic terms
#
# `regress realrinc c.age##c.age educ i.female`: predicted income and the
# slope of age at ages 20, 30, ..., 80, and the age at which income peaks.

# %%
fit = sp.regress("realrinc ~ age + I(age**2) + educ + C(female)", data=gss)
sec3_2_quad = order(fit, ["age", "I(age ** 2)", "educ", "C(female)[T.1]"])
sec3_2_margins = mg(sp.margins_at(fit, data=gss, at={"age": ages}))
s = slopes(fit, gss, "age", [{"age": a} for a in ages])
sec3_2_slopes = mg(s)
sec3_2_peak = lc(sp.nlcom(fit, "-_b[age]/(2*_b[I(age ** 2)])"))
s[["age", "dy/dx", "se"]]

# %% [markdown]
# ## 3.3 Cubic terms
#
# `regress realrinc c.age##c.age##c.age educ i.female`.

# %%
fit = sp.regress("realrinc ~ age + I(age**2) + I(age**3) + educ + C(female)", data=gss)
sec3_3_cubic = order(fit, ["age", "I(age ** 2)", "I(age ** 3)", "educ", "C(female)[T.1]"])
sec3_3_margins = mg(sp.margins_at(fit, data=gss, at={"age": ages}))
sec3_3_slopes = mg(slopes(fit, gss, "age", [{"age": a} for a in ages]))

# %% [markdown]
# ## 3.4 Fractional polynomial regression
#
# Stata's `fp <age>: regress realrinc <age> educ i.female` fits every
# first- and second-degree fractional polynomial of age with powers
# {-2, -1, -0.5, 0, 0.5, 1, 2, 3} (power 0 is the log, a repeated power
# multiplies by the log) and keeps the second-degree model with the
# smallest deviance. StatsPAI has no `fp`; the same search is a loop over
# `sp.regress`. The deviance is -2 log L of the normal regression.

# %%
POWERS = [-2, -1, -0.5, 0, 0.5, 1, 2, 3]
est = gss.dropna(subset=["realrinc", "age", "educ"]).copy()


def fp_term(x, p):
    return np.log(x) if p == 0 else x ** p


def deviance(f, d):
    resid = d["realrinc"] - f.fitted_values()
    n = len(d)
    return n * (np.log(2 * np.pi) + np.log((resid ** 2).sum() / n) + 1)


def fp_fit(powers):
    d = est.copy()
    names = []
    for j, p in enumerate(powers, 1):
        t = fp_term(d["age"], p)
        if j == 2 and powers[0] == p:
            t = t * np.log(d["age"])
        d[f"age_{j}"] = t
        names.append(f"age_{j}")
    f = sp.regress("realrinc ~ " + " + ".join(names) + " + educ + C(female)", data=d)
    return f, d, names


fits = {}
for k in (1, 2):
    for pw in itertools.combinations_with_replacement(POWERS, k):
        f, d, names = fp_fit(pw)
        fits[pw] = (deviance(f, d), f, names)
best = min((p for p in fits if len(p) == 2), key=lambda p: fits[p][0])
dev, f, names = fits[best]
print("best FP2 powers", best, "deviance", dev)
sec3_4_powers = scalars(p1=best[0], p2=best[1], deviance=dev)
sec3_4_fp = order(f, names + ["educ", "C(female)[T.1]"])

# %% [markdown]
# ## 3.5 Main effects with polynomial terms
#
# With age centred at 40, the linear coefficient of the quadratic model is
# the slope of age at 40 (and equals the `dydx` at 40 of Section 3.2).

# %%
est["age40"] = est["age"] - 40
fit = sp.regress("realrinc ~ age40 + I(age40**2) + educ + C(female)", data=est)
sec3_5_centered = order(fit, ["age40", "I(age40 ** 2)", "educ", "C(female)[T.1]"])

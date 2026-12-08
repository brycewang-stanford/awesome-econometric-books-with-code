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
# # Chapter 10 — Mediation
#
# Gerber and Green, *Field Experiments* (2012), Chapter 10, Exercise 10.3(j):
# the regression approach to mediation over every possible random assignment
# of a 12-subject schedule of potential outcomes, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch10.do`](stata/ch10.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `genperms(Z)`: the 924 assignments of 6 of 12 subjects | `itertools.combinations` (shared file) | read from the shared file |
# | `lm(Y ~ M + Zri)`, `lm(Y ~ Zri)`, `lm(M ~ Zri)` in a loop | `sp.regress` in a loop | `regress` in a loop |
# | `colMeans(na.omit(coefmat))` | assignments where `sp.regress` drops a collinear term are left out | assignments with `e(rank) < 3` are left out |
#
# In six of the 924 assignments the mediator equals the assignment (the
# subjects whose mediator responds are treated exactly when assigned), so
# equation 10.3 cannot separate M from Z; R returns `NA` for one of them and
# `na.omit` drops the row. `sp.regress` drops the collinear column with a
# warning, as Stata's `regress` does, and those six fits are left out here
# too.
#
# Original code for this chapter:
# [`GerberGreenBook_Chapter10_Exercise_10-3.R`](original/GerberGreenBook_Chapter10_Exercise_10-3.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from ggfit import complete_assignments, scalars, write_draws

# %% [markdown]
# ## The schedule of potential outcomes
#
# `YzMm` is the outcome when assignment is z and the mediator is m; `M0` and
# `M1` are the mediator's potential values.

# %%
Z = np.array([0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1])
Y0M0 = np.array([0, 0, 0, 0, 0, 0, 1, 1, 1, 0, 0, 0])
Y1M0 = np.array([0, 0, 0, 1, 1, 1, 0, 0, 0, 1, 1, 1])
Y0M1 = np.array([0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1])
Y1M1 = np.array([0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1])
M0 = np.array([0, 0, 1, 0, 0, 1, 0, 0, 1, 0, 0, 1])
M1 = np.array([0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1])
ex10_3_po = scalars(y0m0=Y0M0.mean(), y1m0=Y1M0.mean(), y0m1=Y0M1.mean(), y1m1=Y1M1.mean(),
                    m0=M0.mean(), m1=M1.mean())
print(ex10_3_po)

# %% [markdown]
# ## Equations 10.1–10.3 over all 924 assignments

# %%
perms = complete_assignments(12, 6)
write_draws("ch10_perms.csv", perms)
fits = {"ymz": [], "yz": [], "mz": []}
for z in perms.T:
    m = M0 * (1 - z) + M1 * z
    y = Y0M0 * (1 - z) * (1 - m) + Y1M0 * z * (1 - m) + Y0M1 * (1 - z) * m + Y1M1 * z * m
    d = pd.DataFrame({"Y": y, "M": m, "Z": z}).astype(float)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")              # the collinear fits, counted below
        ymz = sp.regress("Y ~ M + Z", d)
    if len(ymz.params) == 3:
        fits["ymz"].append(ymz.params[["Intercept", "M", "Z"]].to_numpy())
    fits["yz"].append(sp.regress("Y ~ Z", d).params[["Intercept", "Z"]].to_numpy())
    fits["mz"].append(sp.regress("M ~ Z", d).params[["Intercept", "Z"]].to_numpy())

avg = {k: np.mean(v, axis=0) for k, v in fits.items()}
print(perms.shape[1], "assignments;", len(fits["ymz"]), "with M and Z separable")
ex10_3_avg_ymz = scalars(n=len(fits["ymz"]), b_cons=avg["ymz"][0], b_m=avg["ymz"][1], b_z=avg["ymz"][2])
ex10_3_avg_yz = scalars(b_cons=avg["yz"][0], b_z=avg["yz"][1])
ex10_3_avg_mz = scalars(b_cons=avg["mz"][0], b_z=avg["mz"][1])
print(ex10_3_avg_ymz, ex10_3_avg_yz, ex10_3_avg_mz, sep="\n")

# %% [markdown]
# The average effect of Z on Y (equation 10.2) and of Z on M (10.1) are the
# true ATEs, since difference-in-means is unbiased; the coefficient on M in
# equation 10.3 is not the effect of the mediator, because M is not randomly
# assigned — the point of the exercise.

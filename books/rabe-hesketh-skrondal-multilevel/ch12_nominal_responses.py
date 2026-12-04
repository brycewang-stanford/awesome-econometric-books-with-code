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
# # Chapter 12 — Nominal responses and discrete choice
#
# Rabe-Hesketh & Skrondal (2022), Chapter 12, with StatsPAI: the choice of
# travel mode between Sydney and Melbourne (`travel1.dta`, `travel2.dta`)
# by multinomial and conditional logit, with alternative-specific
# covariates and case-specific covariates interacted with alternative
# dummies; then repeated yogurt purchases (`yogurt.dta`) by conditional
# logit with cluster-robust standard errors. Stata reference run:
# [`stata/ch12.do`](stata/ch12.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `mlogit alt Hinc Psize, baseoutcome(4)` | `sp.mlogit("alt ~ Hinc + Psize", data=df, base=4)` |
# | `clogit Choice GC Ttime, group(traveler)` / `cmclogit` | `sp.clogit(..., group="traveler")` |
# | `clogit ..., group(set) vce(cluster house)` | `sp.clogit(..., group="set", cluster="house")` |
#
# Not ported: the mixed (random-coefficient) logit models fitted with
# `cmxtmixlogit` and `gllamm` (12.5–12.6, simulated or quadrature
# likelihoods with up to 10,000 points; `sp.mixlogit` uses its own Halton
# draws, so its estimates could only be compared approximately), and the
# predicted probabilities.
#
# Original code for this chapter: [`ch12.do`](original/ch12.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import rh_data
from rhfit import Fit, fx, scalars

# %% [markdown]
# ## 12.2 Multinomial logit

# %%
t1 = rh_data.load("travel1").astype(float)
# base is the position of the outcome among the sorted values (alt = 4 is the 4th)
fit = sp.mlogit("alt ~ Hinc + Psize", data=t1, base=3)
print(fit.summary())


def eq(fit, j, terms):
    """Equation ``j`` of an ``sp.mlogit`` fit (terms named ``[j]x``)."""
    names = [f"[{j}]{t}" for t in terms] + [f"[{j}]_cons"]
    f = Fit(fit.params[names], fit.std_errors[names], int(fit.diagnostics["n_obs"]))
    f.params.index = f.std_errors.index = terms + ["_cons"]
    return f


sec12_2_mlogit_1 = eq(fit, 1.0, ["Hinc", "Psize"])
sec12_2_mlogit_2 = eq(fit, 2.0, ["Hinc", "Psize"])
sec12_2_mlogit_3 = eq(fit, 3.0, ["Hinc", "Psize"])
sec12_2_mlogit_ll = scalars(ll=fit.diagnostics["Log-Likelihood"])

# %% [markdown]
# ## 12.3 Conditional logit
#
# Generalized cost and terminal time vary over the alternatives; household
# income and party size vary over travellers only and enter through their
# products with the alternative dummies (car, \`alt = 4\`, is the base).

# %%
t2 = rh_data.load("travel2").astype(float)
fit = sp.clogit("Choice ~ GC + Ttime", data=t2, group="traveler")
print(fit.summary())
sec12_3_clogit = fx(fit, ["GC", "Ttime"], const=False)
sec12_3_clogit_ll = scalars(ll=fit.diagnostics["Log-Likelihood"])
A = []
for j in (1, 2, 3):
    t2[f"a{j}"] = (t2["alt"] == j).astype(float)
for v, s in (("Hinc", "hinc"), ("Psize", "psize")):
    for j in (1, 2, 3):
        t2[f"a{j}_{s}"] = (t2[f"a{j}"] * t2[v]).astype("float32").astype(float)
A = ["a1", "a2", "a3", "a1_hinc", "a2_hinc", "a3_hinc", "a1_psize", "a2_psize", "a3_psize", "GC", "Ttime"]
fit = sp.clogit("Choice ~ " + " + ".join(A), data=t2, group="traveler")
sec12_3_clogit_casevars = fx(fit, A, const=False)

# %% [markdown]
# ## 12.4 Yogurt brands: conditional logit with cluster-robust standard errors
#
# Brands 3 and 4 are merged as in the book (\`recode brand (4=3)\`); Yoplait
# (brand 2) is the base; price is in cents.

# %%
y = rh_data.load("yogurt").astype(float)
y["brand"] = y["brand"].replace(4, 3)
y["set"] = y.groupby(["house", "occ"]).ngroup()
y["pricec"] = (y["price"] * 100).astype("float32").astype(float)
y["b1"] = (y["brand"] == 1).astype(float)
y["b3"] = (y["brand"] == 3).astype(float)
fit = sp.clogit("choice ~ b1 + b3 + feature + pricec", data=y, group="set", cluster="house")
print(fit.summary())
sec12_4_clogit = fx(fit, ["b1", "b3", "feature", "pricec"], const=False)

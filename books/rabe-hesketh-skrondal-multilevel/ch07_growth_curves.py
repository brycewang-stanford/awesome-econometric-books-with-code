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
# # Chapter 7 — Growth-curve models
#
# Rabe-Hesketh & Skrondal (2022), Chapter 7, with StatsPAI: the weight of
# 68 Asian children in the UK between six weeks and 27 months
# (`asian.dta`). Quadratic growth curves with a random slope (and with
# random linear and quadratic terms), a linear spline in age, and the
# girl-by-age interaction. Stata reference run:
# [`stata/ch07.do`](stata/ch07.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `mixed weight girl age age2 \|\| id: age, cov(un) mle` | `sp.mixed(df, "weight", ["girl", "age", "age2"], "id", x_random=["age"], method="ml")` |
# | `mkspline ages1 .4 ages2 .9 ages3 1.5 ages4 = age` | `np.clip` pieces |
#
# The book uses `vce(robust)`; `sp.mixed` has no sandwich estimator, so
# both sides use model-based standard errors. Not ported: heteroskedastic
# level-1 residuals by gender (`residuals(independent, by(gender))`) and
# gender-specific random-effect covariance matrices (7.5), which
# `sp.mixed` cannot specify, and the reading growth curves of 7.7 fitted
# with `sem` and with `mixed ..., residual(independent, by(grade))`.
#
# Original code for this chapter: [`ch7.do`](original/ch7.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp

import rh_data
from rhfit import f32, fx, scalars, vc

df = rh_data.load("asian").astype(float)
df["girl"] = (df["gender"] == 2).astype(float)
df["age2"] = f32(df["age"] ** 2)


def rc(x, rand=("age",), **kw):
    return sp.mixed(df, "weight", x, "id", x_random=list(rand), method="ml", **kw)


# %% [markdown]
# ## 7.3.1 Polynomial models

# %%
X = ["girl", "age", "age2"]
fit = rc(X)
print(fit.summary())
sec7_3_quad = fx(fit, X)
sec7_3_quad_vc = vc(fit)
sec7_3_quad_ll = scalars(ll=fit.log_likelihood)
# With three random effects the default tolerance (1e-9) stops short of the
# maximum (log likelihood -241.01798 against Stata's -241.01654); a
# tighter one reaches it.
fit = rc(X, ("age", "age2"), tol=1e-12, maxiter=5000)
print(fit.variance_components)
sec7_3_quad_rc2 = fx(fit, X)
sec7_3_quad_rc2_ll = scalars(ll=fit.log_likelihood)

# %% [markdown]
# ## 7.3.2 A linear spline in age (knots at 0.4, 0.9 and 1.5 years)

# %%
a = df["age"]
df["ages1"] = f32(np.minimum(a, 0.4))
df["ages2"] = f32(np.clip(a - 0.4, 0, 0.5))
df["ages3"] = f32(np.clip(a - 0.9, 0, 0.6))
df["ages4"] = f32(np.maximum(a - 1.5, 0))
S = ["girl", "ages1", "ages2", "ages3", "ages4"]
fit = rc(S)
sec7_3_spline = fx(fit, S)
sec7_3_spline_vc = vc(fit)

# %% [markdown]
# ## 7.4 Girls' and boys' growth rates

# %%
df["girl_age"] = f32(df["girl"] * df["age"])
X = ["girl", "age", "girl_age", "age2"]
fit = rc(X)
print(fit.summary())
sec7_4_inter = fx(fit, X)
sec7_4_inter_vc = vc(fit)

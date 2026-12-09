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
# # Chapter 11 — Mata-based likelihood evaluators: the bivariate Poisson model
#
# Pitblado, Poi and Gould, *Maximum Likelihood Estimation with Stata*
# (5th ed., 2024), Chapter 11, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch11.do`](stata/ch11.do).
#
# The chapter writes evaluators in Mata (`moptimize`). Its first one
# refits the normal regression of Chapter 2 (`mynormal_m`); the do-file
# checks that it reaches the same estimates. Its larger example is
# `mybipoisson`, a bivariate Poisson model with a common shock ξ₀ for two
# counts, fitted to the book's `donuts` data. StatsPAI has no bivariate
# Poisson regression; the two univariate Poisson fits from which
# `mybipoisson` takes its initial values are compared, and the bivariate
# model is fitted with `sp.mle` (StatsPAI 1.48.0) from the book's
# likelihood.
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `poisson donuts miles cubicle bike gym n_stops` (initial values) | `sp.poisson(...)` |
# | `poisson coffee miles cubicle bike gym n_stops` (initial values) | `sp.poisson(...)` |
# | `mybipoisson (donuts ...) (coffee ...)` | `sp.mle(loglik, start)` (the book's likelihood) |
#
# **Which regressors** enter the two equations is this port's choice: the
# book's files contain the data and the command, not the example's call.
# Both equations use all five regressors of `donuts`.
#
# Original code for this chapter:
# [`make_mynormal_lf_m.do`](original/make_mynormal_lf_m.do),
# [`mynormal_m.ado`](original/mynormal_m.ado),
# [`make_lmybipoisson_mlib.do`](original/make_lmybipoisson_mlib.do),
# [`mybipoisson.ado`](original/mybipoisson.ado)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from scipy.special import gammaln
from ml5_data import read

donuts = read("donuts")
x = "miles + cubicle + bike + gym + n_stops"

# %% [markdown]
# ## Initial values of `mybipoisson`: two univariate Poisson regressions
#
# ```stata
# poisson donuts miles cubicle bike gym n_stops
# poisson coffee miles cubicle bike gym n_stops
# ```

# %%
ex11_1_poisson_donuts = sp.poisson(f"donuts ~ {x}", data=donuts)
ex11_2_poisson_coffee = sp.poisson(f"coffee ~ {x}", data=donuts)
print(ex11_1_poisson_donuts.summary())
print(ex11_2_poisson_coffee.summary())

# %% [markdown]
# ## The bivariate Poisson model
#
# ```stata
# mybipoisson (donuts miles cubicle bike gym n_stops) (coffee miles cubicle bike gym n_stops)
# ```
#
# With independent Poisson shocks u₁ ~ P(ξ₁), u₂ ~ P(ξ₂) and a common
# u₀ ~ P(ξ₀), y₁ = u₁ + u₀ and y₂ = u₂ + u₀. The probability of a pair is
# the sum over the common part r = 0, …, min(y₁, y₂):
#
# P(y₁, y₂) = e^−(ξ₀+ξ₁+ξ₂) Σᵣ ξ₀ʳ/r! · ξ₁^(y₁−r)/(y₁−r)! · ξ₂^(y₂−r)/(y₂−r)!,
#
# with ln ξ₁ = x′β₁, ln ξ₂ = x′β₂ and ln ξ₀ a constant — the likelihood of
# the book's `mybipoisson_lf2()`. `mybipoisson` starts from the two
# univariate fits and ln ξ₀ = 0; so does `sp.mle` here.

# %%
xs = ["miles", "cubicle", "bike", "gym", "n_stops"]
Xd = np.column_stack([donuts[xs].to_numpy(float), np.ones(len(donuts))])
y1 = donuts["donuts"].to_numpy(int)
y2 = donuts["coffee"].to_numpy(int)
R = np.minimum(y1, y2)
r = np.arange(R.max() + 1)[None, :]            # common part r = 0, ..., max min(y1, y2)
valid = r <= R[:, None]
k1 = np.where(valid, y1[:, None] - r, 0)
k2 = np.where(valid, y2[:, None] - r, 0)
log_fact = -(gammaln(r + 1) + gammaln(k1 + 1) + gammaln(k2 + 1))


def bipoisson_ll(theta, data=None):
    xi1 = np.exp(Xd @ theta[:6])[:, None]
    xi2 = np.exp(Xd @ theta[6:12])[:, None]
    xi0 = np.exp(theta[12])
    terms = np.exp(-xi0 - xi1 - xi2 + log_fact) * xi0**r * xi1**k1 * xi2**k2
    return np.log(np.sum(np.where(valid, terms, 0), axis=1))


def stata_names(eq):
    return [f"{eq}_{v}" for v in xs] + [f"{eq}__cons"]


def start_values(res):
    return [res.params[v] for v in xs] + [res.params["Intercept"]]


start = dict(zip(stata_names("donuts") + stata_names("coffee") + ["ln_xi0"],
                 start_values(ex11_1_poisson_donuts) + start_values(ex11_2_poisson_coffee) + [0.0]))
ex11_3_bipoisson = sp.mle(bipoisson_ll, start)
ex11_3_ll = float(ex11_3_bipoisson.diagnostics["log_likelihood"])
print(ex11_3_bipoisson.summary())
print(f"xi0 = {np.exp(ex11_3_bipoisson.params['ln_xi0']):.6f}, log likelihood = {ex11_3_ll:.4f}")

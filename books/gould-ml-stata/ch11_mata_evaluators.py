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
# Poisson regression, so only the two univariate Poisson fits from which
# `mybipoisson` takes its initial values are compared.
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `poisson donuts miles cubicle bike gym n_stops` (initial values) | `sp.poisson(...)` |
# | `poisson coffee miles cubicle bike gym n_stops` (initial values) | `sp.poisson(...)` |
# | `mybipoisson (donuts ...) (coffee ...)` | — (no bivariate Poisson) |
#
# **Which regressors** enter the two equations is this port's choice: the
# book's files contain the data and the command, not the example's call.
# Both equations use all five regressors of `donuts`.
#
# **Not covered.** The bivariate Poisson fit itself. In the reference run
# it gives ξ₀ = 1.3956 and a log likelihood of −5369.5553 (against
# −6362.2753 for the two independent Poissons); StatsPAI cannot fit it.
#
# Original code for this chapter:
# [`make_mynormal_lf_m.do`](original/make_mynormal_lf_m.do),
# [`mynormal_m.ado`](original/mynormal_m.ado),
# [`make_lmybipoisson_mlib.do`](original/make_lmybipoisson_mlib.do),
# [`mybipoisson.ado`](original/mybipoisson.ado)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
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

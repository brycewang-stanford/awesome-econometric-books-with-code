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
# # Chapter 13 — Hierarchical models
#
# Chan, Koop, Poirier and Tobias, *Bayesian Econometric Methods* (2nd ed.,
# 2019), Chapter 13, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch13.do`](stata/ch13.do).
#
# | Book (Matlab) | StatsPAI | Stata |
# |---|---|---|
# | linear growth curves for 30 rats, ML anchor | `sp.mixed(..., method="ml")` | `mixed w day \|\| rat: day, covariance(unstructured) mle` |
# | the same hierarchical model by Gibbs sampling, `rats_gibbs.m` | `sp.bayes_mixed("w ~ day", group="rat", random=["day"], ...)` | `bayes: mixed w day \|\| rat: day, covariance(unstructured)` |
#
# **Priors (`rats_gibbs.m`).** Fixed effects (birth weight, growth rate)
# ~ N((100, 15), diag(40², 10²)); σ² ~ IG(3, 40) (`invgamrnd(3, 1/b)`
# with b = 1/40), i.e. `sigma2_prior=(6, 80)`; the covariance of the
# rat-specific intercept and slope Σ ~ IW(ρ = 5, ρR) with
# R = diag(10², 0.5²), which is `re_prior=(5, R)` in StatsPAI and
# `iwishart(2, 5, 5R)` in Stata.
#
# **How the numbers compare with the book's.** The rats data (Gelfand et
# al. 1990) are the book's. The posterior means agree with the book's
# within Monte Carlo error; StatsPAI and Stata are compared within their
# own Monte Carlo error (🎲).
#
# **Not covered.** Exercise 13.6 (centred and non-centred
# parameterisations) and 13.7 (nonparametric regression with a
# smoothness prior) have no StatsPAI function.
#
# Original code for this chapter: [`rats_gibbs.m`](original/ch13/rats_gibbs.m)
# ([all of Chapter 13](original/ch13/); [sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from bem_data import table
from ckfit import MC

# %% [markdown]
# ## Exercise 13.4 — A hierarchical linear growth model for rats
#
# Weight of each of 30 rats measured at 5 ages, with a rat-specific
# intercept and slope. First maximum likelihood (the fixed effects):
# Stata `mixed w day || rat: day, covariance(unstructured) mle`.

# %%
rats = table("rats")
ex13_4_ml = sp.mixed(rats, y="w", x_fixed=["day"], group="rat", x_random=["day"], method="ml")
print(ex13_4_ml.params)

# %% [markdown]
# Then the posterior by Gibbs sampling, 20,000 draws after 2,000 burn-in
# (Stata: 50,000 after 5,000, since its Metropolis–Hastings updates of the
# fixed effects mix more slowly):
# the fixed effects, the residual variance and the covariance matrix of
# the random intercept and slope.

# %%
post = sp.bayes_mixed("w ~ day", data=rats, group="rat", random=["day"], prior_mean=[100, 15],
                      prior_var=np.diag([40.0**2, 10.0**2]), sigma2_prior=(6, 80),
                      re_prior=(5, np.diag([10.0**2, 0.5**2])), draws=20000, burnin=2000, seed=13)
ex13_4 = MC(post, {"day": "day", "Intercept": "_cons", "var(Intercept)": "rat:U:Sigma_1_1",
                   "cov(Intercept,day)": "rat:U:Sigma_2_1", "var(day)": "rat:U:Sigma_2_2",
                   "sigma2": "e.w:sigma2"}, nobs=len(rats))
print(ex13_4)

PARITY_MCMC = {"ex13_4": True}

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
# # Chapter 16 — Model comparison, selection and big data
#
# Chan, Koop, Poirier and Tobias, *Bayesian Econometric Methods* (2nd ed.,
# 2019), Chapter 16, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch16.do`](stata/ch16.do).
#
# | Book (Matlab) | StatsPAI | Stata |
# |---|---|---|
# | analytic marginal likelihood under a Normal–Gamma prior, `mlcalc.m` | `sp.bayes_regress(..., model="conjugate").log_marginal_likelihood()` | the closed form in Mata (`conjpost()`) |
# | OLS on the 41 growth regressors | `sp.regress` | `regress` |
# | BMA with a g-prior (BRIC) by MC³, `ch16q3.m` | `sp.bma(..., method="gprior", g="benchmark", search="mc3")` | `bmaregress ..., gprior(bric)` |
#
# **Priors.** `mlcalc.m` uses β | σ² ~ N(0, 4σ²I) and σ² ~ IG(3, 0.4)
# (`invgamrnd(a, b)` with a = 3, b = 1/(2·0.2) is an inverse gamma with shape
# 3 and scale 1/b). In Koop's notation ν0/2 = 3 and ν0 s0²/2 = 0.4, so
# `sigma2_prior=(6, 0.8)`.
#
# **How the numbers compare with the book's.** The data of Exercise 16.3
# are simulated in `mlcalc.m` from a clock seed; the same design
# (n = 100, y = 1 + 0.5x + √0.2 ε) is drawn once with NumPy
# (`table("mlcalc")`) and Stata reads the same draws. The growth data
# (Fernández, Ley and Steel) are the book's.
#
# **The BMA of Exercise 16.6 is run but not compared.** Both StatsPAI and
# Stata sample the 2⁴¹ models by MC³ with their own random numbers, and
# neither reports a Monte Carlo standard error for a posterior inclusion
# probability, so there is no honest tolerance for the comparison. The two
# sets of inclusion probabilities are printed side by side in the
# notebook and in `stata/ch16.log`.
#
# **Not covered.** The numerical marginal likelihood estimators of
# Exercise 16.3 (Gelfand–Dey and Chib, from a Gibbs run; no StatsPAI
# function); SSVS (`ssvs.m`, Exercise 16.7) and the Bayesian LASSO on the
# growth data (`LASSO.m`, Exercise 16.8): `sp.bayes_shrink(prior="ssvs")`
# and `prior="lasso"` run them, but Stata has no counterpart to compare
# with; the Smith–Kohn sampler (`smithkohn.m`, Exercise 16.9; no StatsPAI
# function).
#
# Original code for this chapter: [`mlcalc.m`](original/ch16/mlcalc.m),
# [`ch16q3.m`](original/ch16/ch16q3.m) ([all of Chapter 16](original/ch16/);
# [sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from bem_data import table

# %% [markdown]
# ## Exercise 16.3 — The marginal likelihood of a regression under a Normal–Gamma prior
#
# The analytic log marginal likelihood of `mlcalc.m`, with the posterior
# means and standard deviations. Stata: `mata: conjpost(...)`.

# %%
d = table("mlcalc")
ex16_3 = sp.bayes_regress("y ~ x", data=d, model="conjugate", prior_mean=0, prior_var=4 * np.eye(2),
                          sigma2_prior=(6, 0.8), seed=1)
ex16_3_lml = ex16_3.log_marginal_likelihood()
print(ex16_3.summary())
print("log marginal likelihood:", ex16_3_lml)

# %% [markdown]
# ## Exercise 16.6 — Bayesian model averaging on the growth data
#
# 72 countries, GDP growth on 41 candidate regressors. First the
# regression with all of them (Stata: `regress gdp_growth prsc_enroll ... lab_force`),
# then BMA under the g-prior with g = max(n, K²) = 41² (the book's BRIC
# choice g0 = 1/K² on the precision side; Stata `gprior(bric)`), a uniform
# prior over models, 50,000 MC³ draws after 5,000 burn-in.

# %%
g = table("growth")
xs = [c for c in g.columns if c != "gdp_growth"]
ex16_6_ols = sp.regress("gdp_growth ~ " + " + ".join(xs), data=g)
bma16_6 = sp.bma("gdp_growth ~ " + " + ".join(xs), data=g, method="gprior", g="benchmark",
                 search="mc3", draws=50000, burnin=5000, seed=16)
pip = pd.Series(bma16_6.pip, dtype=float).drop("Intercept", errors="ignore").sort_values(ascending=False)
print(pip.round(3).head(15).to_string())

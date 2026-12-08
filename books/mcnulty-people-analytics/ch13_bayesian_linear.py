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
# # Chapter 13 — Bayesian linear regression
#
# McNulty, *Handbook of Regression Modeling in People Analytics* (2nd ed.),
# Chapter 13, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch13.do`](stata/ch13.do).
#
# | Book's code (R, `brms`) | StatsPAI | Stata |
# |---|---|---|
# | `brm(Final ~ Yr1 + Yr2 + Yr3, data = ugtests_bayes)` | `sp.bayes_regress("Final ~ Yr1 + Yr2 + Yr3", d, prior_mean=0, prior_var=1e4, sigma2_prior=(0.02, 0.02))` | `bayes, gibbs prior({Final:}, normal(0,10000)) prior({sigma2}, igamma(0.01,0.01)): regress Final Yr1 Yr2 Yr3` |
# | `prior(normal(0, 0.05), class = b, coef = Yr1)` | `prior_var=[1e4, 0.05**2, 1e4, 1e4]` | `prior({Final:Yr1}, normal(0, 0.0025))` |
#
# **Samples.** The book fits the models to 100 students drawn with R's
# `set.seed(123)`, and updates the model with 150 more. R's sampler
# cannot be reproduced in Python, so the samples are drawn with NumPy
# (`hrpa_data.draws("ugtests100")`, `draws("ugtests150")`) and shared
# with Stata through CSV. The posteriors therefore differ from the
# book's printed ones.
#
# **Priors.** `brms` puts improper flat priors on the coefficients and
# Student-t priors on the intercept and σ. StatsPAI takes normal priors
# on all coefficients and an inverse-gamma prior on σ², so both runs use
# N(0, 10,000) for each coefficient and σ² ~ IG(0.01, 0.01)
# (StatsPAI's `sigma2_prior=(a0, d0)` means IG(a0/2, d0/2)). With 100
# observations these are as uninformative as the book's priors.
#
# **Parity (🎲).** The two samplers draw different random numbers, so
# posterior means are compared within Monte Carlo error. The OLS fit on
# the same sample (✅) and the conjugate normal model, whose posterior is
# exact (✅), anchor them; both are added here and are not in the book.
#
# **Not covered.** `bayes_R2`, `loo`/`loo_compare`, the bridge-sampling
# Bayes factor of two `brm` fits, `posterior_predict` intervals,
# `equivalence_test` and `hypothesis()` on the draws: StatsPAI has
# `sp.bayes_r2`, but not for these priors and not with `brms`'s draws,
# and none of them has a Stata counterpart that would give the same
# number.
#
# Original code for this chapter:
# [`bayesian_linear_regression.qmd`, lines 92–730](original/bayesian_linear_regression.qmd#L92-L730)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd

import statspai as sp
from hrpa_data import draws
from mpfit import table

PARITY_MCMC = {k: True for k in ("ex13_1", "ex13_2", "ex13_3", "ex13_4", "ex13_5")}

d = draws("ugtests100")
f = "Final ~ Yr1 + Yr2 + Yr3"
flat = dict(prior_mean=0.0, sigma2_prior=(0.02, 0.02), seed=123)
print(len(d))


def show(res):
    print(res.tidy()[["term", "estimate", "std_error", "mcse", "lower", "upper"]].round(4).to_string())
    return res


# %% [markdown]
# ## OLS on the 100 students (anchor)

# %%
ex13_0_ols = sp.regress(f, d)
print(ex13_0_ols.params)

# %% [markdown]
# ## The uninformative model
#
# ```r
# uninf_model <- brm(formula = Final ~ Yr1 + Yr2 + Yr3, data = ugtests_bayes,
#                    chains = 4, iter = 10000, seed = 123)
# ```

# %%
ex13_1 = show(sp.bayes_regress(f, data=d, prior_var=1e4, **flat))

# %% [markdown]
# ## An informative prior on `Yr1`
#
# ```r
# priors <- c(prior(normal(0, 0.05), class = b, coef = Yr1))
# inf_model <- brm(formula = Final ~ Yr1 + Yr2 + Yr3, data = ugtests_bayes, prior = priors, ...)
# ```
#
# `normal(0, 0.05)` in Stan is a standard deviation of 0.05, a variance
# of 0.0025. The order of `prior_var` is that of the terms: intercept,
# Yr1, Yr2, Yr3.

# %%
ex13_2 = show(sp.bayes_regress(f, data=d, prior_var=[1e4, 0.05**2, 1e4, 1e4], **flat))

# %% [markdown]
# ## The simple model `Final ~ Yr2`
#
# ```r
# simple_model <- brm(formula = Final ~ Yr2, data = ugtests_bayes, ...)
# ```

# %%
ex13_3 = show(sp.bayes_regress("Final ~ Yr2", data=d, prior_var=1e4, **flat))

# %% [markdown]
# ## The informative model on standardised data
#
# ```r
# ugtests_bayes_std <- ugtests_bayes |> mutate(across(everything(), scale))
# inf_model_std <- brm(formula = Final ~ Yr1 + Yr2 + Yr3, data = ugtests_bayes_std, prior = priors_std, ...)
# ```
#
# `scale()` divides by the sample standard deviation (n − 1), as Stata's
# `egen std()` does.

# %%
cols = ["Yr1", "Yr2", "Yr3", "Final"]
d_std = (d[cols] - d[cols].mean()) / d[cols].std()
ex13_4 = show(sp.bayes_regress(f, data=d_std, prior_var=[1e4, 0.05**2, 1e4, 1e4], **flat))

# %% [markdown]
# ## Updating the informative model with 150 more students
#
# ```r
# new_priors <- bayestestR::model_to_priors(inf_model, dpar = "b")
# updated_model <- brm(formula = Final ~ Yr1 + Yr2 + Yr3, data = ugtests_bayes_update, prior = new_priors, ...)
# ```
#
# `model_to_priors` turns each coefficient's posterior into a normal
# prior with its posterior mean and standard deviation. To give Stata the
# same priors, the informative model's posterior means and standard
# deviations are rounded to three decimals: Yr1 N(0.004, 0.049²), Yr2
# N(0.580, 0.106²), Yr3 N(0.792, 0.088²); the intercept keeps N(0, 10,000).

# %%
print(ex13_2.tidy().set_index("term")[["estimate", "std_error"]].round(3))
upd = draws("ugtests150")
ex13_5 = show(sp.bayes_regress(f, data=upd, prior_mean=[0.0, 0.004, 0.580, 0.792],
                               prior_var=[1e4, 0.049**2, 0.106**2, 0.088**2],
                               sigma2_prior=(0.02, 0.02), seed=123))
print(pd.DataFrame({"informed": ex13_2.tidy().set_index("term").estimate,
                    "updated": ex13_5.tidy().set_index("term").estimate}))

# %% [markdown]
# ## The conjugate normal model: an exact posterior (added)
#
# With the conjugate prior β | σ² ~ N(0, σ² · 10,000 I), σ² ~ IG(0.01,
# 0.01), the posterior mean of β is (X'X + I/10,000)⁻¹ X'y and its
# marginal posterior is a multivariate t. StatsPAI's `model="conjugate"`
# computes it in closed form; the do-file does the same matrix algebra.

# %%
conj = sp.bayes_regress(f, data=d, model="conjugate", prior_mean=0.0, prior_var=1e4, sigma2_prior=(0.02, 0.02))
t = conj.tidy().set_index("term")
t = t[t.index != "sigma2"]
ex13_6 = table(t.estimate.to_dict(), t.std_error.to_dict())
ex13_6

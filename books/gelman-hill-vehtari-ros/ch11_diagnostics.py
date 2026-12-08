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
# # Chapter 11 — Assumptions, diagnostics, and model evaluation
#
# Gelman, Hill & Vehtari, *Regression and Other Stories* (2020), Chapter 11,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch11.do`](stata/ch11.do) is the Stata 18 reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `stan_glm(final ~ midterm)` | `sp.regress` | `regress final midterm` |
# | `stan_glm(y ~ 1)` (Newcomb's speed of light) | `sp.regress("y ~ 1")` | `regress y` |
# | `stan_glm(y ~ y_lag)` (unemployment AR(1)) | `sp.regress` on the lagged series | `regress y L.y` |
# | $R^2$ of the least-squares fit | `res.r2` | `e(r2)` |
#
# **How the book's numbers compare.** Least-squares versions of the book's
# `stan_glm` fits (see Chapter 6). The book's Bayesian $R^2$
# (`bayes_R2`, `sp.bayes_r2` in StatsPAI) has no Stata counterpart: it is
# shown at the end, not compared; the classical $R^2$ is compared instead.
# The LOO $R^2$ has no StatsPAI or Stata counterpart.
#
# **Not covered:** posterior predictive checks (`pp_check`, replicated
# data), `loo`, `loo_R2`, `kfold` (no StatsPAI or Stata counterpart for
# rstanarm's LOO), and residual plots.
#
# Original code for this chapter:
# [`residual_plots.Rmd`](original/Introclass/residual_plots.Rmd),
# [`newcomb.Rmd`](original/Newcomb/newcomb.Rmd),
# [`unemployment.Rmd`](original/Unemployment/unemployment.Rmd),
# [`kidiq_R2.Rmd`](original/KidIQ/kidiq_R2.Rmd)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

from ros_data import read
from rosfit import vec

introclass = read("introclass")
newcomb = read("newcomb")
unemp = read("unemp")
unemp["y_lag"] = unemp["y"].shift(1)
kidiq = read("kidiq")

# %%
sec11_1_introclass = sp.regress("final ~ midterm", data=introclass)
sec11_1_introclass.summary()

# %% [markdown]
# Newcomb's 66 measurements of the speed of light: the mean and its standard error.

# %%
sec11_2_newcomb = sp.regress("y ~ 1", data=newcomb)
sec11_2_newcomb.summary()

# %% [markdown]
# US unemployment rate, 1947–2016, regressed on its previous value.

# %%
sec11_3_unemp_ar1 = sp.regress("y ~ y_lag", data=unemp)
sec11_3_unemp_ar1.summary()

# %% [markdown]
# $R^2$ of the children's test-score model with both predictors.

# %%
k3 = sp.regress("kid_score ~ mom_hs + mom_iq", data=kidiq)
sec11_4_kid_r2 = vec({"r2": k3.r2, "r2_adj": k3.r2_adj})
sec11_4_kid_r2.params

# %% [markdown]
# The book's Bayesian $R^2$ (`bayes_R2`), here `sp.bayes_r2` on the same
# model fitted by MCMC under the explicit prior of Chapter 10. Stata has no
# counterpart, so it is shown, not compared; its posterior median should
# be close to the classical $R^2$ above (0.21).

# %%
kb = sp.bayes_regress("kid_score ~ mom_hs + mom_iq", data=kidiq, model="normal",
                      prior_mean=[0, 0, 0], prior_var=[100**2] * 3,
                      sigma2_prior=(0.02, 0.02), draws=20_000, burnin=2_000, seed=11)
sp.bayes_r2(kb)

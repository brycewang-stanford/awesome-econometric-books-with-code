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
# # Chapter 16 — Bayesian estimation and inference
#
# Greene, *Econometric Analysis* (8th ed., 2018), Chapter 16, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch16.do`](stata/ch16.do).
#
# Greene publishes no code for this chapter. The example is the
# marginal propensity to consume from the quarterly U.S. macroeconomic
# data (Table F5.2, 1950–2000); the ids number the examples of this port,
# not Greene's.
#
# | Stata | StatsPAI |
# |---|---|
# | `regress y x` | `sp.regress("y ~ x", data=df)` |
# | `bayes, gibbs prior({y:x _cons}, normal(0, 1e6)) prior({sigma2}, igamma(0.01, 0.01)): regress y x` | `sp.bayes_regress("y ~ x", data=df, prior_var=1e6, sigma2_prior=(0.02, 0.02))` |
#
# **How the results are compared.** The priors are set explicitly on
# both sides: independent normal priors on the coefficients and an
# inverse gamma prior on σ² (Stata's `igamma(a, b)` is StatsPAI's
# `sigma2_prior=(2a, 2b)`, σ² ~ IG(α₀/2, δ₀/2)). Both programs draw by
# Gibbs sampling (Stata by Metropolis–Hastings in 16.2), 2,500 burn-in and
# 10,000 kept draws, from different
# random numbers, so the posterior means are compared within three Monte
# Carlo standard errors (🎲), never exactly. The least squares estimates
# the diffuse prior barely moves are compared exactly. Posterior standard
# deviations and credible intervals are not compared.
#
# Original code: none for this chapter ([sources and licence](original/README.md)).

# %%
import statspai as sp
from gr_data import read

# %% [markdown]
# ## 16.1 — The marginal propensity to consume: least squares and a diffuse prior
#
# Real consumption on real disposable income, 204 quarters. With normal
# priors of variance 10⁶ on both coefficients and IG(0.01, 0.01) on σ²,
# the posterior means are close to least squares. Stata: `regress REALCONS REALDPI`,
# `bayes, gibbs prior({REALCONS:REALDPI _cons}, normal(0, 1e6)) prior({sigma2}, igamma(0.01, 0.01)) rseed(12345) mcmcsize(10000) burnin(2500): regress REALCONS REALDPI`.

# %%
mac = read("F5.2")
sec16_1_ols = sp.regress("REALCONS ~ REALDPI", data=mac)
sec16_1 = sp.bayes_regress("REALCONS ~ REALDPI", data=mac, prior_var=1e6, sigma2_prior=(0.02, 0.02),
                           draws=10000, burnin=2500, seed=12345)
print(sec16_1_ols.params, sec16_1.summary(), sep="\n\n")

# %% [markdown]
# ## 16.2 — An informative prior on the marginal propensity to consume
#
# The same model with a prior that puts the MPC at 0.9 with standard
# deviation 0.01 (the intercept keeps the diffuse prior). The posterior
# mean moves from 0.9217 towards the prior. Stata:
# `bayes, prior({REALCONS:REALDPI}, normal(0.9, 1e-4)) prior({REALCONS:_cons}, normal(0, 1e6)) ... mcmcsize(50000) burnin(5000): regress REALCONS REALDPI`
# (Stata's `gibbs` option refuses different priors on the coefficients,
# so Stata samples this one by adaptive Metropolis–Hastings, with a longer chain).

# %%
sec16_2 = sp.bayes_regress("REALCONS ~ REALDPI", data=mac, prior_mean=[0, 0.9], prior_var=[1e6, 1e-4],
                           sigma2_prior=(0.02, 0.02), draws=10000, burnin=2500, seed=12345)
print(sec16_2.summary())

PARITY_MCMC = {"sec16_1": True, "sec16_2": True}

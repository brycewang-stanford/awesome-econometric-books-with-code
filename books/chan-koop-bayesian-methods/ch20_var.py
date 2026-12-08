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
# # Chapter 20 — Multivariate time series methods
#
# Chan, Koop, Poirier and Tobias, *Bayesian Econometric Methods* (2nd ed.,
# 2019), Chapter 20, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch20.do`](stata/ch20.do).
#
# | Book (Matlab) | StatsPAI | Stata |
# |---|---|---|
# | VAR(2) for inflation, unemployment and the federal funds rate (OLS anchor for `VAR.m`) | `sp.var(d, variables=[...], lags=2)` | `var inflation unrate fedfunds, lags(1/2)` |
#
# **The sample.** `VAR.m` keeps the first four quarters as initial
# conditions and estimates on observations 5 onwards; with two lags it
# uses observations 3 and 4 as the presample. The same here: StatsPAI is
# given observations 3 onwards, Stata `if t >= 5`. 191 quarters.
#
# **How the numbers compare with the book's.** The data are the book's
# (`US_macrodata.csv`). The book estimates the VAR under an independent
# Normal–Wishart prior by Gibbs sampling; StatsPAI has no such sampler, so
# the OLS estimates (the posterior mean under a flat prior) are compared.
#
# **Not covered.** The Bayesian VAR with an independent Normal–Wishart
# prior and its impulse responses (20.1; Stata could run it with
# `bayes: var`, but StatsPAI has no counterpart); the Minnesota BVAR of
# 20.2 (`sp.bvar` fixes the prior mean at a random walk, the book uses
# zero); the SSVS VAR (20.5), the TVP-VAR (20.6) and the VAR with
# stochastic volatility (20.7): no StatsPAI function.
#
# Original code for this chapter: [`VAR.m`](original/ch20/code_for_exercise_1/VAR.m)
# ([all of Chapter 20](original/ch20/); [sources and licence](original/README.md)).

# %%
import statspai as sp
from bem_data import table
from ckfit import Est

# %% [markdown]
# ## Exercise 20.1 — A VAR(2) by OLS
#
# Equation by equation OLS, standard errors with Stata's `var`
# convention (no degrees-of-freedom correction). StatsPAI's lag names
# (`L1.x`) are renamed to Stata's (`L.x`).

# %%
m = table("macro")
v = sp.var(m.iloc[2:], variables=["inflation", "unrate", "fedfunds"], lags=2)
ren = lambda t: t.replace(":L1.", ":L.")
ex20_1_ols = Est(v.params.rename(ren), v.std_errors.rename(ren), nobs=v.n_obs)
print(v.summary())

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
# # Chapter 11 — Basics of random variate generation and posterior simulation
#
# Chan, Koop, Poirier and Tobias, *Bayesian Econometric Methods* (2nd ed.,
# 2019), Chapter 11, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch11.do`](stata/ch11.do).
#
# | Book (Matlab) | StatsPAI | Stata |
# |---|---|---|
# | Normal–Gamma natural conjugate posterior, `ch11q3.m` | `sp.bayes_regress("y ~ x", model="conjugate", prior_mean=b0, prior_var=V0, sigma2_prior=(ν0, ν0 s0²))` | the closed form in Mata (`conjpost()` in `stata/ck_setup.do`) |
#
# **Priors.** Koop's natural conjugate prior is β | h ~ N(b0, V0/h) with the
# error precision h ~ Gamma(s0⁻², ν0) (mean s0⁻², ν0 degrees of freedom), so
# σ² = 1/h ~ IG(ν0/2, ν0 s0²/2). StatsPAI's `sigma2_prior=(α0, δ0)` is
# σ² ~ IG(α0/2, δ0/2), hence `sigma2_prior=(ν0, ν0·s0²)`.
#
# **How the numbers compare with the book's.** `ch11q3a.m` simulates its data
# with Matlab's `rand`/`randn` seeded from the clock and saves them in
# `ch2q2.out`, which is not published. The same design (n = 100,
# y = 0 + 1·x + ε, x ~ U(0, 1), ε ~ N(0, 1)) is drawn once with NumPy
# (`table("ch2q2")` in [`bem_data.py`](bem_data.py)); Stata reads the same
# draws, so StatsPAI and Stata must agree exactly, but neither reproduces the
# book's printed numbers.
#
# **Not covered.** Exercise 11.2 (`gendat.m`, sample moments of random number
# generators), the accept–reject samplers of Exercise 11.7
# (`acceptreject.m`, `accept_sampling.m`) and importance sampling in
# Exercise 11.12 (`importance_sampling2.m`, `ch11q4.m`): these teach how to
# write a sampler and have no StatsPAI or Stata command to compare.
# Exercise 11.5 (`ch11q5.m`) compares the analytic posterior moments with
# Monte Carlo ones; its analytic part is the same computation as 11.3.
#
# Original code for this chapter: [`ch11q3a.m`](original/ch11/ch11q3a.m),
# [`ch11q3.m`](original/ch11/ch11q3.m) ([all of Chapter 11](original/ch11/);
# [sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from bem_data import table

# %% [markdown]
# ## Exercise 11.3 — Posterior of the normal linear regression model under a natural conjugate prior
#
# Prior: b0 = (0, 1), V0 = I, ν0 = 1, s0² = 1 (`ch11q3.m`). The posterior is
# Normal–Gamma: β has a multivariate t posterior with ν1 = ν0 + n degrees of
# freedom. Posterior means and standard deviations of β and σ², and the log
# marginal likelihood, all in closed form. Stata: `mata: conjpost(...)`.

# %%
d = table("ch2q2")
ex11_3 = sp.bayes_regress("y ~ x", data=d, model="conjugate", prior_mean=[0, 1], prior_var=np.eye(2),
                          sigma2_prior=(1, 1 * 1.0), seed=1)
ex11_3_lml = ex11_3.log_marginal_likelihood()
print(ex11_3.summary())
print("log marginal likelihood:", ex11_3_lml)

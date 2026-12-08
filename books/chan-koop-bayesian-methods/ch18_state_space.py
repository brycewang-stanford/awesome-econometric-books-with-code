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
# # Chapter 18 — State space and Markov switching models
#
# Chan, Koop, Poirier and Tobias, *Bayesian Econometric Methods* (2nd ed.,
# 2019), Chapter 18, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch18.do`](stata/ch18.do).
#
# | Book (Matlab) | StatsPAI | Stata |
# |---|---|---|
# | local level (unobserved components) model for US PCE inflation, ML anchor for `UC.m` | `sp.dlm("y ~ 1", method="mle")` | `ucm y, model(llevel)` |
# | the same by Gibbs sampling, `UC.m` | `sp.dlm("y ~ 1", method="gibbs")` (run, not compared) | none |
# | two-state Markov-switching mean for US GDP growth, ML anchor for `Markov_switch.m` | `sp.mswitch("y", states=2, model="dr")` | `mswitch dr y, states(2)` |
#
# **How the numbers compare with the book's.** The PCE inflation and GDP
# growth series are the book's (`USPCE_2015Q4.csv`, `GDP_2015Q4.csv`,
# transformed as in `UC.m` and `Markov_switch.m`). The book estimates both
# models by MCMC; Stata has no Bayesian counterpart for either, so the
# maximum-likelihood fits of the same models are compared.
#
# **Not covered.** The Gibbs samplers of 18.1 and 18.5 (no Stata
# reference; `sp.dlm(method="gibbs")` runs below), the output-gap UC
# model with an AR(2) cycle of 18.2 and the dynamic factor model of 18.4
# (no StatsPAI function).
#
# Original code for this chapter: [`UC.m`](original/ch18/code_for_exercise_1/UC.m), [`Markov_switch.m`](original/ch18/code_for_exercise_5/Markov_switch.m)
# ([all of Chapter 18](original/ch18/); [sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from bem_data import table
from ckfit import Est

# %% [markdown]
# ## Exercise 18.1 — A local level model for inflation (ML)
#
# y(t) = τ(t) + ε(t), τ(t) = τ(t−1) + u(t). The two variances maximise the
# Kalman-filter likelihood; StatsPAI reports no standard errors for them,
# so the estimates are compared as numbers. Stata: `ucm y, model(llevel)`.

# %%
pce = table("uspce")
uc = sp.dlm("y ~ 1", data=pce, method="mle")
ex18_1_mle_var_obs = float(uc.variances.loc["obs", "estimate"])
ex18_1_mle_var_level = float(uc.variances.loc["state:Intercept", "estimate"])
print(ex18_1_mle_var_obs, ex18_1_mle_var_level)

# %% [markdown]
# The book's Gibbs sampler (priors σ²_y ~ IG(3, 2), σ²_τ ~ IG(3, 0.125)
# in `UC.m`, i.e. `(6, 4)` and `(6, 0.25)` here) runs in StatsPAI; with no
# Stata reference it is not compared.

# %%
ucg = sp.dlm("y ~ 1", data=pce, method="gibbs", obs_var_prior=(6, 4), state_var_prior=(6, 0.25),
             draws=5000, burnin=1000, seed=18)
print(ucg.variances)

# %% [markdown]
# ## Exercise 18.5 — A two-state Markov-switching mean for GDP growth (ML)
#
# y(t) = μ(s(t)) + ε(t), s(t) a two-state Markov chain. Compared on
# Stata's parameterisation: the state means, log σ and the logits of
# p11 and p21. Stata: `mswitch dr y, states(2)`.

# %%
ms = sp.mswitch("y", data=table("usgdp"), states=2, model="dr", seed=1)
names = ["State1:_cons", "State2:_cons", "lnsigma:_cons", "p11:_cons", "p21:_cons"]
ex18_5_mle = Est(dict(zip(names, np.asarray(ms.theta, dtype=float))),
                 dict(zip(names, np.sqrt(np.diag(np.asarray(ms.vcov, dtype=float))))), nobs=ms.n_obs)
print(ms.params, ex18_5_mle, sep="\n\n")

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
# # Chapter 15 — Mixture models
#
# Chan, Koop, Poirier and Tobias, *Bayesian Econometric Methods* (2nd ed.,
# 2019), Chapter 15, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch15.do`](stata/ch15.do).
#
# | Book (Matlab) | StatsPAI | Stata |
# |---|---|---|
# | two-component normal mixture for the schizophrenia data (ML anchor for `schiz.m`) | `sp.fmm("t ~ 1", k=2)` | `fmm 2: regress t` |
# | quantile regression at p = 0.25 (classical anchor for `quantilereg_withscale.m`) | `sp.qreg(..., quantile=0.25)` | `qreg y ed, quantile(.25)` |
#
# **How the numbers compare with the book's.** The schizophrenia reaction
# times and the ACS wage data are the book's. The book's Gibbs samplers for
# the mixture and for the Bayesian quantile regression (asymmetric
# Laplace) have no Stata counterpart (`bayes:` supports neither `fmm` nor
# `qreg`); StatsPAI's `sp.bayes_mixture` and `bayes_regress(model="quantile")`
# run them, but without a reference they are not compared. The
# maximum-likelihood and classical fits are.
#
# **Not covered.** The normal-mixture approximations of 15.5 (no Stata
# reference), the Gibbs samplers of 15.7 and 15.11 (as above) and the
# skew-normal regression of 15.9 (no StatsPAI function).
#
# Original code for this chapter: [`schiz.m`](original/ch15/schiz.m),
# [`quantilereg_withscale.m`](original/ch15/quantilereg_withscale.m)
# ([all of Chapter 15](original/ch15/); [sources and licence](original/README.md)).

# %%
import statspai as sp
from bem_data import table
from ckfit import Est

# %% [markdown]
# ## Exercise 15.7 — A two-component mixture of normals (ML)
#
# The mean log reaction time of each of 17 subjects, 11 controls and 6
# schizophrenics; a mixture of two normals with component-specific means
# and variances. Stata: `fmm 2: regress t`.

# %%
fm = sp.fmm("t ~ 1", data=table("schiz"), k=2, seed=157)
# StatsPAI's names, in Stata's order, renamed as Stata's e(b) names them
st_names = {"2.Class:_cons": "2.Class:_cons", "t:1.Class#_cons": "t:1bn.Class", "t:2.Class#_cons": "t:2.Class",
            "/var(e.t)#1.Class": "/var(e.t)#1bn.Class", "/var(e.t)#2.Class": "/var(e.t)#2.Class"}
ex15_7_mle = Est(fm.params.rename(st_names), fm.std_errors.rename(st_names), nobs=17)
print(ex15_7_mle)

# %% [markdown]
# ## Exercise 15.11 — Quantile regression at p = 0.25
#
# Log hourly wage on years of schooling (888 workers). Stata:
# `qreg y ed, quantile(.25)`.

# %%
ex15_11_qreg = sp.qreg(table("acs"), formula="y ~ ed", quantile=0.25)
print(ex15_11_qreg.params, ex15_11_qreg.std_errors)

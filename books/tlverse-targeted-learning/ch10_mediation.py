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
# # Chapter 10 — Causal mediation analysis (tmle3mediate)
#
# van der Laan et al., *Targeted Learning in R* (tlverse handbook),
# Chapter 10, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch10.do`](stata/ch10.do).
#
# | R (tmle3mediate) | StatsPAI | Stata |
# |---|---|---|
# | `tmle_NIE()`, `tmle_NDE()` (efficient, three mediators, lasso learners) | none | none |
# | linear-model mediation (added) | `sp.mediation_decompose(d, "whz", "tr", "aged", covariates=W)` | `regress` twice, delta method in Mata |
#
# **How the numbers compare with the book's.** The book draws 600 rows with
# R's `sample()`; here they are drawn with NumPy (seed 34729) and Stata reads
# the same rows. `tr` is 1 for every arm but Control, as in the book. The
# book's NIE and NDE are TMLEs with three mediators (`sex`, `month`, `aged`)
# and cross-fitted lasso nuisances; StatsPAI has no efficient (TMLE /
# one-step) estimator of natural effects, so they are not reproduced.
# Example 10.1, added and not in the book, is the linear-model
# decomposition (Valeri and VanderWeele) with the one continuous mediator
# `aged` and the book's eleven covariates: mediator model `aged ~ tr + W`,
# outcome model `whz ~ tr + aged + tr·aged + W`, effects at the covariate
# means, delta-method standard errors with the two models independent
# (Stata `paramed`, R CMAverse `inference = "delta"`).
#
# **Not covered.** `tmle_NIE`, `tmle_NDE`, the population intervention
# (in)direct effects (`tmle_medshift`, `eval = FALSE` in the book).
#
# Original code for this chapter:
# [`10-tmle3mediate.R`](original/R_code/10-tmle3mediate.R)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd
import statspai as sp
from tlfit import Fit, med_data

X, names = med_data()
X[["whz", "tr", "aged"]].describe()

# %% [markdown]
# ## Example 10.1 — natural direct and indirect effects through `aged`, linear models

# %%
med = sp.mediation_decompose(X, "whz", "tr", "aged", covariates=names, inference="analytical")
ex10_1 = Fit(pd.Series({"nde": med.nde, "nie": med.nie, "total": med.total}),
             pd.Series({"nde": med.se["nde"], "nie": med.se["nie"], "total": med.se["total"]}), nobs=len(X))
ex10_1

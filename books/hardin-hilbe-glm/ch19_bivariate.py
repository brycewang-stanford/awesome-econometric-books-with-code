# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 19 — Bivariate and multivariate models
#
# Hardin and Hilbe, *Generalized Linear Models and Extensions* (4th ed.,
# 2018), Chapter 19, with StatsPAI. Stata reference run:
# [`stata/ch19.do`](stata/ch19.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `poisson y1 x11 x12` | `sp.poisson("y1 ~ x11 + x12", data=d)` |
# | the book's `ml` evaluators for copula, Famoye and Marshall–Olkin bivariate count models | no StatsPAI command |
#
# The chapter's models are bivariate count regressions written as `ml`
# evaluators: Poisson and negative binomial margins joined by a Frank
# copula, Famoye's bivariate Poisson and the Marshall–Olkin bivariate
# negative binomial. StatsPAI has no bivariate count model, so only the
# univariate Poisson fits the book uses as starting values are compared.
#
# The book draws its data with `rejectsample`, a command not distributed
# with the code. The Frank-copula Poisson counts (θ = 12) are drawn here
# directly in Python ([`hhsim.py`](hhsim.py)): u uniform, v given u by
# inverting the copula's conditional distribution, each count the Poisson
# quantile of its uniform. The Stata run reads the same numbers from CSV.
#
# **Not covered** (no StatsPAI command): the Frank-copula bivariate
# Poisson and negative binomial models, Famoye's bivariate Poisson and the
# Marshall–Olkin bivariate negative binomial, and the univariate fits of
# their data sets (drawn by `rejectsample` from joint distributions that
# have no direct sampler); the multivariate probit model (`mvprobit`,
# user-written).
#
# Original code for this chapter: [`bivariate.do`](original/bivariate.do)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

from hhfit import order
from hhsim import data

# %% [markdown]
# ## 19.2 Copula functions: the starting fits
#
# 1,000 pairs of counts with Poisson margins, log μ1 = 1 − x11 + x12 and
# log μ2 = 1 + x21 − x22, joined by a Frank copula with θ = 12.

# %%
fp = data("frank_poisson")
p1 = sp.poisson("y1 ~ x11 + x12", data=fp)
ex19_2_y1 = order(p1)
ex19_2_y2 = order(sp.poisson("y2 ~ x21 + x22", data=fp))
p1.summary()

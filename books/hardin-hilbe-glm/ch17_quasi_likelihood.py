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
# # Chapter 17 — Extending the likelihood
#
# Hardin and Hilbe, *Generalized Linear Models and Extensions* (4th ed.,
# 2018), Chapter 17 (quasi-likelihood), with StatsPAI. Stata reference run:
# [`stata/ch17.do`](stata/ch17.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `glm y i.site i.variety, family(binomial) vce(robust)` | `sp.glm("y ~ C(site) + C(variety)", data=d, family="binomial", robust="robust")` |
# | `glm ..., family(binomial) scale(x2)` | `sp.glm(..., family="binomial", scale="x2")` |
# | `glm ..., family(poisson) irls` | `sp.glm(..., family="poisson", information="expected")` |
# | `glm ..., family(gaussian) irls` | `sp.glm(..., family="gaussian", information="expected")` |
#
# The response of the accident data is a proportion, not a count: the
# binomial family then defines a quasi-likelihood (fractional logit), and
# the book compares robust and Pearson-scaled standard errors.
#
# The log likelihood is not compared for these two fits: with a fractional
# response it is a quasi-likelihood whose constant is a convention. Stata
# keeps the binomial coefficient, lnΓ(2) − lnΓ(y + 1) − lnΓ(2 − y), which is
# not zero when y is not 0 or 1 (log likelihood −20.79); StatsPAI uses the
# Bernoulli kernel y log μ + (1 − y) log(1 − μ) (−28.58). Coefficients,
# standard errors, deviance and Pearson statistic agree.
#
# **Not covered** (no StatsPAI option): the user-written variance
# function `binsq`, V(μ) = μ²(1 − μ)², and the user-written Tweedie
# family (`sp.glm` takes no user-defined variance functions and has no
# Tweedie family; the book's Tweedie fits with p = 1 and p = 0 reproduce
# the Poisson and Gaussian fits below); the plots of Pearson residuals.
#
# Original code for this chapter: [`quasi.do`](original/quasi.do)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

from glm4_data import read
from hhfit import gfit

# %% [markdown]
# ## 17.2 Quasi-likelihood: the accident data
#
# The fractional logit of the accident proportions on site and variety,
# with robust (sandwich) standard errors and with standard errors scaled
# by the Pearson dispersion.

# %%
acc = read("accident")
f = "y ~ C(site) + C(variety)"
ex17_2_robust = gfit(sp.glm(f, data=acc, family="binomial", robust="robust"), ll=False)
x2 = sp.glm(f, data=acc, family="binomial", scale="x2")
ex17_2_x2 = gfit(x2, ll=False)
x2.summary()

# %% [markdown]
# ## 17.4 The Poisson and Gaussian fits
#
# Length of stay in the Medicare data by IRLS, the fits the book's
# Tweedie family reproduces with p = 1 and p = 0.

# %%
medpar = read("medpar")
f = "los ~ hmo + white + age"
ex17_4_poisson = gfit(sp.glm(f, data=medpar, family="poisson", information="expected"), ll=False)
ex17_4_gaussian = gfit(sp.glm(f, data=medpar, family="gaussian", information="expected"), ll=False)
ex17_4_poisson.params

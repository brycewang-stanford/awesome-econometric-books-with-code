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
# # Chapter 6 — Maximum likelihood estimation and specification tests
#
# Verbeek, *A Guide to Modern Econometrics*, Chapter 6, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# Negash's R code for this chapter only plots likelihood functions: the
# Bernoulli log likelihood of an urn with N = 100 draws of which N1 = 44
# are red (Figure 6.1), and normal and Bernoulli likelihoods of simulated
# data. The first is an estimation problem: the maximum likelihood
# estimate of p is N1/N = 0.44. A logit with only a constant fits the same
# likelihood, with p = exp(b)/(1 + exp(b)).
#
# | R (Negash) | StatsPAI | Stata |
# |---|---|---|
# | `N1*log(p) + (N - N1)*log(1 - p)` maximised by eye (plot) | `sp.logit("y ~ 1", data=d)` | `logit y` |
#
# **Not covered.** The likelihood plots of simulated normal and Bernoulli
# data (R's `rnorm` draws; the estimates are the sample mean and share).
#
# Original code for this chapter:
# [`negash-r/chapter06.R`](original/negash-r/chapter06.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from vbfit import scalars

# %% [markdown]
# ## Figure 6.1 — The urn: N = 100 draws, N1 = 44 red balls
#
# Stata: `logit y` on the 100 draws; the probability from the constant and
# the maximised log likelihood.

# %%
urn = pd.DataFrame({"y": np.r_[np.ones(44), np.zeros(56)]})
ex6_1 = sp.logit("y ~ 1", data=urn)
print(ex6_1.summary())
b = float(ex6_1.params.iloc[0])
ex6_1_p = scalars(p=np.exp(b) / (1 + np.exp(b)), ll=ex6_1.model_info["ll"])
ex6_1_p

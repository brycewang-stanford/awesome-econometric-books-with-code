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
# # Chapter 8 — Fitting regression models
#
# Gelman, Hill & Vehtari, *Regression and Other Stories* (2020), Chapter 8,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch08.do`](stata/ch08.do) is the Stata 18 reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | least squares, `lm(vote ~ growth)` | `sp.regress` | `regress` |
# | `sigma(fit)`, $\hat\sigma = \sqrt{RSS/(n-2)}$ | `res.data_info["rss"]`, `df_resid` | `e(rmse)` |
# | maximum likelihood $\hat\sigma_{ML} = \sqrt{RSS/n}$, log likelihood | the same, `res.diagnostics["Log-Likelihood"]` | `sqrt(e(rss)/e(N))`, `e(ll)` |
# | `stan_glm(..., prior=NULL, algorithm="optimizing")` (flat prior: the MLE) | `sp.regress` | `regress` |
#
# **Not covered:** the influence plots of Section 8.2 (fake data) and the
# least-squares-by-optimisation demonstration (it reproduces `lm`).
#
# Original code for this chapter:
# [`hibbs.Rmd`](original/ElectionsEconomy/hibbs.Rmd),
# [`hills.Rmd`](original/ElectionsEconomy/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp

from ros_data import read
from rosfit import vec

hibbs = read("hibbs")
fit = sp.regress("vote ~ growth", data=hibbs)

# %% [markdown]
# The residual standard deviation with the n − 2 divisor (what `lm` and the
# book call σ̂), the maximum likelihood estimate with divisor n, and the
# maximised normal log likelihood.

# %%
rss, n, dfr = fit.data_info["rss"], fit.nobs, fit.df_resid
sec8_1_hibbs_sigma = vec({"sigma_hat": np.sqrt(rss / dfr), "sigma_ml": np.sqrt(rss / n),
                          "loglik": fit.diagnostics["Log-Likelihood"]})
sec8_1_hibbs_sigma.params

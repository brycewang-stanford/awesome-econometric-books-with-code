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
# # Chapter 9 — Prediction and Bayesian inference
#
# Gelman, Hill & Vehtari, *Regression and Other Stories* (2020), Chapter 9,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch09.do`](stata/ch09.do) is the Stata 18 reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `predict(fit, newdata=data.frame(growth=2))`, linear predictor and its uncertainty | `sp.lincom(fit, "Intercept + 2*growth")` | `lincom _cons + 2*growth` |
# | predictive sd $\sqrt{se^2 + \hat\sigma^2}$ | from the same | from `r(se)`, `e(rmse)` |
# | `lm(y ~ x)`, sex-ratio data | `sp.regress` | `regress` |
# | `stan_glm(y ~ x, prior=normal(0, 0.2), prior_intercept=normal(48.8, 0.5))` | `sp.bayes_regress(model="normal", prior_mean=[48.8, 0], prior_var=[0.5², 0.2²])` | `bayes, prior({y:_cons}, normal(48.8, 0.25)) prior({y:x}, normal(0, 0.04))` |
#
# **How the book's numbers compare.** The prediction at growth = 2% uses the
# least-squares fit (`lm`); the book's `posterior_linpred` and
# `posterior_predict` give Monte Carlo versions of the same point
# prediction (52.4) and spread. In the sex-ratio example `x` is centred
# (mean 0), so rstanarm's `prior_intercept`, which applies to centred
# predictors, is a prior on the intercept itself and both programs can use
# it as written. rstanarm's default prior on σ, `exponential(1/sd(y))`,
# cannot be written in Stata's `bayes:`; both sides here use
# σ² ~ IG(0.01, 0.01) instead, so the posterior means of σ² are not the
# book's, but those of the intercept and slope are close to its 48.8 and
# 0.2 (the informative prior dominates five data points).
#
# **Not covered:** the posterior simulations of the earnings example
# (Section 9.5 compares priors by plotting draws).
#
# Original code for this chapter:
# [`hibbs.Rmd`](original/ElectionsEconomy/hibbs.Rmd),
# [`sexratio.Rmd`](original/SexRatio/sexratio.Rmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from ros_data import read
from rosfit import mc, vec

hibbs = read("hibbs")
fit = sp.regress("vote ~ growth", data=hibbs)

# %% [markdown]
# Point prediction for growth = 2%, the standard error of the linear
# predictor, and the predictive standard deviation of a new election.

# %%
lc = sp.lincom(fit, "Intercept + 2*growth")
sigma = np.sqrt(fit.data_info["rss"] / fit.df_resid)
sec9_1_hibbs_predict = vec({"linpred": lc["estimate"], "se_linpred": lc["se"],
                            "sd_predict": np.sqrt(lc["se"] ** 2 + sigma ** 2)})
sec9_1_hibbs_predict.params

# %% [markdown]
# The sex-ratio example: percentage of girls born to parents in five
# attractiveness categories, x = −2, …, 2.

# %%
sexratio = pd.DataFrame({"x": np.arange(-2.0, 3.0), "y": [50.0, 44.0, 50.0, 47.0, 56.0]})
sec9_2_sexratio_lm = sp.regress("y ~ x", data=sexratio)
sec9_2_sexratio_lm.summary()

# %% [markdown]
# With the informative prior.

# %%
b9 = sp.bayes_regress("y ~ x", data=sexratio, model="normal",
                      prior_mean=[48.8, 0.0], prior_var=[0.5**2, 0.2**2],
                      sigma2_prior=(0.02, 0.02), draws=100_000, burnin=5_000, seed=9)
sec9_3_sexratio_bayes, mcse9 = mc(b9, {"x": "x", "Intercept": "_cons", "sigma2": "sigma2"})
b9.tidy()

# %%
PARITY_MCMC = {"sec9_3_sexratio_bayes": mcse9}
PARITY_NOTES = {"sec9_3_sexratio_bayes": "posterior means under the book's informative priors on the "
                "intercept and slope and sigma2 ~ IG(0.01, 0.01) on both sides (rstanarm's exponential "
                "prior on sigma cannot be set in Stata)"}

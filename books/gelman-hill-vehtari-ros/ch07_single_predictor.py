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
# # Chapter 7 — Linear regression with a single predictor
#
# Gelman, Hill & Vehtari, *Regression and Other Stories* (2020), Chapter 7,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch07.do`](stata/ch07.do) is the Stata 18 reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `lm(vote ~ growth)` | `sp.regress("vote ~ growth")` | `regress vote growth` |
# | `stan_glm(vote ~ growth)` | `sp.bayes_regress(..., model="normal", prior_mean, prior_var, sigma2_prior)` (Gibbs) | `bayes, prior(...): regress vote growth` (adaptive MH) |
#
# **The Bayesian fit.** rstanarm's default priors are set on centred
# predictors and scaled to the data (`normal(0, 2.5 sd(y)/sd(x))` for the
# slope, `exponential(1/sd(y))` for σ), which Stata's `bayes:` cannot
# express. Both programs here use the same explicit prior instead:
# β ~ N(0, 100²) for the intercept and the slope, independent, and
# σ² ~ IG(0.01, 0.01). The posterior means are compared within three Monte
# Carlo standard errors (🎲); with 16 elections the prior hardly matters, and
# the means agree with rstanarm's medians to the book's digits
# (vote = 46.3 + 3.0 growth).
#
# **Not covered:** the fake-data checks of Section 7.2 (R's random numbers)
# and plots.
#
# Original code for this chapter:
# [`hibbs.Rmd`](original/ElectionsEconomy/hibbs.Rmd)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

from ros_data import read
from rosfit import mc

hibbs = read("hibbs")

# %% [markdown]
# Incumbent party's share of the two-party vote on economic growth,
# 16 elections 1952–2012.

# %%
sec7_1_hibbs = sp.regress("vote ~ growth", data=hibbs)
sec7_1_hibbs.summary()

# %% [markdown]
# The same model by MCMC under the explicit prior.

# %%
b7 = sp.bayes_regress("vote ~ growth", data=hibbs, model="normal",
                      prior_mean=[0, 0], prior_var=[100**2, 100**2],
                      sigma2_prior=(0.02, 0.02), draws=100_000, burnin=5_000, seed=7)
sec7_2_hibbs_bayes, mcse7 = mc(b7, {"growth": "growth", "Intercept": "_cons", "sigma2": "sigma2"})
b7.tidy()

# %%
PARITY_MCMC = {"sec7_2_hibbs_bayes": mcse7}
PARITY_NOTES = {"sec7_2_hibbs_bayes": "posterior means under beta ~ N(0, 100^2), sigma2 ~ IG(0.01, 0.01) "
                "on both sides; StatsPAI Gibbs, Stata adaptive Metropolis-Hastings (bayes: regress)"}

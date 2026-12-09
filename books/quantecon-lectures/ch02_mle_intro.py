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
# # Chapter 2 — Maximum likelihood: Poisson, normal and gamma
#
# Sargent and Stachurski, *A First Course in Quantitative Economics with
# Python* (QuantEcon intro series), lecture "Maximum Likelihood Estimation"
# (`mle_intro.md`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch02.do`](stata/ch02.do).
#
# | Lecture (SciPy/NumPy) | StatsPAI | Stata |
# |---|---|---|
# | Poisson λ̂ = sample mean of goals per match (grid of `poisson.logpmf`) | `sp.poisson("goals ~ 1", data)`, λ̂ = exp(b) | `poisson goals` |
# | normal μ̂ = mean, σ̂ = `std()` (divisor n) | NumPy | `summarize`, σ̂ = sd·sqrt((n − 1)/n) |
# | gamma (a, s) by `scipy.optimize.minimize` | `sp.mle(loglik, start)` | `mlexp` |
#
# Data: total goals in English Premier League matches (2015-16 to
# 2023-24), the heights of US adult women and house prices in Ames, Iowa,
# from QuantEcon's data repository.
#
# **How the lecture's numbers compare.** The lecture locates the Poisson
# maximum on a grid and notes that it is the sample mean; `sp.poisson` with
# only a constant gives log λ̂ with its standard error, and exp(b) is the
# sample mean exactly. The normal estimates are descriptive statistics.
#
# **Not covered.** The Bernoulli and Pareto examples on simulated data and
# their Monte Carlo sampling distributions (NumPy draws that are only
# plotted); the exponential, log-normal and Student-t fits to Amazon returns
# (Yahoo Finance data downloaded with `yfinance`, not pinned).
#
# Original code for this chapter:
# [`mle_intro.md`](original/lecture-python-intro/mle_intro.md)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from qel_data import read
from scipy.special import loggamma
from qelfit import const, scalars

# %% [markdown]
# ## 2.1 — Poisson: goals per match
#
# ```python
# matches = pd.read_csv(url); goals = matches['home_goals'] + matches['away_goals']
# ℓ = [scipy.stats.poisson.logpmf(goals, λ).sum() for λ in λ_grid]
# λ_grid[np.argmax(ℓ)], goals.mean()
# ```

# %%
matches = read("epl_match_goals")
goals = pd.DataFrame({"goals": matches["home_goals"] + matches["away_goals"]})
sec2_1 = sp.poisson("goals ~ 1", data=goals)
lam = float(np.exp(const(sec2_1.params)))
sec2_1_lambda = scalars(lam=lam, mean=goals["goals"].mean(), ll=sec2_1.model_info["ll"])
print(sec2_1_lambda)
sec2_1.summary()

# %% [markdown]
# ## 2.2 — Normal: heights of US adult women
#
# ```python
# female = heights[heights['sex'] == 'female']['height_cm'].to_numpy()
# μ_hat, σ_hat = female.mean(), female.std()
# ```

# %%
heights = read("us_adult_heights")
female = heights.loc[heights["sex"] == "female", "height_cm"].to_numpy()
mu_hat, sigma_hat = female.mean(), female.std()
n = len(female)
loglik = -n / 2 * np.log(2 * np.pi) - n * np.log(sigma_hat) - ((female - mu_hat) ** 2).sum() / (2 * sigma_hat ** 2)
sec2_2 = scalars(mu_hat=mu_hat, sigma_hat=sigma_hat, ll=loglik, n=n)
sec2_2

# %% [markdown]
# ## 2.3 — Gamma: house prices in Ames, Iowa
#
# The gamma distribution's shape `a` has no closed-form ML estimate, so the
# lecture maximizes the log likelihood numerically from the method of
# moments estimates:
#
# ```python
# price = houses['price'].to_numpy() / 1_000
# m, v = price.mean(), price.var()
# a_mom, s_mom = m**2 / v, v / m
# def gamma_neg_log_likelihood(params, x):
#     a, s = np.exp(params)
#     return -np.sum(scipy.stats.gamma.logpdf(x, a, scale=s))
# result = minimize(gamma_neg_log_likelihood, x0=np.log([a_mom, s_mom]), args=(price,))
# ```
#
# `sp.mle` maximizes a log likelihood written per observation, as Stata's
# `mlexp`, and adds standard errors from the observed information. It is
# parameterized here in `a` and `s` themselves (the lecture's logs only keep
# the optimizer away from negative values; the maximum is the same).

# %%
houses = read("ames_house_prices")
houses["price_k"] = houses["price"] / 1_000
m, v = houses["price_k"].mean(), houses["price_k"].var(ddof=0)
a_mom, s_mom = m ** 2 / v, v / m


def gamma_loglik(theta, d):
    a, s = theta
    x = d["price_k"].to_numpy()
    return (a - 1) * np.log(x) - x / s - a * np.log(s) - loggamma(a)


g = sp.mle(gamma_loglik, start={"a": a_mom, "s": s_mom}, data=houses)
print(g.summary())
sec2_3 = scalars(a=g.params["a"], s=g.params["s"], se_a=g.std_errors["a"], se_s=g.std_errors["s"],
                 ll=g.diagnostics["log_likelihood"])
sec2_3_mom = scalars(a_mom=a_mom, s_mom=s_mom)
sec2_3

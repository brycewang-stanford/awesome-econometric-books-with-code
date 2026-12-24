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
# # Chapter 11 — Power analysis to estimate required sample sizes for modeling
#
# McNulty, *Handbook of Regression Modeling in People Analytics* (2nd ed.),
# Chapter 11, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch11.do`](stata/ch11.do).
#
# | Book's code (R, `WebPower`) | StatsPAI | Stata |
# |---|---|---|
# | `wp.t(d = 0.5, p = 0.8, type = "paired")` | `sp.power_ttest(delta=0.5, power=0.8, type="paired")` | `power onemean 0 0.5, sd(1) power(0.8)` |
# | `wp.t(n1 = 20:100, d = 0.5, type = "paired")` | `sp.power_ttest(n=..., delta=0.5, type="paired")` | `power onemean 0 0.5, sd(1) n(20(1)100)` |
# | `wp.regression(n = 100:300, p1 = 2, p2 = 1, f2 = 0.05)` | `sp.power_ols(n, effect_size=√f², n_covariates=1)` | `power rsquared 0 R², ncontrol(1)` |
# | `wp.correlation(n = 50:150, r = 0.3)` | `sp.power_onecorrelation(n=..., effect_size=0.3)` | `power onecorrelation 0 0.3, n(50(1)150)` |
#
# A paired t test of a mean difference d (in standard deviations) is the
# one-sample t test of the differences; all three use the noncentral t
# distribution. `wp.t` reports the sample size as a real number
# (33.37); StatsPAI and Stata round it up to the smallest whole number
# with at least the target power (34), so that is what is compared,
# with the power at 34.
#
# **Not covered.** `wp.logistic` (power of a logistic regression slope)
# is not ported yet (`sp.power_logistic` in StatsPAI 1.62.0). The cluster-randomised, multisite and
# SEM power functions are only named in the text.
#
# Original code for this chapter:
# [`power_tests.qmd`, lines 56–215](original/power_tests.qmd#L56-L215)
# ([sources and licence](original/README.md)).

# %%
# %%
import numpy as np

import statspai as sp
from mpfit import scalars

# %% [markdown]
# ## Sample size for a paired t test with d = 0.5 and power 0.8
#
# ```r
# (n_test <- WebPower::wp.t(d = 0.5, p = 0.8, type = "paired"))
# ```

# %%
r = sp.power_ttest(delta=0.5, power=0.8, type="paired")
print(r, r.params["n_exact"])  # n_exact = 33.367, wp.t's real-valued n
ex11_1 = scalars(n=r.n, power=r.power)

# %% [markdown]
# ## Power at n = 40, over n = 20–100, and over d = 0.2–0.8 at n = 40
#
# ```r
# (p_test <- WebPower::wp.t(n1 = 40, d = 0.5, type = "paired"))
# power <- WebPower::wp.t(n1 = 20:100, d = 0.5, type = "paired")
# samples <- WebPower::wp.t(n1 = rep(40, 7), d = 2:8/10, type = "paired")
# ```

# %%
ex11_2 = float(sp.power_ttest(n=40, delta=0.5, type="paired").power)
ex11_3 = scalars(**{f"n{n}": sp.power_ttest(n=n, delta=0.5, type="paired").power for n in range(20, 101)})
ex11_4 = scalars(**{f"d{d}": sp.power_ttest(n=40, delta=d / 10, type="paired").power for d in range(2, 9)})
print(ex11_2, ex11_4, sep="\n")

# %% [markdown]
# ## Power of an F test for one added predictor, f² = 0.05, n = 100–300
#
# ```r
# f_sq_power <- WebPower::wp.regression(n = 100:300, p1 = 2, p2 = 1, f2 = 0.05)
# ```
#
# `wp.regression` tests p1 − p2 = 1 predictor in a model with p1 = 2,
# with noncentrality λ = n f². In `sp.power_ols` that is one coefficient
# with one other covariate and a standardised effect of √f². Stata:
# `power rsquared 0 R²_f, ncontrol(1)` with R²_f = f²/(1 + f²).
#
# StatsPAI, Stata and `wp.regression` all use the exact noncentral
# F(1, n − 3) distribution.

# %%
ns = list(range(100, 301, 25))
pw = sp.power_ols(n=ns, effect_size=np.sqrt(0.05), n_covariates=1).power
ex11_5 = scalars(**{f"n{n}": p for n, p in zip(ns, np.atleast_1d(pw))})
ex11_5

# %% [markdown]
# ## Power of a test of a correlation, r = 0.3, n = 50–150
#
# ```r
# correl_powers <- WebPower::wp.correlation(n = 50:150, r = 0.3)
# ```
#
# StatsPAI and Stata use Fisher's z transformation of r. The book only
# plots WebPower's curve, so its numbers are not compared.

# %%
ns = list(range(50, 151))
pw = sp.power_onecorrelation(n=ns, effect_size=0.3).power
ex11_6 = scalars(**{f"n{n}": p for n, p in zip(ns, np.atleast_1d(pw))})
print(ex11_6.params.iloc[[0, 50, 100]])

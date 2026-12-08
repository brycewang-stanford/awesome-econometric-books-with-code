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
# # Chapter 1 — Basic formal concepts
#
# Ramírez-Hassan, *Introduction to Bayesian Econometrics: A GUIded Toolkit
# using R* (online edition, data at commit `349106c` of the author's BSTApp
# repository), Chapter 1. Stata reference: [`stata/ch01.do`](stata/ch01.do).
#
# | R (book) | Python here | Stata |
# |---|---|---|
# | Bayes' rule by hand | plain arithmetic | `display` |
# | `dgamma`, `qgamma`, `pgamma`, `pnbinom` | `scipy.stats` | `gammap()`, `invgammap()` |
# | `optim(..., method = "BFGS")` (empirical Bayes) | not compared (see 1.2) | — |
#
# This chapter has no estimator: every number is a closed form, so the
# StatsPAI library is not needed and the check against Stata is a check of
# the formulas.
#
# **How the book's numbers compare.** The book takes the 0.667 quantile of
# the gamma posterior from 10⁶ random draws; here it is the exact
# quantile. The book's empirical-Bayes prior (shape 53.33, scale 0.0225)
# is where R's `optim` stops: the marginal likelihood of a Poisson sample
# with one common rate rises without bound as the gamma prior collapses
# on the sample mean (shape → ∞ with shape × scale = ȳ), so the "optimum"
# depends on the optimiser. Section 1.3 uses R's stopping point as a given
# input on both sides.
#
# **Not covered:** the Monty Hall simulation (10⁵ R draws; the answer, 1/3
# and 2/3, is exact) and the plots.
#
# Original code for this chapter: [`sec11.R`](original/chapters/sec11.R),
# [`sec12.R`](original/chapters/sec12.R), [`sec14.R`](original/chapters/sec14.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
from scipy import stats

from bhfit import scalars

# %% [markdown]
# ## 1.1 — Bayes' rule
#
# P(disease | positive test) with prevalence 0.002, sensitivity 0.98 and
# false-positive rate 0.02; and the resurrection example (prior 2/117e9,
# P(witness | resurrection) = 0.9999999, P(witness | none) = 0.5).
# Stata: `display (.002*.98)/(.002*.98 + .998*.02)`.

# %%
p_d = 0.002 * 0.98 / (0.002 * 0.98 + 0.998 * 0.02)
pr = 2 / (117e9)
p_r = pr * 0.9999999 / (pr * 0.9999999 + (1 - pr) * 0.5)
ex1_1 = scalars(disease=p_d, resurrection=p_r)
print(ex1_1)

# %% [markdown]
# ## 1.2 — Poisson–gamma model, vague prior
#
# y = (0, 3, 2, 1, 0); prior λ ~ Gamma(shape 0.001, scale 1000). The
# posterior is Gamma(a₀ + Σy, b₀ / (n b₀ + 1)); the predictive probability
# of a positive count is 1 − (1 − p)^{a_n} with p = b_n / (b_n + 1).

# %%
y = np.array([0, 3, 2, 1, 0])
a0, b0 = 0.001, 1 / 0.001
an, bn = a0 + y.sum(), b0 / (b0 * len(y) + 1)
p = bn / (bn + 1)
ex1_2 = scalars(prior_mean=a0 * b0, prior_var=a0 * b0**2, post_shape=an, post_scale=bn,
                post_mean=an * bn, pred_pos=1 - (1 - p) ** an)
print(ex1_2)

# %% [markdown]
# ## 1.3 — Decision theory with the book's empirical-Bayes prior
#
# The posterior under the book's empirical-Bayes prior (R's `optim`
# stopping point, a₀ = 53.334827, b₀ = 0.022523912): the Bayes estimates
# under quadratic loss (mean), absolute loss (median) and the generalized
# absolute loss with k₀ = 2, k₁ = 1 (the 2/3 quantile); P(λ < 1); the 95%
# equal-tailed interval; and the optimal point prediction.
# Stata: `invgammap(a, p) * scale`, `gammap(a, 1 / scale)`.

# %%
a_eb, b_eb = 53.334826982121399, 0.022523911542884
shape, scale = y.sum() + a_eb, b_eb / (len(y) * b_eb + 1)
post = stats.gamma(shape, scale=scale)
nb_p = scale / (scale + 1)
ex1_3 = scalars(mean=shape * scale, median=post.ppf(0.5), q667=post.ppf(2 / 3),
                p_h0=post.cdf(1), ci_lo=post.ppf(0.025), ci_hi=post.ppf(0.975),
                pred=nb_p / (1 - nb_p) * shape)
print(ex1_3)

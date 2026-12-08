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
# # Chapter 12 — Bayesian inference
#
# McNulty, *Handbook of Regression Modeling in People Analytics* (2nd ed.),
# Chapter 12. Stata reference: [`stata/ch12.do`](stata/ch12.do).
#
# The chapter's worked example is a grid approximation: a Beta(8, 2)
# prior for a pass rate θ on 1,000 points, updated by 12 passes out of
# 20 and then by 25 out of 30. It is plain arithmetic on a grid, so it is
# written with NumPy and SciPy (StatsPAI has no grid-posterior helper);
# Stata does the same arithmetic on 1,000 observations.
#
# **Not covered.** The Bayes-factor tests of the second half of the
# chapter (`BayesFactor::ttestBF`, its one-sided `nullInterval` variant,
# `correlationBF` and `contingencyTableBF`, with their posterior draws)
# have no StatsPAI counterpart: StatsPAI's `sp.bayes_factor` compares
# fitted models, and offers no JZS t test, correlation or contingency
# Bayes factor. Stata has none of them either. The samples they use come
# from R's `set.seed(42)` and cannot be redrawn outside R.
#
# Original code for this chapter:
# [`bayesian_inference.qmd`, lines 98–440](original/bayesian_inference.qmd#L98-L440)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
from scipy import stats

from mpfit import scalars

# %% [markdown]
# ## Prior, likelihood and posterior on a grid
#
# ```r
# theta_values <- seq(0, 1, length.out = 1000)
# prior_distribution <- dbeta(theta_values, 8, 2); prior_distribution <- prior_distribution / sum(prior_distribution)
# likelihood_function <- dbinom(12, size = 20, prob = theta_values)
# posterior_distribution <- prior_distribution * likelihood_function / sum(...)
# new_likelihood_function <- dbinom(25, size = 30, prob = theta_values)
# new_posterior_distribution <- posterior_distribution * new_likelihood_function / sum(...)
# ```

# %%
theta = np.linspace(0, 1, 1000)
prior = stats.beta.pdf(theta, 8, 2)
prior /= prior.sum()
post = prior * stats.binom.pmf(12, 20, theta)
post /= post.sum()
new_post = post * stats.binom.pmf(25, 30, theta)
new_post /= new_post.sum()

# %% [markdown]
# ## Posterior mean, median, mode and 95% credible interval
#
# ```r
# sum(theta_values * new_posterior_distribution)
# theta_values[which(cumsum(new_posterior_distribution) >= 0.5)[1]]
# theta_values[which.max(new_posterior_distribution)]
# theta_values[which(cumsum_posterior >= 0.025)[1]]; theta_values[which(cumsum_posterior >= 0.975)[1]]
# ```
#
# The exact posterior is Beta(45, 15), with mean 0.75; the grid gives it
# to about 1e-6.

# %%
cum = np.cumsum(new_post)
ex12_1 = scalars(mean=(theta * new_post).sum(), median=theta[np.argmax(cum >= 0.5)],
                 mode=theta[np.argmax(new_post)], lower=theta[np.argmax(cum >= 0.025)],
                 upper=theta[np.argmax(cum >= 0.975)], first_mean=(theta * post).sum())
print(ex12_1, stats.beta.mean(45, 15), sep="\n")

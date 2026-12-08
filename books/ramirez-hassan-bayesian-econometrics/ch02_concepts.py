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
# # Chapter 2 — Conceptual differences between the Bayesian and Frequentist approaches
#
# Ramírez-Hassan, *Introduction to Bayesian Econometrics*, Chapter 2.
# Stata reference: [`stata/ch02.do`](stata/ch02.do).
#
# | R (book) | Python here | Stata |
# |---|---|---|
# | `sum(dbinom(9:12, 12, 0.5))` | `scipy.stats.binom.sf(8, 12, 0.5)` | `binomialtail(12, 9, .5)` |
# | `1 - pnbinom(8, 3, 0.5)` | `scipy.stats.nbinom.sf(8, 3, 0.5)` | `1 - nbinomial(3, 8, .5)` |
# | `qt`, `metRology::pt.scaled` | `scipy.stats.t` | `invttail()`, `ttail()` |
#
# Closed forms only; StatsPAI is not needed here.
#
# Original code for this chapter: [`sec24.R`](original/chapters/sec24.R),
# [`sec26.R`](original/chapters/sec26.R) ([sources and licence](original/README.md)).

# %%
from scipy import stats

from bhfit import scalars

# %% [markdown]
# ## 2.4 — The likelihood principle: binomial and negative binomial stopping rules
#
# Nine successes in twelve trials. Under binomial sampling the one-sided
# p-value is P(X ≥ 9 | p = 0.5) = 0.073; under negative binomial sampling
# (stop at the third tail) it is P(at least 9 heads before the third tail)
# = 0.033. Stata: `display binomialtail(12, 9, .5)`, `display 1 - nbinomial(3, 8, .5)`.

# %%
ex2_4 = scalars(binomial=stats.binom.sf(8, 12, 0.5), negbin=stats.nbinom.sf(8, 3, 0.5))
print(ex2_4)

# %% [markdown]
# ## 2.6 — A frequentist interval and a Bayesian probability
#
# n = 50, sample mean 102, sample variance 10: the 95% t interval for μ and,
# under the noninformative prior, P(μ > 103) from the scaled t posterior.
# Stata: `display 102 - invttail(49, .025) * sqrt(10/50)`, `display ttail(49, (103 - 102) / sqrt(10/50))`.

# %%
se = (10 / 50) ** 0.5
t975 = stats.t.ppf(0.975, 49)
ex2_6 = scalars(lo=102 - t975 * se, hi=102 + t975 * se, p_gt103=stats.t.sf((103 - 102) / se, 49))
print(ex2_6)

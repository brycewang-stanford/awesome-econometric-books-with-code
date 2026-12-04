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
# # Chapter 1 — Probability and random processes
#
# Arthur Turrell, *Coding for Economists*,
# [Probability and Random Processes](https://aeturrell.github.io/coding-for-economists/econmt-probability-random.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch01.do`](stata/ch01.do).
#
# The chapter draws random numbers with NumPy's generator seeded at 78557
# and summarises them. `tc_data.py` makes the same draws in the same order
# (the cell that re-seeds the generator included) and saves them, so that
# Stata summarises the very same numbers.
#
# | Example | Book | Stata |
# |---|---|---|
# | `sec1_1_binom` | `st.binom(20, 0.3).pmf(k)` | `binomialp(20, k, 0.3)` |
# | `sec1_2_normal` | `prng.standard_normal`, `prng.normal(0.5, 2)` | `summarize` |
# | `sec1_3_fair`, `sec1_3_loaded` | die frequencies (`Counter`) | `count if` |
# | `sec1_4_fit` | `st.norm.fit(data)` | `summarize` (ML standard deviation) |
#
# Original code for this chapter:
# [`econmt-probability-random.ipynb`](original/econmt-probability-random.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import scipy.stats as st
import statspai as sp

import tc_data
from tcfit import scalars, series

draws = tc_data.load("prob_draws")

# %% [markdown]
# ## Distributions
#
# The probability mass function of a binomial with $n = 20$ and $p = 0.3$
# at $k = 0, \dots, 14$ (the values the book plots). Distribution functions
# are SciPy's job; StatsPAI does not wrap them.

# %%
k = np.arange(0, 15)
sec1_1_binom = series(st.binom(20, 0.3).pmf(k), "k")
sec1_1_binom.params.round(4).to_numpy()

# %% [markdown]
# ## Random draws
#
# 10,000 standard normal draws and 10,000 draws from $N(0.5, 2^2)$: their
# sample means and standard deviations, from `sp.sumstats`' table and,
# exactly, from the data.

# %%
print(sp.sumstats(draws, vars=["vals", "vals_shift"], output="text"))
sec1_2_normal = scalars(
    mean=draws["vals"].mean(), sd=draws["vals"].std(),
    mean_shift=draws["vals_shift"].mean(), sd_shift=draws["vals_shift"].std(),
)
sec1_2_normal.params

# %% [markdown]
# 1,000 throws of a fair die and of a die loaded towards six
# ($p = 2/7$ for a six), and the share of each face.

# %%
print(sp.tab(draws.dropna(subset=["fair"]), "fair", output="text"))
fair = draws["fair"].dropna().value_counts(normalize=True).sort_index()
load = draws["load"].dropna().value_counts(normalize=True).sort_index()
sec1_3_fair = series(fair.to_numpy(), "face")
sec1_3_loaded = series(load.to_numpy(), "face")
pd.DataFrame({"fair": fair, "loaded": load})

# %% [markdown]
# ## Fitting a distribution
#
# 2,000 draws from $N(2, 1.5^2)$ plus uniform noise on $(-0.5, 0.5)$, and a
# normal distribution fitted by maximum likelihood: the mean and the
# standard deviation with divisor $n$ (what `st.norm.fit` returns).

# %%
data = draws["data"].dropna()
loc, scale = st.norm.fit(data)
sec1_4_fit = scalars(mean=loc, sd=scale)
loc, scale, data.std(ddof=0)

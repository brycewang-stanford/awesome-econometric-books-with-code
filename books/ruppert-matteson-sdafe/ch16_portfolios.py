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
# # Chapter 16 — Portfolio selection
#
# Ruppert & Matteson, *SDAFE* 2e, Chapter 16 (`portfolios.R`). StatsPAI
# has no portfolio functions; the efficient-frontier quantities that are
# pure linear algebra are computed with NumPy and checked against Mata.
# Stata reference: [`stata/ch16.do`](stata/ch16.do).
#
# | R | Python | Stata |
# |---|---|---|
# | `solve.QP` with the two equality constraints (short sales allowed) | closed form, `numpy.linalg.solve` | Mata `lusolve` |
#
# With short sales allowed the frontier has a closed form, so the book's
# grid of 300 target returns is replaced by the exact minimum-variance and
# tangency portfolios (the grid's best points agree with them to the
# grid's resolution).
#
# **Not covered.** The frontier without short sales (an inequality-
# constrained quadratic program: neither StatsPAI nor Stata has a QP
# solver), the bootstrap of the tangency portfolio (R's random numbers),
# `FourStocks_Daily2013.csv` (not in the data archive), plots.
#
# Original code for this chapter: [`portfolios.R`](original/portfolios.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
from sd_data import frame
from sdfit import scalars

# %% [markdown]
# ## GE, IBM and Mobil daily returns (CRSPday, in percent)

# %%
R = 100 * frame("CRSPday")[["ge", "ibm", "mobil"]]
mu = R.mean().to_numpy()
S = R.cov().to_numpy()
one = np.ones(3)
mufree = 1.3 / 253
w_mv = np.linalg.solve(S, one)
w_mv /= w_mv.sum()
w_t = np.linalg.solve(S, mu - mufree)
w_t /= w_t.sum()
ex16_1_frontier = scalars(**{f"mv_{k}": v for k, v in zip(R.columns, w_mv)},
                          mv_mean=w_mv @ mu, mv_sd=np.sqrt(w_mv @ S @ w_mv),
                          **{f"tan_{k}": v for k, v in zip(R.columns, w_t)},
                          tan_mean=w_t @ mu, tan_sd=np.sqrt(w_t @ S @ w_t),
                          sharpe=(w_t @ mu - mufree) / np.sqrt(w_t @ S @ w_t))
ex16_1_frontier

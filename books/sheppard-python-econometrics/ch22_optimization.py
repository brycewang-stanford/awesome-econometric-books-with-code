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
# # Chapter 22 — Optimization: nonlinear least squares
#
# Sheppard, *Introduction to Python for Econometrics, Statistics and Data
# Analysis*, 5th ed. (2021), §22.6, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch22.do`](stata/ch22.do).
#
# | Notes (SciPy) | StatsPAI | Stata |
# |---|---|---|
# | `opt.leastsq(nlls_objective, beta0, args=(y, X))` | `sp.nls("y ~ {b0} + {b1}*X^{b2}")` | `nl (y = {b0} + {b1}*X^{b2})` |
#
# The notes simulate y = 10 + 2 X^1.5 + e with X = 10 U(0, 1) and no seed;
# here the 1,000 draws come from `pye_data.draws_ch22()` (fixed seed), and
# the do-file reads the same numbers. Both start from the notes' β₀ =
# (10, 2, 1.5). `leastsq` returns the estimates only; `sp.nls` and `nl`
# add the usual (homoskedastic) standard errors.
#
# **Not covered.** §22.1–22.5 and 22.7: the optimizers themselves
# (`fmin_bfgs`, `fmin_slsqp` on a utility function, `brent`, `fminbound`,
# constrained problems), with nothing estimated.
#
# Original code for this chapter:
# [`optimization_basic.py`](original/code_from_notes/optimization_basic.py)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from pye_data import draws_ch22
from pyefit import scalars

d = draws_ch22()
d.describe()

# %% [markdown]
# ## 22.6 — Nonlinear least squares
#
# ```python
# def nlls_objective(beta, y, X):
#     b0 = beta[0]
#     b1 = beta[1]
#     b2 = beta[2]
#     return y - b0 - b1 * (X**b2)
#
# beta0 = array([10.0,2.0,1.5])
# opt.leastsq(nlls_objective, beta0, args = (y, X))
# ```

# %%
sec22_6_nlls = sp.nls("y ~ {b0} + {b1}*X^{b2}", data=d, start={"b0": 10.0, "b1": 2.0, "b2": 1.5})
sec22_6_nlls_fit = scalars(rss=sec22_6_nlls.data_info["rss"], rmse=sec22_6_nlls.diagnostics["Root MSE"],
                           r2=sec22_6_nlls.diagnostics["R-squared"])
sec22_6_nlls.summary()

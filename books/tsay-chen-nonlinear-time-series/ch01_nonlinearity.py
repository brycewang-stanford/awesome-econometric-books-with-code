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
# # Chapter 1 — Why should we care about nonlinearity?
#
# Tsay and Chen, *Nonlinear Time Series Analysis* (2018), Chapter 1
# (`rcommands_ch1.txt`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch01.do`](stata/ch01.do).
#
# | R (book) | StatsPAI | Stata |
# |---|---|---|
# | `Keenan.test(x, m)` (TSA) | `sp.keenan_test(x, order=m, constant=False)` | `regress ..., noconstant`, `predict`, `regress`, `test` |
# | `Tsay.test(x, m)` (TSA) | `sp.tsay_test(x, order=m)` | `regress`, `test` |
# | Engle's ARCH test by `lm` + `anova` | `sp.regress` of the squared returns on 10 lags, overall F | `regress` |
#
# StatsPAI has both tests (`sp.keenan_test`, `sp.tsay_test`); Stata has no
# command for them, so the Stata side builds them from OLS regressions as
# TSA's code does. TSA's `Keenan.test` fits the AR *without* a constant and
# rescales the F statistic to N - 2m - 2 degrees of freedom
# (`constant=False`; StatsPAI's default keeps the constant); `Tsay.test` is
# the partial F of the cross products in a regression with a constant.
#
# **How the numbers compare with the book's.** On the posted
# `m-precipitationLondon.txt` the Keenan statistic is the book's (29.23,
# Chapter 2). The book's Keenan and Tsay statistics for the unemployment
# rate (7.43 and 2.626) come from a slightly different copy of the series:
# on the posted `q-unrate.txt` TSA itself gives 7.507 and 2.63, the values
# below. The book's ARCH test uses Microsoft returns from a live download;
# it is run here on the SPY returns of `SPY0717.txt`.
#
# **Not covered.** The BDS test on simulated normals (`sp.bds` exists, but
# Stata has no BDS command and NumPy's draws are not R's); the Ljung–Box
# tests and PRnd test of IBM and Microsoft returns downloaded live with
# `quantmod` (not posted); the tests on `log10(lynx)`, an R data set that is
# not among the book's files; NTS's `F.test`, `thr.test` and `tlrt`
# (threshold tests with no StatsPAI or Stata counterpart). Plots.
#
# Original code for this chapter:
# [`rcommands_ch1.txt`](original/rcommands_ch1.txt)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from nts_data import read
from ntsfit import lagmat, scalars

unrate = read("q-unrate").V1.to_numpy()

# %% [markdown]
# ## Keenan's test for the quarterly unemployment rate (order 5)
#
# ```r
# Keenan.test(unrate)        # order 5 chosen by ar()
# ```

# %%
k = sp.keenan_test(unrate, order=5, constant=False)
ex1_4_keenan_unrate = scalars(F=k.statistic, p=k.pvalue, N=k.n_obs)
print(ex1_4_keenan_unrate)

# %% [markdown]
# ## Tsay's F test for the unemployment rate (order 5)
#
# ```r
# Tsay.test(unrate)
# ```

# %%
ts = sp.tsay_test(unrate, order=5)
ex1_5_tsay_unrate = scalars(F=ts.statistic, p=ts.pvalue, N=ts.n_obs)
print(ex1_5_tsay_unrate)

# %% [markdown]
# ## Engle's ARCH test with m = 10 (SPY daily returns)
#
# The book regresses the squared (demeaned) returns on their 10 lags with
# `lm` and compares with the constant-only model by `anova`: the overall F
# of the regression.

# %%
spy = read("SPY0717").rtn.to_numpy()
a2 = (spy - spy.mean()) ** 2
d = lagmat(a2, range(1, 11))
m = sp.regress("y ~ " + " + ".join(f"L{k}" for k in range(1, 11)), data=d)
ex1_3_archlm = scalars(F=m.diagnostics["F-statistic"], N=m.nobs)
print(ex1_3_archlm)

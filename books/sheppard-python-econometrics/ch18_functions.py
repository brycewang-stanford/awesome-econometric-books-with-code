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
# # Chapter 18 — Custom functions: least squares with Newey-West covariance
#
# Sheppard, *Introduction to Python for Econometrics, Statistics and Data
# Analysis*, 5th ed. (2021), §18.3, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch18.do`](stata/ch18.do).
#
# | Notes (NumPy) | StatsPAI | Stata |
# |---|---|---|
# | `olsnw(y, X, constant=True, lags=None)`: OLS, Bartlett-kernel long-run covariance of the scores, R², adjusted R² | `sp.regress(..., robust="hac", hac_lags=L)` | `ivregress 2sls y x, vce(hac nwest L)` |
# | the same with the N/(N − K) factor | `sp.regress(..., robust="newey", hac_lags=L)` | `newey y x, lag(L)` |
#
# `olsnw` weights lag j by 1 − j/(L + 1) and has no small-sample factor;
# with `lags=None` it uses L = ceil(1.2 T^(1/3)). The notes give the function
# with random data only (`randn`); here it is applied to the data of
# Chapter 31: the excess return of the small-growth portfolio (S1V1) on the
# three Fama-French factors, T = 1026 months, so L = 13.
#
# **Not covered.** §18.1–18.2 and 18.4–18.9 (functions, scope, modules):
# Python itself; `olsnw`'s s2, the long-run variance of the errors, which no
# StatsPAI function reports.
#
# Original code for this chapter:
# [`custom_functions_and_modules_basic.py`](original/code_from_notes/custom_functions_and_modules_basic.py)
# (the listing of `olsnw` is in the appendix of Chapter 18 of the notes)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from pyefit import ff_excess, scalars

factors, excess = ff_excess()
data = pd.concat([factors, excess["S1V1"]], axis=1)
T = len(data)
lags = int(np.ceil(1.2 * float(T) ** (1.0 / 3)))
lags

# %% [markdown]
# ## 18.3 — `olsnw`: OLS with the Newey-West covariance
#
# ```python
# if lags is None:
#     lags = int(ceil(1.2 * float(T)**(1.0/3)))
# out = lstsq(X,y)
# ...
# vcv = mat(XpXi)*S*mat(XpXi)/T
# R2 = 1 - e.T @ e / ((y - mean(y)).T @ (y - mean(y)))
# R2bar = 1 - (1-R2)*(T-1)/(T-K)
# ```

# %%
sec18_3_olsnw = sp.regress("S1V1 ~ VWMe + SMB + HML", data=data, robust="hac", hac_lags=lags)
sec18_3_olsnw_r2 = scalars(r2=sec18_3_olsnw.r2, r2_a=sec18_3_olsnw.r2_adj)
sec18_3_olsnw.summary()

# %% [markdown]
# ## 18.3 — The same regression with Stata's `newey` (N/(N − K) factor)

# %%
sec18_3_newey = sp.regress("S1V1 ~ VWMe + SMB + HML", data=data, robust="newey", hac_lags=lags)
pd.DataFrame({"olsnw": sec18_3_olsnw.std_errors, "newey": sec18_3_newey.std_errors})

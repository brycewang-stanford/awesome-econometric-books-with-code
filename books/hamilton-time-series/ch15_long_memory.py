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
# # Chapter 15 — Fractional integration: the GPH estimate of d
#
# Hamilton, *Time Series Analysis* (1994), Section 15.5 (p. 448): the
# Geweke–Porter-Hudak (1983) log-periodogram estimate of the fractional
# difference parameter d for the log of U.S. GNP and the Treasury bill
# rate, as RcompHam94's `p448.R` computes it with `fracdiff::fdGPH`, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch15.do`](stata/ch15.do).
#
# | R (RcompHam94) | StatsPAI | Stata |
# |---|---|---|
# | `fdGPH(x)`: regress log I(λⱼ) on log(4 sin²(λⱼ/2)), λⱼ = 2πj/T, j = 1, …, ⌊T^0.5⌋; d = −slope | `sp.gph(x)` (`.d`, `.se_regression`, `.se_asymptotic`, `.m`) | the periodogram in Mata, then `regress` |
#
# **The standard errors.** `se_regression` is the OLS standard error of the
# slope (residual variance over m − 2 degrees of freedom, as Stata's
# `regress`); `se_asymptotic` replaces the residual variance by π²/6, the
# variance of the log of an exponential variable. Stata has no GPH command
# built in; the do-file runs the regression with `regress`.
#
# Original code for this chapter:
# [`p448.R`](original/RcompHam94/demo/p448.R), explained in
# [`p448.H`](original/RcompHam94/doc/p448.H)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from ham_data import read
from hamfit import scalars

g = read("gnptbill")
print(len(g))

# %% [markdown]
# ## GPH estimates for log GNP and the T-bill rate (p. 448)
#
# ```r
# print( fdGPH(log(gnptbill[,"GNP"]) ) )
# print( fdGPH(gnptbill[,"TBILL"]) )
# ```
#
# Stata: the periodogram of the demeaned series at λⱼ in Mata; `regress lI lx in 1/m`


# %%
def gph(x):
    r = sp.gph(x)
    return scalars(d=r.d, se_reg=r.se_regression, se_as=r.se_asymptotic, m=r.m)


ex15_448_gnp = gph(np.log(g.GNP.to_numpy()))
ex15_448_tbill = gph(g.TBILL.to_numpy())
print(ex15_448_gnp, ex15_448_tbill, sep="\n\n")

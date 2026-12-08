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
# # Chapter 6 — State space models
#
# Tsay and Chen, *Nonlinear Time Series Analysis* (2018), Chapter 6
# (`rcommands_ch6.txt`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# The chapter's worked example with posted data is the Fama–French
# regression of a portfolio's monthly excess return (`FF_example.csv`,
# 780 months, 1946–2010) and its time-varying betas.
#
# | R (book) | StatsPAI | Stata |
# |---|---|---|
# | `lm(y ~ xx)` | `sp.regress` | `regress` |
# | 3-year regressions moved a year at a time (a loop of `lm`) | `sp.rolling(window=36, step=12)` | `rolling _b _se, window(36) stepsize(12)` |
#
# **Not covered.** The time-varying-coefficient model fitted by `dlm`
# (`dlmMLE` of a five-state random-walk-coefficient model, then
# `dlmSmooth`): `sp.statespace` can fit it (its observation matrix may vary
# over time, `G` of shape (T, 1, 5) holding the regressors), but Stata's
# `sspace` cannot put data in the observation matrix, so there is no
# reference to check it against. The tracking examples (simulated with R's
# random numbers), the mixed-frequency and dynamic-factor models of US GDP
# (`dlm` builders with 20 to 60 parameters, data downloaded live), and the
# stochastic-volatility example. Plots.
#
# Original code for this chapter:
# [`rcommands_ch6.txt`](original/rcommands_ch6.txt)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from nts_data import read
from ntsfit import Fit

ff = read("FF_example")
ff.columns = [c.lower().replace(".", "_") for c in ff.columns]
X = ["mkt_rf", "smb", "hml", "mom"]

# %% [markdown]
# ## 6.3 The Fama–French–Carhart regression over the whole sample
#
# ```r
# out0 <- lm(y ~ xx)
# ```

# %%
ex6_3_ff_ols = sp.regress("y ~ " + " + ".join(X), data=ff)
print(ex6_3_ff_ols.summary())

# %% [markdown]
# ## 6.3 Three-year regressions, a year apart (63 windows)
#
# ```r
# for (i in 3:nyear) { t0 <- (i-3)*12 + (1:36); out <- lm(y[t0] ~ xx[t0,]) }
# ```
#
# All 63 × 5 coefficients and their standard errors are compared, named
# `w<window>_<term>`.

# %%
roll = sp.rolling("y ~ " + " + ".join(X), data=ff.reset_index(drop=True), window=36, step=12)
terms = ["Intercept"] + X
b, se, names = [], [], []
for w, (_, row) in enumerate(roll.iterrows(), 1):
    for t in terms:
        b.append(row[t]); se.append(row[f"se_{t}"])
        names.append(f"w{w}_{'cons' if t == 'Intercept' else t}")
ex6_3_ff_rolling = Fit(pd.Series(b, index=names, dtype=float), pd.Series(se, index=names, dtype=float),
                       nobs=len(roll))
print(len(roll), "windows")
print(roll[terms].describe().loc[["mean", "min", "max"]])

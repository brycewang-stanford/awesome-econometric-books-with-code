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
# # Chapter 11 — State-space models and Kalman filter
#
# Tsay, *Analysis of Financial Time Series*, 3rd ed. (Wiley 2010), Chapter 11,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch11.do`](stata/ch11.do).
#
# | Book (R, SsfPack) | StatsPAI | Stata |
# |---|---|---|
# | local trend (local level) model by ML | `sp.dlm("y ~ 1", method="mle")` | `ucm y, model(llevel)` |
#
# **The model (Section 11.1).** y_t = μ_t + e_t, μ_{t+1} = μ_t + η_t, with
# e_t ~ N(0, σ²_e) and η_t ~ N(0, σ²_η), fitted to the logarithm of the
# daily realised volatility of Alcoa stock, January 2, 2003 to May 7, 2004
# (340 days; `aa-3rv.txt`, whose three columns use 5-, 10- and 20-minute
# intraday returns). The book works with the 10-minute series; the 5- and
# 20-minute series are fitted as well. The two variances maximise the
# Kalman-filter likelihood with a diffuse initial level. StatsPAI reports no
# standard errors for them, so the estimates are compared as numbers.
#
# **Not covered.** The filtered and smoothed states and their plots; the
# missing-value and forecasting illustrations; the time-varying-coefficient
# CAPM and the ARMA models in state-space form of Sections 11.3–11.4
# (`sp.statespace` could fit them, but they use data files the book does not
# list for these sections).
#
# Chapter 11 has no code on the book's page
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from af_data import read
from affit import scalars

PARITY_NOTES = {}

# %% [markdown]
# ## 11.1 — Local trend model of the log realised volatility of Alcoa

# %%
rv = read("aa-3rv")
for c in ["rv10", "rv5", "rv20"]:
    d = pd.DataFrame({"y": np.log(rv[c])})
    m = sp.dlm("y ~ 1", data=d, method="mle")
    globals()[f"sec11_1_llevel_{c}"] = scalars(
        var_obs=float(m.variances.loc["obs", "estimate"]),
        var_level=float(m.variances.loc["state:Intercept", "estimate"]))
    print(c, globals()[f"sec11_1_llevel_{c}"])

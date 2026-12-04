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
# # Chapter 7 — Multivariate statistical models
#
# Ruppert & Matteson, *SDAFE* 2e, Chapter 7 (`multivariate.R`), with
# StatsPAI. Stata reference: [`stata/ch07.do`](stata/ch07.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `cor(X)` | `sp.pwcorr` | `correlate` |
# | `cov(X)` | `DataFrame.cov` (no StatsPAI function) | `correlate, covariance` |
#
# **Not covered.** The multivariate-t fits (`cov.trob` and the
# `optim` maximum likelihood of `mnormt`): neither StatsPAI nor
# Stata has a multivariate-t estimator. The bootstrap of the t fit uses R's
# random numbers.
#
# Original code for this chapter: [`multivariate.R`](original/multivariate.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from sd_data import frame
from sdfit import scalars


def matrix_terms(m, prefix):
    """The lower triangle (with the diagonal) of a square table."""
    cols = list(m.columns)
    return {f"{prefix}_{a}_{b}": m.loc[a, b] for i, a in enumerate(cols) for b in cols[:i + 1]}


# %% [markdown]
# ## Daily returns of GE, IBM, Mobil and the CRSP index (CRSPday)

# %%
crsp = frame("CRSPday")[["ge", "ibm", "mobil", "crsp"]]
ex7_1_crsp = scalars(**matrix_terms(crsp.cov(), "cov"), **matrix_terms(sp.pwcorr(crsp, output="dataframe"), "cor"))
ex7_1_crsp

# %% [markdown]
# ## Berndt's monthly returns: CITCRP, CONED, CONTIL, DATGEN

# %%
berndt = frame("berndtInvest")[["CITCRP", "CONED", "CONTIL", "DATGEN"]]
ex7_2_berndt = scalars(**matrix_terms(berndt.cov(), "cov"), **matrix_terms(sp.pwcorr(berndt, output="dataframe"), "cor"))
ex7_2_berndt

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
# # Chapter 27 — Missing Data and Imputation
#
# Cameron and Trivedi, *Microeconometrics: Methods and Applications*
# (2005), Section 27.8 (`mma27p1milinear.do`, `mma27p3milogit.do`; the
# multiple imputations of `mma27p2milinear.sas` and `mma27p4milogit.sas`),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference run [`stata/ch27.do`](stata/ch27.do).
#
# Generated data, $N = 1000$: $y = 1 + x_1 + x_2 + u$ (linear model, Tables
# 27.2–27.4) and $y = 1(1 + x_1 + x_2 + u \le 0)$ with a logistic $u$ (logit
# model, Tables 27.5–27.6), $(x_1, x_2)$ bivariate normal with correlation
# 0.64 (cases 1, 2) or 0.36 (cases 3, 4), and 10% (cases 1, 3) or 25%
# (cases 2, 4) of each regressor missing completely at random. The authors
# publish the four data sets with the missing values (`mma27linear1-4.asc`,
# `mma27logit1-4.asc`), not the complete data (drawn by Stata's `drawnorm`),
# so the first column of the tables (no data missing) is not reproduced.
#
# Columns: listwise deletion, mean imputation, and multiple imputation
# (ten imputations, as the book's SAS `PROC MI`). The imputations are drawn
# by `sp.mice` (Bayesian linear regression, `method="norm"`, in place of
# SAS's MCMC data augmentation) and written to the data cache, so that
# Stata's `mi estimate` pools the same ten data sets: the comparison checks
# Rubin's rules, not the random draws.
#
# Original code for this chapter:
# [`mma27p1milinear.do`](original/mma27p1milinear.do),
# [`mma27p2milinear.sas`](original/mma27p2milinear.sas),
# [`mma27p3milogit.do`](original/mma27p3milogit.do) and
# [`mma27p4milogit.sas`](original/mma27p4milogit.sas)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from mma_data import CACHE, read
from mmafit import Fit

warnings.simplefilter("ignore")

COLS = ["y", "x1missing", "x2missing"]
F = "y ~ x1missing + x2missing"
data = {(kind, k): read(f"mma27{kind}{k}.asc", names=COLS) for kind in ("linear", "logit") for k in range(1, 5)}
print(pd.DataFrame({f"{kind}{k}": d.isna().mean() for (kind, k), d in data.items()}).round(3))

# %% [markdown]
# ## Tables 27.2–27.6 — listwise deletion, mean imputation, multiple imputation

# %%
rows = {}
for (kind, k), d in data.items():
    fit = sp.regress if kind == "linear" else sp.logit
    lw = fit(F, data=d.dropna())
    mean = fit(F, data=d.fillna(d.mean()))
    imp = sp.mice(d, m=10, method="norm", seed=1401 + k)
    flong = pd.concat([d.assign(m=0)] + [imp.complete(m).assign(m=m + 1) for m in range(10)])
    flong.assign(obs=np.tile(np.arange(1, len(d) + 1), 11)).to_csv(
        CACHE / f"mi_ch27_{kind}{k}.csv", index=False, float_format="%.17g")
    mi = sp.mi_estimate(imp, fit, formula=F)
    mi = Fit(pd.Series(mi.params), pd.Series(mi.std_errors), len(d))
    for lab, res in (("listwise", lw), ("meanimpute", mean), ("mi", mi)):
        globals()[f"sec27_8_{kind}{k}_{lab}"] = res
        rows[(kind, k, lab)] = pd.concat([res.params, res.std_errors], keys=["b", "se"])
print(pd.DataFrame(rows).T.round(3))

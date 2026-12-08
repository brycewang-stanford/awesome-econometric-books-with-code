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
# # Chapter 9 — Basic tools of multivariate matching (and Table 11.1)
#
# Rosenbaum, *Design of Observational Studies* (2nd ed., 2020), Tables 9.5
# and 9.6 and, from Chapter 11 (fine balance), Table 11.1: the distance
# matrices from which the 21 welders of Costa et al. are matched to 26
# controls, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch09.do`](stata/ch09.do), with the distances in
# Mata ([`stata/dosdist.do`](stata/dosdist.do)).
#
# | Book (R, DOS2) | Here | Stata 18 reference |
# |---|---|---|
# | `glm(z ~ age + aa + smoker, family=binomial)` | `sp.logit` | `logit z age aa smoker` |
# | `mahal(z, x)` (Table 9.5) | NumPy (`dosfit.mahal`) | Mata |
# | `smahal(z, x)` (Table 9.6) | StatsPAI's rank-based Mahalanobis distance (`statspai.matching.two_criteria.rank_mahalanobis`, not exported) | Mata |
# | `addcaliper(dmat, z, p, caliper=.5)` | NumPy (`dosfit.addcaliper`) | Mata |
# | `addalmostexact(dmat, z, smoker, mult=10)` | NumPy | Mata |
# | `fine(dmat, z, aa, mult=1)` (Table 11.1) | NumPy | Mata |
#
# **StatsPAI and these tables.** StatsPAI's matching functions build such
# distances internally but export none of them. Its rank-based Mahalanobis
# distance is the book's `smahal` and is used here from its module; the
# ordinary Mahalanobis distance inside `sp.optimal_match` is a different
# one (the covariance pooled within groups, plus a ridge of 1e-8, and the
# square root), so `mahal`, the caliper and almost-exact penalties and the
# fine-balance expansion are written in NumPy from the book's R code. The
# distances are squared, as R's `mahalanobis()` returns them, and use the
# Moore–Penrose inverse (`MASS::ginv`, Mata `pinv`).
#
# The book prints the first six columns, rounded; all 21 (26 for Table
# 11.1) rows of those columns are compared here.
#
# **Not covered.** The optimal pair match itself (`optmatch::pairmatch` on
# these matrices, inside `\dontrun`): it is a network-flow solution that
# Stata does not compute, and `sp.optimal_match` takes covariates, not a
# distance matrix. The `Inf` versions of the tables (penalties above 20 set
# to infinity) are a display convention.
#
# Original code for this chapter: [`mahal.Rd`](original/man/mahal.Rd),
# [`smahal.Rd`](original/man/smahal.Rd), [`addcaliper.Rd`](original/man/addcaliper.Rd),
# [`addalmostexact.Rd`](original/man/addalmostexact.Rd), [`fine.Rd`](original/man/fine.Rd),
# [`mahal.R`](original/R/mahal.R), [`smahal.R`](original/R/smahal.R),
# [`addcaliper.R`](original/R/addcaliper.R), [`fine.R`](original/R/fine.R),
# [`addalmostexact.R`](original/R/addalmostexact.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from dos_data import read
from dosfit import scalars, matrix_terms, mahal, smahal, addcaliper, addalmostexact, fine

costa = read("costa")
d = pd.DataFrame({
    "z": (costa["welder"].astype(str) == "Y").astype(int),
    "age": costa["age"].astype(float),
    "aa": (costa["race"].astype(str) == "A").astype(int),
    "smoker": (costa["smoker"].astype(str) == "Y").astype(int),
})
X = d[["age", "aa", "smoker"]].to_numpy(dtype=float)
z = d["z"].to_numpy()
print(d["z"].value_counts())

# %% [markdown]
# ## The propensity score
# Stata: `logit z age aa smoker`

# %%
ex9_5_ps = sp.logit("z ~ age + aa + smoker", data=d)
print(ex9_5_ps.summary())
p = np.asarray(ex9_5_ps.predict(d), dtype=float)

# %% [markdown]
# ## Table 9.5 — Mahalanobis distances and the propensity-score caliper

# %%
dm = mahal(z, X)
print(pd.DataFrame(dm[:, :6]).round(2))
ex9_5_mahal = matrix_terms(dm[:, :6])
dmc = addcaliper(dm, z, p, caliper=0.5)
print(pd.DataFrame(dmc[:, :6]).round(2))
ex9_5_caliper = matrix_terms(dmc[:, :6])

# %% [markdown]
# ## Almost-exact matching on smoking (`addalmostexact`, mult = 10)

# %%
dma = addalmostexact(dm, z, d["smoker"].to_numpy(), mult=10)
ex9_5_almostexact = matrix_terms(dma[:, :6])
print(pd.DataFrame(dma[:, :6]).round(2))

# %% [markdown]
# ## Table 9.6 — rank-based Mahalanobis distance, with the caliper

# %%
ds = smahal(z, X)
print(pd.DataFrame(ds[:, :6]).round(2))
ex9_6_smahal = matrix_terms(ds[:, :6])
ex9_6_smahal_caliper = matrix_terms(addcaliper(ds, z, p, caliper=0.5)[:, :6])

# %% [markdown]
# ## Table 11.1 — fine balance on race
# `fine(dmat, z, aa, mult=1)` adds 5 rows ("extras"), one for each control
# that must be discarded so that the matched controls have the treated
# group's racial composition.

# %%
dfine = fine(dmc, z, d["aa"].to_numpy(), mult=1)
print(dfine.shape)
print(pd.DataFrame(dfine[:, :6]).round(2))
ex11_1_fine = matrix_terms(dfine[:, :6])
ex11_1_fine_rows = float(dfine.shape[0])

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
# # Chapter 14 — A matched observational study: Dynarski's college aid data
#
# Rosenbaum, *Design of Observational Studies* (2nd ed., 2020), Chapter 14:
# Dynarski's (2003) natural experiment (the end of Social Security student
# benefits for children of deceased fathers), Tables 14.1–14.4, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch14.do`](stata/ch14.do), with the distances in Mata
# ([`stata/dosdist.do`](stata/dosdist.do)).
#
# | Book (R, DOS2 help page `dynarski`) | Here | Stata 18 reference |
# |---|---|---|
# | `table(zbf)` (Table 14.2) | pandas | `tabulate zb` |
# | `glm(zb ~ Xb$faminc + ... + Xb$female, family=binomial)` | `sp.logit` | `logit zb faminc incmiss black hisp afqtpct edmissm edm female` |
# | `smahal(zb, Xb)` (Table 14.3) | StatsPAI's rank-based Mahalanobis distance (not exported) | Mata |
# | `addcaliper(dmat, zb, p, caliper=.2)` (Table 14.4) | NumPy (`dosfit.addcaliper`) | Mata |
#
# The book prints the top-left 5 × 5 corner of the treated × control
# matrices; the first 5 columns of all treated rows are compared here.
#
# **Not covered.** The 1-to-10 optimal match of Section 14.6 and Table 14.5
# (`optmatch::fullmatch`, inside `\dontrun`): Stata has no optimal
# matching, and `sp.optimal_match` / `sp.full_match` take covariates rather
# than this distance matrix. Figure 14.1 (boxplots) is not reproduced.
#
# Original code for this chapter: [`dynarski.Rd`](original/man/dynarski.Rd),
# [`smahal.R`](original/R/smahal.R), [`addcaliper.R`](original/R/addcaliper.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from dos_data import read
from dosfit import scalars, matrix_terms, smahal, addcaliper

dyn = read("dynarski")
print(dyn.head())          # Table 14.1
xvars = ["faminc", "incmiss", "black", "hisp", "afqtpct", "edmissm", "edm", "female"]

# %% [markdown]
# ## Table 14.2 — father deceased or not
# Stata: `tabulate zb`

# %%
counts = dyn["zb"].value_counts().sort_index()
print(counts)
ex14_2_tab = scalars(not_deceased=counts.loc[0], deceased=counts.loc[1])

# %% [markdown]
# ## Section 14.3 — the propensity score
# Stata: `logit zb faminc incmiss black hisp afqtpct edmissm edm female`

# %%
ex14_3_ps = sp.logit("zb ~ " + " + ".join(xvars), data=dyn)
print(ex14_3_ps.summary())
p = np.asarray(ex14_3_ps.predict(dyn), dtype=float)

# %% [markdown]
# ## Table 14.3 — rank-based Mahalanobis distances

# %%
zb = dyn["zb"].to_numpy()
dmat = smahal(zb, dyn[xvars].to_numpy(dtype=float))
print(dmat.shape)
print(pd.DataFrame(dmat[:5, :5]).round(2))
ex14_3_smahal = matrix_terms(dmat[:, :5])

# %% [markdown]
# ## Table 14.4 — with a caliper of 0.2 standard deviations on the propensity score

# %%
dcal = addcaliper(dmat, zb, p, caliper=0.2)
print(pd.DataFrame(dcal[:5, :5]).round(2))
ex14_4_caliper = matrix_terms(dcal[:, :5])

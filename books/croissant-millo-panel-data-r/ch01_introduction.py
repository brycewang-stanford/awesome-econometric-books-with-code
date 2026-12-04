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
# # Chapter 1 — Introduction
#
# Croissant and Millo, *Panel Data Econometrics with R*, Chapter 1, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch01.do`](stata/ch01.do). The book's code is in the
# examples of the `pder` package's help pages (here `?Tileries`).
#
# | R (`plm`, `car`, `sandwich`) | StatsPAI | Stata |
# |---|---|---|
# | `plm(...)` (within, the default) | `sp.panel(method="fe")` | `xtreg, fe` |
# | `plm(..., model="pooling")`, `lm(...)` | `sp.regress` | `regress` |
# | `lht(lm, "a + b = 1")` | `sp.test(fit, "a + b = 1")` | `test a + b = 1` |
# | `lht(lm, ..., vcov = vcovHC)` (HC3) | `sp.regress(robust="hc3")` + `sp.test` | `regress, vce(hc3)` + `test` |
# | `lht(plm, ..., vcov = vcovHC)` (Arellano, HC0) | `sp.panel(cluster=)` + `sp.test`, rescaled | `xtreg, fe vce(cluster)` + `test`, rescaled |
#
# Original code for this chapter: [`Ch1.R`](original/Codes/Ch1.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cm_data import read_data
from cmfit import scalars

til = read_data("Tileries")
for v in ("output", "labor", "machine"):
    til["l" + v] = np.log(til[v])
fay = til[til.area == "fayoum"].copy()

# %% [markdown]
# ## Example 1-2 — Within and pooled OLS, Egyptian tileries (Fayoum)
#
# `plm(log(output) ~ log(labor) + machine, Tileries, subset = area == "fayoum")`:
# the within estimator, and the same equation by pooled OLS.

# %%
ex1_2_within = sp.panel(fay, "loutput ~ llabor + machine", entity="id", time="week", method="fe")
ex1_2_pooling = sp.regress("loutput ~ llabor + machine", data=fay)
print(pd.DataFrame({"within": ex1_2_within.params, "se_w": ex1_2_within.std_errors,
                    "pooling": ex1_2_pooling.params, "se_p": ex1_2_pooling.std_errors}))

# %% [markdown]
# ## Example 1-5 — Testing constant returns to scale
#
# `lht(lm.mod, "log(labor) + log(machine) = 1")`, first with the classical
# variance and then with `vcov = vcovHC`, which for an `lm` fit is the HC3
# sandwich.

# %%
ex1_5_ols = sp.regress("loutput ~ llabor + lmachine", data=fay)
ex1_5_lht = sp.test(ex1_5_ols, "llabor + lmachine = 1")
ex1_5_lht_hc3 = sp.test(sp.regress("loutput ~ llabor + lmachine", data=fay, robust="hc3"),
                        "llabor + lmachine = 1")
print(ex1_5_lht["statistic"], ex1_5_lht_hc3["statistic"])

# %% [markdown]
# ## Example 1-6 — The same test after the within estimator
#
# For a `plm` fit `vcovHC` is Arellano's cluster-robust variance with no
# small-sample factor (`type = "HC0"`), and `lht` reports a χ² statistic.
# StatsPAI's clustered variance, like Stata's `xtreg, fe vce(cluster id)`,
# carries `G/(G-1) · (N-1)/(N-K)`; dividing the Wald statistic by that factor
# gives the book's χ² (0.75792).

# %%
ex1_6_within = sp.panel(fay, "loutput ~ llabor + lmachine", entity="id", time="week", method="fe")
fe_cl = sp.panel(fay, "loutput ~ llabor + lmachine", entity="id", time="week", method="fe",
                 cluster="id")
ex1_6_within_cl = fe_cl
wald = sp.test(fe_cl, "llabor + lmachine = 1")
G, N, K = fay.id.nunique(), len(fay), len(fe_cl.params) + 1
c = G / (G - 1) * (N - 1) / (N - K)
ex1_6_lht = scalars(F=wald["statistic"], chi2_hc0=wald["statistic"] * c)
print(ex1_6_lht.params)

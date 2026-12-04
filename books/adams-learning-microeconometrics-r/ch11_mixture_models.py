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
# # Chapter 11 — Mixture Models
#
# Adams, *Learning Microeconometrics with R*, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch11.do`](stata/ch11.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `lm(dlwage ~ deduc, data = xf)` | `sp.regress` | `regress` |
#
# **Not reproduced.** The chapter's estimator, `mixmod_fun`, starts from
# R's `kmeans` and iterates kernel density estimates (`density()`, R's
# default bandwidth, evaluated at the nearest of 512 grid points) — the
# author's own algorithm, with no StatsPAI or Stata counterpart. Its uses
# (the two-signal simulation, the twins' mis-reported schooling in `lm3`
# and `lm4`, and the Card–Krueger restaurant types) are therefore not
# reproduced; the twins regressions that do not depend on it are.
#
# Original code for this chapter:
# [`LMMwR.R`, lines 2503–2724](original/LMMwR.R#L2503-L2724)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
from adm_data import read

# %% [markdown]
# ## 11.4 Twins reports and returns to schooling
#
# R: Ashenfelter and Krueger's twins (`pubtwins.dta`); for the first twin
# of each pair, the within-pair difference in log wages on the difference
# in schooling, then with differences in union coverage, marriage and
# tenure.

# %%
x = read("pubtwins.dta")
xf = x[x["first"].notna()]
sec11_4_lm1 = sp.regress("dlwage ~ deduc", data=xf)
sec11_4_lm2 = sp.regress("dlwage ~ deduc + duncov + dmaried + dtenure", data=xf)
print(sec11_4_lm2.summary())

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
# # Chapter 3 — The WASH Benefits example data
#
# van der Laan et al., *Targeted Learning in R* (tlverse handbook),
# Chapter 3, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch03.do`](stata/ch03.do).
#
# | R (handbook) | StatsPAI | Stata |
# |---|---|---|
# | `skimr::skim(dat)` | `sp.sumstats(d, stats=[...], percentile_method="stata")` | `summarize, detail` |
# | `table(dat$tr)` | `value_counts()` | `tabulate tr` |
#
# **How the numbers compare with the book's.** `skim` prints quartiles by
# R's default rule (type 7, linear interpolation). Here the quartiles use
# Stata's rule (`percentile_method="stata"`), so that both sides compute the
# same number; `sp.sumstats`' default `"linear"` gives `skim`'s values.
#
# **Not covered.** `skim`'s histograms (sparklines).
#
# Original code for this chapter: [`03-data.R`](original/R_code/03-data.R)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd
import statspai as sp
from tlfit import washb, scalars, is_factor

d = washb()
num = [c for c in d.columns if not is_factor(d[c])]

# %% [markdown]
# ## Example 3.1 — `skim(dat)`: the numeric columns
# Stata: `summarize v, detail` for each numeric column; `count if missing(v)`.

# %%
STATS = ["n", "mean", "sd", "min", "p25", "p50", "p75", "max"]
tab = sp.sumstats(d, num, stats=STATS, output="numeric", percentile_method="stata")
vals = {}
for v in num:
    for s, col in zip(STATS, tab.columns):
        vals[f"{v}_{s}"] = tab.loc[v, col]
    vals[f"{v}_miss"] = d[v].isna().sum()
ex3_1 = scalars(**vals)
tab

# %% [markdown]
# ## Example 3.2 — the factors: frequencies
# Stata: `count if tr == "<arm>"` for each level, and the number of levels of
# the other factors.

# %%
vals = {}
for v in [c for c in d.columns if is_factor(d[c])]:
    counts = d[v].value_counts().sort_index()
    vals[f"{v}_nlev"] = len(counts)
    for k, (level, n) in enumerate(counts.items(), start=1):
        vals[f"{v}_{k}"] = n
ex3_2 = scalars(**vals)
d["tr"].value_counts().sort_index()

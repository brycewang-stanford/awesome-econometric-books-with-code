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
# # Chapter 1 — Causality: hey, we have machine learning, so why even bother?
#
# Molak, *Causal Inference and Discovery in Python* (Packt, 2023), Chapter 1,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch01.do`](stata/ch01.do).
#
# | Book (Python) | StatsPAI | Stata |
# |---|---|---|
# | `stats.pearsonr(a, c)` | `sp.pwcorr(df, ["a", "c"], output="dataframe")`; the p-value of the slope in `sp.regress("c ~ a")` (the same t test) | `correlate a c`; `regress c a` |
#
# **The book's numbers.** The notebook draws with NumPy's legacy global
# generator after `np.random.seed(45)`; the same calls in the same order give
# the same data, so the correlation below is the book's 0.9627497625297509.
#
# **Not covered.** The scatter plots.
#
# Original code for this chapter:
# [`Chapter_01.ipynb`](original/Chapter_01.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cdfit import scalars, write_sim

# %% [markdown]
# ## Example 1.1 — Two children of a confounder are correlated (c3–c4)
#
# Stata: `correlate a c` (r) and `regress c a` (the p-value of r).

# %%
np.random.seed(45)
b = np.random.rand(100)
a = b + .1 * np.random.rand(100)
c = b + .3 * np.random.rand(100)
df1 = write_sim("ch01_abc", pd.DataFrame({"a": a, "b": b, "c": c}))

r = sp.pwcorr(df1, ["a", "c"], output="dataframe").loc["a", "c"]
p = sp.regress("c ~ a", data=df1).pvalues["a"]
ex1_1 = scalars(r=r, p=p)
print(ex1_1)
print("book: 0.9627497625297509")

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
# # Chapter 1 — Econometrics: the Keynesian consumption function
#
# Greene, *Econometric Analysis* (8th ed., 2018), Chapter 1, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch01.do`](stata/ch01.do).
#
# Greene's examples are computed in NLOGIT and he publishes no code; the
# sections follow Solomon Negash's R replication of the chapter. The ids
# (`sec1_1`, ...) number the examples of this port, not Greene's example
# numbers.
#
# | R | StatsPAI |
# |---|---|
# | `lm(C ~ X)` | `sp.regress("C ~ X", data=df)` |
#
# **Not covered.** Figure 1.1 and the figure of the average propensity to
# consume are plots.
#
# Original code for this chapter:
# [`chapter01.R`](original/negash-r/chapter01.R)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
from gr_data import read

# %% [markdown]
# ## 1.1 — Aggregate U.S. consumption and income, 2000–2009 (Table F1.1)
#
# Stata: `regress C X`.

# %%
f11 = read("F1.1")
sec1_1 = sp.regress("C ~ X", data=f11)
print(sec1_1.summary())

# %% [markdown]
# ## 1.2 — Is the average propensity to consume falling in income?
#
# Stata: `generate APC = C/X`, `regress APC X`.

# %%
f11["APC"] = f11["C"] / f11["X"]
sec1_2 = sp.regress("APC ~ X", data=f11)
print(sec1_2.summary())

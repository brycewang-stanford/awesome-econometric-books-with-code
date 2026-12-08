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
# # Chapter 2 — The basics of the R programming language
#
# McNulty, *Handbook of Regression Modeling in People Analytics* (2nd ed.),
# Chapter 2, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch02.do`](stata/ch02.do).
#
# The chapter teaches R itself; its only numbers are a summary of the
# `salespeople` data and the mean of a subset.
#
# | Book's code | StatsPAI | Stata |
# |---|---|---|
# | `salespeople[complete.cases(salespeople), ]` | `d.dropna()` | `drop if missing(...)` |
# | `summary(salespeople)` | `sp.sumstats(d, output="numeric")` | `summarize` |
# | `mean(subset(salespeople$sales, subset = salespeople$sales < 500))` | pandas | `summarize sales if sales < 500` |
#
# **Not covered.** The R-language material (vectors, lists, functions,
# pipes, packages) and the plots (`plot`, `hist`, `boxplot`, `ggpairs`).
#
# Original code for this chapter:
# [`basic_r.qmd`, lines 248–505](original/basic_r.qmd#L248-L505)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
from hrpa_data import read
from mpfit import scalars

salespeople = read("salespeople")
print(salespeople.shape, "missing values:", int(salespeople.isna().sum().sum()))
salespeople = salespeople.dropna()          # complete.cases(), line 302
print(salespeople.shape)

# %% [markdown]
# ## `summary(salespeople)` after dropping incomplete rows
#
# Stata: `summarize promoted sales customer_rate performance`.

# %%
s = sp.sumstats(salespeople, vars=["promoted", "sales", "customer_rate", "performance"],
                stats=["mean", "sd", "min", "max"], output="numeric")
print(s)
ex2_2 = scalars(**{f"{stat}_{v}": s.loc[v, col]
                   for v in s.index for stat, col in [("mean", "Mean"), ("sd", "Std. Dev."),
                                                       ("min", "Min"), ("max", "Max")]})

# %% [markdown]
# ## The mean sales of those with sales below 500
#
# ```r
# mean(subset(salespeople$sales, subset = salespeople$sales < 500))
# ```

# %%
ex2_1 = salespeople.loc[salespeople.sales < 500, "sales"].mean()
print(ex2_1)

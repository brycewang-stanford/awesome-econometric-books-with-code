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
# Imai, *Quantitative Social Science: An Introduction* (2017), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The book's R
# code is `INTRO/intro.R` in the author's
# [repository](https://github.com/kosukeimai/qss); Stata reference:
# [`stata/ch01.do`](stata/ch01.do).
#
# Chapter 1 teaches R itself: arithmetic, objects, vectors, functions and
# data files, with the world population of 1950–2010 as the running
# example. The numbers it produces are kept here; the R tutorial lines that
# only print text or classes (`class(sqrt)`, `"instructor"`) are not.
#
# Original code for this chapter: [`INTRO/`](original/INTRO/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from qss_data import fetch
from qssfit import rsumm, scalars, series

# %% [markdown]
# ## 1.3.1 Arithmetic operations
#
# R: `5 + 3`, `5 - 3`, `5 / 3`, `5 ^ 3`, `5 * (10 - 3)`, `sqrt(4)`.

# %%
sec1_3_arith = scalars(add=5 + 3, sub=5 - 3, div=5 / 3, pow=5 ** 3, mul=5 * (10 - 3), sqrt=np.sqrt(4))
print(sec1_3_arith.params)

# %% [markdown]
# ## 1.3.3 Vectors
#
# R: `world.pop <- c(2525779, ...)`, then `world.pop / 1000`,
# `world.pop / world.pop[1]`, and the percentage increase of every decade
# (`pop.increase / world.pop[-7] * 100`).

# %%
world_pop = np.array([2525779, 3026003, 3691173, 4449049, 5320817, 6127700, 6916183], float)
sec1_3_million = series(world_pop / 1000, "m")
sec1_3_rate = series(world_pop / world_pop[0], "r")
percent_increase = (world_pop[1:] - world_pop[:-1]) / world_pop[:-1] * 100
sec1_3_increase = series(percent_increase, "pct")
print(pd.DataFrame({"million": world_pop / 1000, "rate": world_pop / world_pop[0]},
                   index=range(1950, 2011, 10)))
print(np.round(percent_increase, 2))

# %% [markdown]
# ## 1.3.4 Functions
#
# R: `length()`, `min()`, `max()`, `range()`, `mean()`, and the book's own
# function `my.summary()`, which returns the sum, the length and the mean.
# `sp.sumstats` computes these (Stata `summarize`).

# %%
wp = pd.DataFrame({"world_pop": world_pop})
s = sp.sumstats(wp, stats=["n", "sum", "mean", "min", "max"], output="numeric").loc["world_pop"]
sec1_3_functions = scalars(length=s["N"], min=s["Min"], max=s["Max"], mean=s["Mean"], sum=s["Sum"])
z = pd.DataFrame({"z": np.arange(1, 11, dtype=float)})
sz = sp.sumstats(z, stats=["sum", "n", "mean"], output="numeric").loc["z"]
sec1_3_my_summary = scalars(sum=sz["Sum"], length=sz["N"], mean=sz["Mean"])
print(s, sz, sep="\n")

# %% [markdown]
# ## 1.3.5 Data files
#
# R: `UNpop <- read.csv("UNpop.csv")`, then `summary(UNpop)` (minimum,
# quartiles, mean, maximum; R's quantiles interpolate between order
# statistics, `percentile_method="linear"` here) and every other year of the
# population. The CSV file has a space after each comma.

# %%
UNpop = pd.read_csv(fetch("INTRO", "UNpop.csv"), skipinitialspace=True).astype(float)
UNpop.columns = ["year", "world_pop"]
sec1_3_unpop = rsumm(UNpop, ["year", "world_pop"])
print(sp.sumstats(UNpop, percentile_method="linear"))
sec1_3_every_other = series(UNpop["world_pop"].iloc[::2], "y")

# %% [markdown]
# `mean(world.pop)` with an `NA` appended is `NA` in R;
# `mean(world.pop, na.rm = TRUE)` drops it, as `sp.sumstats` (and Stata)
# always do.

# %%
wpna = pd.DataFrame({"world_pop": list(UNpop["world_pop"]) + [np.nan]})
sec1_3_mean_narm = scalars(mean=sp.sumstats(wpna, stats=["mean"], output="numeric").loc["world_pop", "Mean"])
print(sec1_3_mean_narm.params)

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
# # Chapter 2 — Causal inference and experimentation
#
# Gerber and Green, *Field Experiments: Design, Analysis, and
# Interpretation* (2012), Chapter 2 (Table 2.1, the sampling distribution of
# Table 2.2), with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch02.do`](stata/ch02.do).
#
# | R (`ri` package) | StatsPAI / Python | Stata |
# |---|---|---|
# | `colMeans(Ys)` | `sp.sumstats` | `summarize` |
# | `genperms(Z)` (all C(7,2) = 21 assignments) | `ggfit.complete_assignments(7, 2)` | reads the same assignment file |
# | `gendist(Ys, perms)` | difference in means of the schedule under each assignment | `mata` over the assignment file |
#
# **Book's numbers.** The schedule of Table 2.1 is typed in the code, so the
# true ATE (5) and the 21 estimates of Table 2.2 are reproduced exactly.
#
# **Not covered.** `HowToRandomize_7treat2.R` draws two villages with R's
# `rnorm` and `set.seed(1234567)`; R's random numbers cannot be drawn in
# Python, so the method is shown with NumPy's generator and not compared.
# The histogram of `dispdist` is a plot.
#
# Original code for this chapter:
# [`GerberGreenBook_Chapter2_Simulation_7_treat_2_Table_2_1.R`](original/GerberGreenBook_Chapter2_Simulation_7_treat_2_Table_2_1.R),
# [`GerberGreenBook_Chapter2_HowToRandomize_7treat2.R`](original/GerberGreenBook_Chapter2_HowToRandomize_7treat2.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from ffe_data import read
from ggfit import complete_assignments, scalars, write_matrix

# %% [markdown]
# ## Table 2.1 — potential outcomes of seven villages
#
# ```r
# Y0 <- c(10,15,20,20,10,15,15); Y1 <- c(15,15,30,15,20,15,30)
# colMeans(Ys)
# ```
#
# Stata: `summarize Y0 Y1 te`.

# %%
tab21 = pd.DataFrame({"Y0": [10, 15, 20, 20, 10, 15, 15], "Y1": [15, 15, 30, 15, 20, 15, 30]})
tab21["te"] = tab21.Y1 - tab21.Y0
print(read("GerberGreenBook_Chapter2_Table_2_1.csv"))       # the authors' copy of the table
m = sp.sumstats(tab21, vars=["Y0", "Y1", "te"], stats=["mean"], output="dataframe")
print(m)
ex2_1_ate = scalars(mean_Y0=tab21.Y0.mean(), mean_Y1=tab21.Y1.mean(), ate=tab21.te.mean())
print(ex2_1_ate)

# %% [markdown]
# ## Table 2.2 — the sampling distribution of the difference in means
#
# ```r
# Z <- c(rep(1,2),rep(0,5)); perms <- genperms(Z)          # 21 assignments
# truedist <- gendist(Ys,perms,prob=probs); table(truedist)
# ```
#
# Every one of the C(7, 2) = 21 assignments is enumerated; under each the
# estimate is mean(Y1 of the treated) − mean(Y0 of the controls). The
# assignment matrix is written to the data cache for the Stata run.

# %%
perms = complete_assignments(7, 2)
write_matrix("ch02_perms.csv", perms)
Y0, Y1 = tab21.Y0.to_numpy(float), tab21.Y1.to_numpy(float)
est = np.array([Y1[z == 1].mean() - Y0[z == 0].mean() for z in perms.T])
print(pd.Series(est).value_counts().sort_index())
ex2_2_dist = scalars(n=len(est), mean=est.mean(), sd=est.std(ddof=1), min=est.min(), max=est.max(),
                     share_pos=(est > 0).mean())
print(ex2_2_dist)

# %% [markdown]
# The mean of the 21 estimates is the true ATE of 5: the difference in means
# is unbiased under complete random assignment.
#
# ## How to randomize (`HowToRandomize_7treat2.R`)
#
# The authors order seven standard normal draws and treat the two units with
# the largest; the same method with NumPy's generator (not R's draw, so not
# the book's villages):

# %%
villages = read("GerberGreenBook_Chapter2_HowToRandomize_7treat2.RData")
sel = np.argsort(-np.random.default_rng(1234567).standard_normal(len(villages)))
villages["Tr"] = 0
villages.loc[villages.index[sel[:2]], "Tr"] = 1
print(villages)

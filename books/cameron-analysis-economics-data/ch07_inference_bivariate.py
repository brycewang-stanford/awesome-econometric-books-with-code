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
# # Chapter 7 — Statistical inference for bivariate regression
#
# Cameron, *Analysis of Economics Data* (2022), Chapter 7, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI): confidence
# intervals for the slope, tests of statistical significance, a two-sided
# test of H₀: β = 90, and heteroskedasticity-robust standard errors. The
# Stata reference run is [`stata/ch07.do`](stata/ch07.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `regress price size` | `sp.regress("price ~ size", data=d)` (`.conf_int()`) |
# | `test size = 90` | `sp.test(m, "size = 90")` |
# | `regress price size, vce(robust)` | `sp.regress(..., robust="hc1")` |
# | `ttest size = 90` | `sp.ttest(d, "size", mu=90)` |
#
# The numbers are the book's (Table 7.1: 95% interval for the slope
# (50.84, 96.70); robust standard error 11.33; F = 2.11 and p = 0.158 for
# H₀: β = 90).
#
# **Not covered.** Figure 7.1.
#
# Original code for this chapter: [`aed_ch07.do`](original/stata/aed_ch07.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from aed_data import read
from aedfit import cis, fitstats, scalars, summ, test_dict, tt

# %% [markdown]
# ## 7.1 House price and size (Table 7.1)

# %%
house = read("house")
sec7_1_reg = sp.regress("price ~ size", data=house)
print(sec7_1_reg.summary())
sec7_1_ci = cis(sec7_1_reg)
sec7_1_fit = fitstats(sec7_1_reg)

# %% [markdown]
# ## 7.3 Confidence intervals: the five artificial observations

# %%
art = pd.DataFrame({"x": [1, 2, 3, 4, 5.0], "y": [1, 2, 2, 2, 3.0]})
sec7_3_reg = sp.regress("y ~ x", data=art)
sec7_3_ci = cis(sec7_3_reg)

# %% [markdown]
# ## 7.5 Two-sided test of H₀: β = 90
#
# F(1, 27) = t², and the t statistic by hand.

# %%
r = sp.test(sec7_1_reg, "size = 90")
print(r)
sec7_5_test = test_dict(r)
m = sec7_1_reg
t = (m.params["size"] - 90) / m.std_errors["size"]
sec7_5_t = scalars(t=t)

# %% [markdown]
# ## 7.6 One-sided tests
#
# The book halves the two-sided p-value. Its do-file then runs
# `ttest size = 90`, which tests the *mean house size* against 90 (not the
# slope); it is reproduced as written.

# %%
sec7_6_ttest = tt(sp.ttest(house, "size", mu=90))

# %% [markdown]
# ## 7.7 Heteroskedasticity-robust standard errors

# %%
sec7_7_robust = sp.regress("price ~ size", data=house, robust="hc1")
print(sec7_7_robust.summary())
sec7_7_ci = cis(sec7_7_robust)
sec7_7_fit = fitstats(sec7_7_robust)

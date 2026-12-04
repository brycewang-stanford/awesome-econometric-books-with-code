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
# # Chapter 2 — Returns
#
# Ruppert & Matteson, *Statistics and Data Analysis for Financial
# Engineering, with R Examples* (2nd ed., 2015), Chapter 2 (`returns.R`),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch02.do`](stata/ch02.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `cor(x, y)` | `sp.pwcorr` | `correlate` |
#
# Example ids number the analyses of each chapter in the order of the
# book's R script (`ex2_1`, `ex2_2`, ...), not the book's example numbers.
#
# **Not covered.** The simulation of a random walk hitting a barrier (R's
# random numbers) and the plots.
#
# Original code for this chapter: [`returns.R`](original/returns.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from sd_data import frame
from sdfit import scalars

# %% [markdown]
# ## Daily net returns of GM, Ford, Microsoft and Merck (Stock_Bond.csv)

# %%
sb = frame("Stock_Bond")
ret = pd.DataFrame({k: sb[k + "_AC"].to_numpy()[1:] / sb[k + "_AC"].to_numpy()[:-1] - 1
                    for k in ["GM", "F", "MSFT", "MRK"]})
c = sp.pwcorr(ret, output="dataframe")
ex2_1_cor = scalars(gm_f=c.loc["GM", "F"], msft_mrk=c.loc["MSFT", "MRK"])
ex2_1_cor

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
# # Foundations, Section 2 — The Sharp RD Design
#
# Matias Cattaneo, Nicolás Idrobo and Rocío Titiunik, *A Practical
# Introduction to Regression Discontinuity Designs: Foundations* (Cambridge
# Elements, 2020), Section 2, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch02.do`](stata/ch02.do) runs the authors' Stata code
# (`CIT_2020_CUP_polecon.do`); [`parity/PARITY.md`](parity/PARITY.md)
# compares the two.
#
# Data: Meyersson (2014), *Econometrica*: Turkish municipalities in the 1994
# mayoral elections. The score `X` is the Islamic party's margin of victory,
# the treatment `T` an Islamic mayor, the outcome `Y` the share of women aged
# 15–20 who completed high school by 2000.
#
# Original code for this chapter:
# [`CIT_2020_CUP_polecon.do`](original/CIT_2020_CUP/CIT_2020_CUP_polecon.do),
# [`CIT_2020_CUP_polecon.py`](original/CIT_2020_CUP/CIT_2020_CUP_polecon.py)
# and [`CIT_2020_CUP_polecon.R`](original/CIT_2020_CUP/CIT_2020_CUP_polecon.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import statspai as sp
from cit_data import read_data
from rdfit import plot, summ

df = read_data("polecon")

# %% [markdown]
# ## Figure 3a — Raw comparison of means
#
# 2,500 evenly spaced bins on the left and 500 on the right, with a flat
# (`p = 0`) fit on each side:
# ```stata
# rdplot Y X, nbins(2500 500) p(0)
# ```

# %%
fig, ax = sp.rdplot(df, y="Y", x="X", nbins=(2500, 500), p=0,
                    x_label="Islamic Margin of Victory",
                    y_label="Female High School Percentage")
sec2_3_figa = plot(fig)
plt.show()

# %% [markdown]
# ## Figure 3b — Local comparison of means
#
# The same bins within 50 points of the cutoff, with a fourth-order
# polynomial on each side:
# ```stata
# rdplot Y X if abs(X) <= 50, nbins(2500 500) p(4)
# ```

# %%
fig, ax = sp.rdplot(df[df.X.abs() <= 50], y="Y", x="X", nbins=(2500, 500), p=4,
                    x_label="Islamic Margin of Victory",
                    y_label="Female High School Percentage")
sec2_3_figb = plot(fig)
plt.show()

# %% [markdown]
# ## Table 1 — Descriptive statistics
#
# ```stata
# summarize Y X T hischshr1520m vshr_islam1994 partycount lpop1994 ///
#     ageshr19 ageshr60 sexr shhs merkezi merkezp subbuyuk, detail
# ```
# `percentile_method="stata"` gives Stata's percentiles (the mean of two
# order statistics when `N p / 100` is an integer).

# %%
sumvars = ["Y", "X", "T", "hischshr1520m", "vshr_islam1994", "partycount", "lpop1994",
           "ageshr19", "ageshr60", "sexr", "shhs", "merkezi", "merkezp", "subbuyuk"]
print(sp.sumstats(df, vars=sumvars, stats=["mean", "p50", "sd", "min", "max", "n"],
                  percentile_method="stata"))
sec2_1_tab = summ(df, sumvars)

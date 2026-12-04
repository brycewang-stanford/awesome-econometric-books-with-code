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
# # Chapter 4 — Exploratory data analysis
#
# Ruppert & Matteson, *SDAFE* 2e, Chapter 4 (`EDA.R`), with StatsPAI.
# Stata reference: [`stata/ch04.do`](stata/ch04.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `shapiro.test` | `sp.swilk` | `swilk` |
# | `mean`, `median`, `sd` | `sp.sumstats` | `summarize, detail` |
#
# **Not covered.** Normal and t probability plots, kernel density
# estimates and the Box–Cox exploration of the risk-free rate (plots), the
# McDonald's prices (`MCD_PriceDaily.csv` is not in the book's data
# archive).
#
# Original code for this chapter: [`EDA.R`](original/EDA.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from sd_data import frame
from sdfit import scalars

PARITY_NOTES = {
    k: "sp.swilk agrees with R's shapiro.test (Royston's 1995 algorithm, the book's numbers) to 1e-10; Stata's "
       "swilk approximates the Shapiro-Wilk coefficients differently, so W differs in the fifth digit at "
       "n = 1859 and 2000"
    for k in ["ex4_1_swilk", "ex4_2_ford"]
}

# %% [markdown]
# ## Shapiro–Wilk tests of the daily log returns of four European indices

# %%
eu = frame("EuStockMarkets")
logR = np.log(eu).diff().dropna()
sw = sp.swilk(logR)
ex4_1_swilk = scalars(**{f"{s}_{k}": sw.loc[k, c] for k in logR.columns for s, c in (("W", "W"), ("p", "pvalue"))})
ex4_1_swilk

# %% [markdown]
# ## Ford daily returns: mean, median, standard deviation and Shapiro–Wilk

# %%
ford = frame("ford")
s = sp.sumstats(ford, vars=["FORD"], output="numeric", stats=["mean", "p50", "sd"])
sw = sp.swilk(ford[["FORD"]])
ex4_2_ford = scalars(mean=s.loc["FORD", "Mean"], median=s.loc["FORD", "Median"], sd=s.loc["FORD", "Std. Dev."],
                     W=sw.loc["FORD", "W"], p=sw.loc["FORD", "pvalue"])
ex4_2_ford

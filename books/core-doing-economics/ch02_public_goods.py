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
# # Project 2 — Collecting and analysing data from experiments
#
# CORE Econ, *Doing Economics*, Empirical Project 2, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch02.do`](stata/ch02.do).
#
# Average contributions in the public-goods game of Herrmann, Thöni and
# Gächter (2008), by period, in 16 cities, without and with punishment.
# Part 2.2: the mean, standard deviation, variance, minimum, maximum and
# range across cities in each period, and t-tests of the period-1
# difference between the two treatments.
#
# Original code for this chapter:
# [`empirical_project_2.ipynb`](original/empirical_project_2.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import ce_data
from cefit import Fit, test

raw = pd.read_excel(ce_data.path("Public-goods-experimental-data.xlsx"),
                    usecols="A:Q", header=1, index_col="Period")
data_n = raw.iloc[:10, :].astype("double")
data_p = raw.iloc[14:24, :].astype("double")
data_n.index = data_p.index = range(1, 11)
data_n.head()

# %% [markdown]
# ## 2.2 Describing the data
#
# Summary statistics of each period across the 16 cities: with the periods
# as variables, `sp.sumstats` gives the mean, standard deviation, minimum
# and maximum; the variance and the range follow.

# %%
def by_period(data: pd.DataFrame) -> tuple[pd.DataFrame, Fit]:
    wide = data.T.rename(columns=lambda p: f"p{p}")
    s = sp.sumstats(wide, vars=list(wide.columns), stats=["mean", "sd", "min", "max"],
                    output="numeric")
    s = s.rename(columns={"Mean": "mean", "Std. Dev.": "sd", "Min": "min", "Max": "max"})
    s["var"] = s["sd"] ** 2
    s["range"] = s["max"] - s["min"]
    s = s[["mean", "sd", "var", "min", "max", "range"]].astype(float)
    b = pd.Series({f"{c}{j}": s[c].iloc[j - 1] for c in s.columns for j in range(1, 11)})
    return s, Fit(b, pd.Series(0.0, index=b.index))


summ_n, sec2_2_summ_n = by_period(data_n)
summ_p, sec2_2_summ_p = by_period(data_p)
summ_n.loc[["p1", "p10"]].round(2), summ_p.loc[["p1", "p10"]].round(2)

# %% [markdown]
# Period 1, without against with punishment, across the 16 cities: a
# two-sample t-test (equal variances, which is what pingouin uses when the
# two groups are the same size) and a paired t-test.

# %%
p1 = pd.DataFrame({"n": data_n.loc[1], "p": data_p.loc[1]})
sec2_2_ttest = test(sp.ttest(p1, "n", other="p", paired=False))
sec2_2_ttest_paired = test(sp.ttest(p1, "n", other="p", paired=True))
sec2_2_ttest.params, sec2_2_ttest_paired.params

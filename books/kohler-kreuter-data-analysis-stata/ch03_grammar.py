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
# # Chapter 3 — The grammar of Stata
#
# Kohler, Kreuter and Haensch, *Data Analysis Using Stata*, 4th edition,
# Chapter 3, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The numbers of the chapter's grammar section: the `if` qualifier, the
# `by` prefix and the four kinds of weights, with the book's small data sets
# `freqwe.dta` (one row per year of birth and the number of respondents born
# in it) and `analwe.dta` (the mean year of birth of each state and the
# number of respondents behind it). The Stata reference run is
# [`stata/ch03.do`](stata/ch03.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `summarize x [aweight=w]` | `sp.sumstats(d, vars=["x"], weights="w")` |
# | `summarize x [fweight=n]` | `sp.sumstats` on the rows expanded `n` times (no frequency weights in `sp.sumstats`) |
# | `mean x [pweight=w]` | `sp.survey.svymean("x", sp.svydesign(d, weights="w"))` |
#
# The book's code has no do-file for this chapter; the two data sets are
# built by [`crfreqwe.do`](original/daus4/crfreqwe.do) and
# [`cranalwe.do`](original/daus4/cranalwe.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from daus_data import read
from kkfit import Fit, detail, scalars, summ

# %%
data1 = read("data1")
# Stata: summarize ybirth
sec3_1_ybirth = summ(data1, ["ybirth"])
# Stata: by sex: summarize ybirth
by = {}
for s in (1, 2):
    r = detail(data1[data1["sex"] == s], "ybirth")
    by |= {f"N{s}": r["N"], f"mean{s}": r["mean"], f"sd{s}": r["sd"]}
sec3_1_by = scalars(**by)
print(sp.sumstats(data1, vars=["ybirth"], by="sex"))
# Stata: summarize ybirth if edu == 4 & sex == 2
sec3_1_if = summ(data1[(data1["edu"] == 4) & (data1["sex"] == 2)], ["ybirth"])

# %% [markdown]
# ## Frequency weights
#
# `summarize ybirth [fweight=n]` treats each row of `freqwe` as `n`
# identical respondents: N is the number of respondents (4,875), not of
# rows. `sp.sumstats` takes only analytic weights, which give the same mean
# but another N and standard deviation, so the rows are expanded first
# (`expand n` in Stata).

# %%
freqwe = read("freqwe")
expanded = freqwe.loc[freqwe.index.repeat(freqwe["n"].astype(int))]
r = detail(expanded, "ybirth")
sec3_2_fw = scalars(N=r["N"], sum_w=freqwe["n"].sum(), mean=r["mean"], sd=r["sd"])
print(pd.Series(r).round(3))
# Stata: summarize ybirth  (unweighted: 81 years of birth)
r = detail(freqwe, "ybirth")
sec3_2_unweighted = scalars(N=r["N"], mean=r["mean"], sd=r["sd"])

# %% [markdown]
# ## Analytic weights
#
# Each row of `analwe` is the mean year of birth of a state; `[aweight=n]`
# weights it by the number of respondents behind the mean.

# %%
analwe = read("analwe")
r = detail(analwe, "ybirth", weights="n")
sec3_3_aw = scalars(N=r["N"], sum_w=analwe["n"].sum(), mean=r["mean"], sd=r["sd"])
print(sp.sumstats(analwe, vars=["ybirth"], weights="n"))

# %% [markdown]
# ## Sampling weights
#
# `xweights` are the cross-sectional weights of the GSOEP. With
# `[aweight=]` they change the mean; `mean ybirth [pweight=xweights]` also
# gives its design-based (linearised) standard error, here a survey design
# with weights only.

# %%
r = detail(data1, "ybirth", weights="xweights")
sec3_4_aw_x = scalars(N=r["N"], mean=r["mean"], sd=r["sd"])
# Stata: mean ybirth [pweight=xweights]
des = sp.svydesign(data1[data1["xweights"].notna()], weights="xweights")
pw = sp.survey.svymean("ybirth", des)
print(pw.summary() if hasattr(pw, "summary") else pw)
sec3_4_pw = Fit(pd.Series({"ybirth": float(pw.estimate.iloc[0])}),
                pd.Series({"ybirth": float(pw.std_error.iloc[0])}), int(data1["xweights"].notna().sum()))

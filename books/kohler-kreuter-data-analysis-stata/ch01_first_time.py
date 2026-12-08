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
# # Chapter 1 — The first time
#
# Kohler, Kreuter and Haensch, *Data Analysis Using Stata*, 4th edition,
# Chapter 1, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The chapter is a first session: summarize income, compare men and women,
# tabulate employment status by sex and run a first regression. The Stata
# reference run is [`stata/ch01.do`](stata/ch01.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `summarize x` [`if`] | `sp.sumstats(d, vars=["x"])` |
# | `summarize x, detail` | `sp.sumstats(..., stats=[...], percentile_method="stata")` |
# | `by g: summarize x` | `sp.sumstats(d, vars=["x"], by="g")` |
# | `tabulate a b` | `sp.tab(d, "a", "b")` |
# | `regress y x i.f` | `sp.regress("y ~ x + C(f)", data=d)` |
#
# **Not covered.** `describe`, `list`, `dir`, `search`, `help` and the box
# plot (`graph box`) have nothing to compare.
#
# Original code for this chapter: [`an1cmdkkh.do`](original/daus4/an1cmdkkh.do),
# [`an1kkh.do`](original/daus4/an1kkh.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from daus_data import read
from kkfit import detail, ordered, scalars, summ

# %% [markdown]
# ## Describing income
#
# `use data1` (a 2020 extract of the German Socio-Economic Panel, 4,875
# respondents), `drop ymove - xweights`, then `summarize`. Stata's missing
# codes `.a`–`.d` are read as NaN.

# %%
data1 = read("data1")
data1 = data1.loc[:, :"rel2head"].join(data1.loc[:, "hhtyp":"pic"]).join(data1.loc[:, "lsat":"wor12"])
# Stata: summarize income
sec1_1_summ = summ(data1, ["income"])
print(sp.sumstats(data1, vars=["income"]))
# Stata: summarize   (the numeric variables of the first block)
first = ["ybirth", "sex", "mar", "edu", "yedu", "voc", "emp", "egp", "income", "hhinc", "hhsize"]
sec1_1_summ_all = summ(data1, first)
print(sp.sumstats(data1, vars=first, stats=["n", "mean", "sd", "min", "max"]))
# Stata: summarize income if sex == 1 / if sex == 2
sec1_1_men = summ(data1[data1["sex"] == 1], ["income"])
sec1_1_women = summ(data1[data1["sex"] == 2], ["income"])

# %% [markdown]
# Zero incomes are coded as missing (`mvdecode income, mv(0=.c)`), then
# income is described by sex and in detail.

# %%
data1.loc[data1["income"] == 0, "income"] = np.nan
# Stata: sort sex; by sex: summarize income
print(sp.sumstats(data1, vars=["income"], by="sex", stats=["n", "mean", "sd", "min", "max"]))
by = {}
for s in (1, 2):
    r = detail(data1[data1["sex"] == s], "income")
    by |= {f"N{s}": r["N"], f"mean{s}": r["mean"], f"sd{s}": r["sd"], f"min{s}": r["min"],
           f"max{s}": r["max"]}
sec1_2_bysex = scalars(**by)

# %%
# Stata: summarize income, detail
r = detail(data1, "income")
sec1_2_detail = scalars(**{k: r[k] for k in ["N", "mean", "sd", "var", "skewness", "kurtosis", "p1", "p5",
                                              "p10", "p25", "p50", "p75", "p90", "p95", "p99", "sum"]})
print(pd.Series(r).round(2))

# %%
# Stata: by sex: summarize income if edu == 4, detail
out = {}
for s in (1, 2):
    r = detail(data1[(data1["sex"] == s) & (data1["edu"] == 4)], "income")
    out |= {f"N{s}": r["N"], f"mean{s}": r["mean"], f"sd{s}": r["sd"], f"p25_{s}": r["p25"],
            f"p50_{s}": r["p50"], f"p75_{s}": r["p75"], f"skew{s}": r["skewness"], f"kurt{s}": r["kurtosis"]}
sec1_2_detail_edu4 = scalars(**out)

# %% [markdown]
# ## Tables

# %%
# Stata: tabulate sex
t = sp.tab(data1, "sex", output="dataframe", test=False)
print(t)
sec1_3_tab_sex = scalars(male=t.loc[1, "Freq"], female=t.loc[2, "Freq"])

# %%
# Stata: tabulate emp sex, chi2
t = sp.tab(data1, "emp", "sex", output="dataframe")
print(t)
sec1_3_tab_emp_sex = scalars(**{f"n{int(e)}_{s}": t.loc[e, s] for e in (1, 2, 4, 5) for s in (1, 2)})
test = t.attrs["test"]
sec1_3_tab_emp_sex_chi2 = scalars(chi2=test["chi2"], p=test["pvalue"], N=test["n"])

# %% [markdown]
# ## The first regression
#
# `men` is a dummy for men; `emp3` merges the employment status into full
# time, part time and irregular (the not employed drop out).

# %%
data1["men"] = (data1["sex"] == 1).astype(float).where(data1["sex"].notna())
data1["emp3"] = data1["emp"].where(data1["emp"] <= 2)
data1.loc[data1["emp"] == 4, "emp3"] = 3
# Stata: regress income men i.emp3
m = sp.regress("income ~ men + C(emp3)", data=data1)
print(m.summary())
sec1_4_reg = ordered(m, "men", "C(emp3)")

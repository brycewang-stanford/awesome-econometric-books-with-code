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
# # Chapter 2 — Working with do-files
#
# Kohler, Kreuter and Haensch, *Data Analysis Using Stata*, 4th edition,
# Chapter 2, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The chapter turns the first session into the do-file `an2kkh.do`: income
# inequality between men and women, controlling for employment status and
# then for an interaction of sex and (centred) age. The Stata reference run
# is [`stata/ch02.do`](stata/ch02.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `tabulate a b, column nofreq` | `sp.tab(d, "a", "b", normalize="columns")` |
# | `center age if ...` (SSC) | pandas: `age - mean(age)` over the sample |
# | `regress y i.f c.a##c.b` | `sp.regress("y ~ C(f) + a * b", data=d)` |
#
# **Not covered.** `log using`, `version` and the comments of the do-file.
#
# Original code for this chapter: [`an2kkh.do`](original/daus4/an2kkh.do),
# [`an2_0kkh.do`](original/daus4/an2_0kkh.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from daus_data import read
from kkfit import detail, ordered, scalars

# %%
data1 = read("data1")
# Stata: summarize income
r = detail(data1, "income")
sec2_1_summ = scalars(N=r["N"], mean=r["mean"], sd=r["sd"])
# Stata: mvdecode income, mv(0=.c); summarize income, detail
data1.loc[data1["income"] == 0, "income"] = np.nan
r = detail(data1, "income")
sec2_1_detail = scalars(N=r["N"], mean=r["mean"], sd=r["sd"], p50=r["p50"], skewness=r["skewness"])

# %% [markdown]
# Women work part time far more often than men (note 3 of the do-file).

# %%
# Stata: tabulate emp sex, column nofreq
t = sp.tab(data1, "emp", "sex", output="dataframe", normalize="columns", test=False)
print(t)
counts = sp.tab(data1, "emp", "sex", output="dataframe", test=False)
pct = 100 * counts.loc[[1, 2, 4, 5], [1, 2]] / counts.loc["Total", [1, 2]]
sec2_2_colpct = scalars(**{f"pct{e}_{s}": pct.loc[e, s] for e in (1, 2, 4, 5) for s in (1, 2)})

# %%
# Stata: generate men = sex == 1; generate emp3 = emp if emp != 5; regress income men i.emp3
data1["men"] = (data1["sex"] == 1).astype(float)
data1["emp3"] = data1["emp"].where(data1["emp"] != 5)
m1 = sp.regress("income ~ men + C(emp3)", data=data1)
print(m1.summary())
sec2_3_reg1 = ordered(m1, "men", "C(emp3)")

# %% [markdown]
# Age is centred at its mean among respondents with income and employment
# status (`center age if !mi(income,emp)`, the SSC command `center`).

# %%
data1["age"] = 2020 - data1["ybirth"]
keep = data1["income"].notna() & data1["emp"].notna()
sec2_4_meanage = data1.loc[keep, "age"].mean()
data1["c_age"] = (data1["age"] - sec2_4_meanage).where(keep)
# Stata: regress income i.emp c.men##c.c_age
m2 = sp.regress("income ~ C(emp) + men * c_age", data=data1)
print(m2.summary())
sec2_4_reg2 = ordered(m2, "C(emp)", "men", "c_age", "men:c_age")

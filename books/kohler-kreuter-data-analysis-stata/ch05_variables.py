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
# # Chapter 5 — Creating and changing variables
#
# Kohler, Kreuter and Haensch, *Data Analysis Using Stata*, 4th edition,
# Chapter 5, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# `generate`, `replace` and `recode` are plain pandas; the `egen` functions
# are `sp.egen`, which follows Stata's rules for missing values, groups and
# ties. Each new variable is checked through its `summarize` line. The Stata
# reference run is [`stata/ch05.do`](stata/ch05.do).
#
# | Stata | StatsPAI / pandas |
# |---|---|
# | `generate`, `replace`, `recode` | pandas |
# | `egen v = fcn(x), by(g)` | `sp.egen(d, "fcn", "x", by="g")` |
# | `egen v = rowmean(x1-x9)`, `anycount(...), values(1)` | `sp.egen(d, "rowmean", [...])`, `sp.egen(d, "anycount", [...], values=[1])` |
# | `egen v = cut(x), group(4)` / `at(...)` | `sp.egen(d, "cut", "x", n_groups=4)` / `at=[...]` |
#
# **Not covered.** String functions, dates and labels (no numbers to check).
#
# The book has no do-file for this chapter
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from daus_data import read
from kkfit import f32, summ

data1 = read("data1")
data1.loc[data1["income"] == 0, "income"] = np.nan

# %% [markdown]
# ## `generate`, `replace` and `recode`
#
# Variables made by `generate` without `double` are stored by Stata in
# single precision; `f32` does the same here.

# %%
d = data1
d["age"] = 2020 - d["ybirth"]
d["lnincome"] = np.log(d["income"])                                   # generate double
d["men"] = (d["sex"] == 1).astype(float).where(d["sex"].notna())
d["incmen"] = d["income"] * d["men"]
# Stata: recode edu (1 = 1) (2 = 2) (3 4 = 3) (5 = 4), generate(edu4)
d["edu4"] = d["edu"].replace({3: 3, 4: 3, 5: 4})
d["agegroup"] = np.select([d["age"] < 30, d["age"].between(30, 59), d["age"] >= 60], [1, 2, 3], np.nan)
d["rentsq"] = (d["rent"] / d["size"]).where(d["rent"] > 0)
sec5_1_gen = summ(d, ["age", "lnincome", "men", "incmen", "edu4", "agegroup", "rentsq"])

# %% [markdown]
# ## `egen`

# %%
wor = [f"wor{j:02d}" for j in range(1, 13)]
eqp = list(d.loc[:, "eqpbas":"eqpnrj"].columns)
new = {
    "hhmeaninc": sp.egen(d, "mean", "income", by="hid2020"),
    "hhn": sp.egen(d, "count", "income", by="hid2020"),
    "meaninc_sex": sp.egen(d, "mean", "income", by="sex"),
    "medinc_emp": sp.egen(d, "median", "income", by="emp"),
    "sdinc_state": sp.egen(d, "sd", "income", by="state"),
    "totinc_hh": sp.egen(d, "total", "income", by="hid2020"),
    "zybirth": sp.egen(d, "std", "ybirth"),
    "rankinc": sp.egen(d, "rank", "income"),
    "worrymean": sp.egen(d, "rowmean", wor),
    "nworry": sp.egen(d, "anycount", wor, values=[1]),
    "nmisswor": sp.egen(d, "rowmiss", wor),
    "neqp": sp.egen(d, "anycount", eqp, values=[1]),
    "sexemp": sp.egen(d, "group", ["sex", "emp"]),
    "hhtag": sp.egen(d, "tag", ["hid2020"]),
    "incq": sp.egen(d, "cut", "income", n_groups=4),
    "inccut": sp.egen(d, "cut", "income", at=[0, 10000, 30000, 60000, 500000]),
}
for k, v in new.items():
    d[k] = v
sec5_2_egen = summ(d, list(new))
print(sp.sumstats(d, vars=list(new), stats=["n", "mean", "sd", "min", "max"]))

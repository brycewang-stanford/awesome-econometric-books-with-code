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
# # Chapter 2 — Getting started with Stata
#
# 陈强《计量经济学及Stata应用》(2nd ed., 2023), Chapter 2 (Stata 入门): the first
# commands on `grilic_small.dta` (30 young men: schooling `s`, experience `expr`,
# log wage `lnw`), with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch02.do`](stata/ch02.do).
#
# The author's do-file has no section numbers, so the ids `ex2_1`, `ex2_2`, ...
# number its commands in order. `describe`, `list`, `sort`, the graphs and the
# calculator lines (`display log(2)`) produce no estimates and are left out.
#
# Original code for this chapter: [`Chapter_02.do`](original/Chapter_02.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from cq_data import read_data
from cqfit import scalars

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)
d = read_data("grilic_small")


def summarize(data, variables, suffix=True):
    """`summarize` (N, mean, sd, min, max) of each variable as one example."""
    s = sp.sumstats(data, vars=list(variables), stats=["n", "mean", "sd", "min", "max"], output="numeric")
    out = {}
    for v in variables:
        tag = f"_{v}" if suffix else ""
        r = s.loc[v]
        out.update({f"N{tag}": r["N"], f"mean{tag}": r["Mean"], f"sd{tag}": r["Std. Dev."],
                    f"min{tag}": r["Min"], f"max{tag}": r["Max"]})
    return scalars(**out)


# %% [markdown]
# ## `summarize s` and `sum`

# %%
ex2_1_sum_s = summarize(d, ["s"], suffix=False)
ex2_2_sum = summarize(d, ["s", "expr", "lnw"])
print(sp.sumstats(d, vars=["s", "expr", "lnw"], stats=["n", "mean", "sd", "min", "max"]))

# %% [markdown]
# ## `tabulate s`

# %%
tab = sp.tab(d, "s", output="dataframe")
print(tab)
ex2_3_tab_s = scalars(**{f"f{int(k)}": v for k, v in tab["Freq"].items() if k != "Total"},
                      N=tab.loc["Total", "Freq"])

# %% [markdown]
# ## `pwcorr lnw s expr, sig star(.05)`

# %%
print(sp.pwcorr(d, ["lnw", "s", "expr"]))
corr = sp.pwcorr(d, ["lnw", "s", "expr"], output="dataframe")
pv = corr.attrs["pvalues"]
pairs = [("s", "lnw"), ("expr", "lnw"), ("expr", "s")]
ex2_4_pwcorr = scalars(**{k: v for a, b in pairs
                          for k, v in ((f"r_{a}_{b}", corr.loc[a, b]), (f"p_{a}_{b}", pv.loc[a, b]))})

# %% [markdown]
# ## `generate`, `rename`, `replace`
#
# ```stata
# generate lns=log(s)
# gen s2=s^2
# gen exprs=s*expr
# gen w=exp(lnw)
# gen colleg=(s>=16)
# rename colleg college
# replace college=(s>=15)
# ```
#
# `gen` stores floats, hence the float round trip.

# %%
d["lns"] = f32(np.log(d.s))
d["s2"] = f32(d.s ** 2)
d["exprs"] = f32(d.s * d.expr)
d["w"] = f32(np.exp(d.lnw))
d["college"] = (d.s >= 16).astype(float)
ex2_5_college = scalars(mean16=d.college.mean())
d["college"] = (d.s >= 15).astype(float)
g = sp.sumstats(d, vars=["lns", "s2", "exprs", "w", "college"], stats=["mean", "sd"], output="numeric")
ex2_5_gen = scalars(**{f"{k}_{v}": g.loc[v, col] for v in g.index
                       for k, col in (("mean", "Mean"), ("sd", "Std. Dev."))})
print(g)

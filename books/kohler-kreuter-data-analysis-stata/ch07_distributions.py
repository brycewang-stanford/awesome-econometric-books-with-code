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
# # Chapter 7 — Describing and comparing distributions
#
# Kohler, Kreuter and Haensch, *Data Analysis Using Stata*, 4th edition,
# Chapter 7, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Frequency tables and cross tables of categorical variables, summary
# statistics of income by group, percentiles and kernel density estimates.
# The Stata reference run is [`stata/ch07.do`](stata/ch07.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `tabulate x`, `tabulate a b, row chi2 lrchi2 V` | `sp.tab(d, "x")`, `sp.tab(d, "a", "b", normalize="index")` and `.attrs["test"]` |
# | `tabstat x, by(g) statistics(...)` | `sp.sumstats(d, vars=["x"], by="g", stats=[...])` |
# | `_pctile x, percentiles(...)` | `sp.egen(d, "pctile", "x", p=...)` |
# | `mean x, over(g)` | `sp.ci` by group |
# | `kdensity x, at(g)` | `sp.kdensity(d, "x", kernel="epanechnikov", bandwidth=√5·h, grid=g)` |
#
# **Not covered.** Histograms, box plots, bar charts, dot charts and
# quantile plots (figures only).
#
# Original code for this chapter: [`denscomp.do`](original/daus4/denscomp.do)
# (the kernel density comparison; [`grmeans.do`](original/daus4/grmeans.do)
# draws a figure only) ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from daus_data import read
from kkfit import Fit, f32, scalars, vec

data1 = read("data1")
data1.loc[data1["income"] == 0, "income"] = np.nan

# %% [markdown]
# ## Categorical variables

# %%
# Stata: tabulate pib
t = sp.tab(data1, "pib", output="dataframe", test=False)
print(t)
sec7_1_tab_pib = scalars(**{f"n{k}": t.loc[k, "Freq"] for k in range(1, 9)})
# Stata: tabulate wor01, missing
w = data1["wor01"].value_counts(dropna=False)
sec7_1_tab_wor01 = scalars(n1=w[1.0], n2=w[2.0], n3=w[3.0], nmiss=data1["wor01"].isna().sum())

# %%
# Stata: tabulate pib sex, row chi2 lrchi2 V
row = sp.tab(data1, "pib", "sex", output="dataframe", normalize="index", test=False)
print(row)
c = sp.tab(data1, "pib", "sex", output="dataframe")
sec7_1_pib_sex_row = scalars(**{f"men{k}": 100 * c.loc[k, 1] / c.loc[k, "Total"] for k in range(1, 9)})
test = c.attrs["test"]
sec7_1_pib_sex_chi2 = scalars(chi2=test["chi2"], p=test["pvalue"], lr=test["chi2_lr"], V=test["cramers_v"])

# %% [markdown]
# ## Continuous variables

# %%
# Stata: tabstat income, by(sex) statistics(n mean sd p25 p50 p75 iqr)
st = sp.sumstats(data1, vars=["income"], by="sex", stats=["n", "mean", "sd", "p25", "p50", "p75", "iqr"],
                 output="numeric", percentile_method="stata")
print(st)
by = {}
for s in (1, 2):
    r = sp.sumstats(data1[data1["sex"] == s], vars=["income"], output="numeric", percentile_method="stata",
                    stats=["n", "mean", "sd", "p25", "p50", "p75", "iqr"]).loc["income"]
    by |= {f"n{s}": r["N"], f"mean{s}": r["Mean"], f"sd{s}": r["Std. Dev."], f"p25_{s}": r["P25"],
           f"p50_{s}": r["Median"], f"p75_{s}": r["P75"], f"iqr{s}": r["IQR"]}
sec7_2_tabstat = scalars(**by)

# %%
# Stata: tabulate emp sex, summarize(income) nostandard nofreq
cell = data1.groupby(["emp", "sex"])["income"].mean()
sec7_2_tabsum = scalars(**{f"mean{e}_{s}": cell[(e, s)] for e in (1, 2, 4, 5) for s in (1, 2)})
# Stata: _pctile income, percentiles(10(10)90)   (sp.egen's pctile uses the same definition)
sec7_2_pctile = scalars(**{f"p{p}": sp.egen(data1, "pctile", "income", p=p).iloc[0] for p in range(10, 100, 10)})
print(sec7_2_pctile.params)

# %%
# Stata: mean income, over(sex)
ci = pd.concat({s: sp.ci(data1[data1["sex"] == s], ["income"]) for s in (1, 2)})
print(ci)
sec7_2_mean_over = Fit(pd.Series(ci["mean"].to_numpy(), index=["men", "women"]),
                       pd.Series(ci["se"].to_numpy(), index=["men", "women"]), int(ci["n"].sum()))

# %% [markdown]
# ## Kernel density of log income, men and women
#
# `denscomp.do` evaluates both densities at one grid. Stata's default
# kernel is the Epanechnikov kernel on [−√5, √5] (unit variance) with
# bandwidth 0.9 min(sd, IQR/1.349) n^(−1/5). `sp.kdensity`'s
# `"epanechnikov"` is Stata's `epan2` (support [−1, 1]), so the default
# kernel is written out here as `epan2` with the bandwidth multiplied by √5,
# which is the same function.

# %%
data1["linc"] = f32(np.log(data1["income"]))
lo, hi = data1["linc"].min(), data1["linc"].max()
grid = lo + np.arange(50) * (hi - lo) / 49
dens, bws = {}, {}
for s, name in ((1, "men"), (2, "women")):
    sub = data1[(data1["sex"] == s) & data1["linc"].notna()]
    k = sp.kdensity(sub, "linc", kernel="epanechnikov", bw_method="stata", grid=grid)
    bws[name] = k.bandwidth
    k5 = sp.kdensity(sub, "linc", kernel="epanechnikov", bandwidth=np.sqrt(5) * k.bandwidth, grid=grid)
    dens[name] = np.asarray(k5.density)
    if s == 1:
        sec7_3_kdens_epan2 = scalars(**{f"d{j + 1}": v for j, v in enumerate(np.asarray(k.density))})
sec7_3_bw = scalars(**bws)
sec7_3_kdens_men = scalars(**{f"d{j + 1}": v for j, v in enumerate(dens["men"])})
sec7_3_kdens_women = scalars(**{f"d{j + 1}": v for j, v in enumerate(dens["women"])})
plt.plot(grid, dens["men"], label="Men")
plt.plot(grid, dens["women"], label="Women")
plt.xlabel("Log (Income)"); plt.ylabel("Density"); plt.title("Income by Gender"); plt.legend()
plt.show()

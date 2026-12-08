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
# # Chapter 4 — General comments on the statistical commands
#
# Kohler, Kreuter and Haensch, *Data Analysis Using Stata*, 4th edition,
# Chapter 4, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# What every statistical command leaves behind: the `r()` results of
# `summarize`, the `e()` results of `regress`, predictions, and factor-variable
# notation. In StatsPAI these are attributes of the returned object. The Stata
# reference run is [`stata/ch04.do`](stata/ch04.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `r(mean)`, `r(sd)` | `sp.sumstats(..., output="numeric")` |
# | `e(N)`, `e(r2)`, `e(F)`, `e(ll)`, `e(rss)` | `m.nobs`, `m.r2`, `m.diagnostics["F-statistic"]`, `m.diagnostics["Log-Likelihood"]`, `m.data_info["rss"]` |
# | `predict yhat` / `predict e, residuals` | `m.fitted_values()` / `m.residuals()` |
# | `c.x##i.g`, `ib4.f` | `x * C(g)`, `C(f, Treatment(4))` |
#
# The book has no do-file for this chapter
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from daus_data import read
from kkfit import detail, ordered, scalars, summ

data1 = read("data1")
data1.loc[data1["income"] == 0, "income"] = np.nan

# %% [markdown]
# ## Using `r()`: standardizing income

# %%
# Stata: summarize income; generate double z_income = (income - r(mean))/r(sd)
r = detail(data1, "income")
data1["z_income"] = (data1["income"] - r["mean"]) / r["sd"]
sec4_1_z = summ(data1, ["z_income"])

# %% [markdown]
# ## Using `e()`: what a regression leaves behind

# %%
# Stata: regress income yedu
m = sp.regress("income ~ yedu", data=data1)
print(m.summary())
sec4_2_reg = m
info = m.data_info
mss = float(np.sum((m.fitted_values() - m.fitted_values().mean()) ** 2))
dg = m.diagnostics
sec4_2_e = scalars(N=m.nobs, df_m=info["df_model"], df_r=m.df_resid, F=dg["F-statistic"], r2=m.r2,
                   r2_a=m.r2_adj, rmse=np.sqrt(info["rss"] / m.df_resid), mss=mss, rss=info["rss"],
                   ll=dg["Log-Likelihood"])
# Stata: predict yhat; predict resid, residuals
sample = pd.DataFrame({"yhat": np.asarray(m.fitted_values()), "resid": np.asarray(m.residuals())})
sec4_2_pred = summ(sample, ["yhat"])
# the residuals' mean is zero up to rounding: compare their sd, min and max
sec4_2_resid = scalars(sd=sample["resid"].std(), min=sample["resid"].min(), max=sample["resid"].max())

# %% [markdown]
# ## Factor variables
#
# `c.yedu##i.sex` is `yedu * C(sex)`; `ib4.edu` sets level 4 of education
# as the base, `C(edu, Treatment(4))`.

# %%
# Stata: regress income c.yedu##i.sex
fv = sp.regress("income ~ yedu * C(sex)", data=data1)
sec4_3_fv = ordered(fv, "yedu", "C(sex)", "yedu:C(sex)")
# Stata: regress income i.sex ib4.edu c.yedu
ib = sp.regress("income ~ C(sex) + C(edu, Treatment(4)) + yedu", data=data1)
sec4_3_ib = ordered(ib, "C(sex)", "C(edu", "yedu")
print(sp.regtable(m, fv, ib))

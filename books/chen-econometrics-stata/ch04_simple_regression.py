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
# # Chapter 4 — Simple regression
#
# 陈强《计量经济学及Stata应用》(2nd ed., 2023), Chapter 4 (一元线性回归): the
# return to schooling in `grilic.dta`, the results Stata stores after
# `summarize` and `regress`, and a regression on simulated data, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch04.do`](stata/ch04.do).
#
# Original code for this chapter: [`Chapter_04.do`](original/Chapter_04.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from cq_data import read_data
from cq_sim import read_sim
from cqfit import scalars

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)
d = read_data("grilic")

# %% [markdown]
# ## 4.7 — OLS with and without a constant
#
# ```stata
# reg lnw s
# reg lnw s,noc
# ```

# %%
sec4_7_ols = sp.regress("lnw ~ s", data=d)
sec4_7_noc = sp.regress("lnw ~ 0 + s", data=d)
print(sec4_7_ols.summary())
print(sec4_7_noc.params, sec4_7_noc.std_errors)

# %% [markdown]
# ## 4.8 — Stored results
#
# ```stata
# sum s
# return list
# display r(sd)/r(mean)
# reg lnw s
# ereturn list
# ```

# %%
s = sp.sumstats(d, vars=["s"], stats=["n", "mean", "variance", "sd", "min", "max", "sum", "cv"],
                output="numeric").loc["s"]
sec4_8_sum = scalars(N=s["N"], mean=s["Mean"], Var=s["Variance"], sd=s["Std. Dev."], min=s["Min"],
                     max=s["Max"], sum=s["Sum"], cv=s["CV"])

r = sec4_7_ols
info = r.data_info
# e(rmse), e(mss) and e(ll_0) have no attribute: they come from the residual sum
# of squares and from the regression on a constant
null = sp.regress("lnw ~ 1", data=d)
sec4_8_ereturn = scalars(N=r.nobs, df_m=info["df_model"], df_r=r.df_resid, F=r.diagnostics["F-statistic"],
                         r2=r.r2, rmse=np.sqrt(info["rss"] / r.df_resid), mss=info["tss"] - info["rss"],
                         rss=info["rss"], r2_a=r.r2_adj, ll=r.diagnostics["Log-Likelihood"],
                         ll_0=null.diagnostics["Log-Likelihood"], rank=len(r.params))
print(sec4_8_ereturn.params)

# %% [markdown]
# ## 4.9 — OLS on simulated data
#
# ```stata
# clear
# set obs 20
# set seed 10101
# gen x = rnormal(3,4)
# gen e = rnormal(0,9)
# gen y = 1 + 2*x + e
# reg y x
# ```
#
# The draws come from `cq_sim.py` (Stata reads the same file), so the
# estimates differ from the book's but match the Stata run.

# %%
sim = read_sim("sim_ch04_ols")
sim["y"] = f32(1 + 2 * sim.x + sim.e)
sec4_9_ols = sp.regress("y ~ x", data=sim)
print(sec4_9_ols.summary())

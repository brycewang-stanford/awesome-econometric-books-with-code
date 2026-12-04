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
# # Chapter 3 — Review of probability and statistics
#
# 陈强《计量经济学及Stata应用》(2nd ed., 2023), Chapter 3 (数学回顾): summary
# statistics of `grilic.dta` (758 young men from the NLS, Griliches 1976),
# conditional means and the normal distribution, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch03.do`](stata/ch03.do).
#
# Sections 3.2 and 3.8 are mostly graphs of functions and densities
# (`twoway function`, `hist`, `kdensity`); they produce no numbers to check
# and are not reproduced.
#
# Original code for this chapter: [`Chapter_03.do`](original/Chapter_03.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
from scipy import stats
import statspai as sp
from cq_data import read_data
from cqfit import scalars

d = read_data("grilic")

# %% [markdown]
# ## 3.5 — Summary statistics
#
# ```stata
# sum
# sum lnw,detail
# ```

# %%
cols = list(d.columns)
s = sp.sumstats(d, vars=cols, stats=["n", "mean", "sd", "min", "max"], output="numeric")
print(s)
sec3_5_sum = scalars(**{f"{k}_{v}": s.loc[v, c] for v in cols
                        for k, c in (("N", "N"), ("mean", "Mean"), ("sd", "Std. Dev."), ("min", "Min"),
                                     ("max", "Max"))})

det_stats = ["n", "mean", "sd", "variance", "skewness", "kurtosis", "min", "p1", "p5", "p10", "p25", "p50",
             "p75", "p90", "p95", "p99", "max"]
det = sp.sumstats(d, vars=["lnw"], stats=det_stats, output="numeric", percentile_method="stata")
print(det.T)
r = det.loc["lnw"]
names = ["N", "mean", "sd", "Var", "skewness", "kurtosis", "min", "p1", "p5", "p10", "p25", "p50", "p75", "p90",
         "p95", "p99", "max"]
sec3_5_detail = scalars(**dict(zip(names, r.to_numpy(dtype=float))))

# %% [markdown]
# ## 3.6 — Conditional expectations
#
# ```stata
# sum lnw
# sum lnw if s==16
# sum lnw if rns==0
# sum lnw if rns==1
# dis 5.725644*(554/(554+204))+5.581083*(204/(554+204))
# ```
#
# The mean of `lnw` is the average of the means in the South (`rns==1`) and
# elsewhere, weighted by the group sizes (the law of iterated expectations).

# %%
def mean_sd(data):
    m = sp.sumstats(data, vars=["lnw"], stats=["n", "mean", "sd"], output="numeric").loc["lnw"]
    return scalars(N=m["N"], mean=m["Mean"], sd=m["Std. Dev."])


sec3_6_all = mean_sd(d)
sec3_6_s16 = mean_sd(d[d.s == 16])
sec3_6_rns0 = mean_sd(d[d.rns == 0])
sec3_6_rns1 = mean_sd(d[d.rns == 1])
print(sp.sumstats(d, vars=["lnw"], by="rns", stats=["n", "mean", "sd"]))
n0, n1 = sec3_6_rns0.params["N"], sec3_6_rns1.params["N"]
sec3_6_lie = (sec3_6_rns0.params["mean"] * n0 + sec3_6_rns1.params["mean"] * n1) / (n0 + n1)
print(sec3_6_lie)

# %% [markdown]
# ## 3.8 — The normal distribution
#
# ```stata
# dis normal(1.96)
# ```
#
# A distribution function, from SciPy (StatsPAI has no calculator of its own).

# %%
sec3_8_normal = stats.norm.cdf(1.96)

# %%
PARITY_NOTES = {
    "sec3_8_normal": "scipy.stats.norm.cdf, not StatsPAI",
}

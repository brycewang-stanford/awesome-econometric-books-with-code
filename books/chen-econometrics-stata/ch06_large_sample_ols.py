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
# # Chapter 6 — Large-sample theory of OLS
#
# 陈强《计量经济学及Stata应用》(2nd ed., 2023), Chapter 6 (大样本OLS): the
# central limit theorem by simulation, returns to scale in electricity
# generation (Nerlove 1963) with robust standard errors, and the OLS
# estimator when the errors are chi-squared, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch06.do`](stata/ch06.do).
#
# Sections 6.1, 6.2, 6.5 and 6.6 only draw densities and series and are not
# reproduced. The simulations use the draws of `cq_sim.py`, which the Stata
# run reads too (Stata's and NumPy's random numbers differ); the book's
# sample sizes and 10,000 replications are kept. The book shows histograms of
# the simulated estimates; their summary statistics are compared here.
#
# Original code for this chapter: [`Chapter_06.do`](original/Chapter_06.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cq_data import read_data
from cq_sim import read_sim
from cqfit import scalars, summ

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)

# %% [markdown]
# ## 6.4 — The distribution of the sample mean
#
# ```stata
# program onesample,rclass
#   drop _all
#   set obs 30
#   gen x=runiform()
#   sum x
#   return scalar mean_sample=r(mean)
# end
# simulate xbar=r(mean_sample),seed(101) reps(10000) nodots: onesample
# hist xbar,normal
# ```

# %%
mc = read_sim("mc_ch06_mean")
# simulate stores its results as floats
xbar = pd.DataFrame({"xbar": f32(mc.groupby("rep")["x"].mean())})
sec6_4_xbar = summ(xbar, ["xbar"])
print(sp.sumstats(xbar, vars=["xbar"]))
# the central limit theorem: mean 1/2, standard deviation sqrt(1/12/30)
print(0.5, np.sqrt(1 / 12 / 30))

# %% [markdown]
# ## 6.10 — Returns to scale in electricity generation
#
# ```stata
# use nerlove.dta,clear
# reg lntc lnq lnpl lnpk lnpf
# display 1/_b[lnq]
# test lnq=1
# reg lntc lnq lnpl lnpk lnpf,r
# test lnq=1
# ```

# %%
ner = read_data("nerlove")
fml = "lntc ~ lnq + lnpl + lnpk + lnpf"
sec6_10_ols = sp.regress(fml, data=ner)
print(sec6_10_ols.summary())
sec6_10_scale = sp.nlcom(sec6_10_ols, "1 / lnq")["estimate"]
t = sp.test(sec6_10_ols, "lnq = 1")
sec6_10_test = scalars(F=t["statistic"], p=t["pvalue"])
sec6_10_robust = sp.regress(fml, data=ner, robust="hc1")
t = sp.test(sec6_10_robust, "lnq = 1")
sec6_10_robust_test = scalars(F=t["statistic"], p=t["pvalue"])
print(sec6_10_scale, sec6_10_test.params.to_dict(), sec6_10_robust_test.params.to_dict())

# %% [markdown]
# ## 6.11 — OLS with chi-squared errors
#
# ```stata
# program chi2data_20,rclass
#   drop _all
#   set obs 20
#   gen x = rchi2(1)
#   gen y = 1 + 2*x + rchi2(10)-10
#   reg y x
#   return scalar b=_b[x]
# end
# simulate bhat=r(b),reps(10000) seed(10101) nodots:chi2data_20
# sum bhat
# hist bhat,normal
# ```
#
# and the same with 100 and 1,000 observations. The error `rchi2(10)-10` has
# mean zero but is skewed; the distribution of the slope approaches the
# normal as n grows. `gen` stores `y` as a float.

# %%
for n in (20, 100, 1000):
    mc = read_sim(f"mc_ch06_chi2_{n}")
    mc["y"] = f32(1 + 2 * mc.x + mc.c - 10)
    x = mc.x.to_numpy().reshape(-1, n)
    y = mc.y.to_numpy().reshape(-1, n)
    bhat = [sp.regress("y ~ x", data=pd.DataFrame({"y": y[r], "x": x[r]}), coef_only=True).params["x"]
            for r in range(len(x))]
    sims = pd.DataFrame({"bhat": f32(bhat)})
    globals()[f"sec6_11_n{n}"] = summ(sims, ["bhat"])
    print(n, sp.sumstats(sims, vars=["bhat"], output="numeric").round(4).to_dict("records"))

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
# # Chapter 5 — Multiple regression
#
# 陈强《计量经济学及Stata应用》(2nd ed., 2023), Chapter 5 (多元线性回归): the
# Cobb-Douglas production function and the wage equation on `grilic.dta`,
# with subsamples and linear hypothesis tests, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch05.do`](stata/ch05.do).
#
# Original code for this chapter: [`Chapter_05.do`](original/Chapter_05.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
from scipy import stats
import statspai as sp
from cq_data import read_data
from cqfit import scalars, summ

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)

# %% [markdown]
# ## 5.1 — The Cobb-Douglas production function
#
# ```stata
# use cobb_douglas.dta, clear
# reg lny lnk lnl
# predict lny1
# predict e,residual
# ```
#
# `predict` stores floats.

# %%
cd = read_data("cobb_douglas")
sec5_1_ols = sp.regress("lny ~ lnk + lnl", data=cd)
print(sec5_1_ols.summary())
cd["lny1"] = f32(sec5_1_ols.predict(cd))
cd["e"] = f32(cd.lny - sec5_1_ols.predict(cd))
sec5_1_pred = scalars(**{k: v for i in range(len(cd))
                         for k, v in ((f"yhat{i + 1}", cd.lny1[i]), (f"e{i + 1}", cd.e[i]))})
print(cd[["year", "lny", "lny1", "e"]])

# %% [markdown]
# ## 5.12 — The wage equation
#
# ```stata
# use grilic.dta,clear
# reg lnw s expr tenure smsa rns
# vce
# reg lnw s expr tenure smsa rns,noc
# ```

# %%
d = read_data("grilic")
x = "s + expr + tenure + smsa + rns"
sec5_12_ols = sp.regress(f"lnw ~ {x}", data=d)
print(sec5_12_ols.summary())
V = sec5_12_ols.vcov()
order = ["s", "expr", "tenure", "smsa", "rns", "Intercept"]
names = order[:-1] + ["_cons"]
sec5_12_vce = scalars(**{f"{names[i]}_{names[j]}": V.loc[order[i], order[j]]
                         for i in range(6) for j in range(i + 1)})
sec5_12_noc = sp.regress(f"lnw ~ 0 + {x}", data=d)

# %% [markdown]
# ### Subsamples
#
# ```stata
# reg lnw s expr tenure smsa if rns
# reg lnw s expr tenure smsa if ~rns
# reg lnw s expr tenure smsa if !rns
# reg lnw s expr tenure smsa rns if s>=12
# reg lnw s expr tenure smsa if s>=12 & rns
# ```

# %%
x4 = "s + expr + tenure + smsa"
sec5_12_rns1 = sp.regress(f"lnw ~ {x4}", data=d[d.rns == 1])
sec5_12_rns0 = sp.regress(f"lnw ~ {x4}", data=d[d.rns == 0])
sec5_12_s12 = sp.regress(f"lnw ~ {x}", data=d[d.s >= 12])
sec5_12_s12_rns1 = sp.regress(f"lnw ~ {x4}", data=d[(d.s >= 12) & (d.rns == 1)])

# %% [markdown]
# ### Fitted values and residuals
#
# ```stata
# quietly reg lnw s expr tenure smsa rns
# predict lnw1
# predict e,residual
# ```

# %%
d["lnw1"] = f32(sec5_12_ols.predict(d))
d["e"] = f32(d.lnw - sec5_12_ols.predict(d))
sec5_12_pred = summ(d, ["lnw1"])
e = sp.sumstats(d, vars=["e"], stats=["sd", "min", "max"], output="numeric").loc["e"]
sec5_12_resid = scalars(sd=e["Std. Dev."], min=e["Min"], max=e["Max"])

# %% [markdown]
# ### Linear hypotheses
#
# ```stata
# test s=0.1
# dis ttail(752,0.45188757)*2
# dis ttail(752,0.45188757)
# test expr=tenure
# test expr+tenure=s
# ```
#
# The two `ttail` lines turn the t statistic sqrt(F) into two- and one-sided
# p-values by hand; they are a calculator (SciPy here).

# %%
t = sp.test(sec5_12_ols, "s = 0.1")
sec5_12_test_s = scalars(F=t["statistic"], p=t["pvalue"], df_r=t["df"][1])
print(t)
sec5_12_ttail2 = 2 * stats.t.sf(0.45188757, 752)
sec5_12_ttail1 = stats.t.sf(0.45188757, 752)
t = sp.test(sec5_12_ols, "expr = tenure")
sec5_12_test_et = scalars(F=t["statistic"], p=t["pvalue"])
t = sp.test(sec5_12_ols, "expr + tenure = s")
sec5_12_test_ets = scalars(F=t["statistic"], p=t["pvalue"])
print(t)

# %%
PARITY_NOTES = {
    "sec5_12_ttail2": "scipy.stats.t.sf (a calculator line of the book)",
    "sec5_12_ttail1": "scipy.stats.t.sf (a calculator line of the book)",
}

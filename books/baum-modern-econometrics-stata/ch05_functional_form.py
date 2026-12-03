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
# # Chapter 5 — Specifying the functional form
#
# Baum, *An Introduction to Modern Econometrics Using Stata*, 2nd edition,
# Chapter 5, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The author's do-file is [`original/ch5.do`](original/ch5.do); the Stata
# reference run is [`stata/ch05.do`](stata/ch05.do). Results are numbered
# `ex5_1`, `ex5_2`, ... in the order of the do-file.

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bm_data import webuse
from bmfit import mg, ordered, scalars, summ

FACTORS = ["C(race)", "C(south)", "C(smsa)", "C(union)"]
nlsw = webuse("nlsw88")

# %% [markdown]
# ## Scatterplot matrix and added-variable plots

# %%
# Stata: graph matrix wage ttl_exp tenure hours, half
pd.plotting.scatter_matrix(nlsw[["wage", "ttl_exp", "tenure", "hours"]], s=2, figsize=(6, 6))
plt.show()

# Stata: regress wage ttl_exp tenure c.grade##c.grade
ex5_1 = sp.regress("wage ~ ttl_exp + tenure + grade + I(grade**2)", data=nlsw)
print(ex5_1.summary())

# %% [markdown]
# ## Ramsey's RESET
#
# `estat ovtest` adds the second to fourth powers of the fitted values
# (`powers=4`); with `rhs`, the powers of every regressor. Powers of 0/1
# indicators equal the indicators, so only those of `ttl_exp`, `tenure` and
# `grade` enter.

# %%
# Stata: quietly regress wage ttl_exp tenure c.grade i.(race south smsa union)
m = sp.regress("wage ~ ttl_exp + tenure + grade + " + " + ".join(FACTORS), data=nlsw)
ex5_2 = ordered(m, "ttl_exp", "tenure", "grade", *FACTORS)
# Stata: estat ovtest / estat ovtest, rhs
ov = sp.estat(m, "ovtest", powers=4, print_results=False)
ov_rhs = sp.estat(m, "ovtest", powers=4, rhs=True, print_results=False)
print(ov, ov_rhs, sep="\n")


def ftest(r):
    return scalars(stat=r["statistic"], df=r["df1"], df_r=r["df2"], p=r["pvalue"])


ex5_2_ovtest = ftest(ov)
ex5_2_ovrhs = ftest(ov_rhs)

# %% [markdown]
# ## An interaction of continuous variables

# %%
# Stata: regress wage c.ttl_exp##c.grade tenure i.(race south smsa union); margins, dydx(*)
f_int = "wage ~ ttl_exp + grade + ttl_exp:grade + tenure + " + " + ".join(FACTORS)
m_int = sp.regress(f_int, data=nlsw)
ex5_3 = ordered(m_int, "ttl_exp", "grade", "ttl_exp:grade", "tenure", *FACTORS)
dydx = sp.margins(m_int, nlsw, variables=["ttl_exp", "grade", "tenure", "race", "south", "smsa", "union"])
ex5_4 = mg(dydx)
print(dydx)

# %% [markdown]
# ## Influential observations
#
# Leverage, residuals, DFITS and DFBETA of the same regression
# (`sp.influence_measures`, Belsley, Kuh and Welsch's definitions, as
# Stata's `predict, leverage / dfits` and `dfbeta`).

# %%
sample = nlsw.loc[m_int.sample_index].copy()
infl = sp.influence_measures(m_int)
sample["lev"] = infl["leverage"].to_numpy()
sample["eps"] = m_int.residuals()
sample["eps2"] = sample["eps"] ** 2
# Stata: summarize wage if e(sample)
ex5_5 = summ(sample, ["wage"])
ex5_5_lev = summ(sample, ["lev", "eps2"])
print(sample.sort_values("lev", ascending=False)[["idcode", "wage", "lev", "eps2"]].head(5))
print(sample.sort_values("eps2", ascending=False)[["idcode", "wage", "lev", "eps2"]].head(5))

# %%
# Stata: predict dfits, dfits; cutoff = abs(dfits) > 2*sqrt((e(df_m)+1)/e(N))
k, n = len(m_int.params), int(m_int.nobs)
sample["dfits"] = infl["dfits"].to_numpy()
sample["cutoff"] = (sample["dfits"].abs() > 2 * np.sqrt(k / n)).astype(float)
ex5_6 = summ(sample, ["dfits", "cutoff"])
print(sample.loc[sample["cutoff"] == 1].sort_values("dfits", ascending=False)[["idcode", "wage", "dfits"]])

# %%
# Stata: dfbeta ttl_exp; dfcut = abs(_dfbeta_1) > 2/sqrt(e(N))
sample["_dfbeta_1"] = infl["dfbeta_ttl_exp"].to_numpy()
sample["dfcut"] = (sample["_dfbeta_1"].abs() > 2 / np.sqrt(n)).astype(float)
ex5_7 = summ(sample, ["_dfbeta_1", "dfcut"])
print(sample.loc[sample["dfcut"] == 1, ["idcode", "wage", "ttl_exp", "_dfbeta_1"]].head(10))

# %% [markdown]
# ## Predicting the level from a log-linear model
#
# `levpredict` (Baum, SSC) retransforms `exp(xb)` with `exp(s²/2)` under
# normal errors, or with Duan's smearing factor, the mean of `exp(residual)`.
# Both are one line on top of `sp.regress`. Poisson and gamma GLM with a log
# link predict the level directly.

# %%
nlsw = webuse("nlsw88")
nlsw["lwage"] = np.log(nlsw["wage"]).astype(np.float32).astype(float)
# Stata: regress lwage ttl_exp tenure c.grade i.(race south smsa union), robust
ll = sp.regress("lwage ~ ttl_exp + tenure + grade + " + " + ".join(FACTORS), data=nlsw, robust="hc1")
ex5_8 = ordered(ll, "ttl_exp", "tenure", "grade", *FACTORS)
s = nlsw.loc[ll.sample_index].copy()
xb = ll.fitted_values()
rmse = np.sqrt(ll.data_info["rss"] / ll.df_resid)
# Stata: levpredict w_norm / levpredict w_duan, duan
s["w_norm"] = np.exp(xb) * np.exp(0.5 * rmse ** 2)
s["w_duan"] = np.exp(xb) * np.mean(np.exp(ll.residuals()))
ex5_9 = summ(s, ["wage", "w_norm", "w_duan"])
print("mean level prediction ignoring E[exp(u)]:", np.exp(xb).mean())

# %%
# Stata: poisson wage ttl_exp tenure c.grade i.(race south smsa union), robust
po = sp.poisson("wage ~ ttl_exp + tenure + grade + " + " + ".join(FACTORS), data=nlsw, robust="robust")
ex5_10 = ordered(po, "ttl_exp", "tenure", "grade", *FACTORS)
s = nlsw.loc[po.sample_index].copy()
s["w_poisson"] = np.asarray(po.predict(s)).astype(np.float32)  # predict ..., n (float)
ex5_11 = summ(s, ["wage", "w_poisson"])

# %%
# Stata: glm wage ttl_exp tenure c.grade i.(race south smsa union), family(gamma) link(log)
gl = sp.glm("wage ~ ttl_exp + tenure + grade + " + " + ".join(FACTORS), data=nlsw,
            family="gamma", link="log")
ex5_12 = ordered(gl, "ttl_exp", "tenure", "grade", *FACTORS)
s = nlsw.loc[gl.sample_index].copy()
s["w_glm"] = np.asarray(gl.predict(s)).astype(np.float32)  # predict ..., mu (float)
ex5_13 = summ(s, ["wage", "w_glm"])
print(sp.esttab(ll, po, gl))

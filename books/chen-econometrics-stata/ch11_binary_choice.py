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
# # Chapter 11 — Binary Choice Models
#
# 陈强《计量经济学及Stata应用》(2nd ed., 2023), Chapter 11 (第11章 二值选择模型),
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch11.do`](stata/ch11.do), the author's
# `Chapter_11.do`. Section 11.1 only draws the probit and logit CDFs.
#
# Section 11.9 asks who survived the sinking of the Titanic. The data set has
# 24 rows, one per cell of class × age × sex × survival, and `freq` counts
# the passengers in each cell: every command uses `[fweight=freq]`.
#
# * `sp.logit` / `sp.probit` take `weights="freq"` as frequency weights,
#   and `sp.margins` uses them.
# * `sp.regress`, `sp.sumstats`, `sp.pwcorr` and `sp.estat(...,
#   "classification")` have no frequency weights. A frequency weight means
#   "this row stands for `freq` identical observations", so for them the
#   data are expanded to the 2,201 passengers (`expand freq` in Stata),
#   which gives exactly the `[fweight=]` numbers.
#
# Original code for this chapter: [`Chapter_11.do`](original/Chapter_11.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cq_data import read_data
from cqfit import Fit, mg, scalars

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)
d = read_data("titanic")
# one row per passenger: what [fweight=freq] means
dx = d.loc[d.index.repeat(d.freq.astype(int))].reset_index(drop=True)
print(len(d), "cells,", len(dx), "passengers")

# %% [markdown]
# ## 11.9 — Summary statistics and survival rates
#
# ```stata
# sum [fweight=freq]
# sum survive if child [fweight=freq]      // ... female, class1-class4
# ```

# %%
cols = list(d.columns)
s = sp.sumstats(dx, vars=cols, stats=["n", "mean", "sd", "min", "max"], output="numeric")
sec11_9_summ = scalars(**{f"{k}_{v}": s.loc[v, c] for v in cols
                          for k, c in (("mean", "Mean"), ("sd", "Std. Dev."), ("min", "Min"),
                                       ("max", "Max"), ("N", "N"))})
for g in ["child", "female", "class1", "class2", "class3", "class4"]:
    sg = sp.sumstats(dx[dx[g] == 1], vars=["survive"], stats=["n", "mean", "sd"], output="numeric")
    globals()[f"sec11_9_surv_{g}"] = scalars(mean=sg.loc["survive", "Mean"], sd=sg.loc["survive", "Std. Dev."],
                                             N=sg.loc["survive", "N"])
print(s.round(4))
print(pd.Series({g: globals()[f"sec11_9_surv_{g}"].params["mean"]
                 for g in ["child", "female", "class1", "class2", "class3", "class4"]}).round(4))

# %% [markdown]
# ## 11.9 — Linear probability model and logit
#
# ```stata
# reg survive child female class1 class2 class3 [fweight=freq], r
# logit survive child female class1 class2 class3 [fweight=freq], nolog
# logit survive child female class1 class2 class3 [fweight=freq], nolog r
# logit survive child female class1 class2 class3 [fweight=freq], or nolog
# ```
# `sp.regress` refuses `weights_as="frequency"`, so the linear probability
# model is fitted on the expanded data.

# %%
f = "survive ~ child + female + class1 + class2 + class3"
X = ["child", "female", "class1", "class2", "class3"]
sec11_9_lpm = sp.regress(f, data=dx, robust="hc1")
sec11_9_logit = sp.logit(f, data=d, weights="freq")
mi = sec11_9_logit.model_info
sec11_9_logit_fit = scalars(ll=mi["ll"], r2_p=mi["pseudo_r2"], chi2=mi["lr_chi2"])
sec11_9_logit_r = sp.logit(f, data=d, weights="freq", robust="robust")
lo = sp.logit(f, data=d, weights="freq", odds_ratio=True).model_info["odds_ratio"]
sec11_9_logit_or = scalars(**{f"{k}_{x}": lo.loc[x, c] for x in X for k, c in (("or", "OR"), ("se", "Std. Err."))})
print(sec11_9_logit.summary())
print(lo.round(4))

# %% [markdown]
# ## 11.9 — Marginal effects, classification and predicted probabilities
#
# ```stata
# margins, dydx(*)
# margins, dydx(*) atmeans
# estat clas
# predict prob
# list prob survive freq if class1==1 & child==0 & female==1
# list prob survive freq if class3==1 & child==0 & female==0
# ```
# `sp.estat(..., "classification")` refuses a weighted fit, so the table is
# computed from the same logit fitted on the expanded data (identical
# coefficients).

# %%
sec11_9_logit_ame = mg(sp.margins(sec11_9_logit, d))
sec11_9_logit_mem = mg(sp.margins(sec11_9_logit, d, method="mem"))
print(sp.margins(sec11_9_logit, d))


def clas(result) -> Fit:
    c = sp.estat(result, "classification", print_results=False)
    return scalars(correct=100 * c["correctly_classified"], sens=100 * c["sensitivity"],
                   spec=100 * c["specificity"], ppv=100 * c["ppv"], npv=100 * c["npv"])


sec11_9_logit_clas = clas(sp.logit(f, data=dx))
print(sec11_9_logit_clas.params.round(2))

d["prob"] = f32(sec11_9_logit.predict(d))      # predict creates a float variable
sec11_9_prob_c1_woman = float(d.loc[(d.class1 == 1) & (d.child == 0) & (d.female == 1), "prob"].iloc[0])
sec11_9_prob_c3_man = float(d.loc[(d.class3 == 1) & (d.child == 0) & (d.female == 0), "prob"].iloc[0])
print(f"first-class woman {sec11_9_prob_c1_woman:.4f}, third-class man {sec11_9_prob_c3_man:.4f}")

# %% [markdown]
# ## 11.9 — Probit
#
# ```stata
# probit survive child female class1 class2 class3 [fweight=freq], nolog
# margins, dydx(*)
# estat clas
# predict prob1
# corr prob prob1 [fweight=freq]
# ```

# %%
sec11_9_probit = sp.probit(f, data=d, weights="freq")
mi = sec11_9_probit.model_info
sec11_9_probit_fit = scalars(ll=mi["ll"], r2_p=mi["pseudo_r2"], chi2=mi["lr_chi2"])
sec11_9_probit_ame = mg(sp.margins(sec11_9_probit, d))
sec11_9_probit_clas = clas(sp.probit(f, data=dx))
d["prob1"] = f32(sec11_9_probit.predict(d))
c = sp.pwcorr(d.loc[d.index.repeat(d.freq.astype(int))], vars=["prob", "prob1"], output="dataframe", stars=False)
sec11_9_corr = float(c.loc["prob", "prob1"])
print(sec11_9_probit.summary())
print(f"corr(prob, prob1) = {sec11_9_corr:.6f}")

# %%
PARITY_NOTES = {
    "sec11_9_logit": "StatsPAI problem: with weights= (frequency weights) the coefficients and standard errors "
                     "match, but nobs is 24 (rows) instead of 2,201 (the sum of the weights, Stata's e(N))",
    "sec11_9_logit_r": "StatsPAI problem: robust standard errors with frequency weights are wrong (e.g. child "
                       "1.41 vs Stata 0.277, also with weights_as='frequency'); on the expanded data sp.logit(robust='robust') gives Stata's "
                       "numbers. nobs is also 24 instead of 2,201",
    "sec11_9_probit": "StatsPAI problem: nobs is 24 rows instead of 2,201 (sum of frequency weights)",
}

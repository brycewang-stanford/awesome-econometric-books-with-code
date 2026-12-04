# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 5 — Binary outcomes: estimation, testing, and fit
#
# Long and Freese (2014), `rm3ch5-binary-esttestfit.do`, redone with
# StatsPAI. Stata reference run: [`stata/ch05.do`](stata/ch05.do).
#
# Original code for this chapter:
# [`rm3ch5-binary-esttestfit.do`](original/rm3ch5-binary-esttestfit.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import lf_data
from lffit import fitstat_binary, lr, ordered, scalars, test_dict, tst

lfp = lf_data.load("binlfp4")
X = ["k5", "k618", "C(agecat)", "C(wc)", "C(hc)", "lwg", "inc"]
F = "lfp ~ " + " + ".join(X)

# %% [markdown]
# ## 5.2 Logit and probit
#
# Stata: `logit lfp k5 k618 i.agecat i.wc i.hc lwg inc`, the same with
# `probit`.

# %%
logit = sp.logit(F, data=lfp)
probit = sp.probit(F, data=lfp)
sec5_2_logit = ordered(logit, *X)
sec5_2_probit = ordered(probit, *X)
pd.DataFrame({"logit": sec5_2_logit.params, "probit": sec5_2_probit.params,
              "ratio": sec5_2_logit.params / sec5_2_probit.params}).round(3)

# %% [markdown]
# ### Observations predicted perfectly
#
# The three women with three young children are all out of the labor force:
# `k5_3` predicts failure perfectly. Stata drops the variable and the three
# observations; so does `sp.logit` (`perfect_prediction="drop"`, the
# default).

# %%
perf = sp.logit("lfp ~ k5_1 + k5_2 + k5_3", data=lfp)
sec5_2_perfect = perf
print(perf.model_info["perfect_prediction_omitted"], perf.model_info["n_perfect_prediction_dropped"])
pd.crosstab(lfp["lfp"], lfp["k5"])

# %% [markdown]
# ## 5.3 Hypothesis tests
#
# Wald tests (`sp.test`) and likelihood-ratio tests (`sp.lrtest`).

# %%
XR = ["k5", "C(wc)", "C(hc)", "k618", "C(agecat)", "lwg", "inc"]
re = sp.logit("lfp ~ " + " + ".join(XR), data=lfp)
sec5_3_reordered = ordered(re, *XR)
t = sp.test(re, "k5")
sec5_3_k5 = test_dict(t)
sec5_3_k5_z = float(np.sqrt(t["statistic"]))
sec5_3_wc = test_dict(sp.test(re, "1.wc"))
nok5 = sp.logit("lfp ~ k618 + C(agecat) + C(wc) + C(hc) + lwg + inc", data=lfp)
sec5_3_lr_k5 = lr(sp.lrtest(nok5, logit))
sec5_3_hc_wc = test_dict(sp.test(logit, "1.hc 1.wc"))
sec5_3_hc_eq_wc = test_dict(sp.test(logit, "1.hc = 1.wc"))
sec5_3_agecat = test_dict(sp.test(logit, "2.agecat 3.agecat"))
sec5_3_testparm = test_dict(sp.test(logit, "i.agecat"))
nowchc = sp.logit("lfp ~ k5 + k618 + C(agecat) + lwg + inc", data=lfp)
sec5_3_lr_wchc = lr(sp.lrtest(nowchc, logit))
sec5_3_lr_null = lr(sp.lrtest(sp.logit("lfp ~ 1", data=lfp), logit))
pd.DataFrame({k: v.params for k, v in {"Wald k5": sec5_3_k5, "LR k5": sec5_3_lr_k5,
                                         "Wald wc, hc": sec5_3_hc_wc, "LR wc, hc": sec5_3_lr_wchc}.items()}).T

# %% [markdown]
# ## 5.4 Predicted probabilities, residuals and influential observations

# %%
prl = pd.Series(logit.predict(data=lfp))
prp = pd.Series(probit.predict(data=lfp))
sec5_4_prlogit = scalars(mean=prl.mean(), sd=prl.std(), min=prl.min(), max=prl.max())
sec5_4_prprobit = scalars(mean=prp.mean(), sd=prp.std(), min=prp.min(), max=prp.max())
sec5_4_corr = float(np.corrcoef(prl, prp)[0, 1])

import matplotlib.pyplot as plt

fig, ax = plt.subplots(figsize=(4, 4))
ax.scatter(prp, prl, s=8, facecolors="none", edgecolors="k")
ax.set_xlabel("Probit: Pr(lfp | X)")
ax.set_ylabel("Logit: Pr(lfp | X)")
plt.show()

# %% [markdown]
# Pregibon's diagnostics with `sp.logit_influence`: standardized Pearson
# residuals (`predict rstd, rstandard`) and the influence statistic
# (`predict deltabeta, dbeta`). Observation 142, after sorting on income,
# is the largest residual.

# %%
inf = sp.logit_influence(logit)
inf.index = lfp.index
rstd = inf["rstandard"]
sec5_4_rstd = scalars(mean=rstd.mean(), sd=rstd.std(), min=rstd.min(), max=rstd.max())
sec5_4_rstd_large = float((rstd.abs() > 1.7).sum())
srt = lfp.assign(rstd=rstd).sort_values("inc", kind="stable").reset_index(drop=True)
sec5_4_obs142 = scalars(rstd=srt.loc[141, "rstd"], inc=srt.loc[141, "inc"], k5=srt.loc[141, "k5"])
db = inf["dbeta"]
sec5_4_dbeta = scalars(mean=db.mean(), sd=db.std(), min=db.min(), max=db.max())

fig, ax = plt.subplots(figsize=(6, 3))
ax.scatter(np.arange(1, len(srt) + 1), srt["rstd"], s=8, facecolors="none", edgecolors="k")
ax.axhline(0, color="k", lw=0.8)
ax.set_xlabel("Observation number")
ax.set_ylabel("Standardized residual")
plt.show()

# %% [markdown]
# Least likely observations (SPost `leastlikely`): the five smallest
# predicted probabilities of the outcome each woman has.

# %%
probobs = np.where(lfp["lfp"] == 1, prl, 1 - prl)
for y in (0, 1):
    p = np.sort(probobs[lfp["lfp"].to_numpy() == y])[:5]
    globals()[f"sec5_4_leastlikely{y}"] = scalars(**{f"p{j + 1}": p[j] for j in range(5)})
sec5_4_leastlikely1.params

# %% [markdown]
# ## 5.5 Measures of fit
#
# `fitstat` for two non-nested models, `estat ic`, and the Hosmer–Lemeshow
# test (`sp.logit_gof(fit, groups=10)`, Stata `estat gof, group(10)`) for
# 5 to 15 groups.

# %%
y = lfp["lfp"].to_numpy(float)
X2 = ["k5", "C(agecat)", "C(wc)", "inc", "I(inc ** 2)"]
m2 = sp.logit("lfp ~ " + " + ".join(X2), data=lfp)
sec5_5_model2 = ordered(m2, *X2)
sec5_5_fit1 = fitstat_binary(logit, y, logit.predict(data=lfp, pred_type="link"))
sec5_5_fit2 = fitstat_binary(m2, y, m2.predict(data=lfp, pred_type="link"))
ic1 = sp.estat(logit, "ic", print_results=False)
ic2 = sp.estat(m2, "ic", print_results=False)
sec5_5_ic1 = scalars(ll=ic1["ll"], aic=ic1["AIC"], bic=ic1["BIC"])
sec5_5_ic2 = scalars(ll=ic2["ll"], aic=ic2["AIC"], bic=ic2["BIC"])
fits = pd.DataFrame({"model 1": sec5_5_fit1.params, "model 2": sec5_5_fit2.params})
fits["difference"] = fits["model 1"] - fits["model 2"]
fits.round(4)

# %%
hl = sp.logit_gof(logit, groups=10)
sec5_5_hl10 = tst(hl["statistic"], hl["df"], hl["pvalue"])
sec5_5_hl_groups = scalars(**{f"g{g}": sp.logit_gof(logit, groups=g)["statistic"] for g in range(5, 16)})
pd.DataFrame({"chi2": sec5_5_hl_groups.params})

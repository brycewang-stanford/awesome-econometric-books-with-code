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
# # Chapter 9 — Regression: basics
#
# Ruppert & Matteson, *SDAFE* 2e, Chapter 9 (`regression-basics.R`),
# with StatsPAI. Stata reference: [`stata/ch09.do`](stata/ch09.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `lm(y ~ x)`, `confint` | `sp.regress` | `regress` |
# | `anova(fit1, fit3)` | `sp.test(fit, [...])` | `test` |
# | `anova(fit)` (sequential sums of squares) | residual sums of squares of nested `sp.regress` fits | `e(rss)` of nested `regress` fits |
# | `faraway::vif` | `sp.vif` | `estat vif` |
# | `regsubsets(y ~ ., nbest=1)`, `leaps(x, y, nbest=1)` | `sp.best_subset(data, y, x, criterion=)` | every subset by `regress` |
# | `AIC(fit1) - AIC(fit2)` | `sp.regress` log likelihoods | `e(ll)` |
#
# **Best subsets.** `regsubsets` and `leaps` are `sp.best_subset`
# (StatsPAI 1.48.0); Stata has no best-subset command, so the do-file
# enumerates every subset with `regress`. Compared: for each size, the
# smallest residual sum of squares, its adjusted R² and Mallows' Cp.
# (`regsubsets`' BIC is n log(RSS/n) + p log(n); StatsPAI's BIC is the
# likelihood one, which differs from it by a constant.)
#
# **`stepAIC`.** `sp.stepwise(criterion="aic")` makes the same choices
# as `stepAIC` here; Stata has no AIC-based search (its `stepwise` uses
# p-values), so the selected models are compared.
#
# **Not covered.** Component-residual plots.
#
# Original code for this chapter:
# [`regression-basics.R`](original/regression-basics.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from sd_data import frame
from sdfit import scalars


def rss(fit):
    return float(fit.data_info["rss"])


# %% [markdown]
# ## Weekly interest rates: changes in the AAA rate on changes in Treasury rates

# %%
w = frame("WeekInt")
d = w[["cm10", "aaa", "cm30", "ff"]].diff().dropna().add_suffix("_dif")
ex9_1_aaa = sp.regress("aaa_dif ~ cm10_dif", d)
ex9_1_aaa.summary()

# %% [markdown]
# ## CAPM regression for the food industry (Capm)

# %%
capm = frame("Capm")
capm["rfood2"], capm["rmrf2"] = capm.rfood / 100, capm.rmrf / 100
ex9_2_food = sp.regress("rfood2 ~ rmrf2", capm)
ex9_2_food.summary()

# %% [markdown]
# ## Three Treasury rates; sequential sums of squares, F tests, VIF

# %%
fit1 = ex9_1_aaa
fit2 = sp.regress("aaa_dif ~ cm10_dif + cm30_dif", d)
ex9_3_aaa3 = sp.regress("aaa_dif ~ cm10_dif + cm30_dif + ff_dif", d)
fit0 = sp.regress("aaa_dif ~ 1", d)
ffit = sp.regress("aaa_dif ~ ff_dif", d)
f30 = sp.regress("aaa_dif ~ ff_dif + cm30_dif", d)
ex9_3_anova = scalars(ss_cm10=rss(fit0) - rss(fit1), ss_cm30=rss(fit1) - rss(fit2),
                      ss_ff=rss(fit2) - rss(ex9_3_aaa3), rss=rss(ex9_3_aaa3),
                      ss_ff_first=rss(fit0) - rss(ffit), ss_cm30_second=rss(ffit) - rss(f30),
                      ss_cm10_last=rss(f30) - rss(ex9_3_aaa3))
ex9_3_f13 = sp.test(ex9_3_aaa3, ["cm30_dif=0", "ff_dif=0"])
ex9_3_f23 = sp.test(ex9_3_aaa3, ["ff_dif=0"])
v = sp.vif(d, ["cm10_dif", "cm30_dif", "ff_dif"]).set_index("variable")["VIF"]
ex9_3_vif = scalars(**{f"vif_{k}": v[k] for k in ["cm10_dif", "cm30_dif", "ff_dif"]})
ex9_3_anova, ex9_3_f13["statistic"], ex9_3_f23["statistic"], ex9_3_vif

# %% [markdown]
# ### Example 9.7: best subsets
#
# ```r
# subsets = regsubsets(aaa_dif~.,
#                      data=as.data.frame(cbind(cm10_dif,cm30_dif,ff_dif)),nbest=1)
# b = summary(subsets)
# ```
#
# R: the best models add `cm10_dif`, then `cm30_dif`, then `ff_dif`; Cp
# 36.07, 2.61, 4.00; BIC −1193.35, −1221.47, −1215.30 (both pick the
# two-variable model).


# %%
def subsets(res):
    h = res.history.set_index("size")
    out = {}
    for p, row in h.iterrows():
        out.update({f"rss{p}": row["rss"], f"adjr2_{p}": row["adj_r_squared"], f"cp{p}": row["cp"]})
    return scalars(**out)


bs = sp.best_subset(d, "aaa_dif", ["cm10_dif", "cm30_dif", "ff_dif"], criterion="bic")
print(bs.history[["size", "variables", "rss", "adj_r_squared", "bic", "cp"]])
ex9_3_subsets = subsets(bs)

# %% [markdown]
# ## Nelson–Plosser macroeconomic variables: S&P 500 log returns

# %%
np_ = frame("nelsonplosser").dropna()
nd = pd.DataFrame({"dlsp": np.log(np_.sp).diff(), "dgnp_r": np_.gnp_r.diff(), "dgnp_pc": np_.gnp_pc.diff(),
                   "dlip": np.log(np_.ip).diff(), "dlcpi": np.log(np_.cpi).diff(),
                   "demp": np_.emp.diff(), "dbnd": np_.bnd.diff()}).dropna()
xs = ["dgnp_r", "dgnp_pc", "dlip", "dlcpi", "demp", "dbnd"]
ex9_4_np = sp.regress("dlsp ~ " + " + ".join(xs), nd)
v = sp.vif(nd, xs).set_index("variable")["VIF"]
ex9_4_vif = scalars(**{f"vif_{k}": v[k] for k in xs})
ex9_4_cor = float(sp.pwcorr(nd[["dgnp_r", "dgnp_pc"]], output="dataframe").iloc[0, 1])
ex9_4_np2 = sp.regress("dlsp ~ dlip + dbnd", nd)
ex9_4_np.summary(), ex9_4_vif, ex9_4_cor, ex9_4_np2.summary()

# %% [markdown]
# ### Example 9.8: Mallows' Cp with `leaps`
#
# ```r
# leaps.fit = leaps(y = diff(log(sp)),x=x1,names=names_x1,nbest=1)
# cbind(leaps.fit$which,leaps.fit$Cp)
# ```
#
# The smallest Cp, 3.76, is that of `log(ip)` and `bnd`, the model
# `ex9_4_np2`.

# %%
lp = sp.best_subset(nd, "dlsp", xs, criterion="cp")
print(lp.history[["size", "variables", "cp"]])
ex9_4_leaps = subsets(lp)

# %% [markdown]
# ### Example 9.8: `stepAIC`
#
# ```r
# step_lm = stepAIC(fit_lm)
# summary(lm(step_lm))
# ```
#
# `stepAIC` drops `log(cpi)` and `emp`, keeping `gnp.r`, `gnp.pc`,
# `log(ip)` and `bnd`; so does backward elimination by AIC in StatsPAI.

# %%
st9 = sp.stepwise(nd, "dlsp", xs, method="backward", criterion="aic", verbose=False)
print("selected:", st9.selected)
ex9_4_step = sp.regress("dlsp ~ " + " + ".join(st9.selected), nd)
ex9_4_step.summary()

# %% [markdown]
# ## USMacroG: changes in consumption

# %%
mac = frame("USMacroG").diff().iloc[1:]
ex9_5_macro = sp.regress("consumption ~ dpi + cpi + government + unemp", mac)
v = sp.vif(mac, ["dpi", "cpi", "government", "unemp"]).set_index("variable")["VIF"]
ex9_5_vif = scalars(**{f"vif_{k}": v[k] for k in ["dpi", "cpi", "government", "unemp"]})
step = sp.stepwise(mac, "consumption", ["dpi", "cpi", "government", "unemp"], method="backward", criterion="aic")
step

# %% [markdown]
# Backward elimination by AIC drops `government` and then `cpi`, as
# `stepAIC` does in the book. The selected model, and the difference
# between the AICs of the two models (the same in R, which counts sigma as
# a parameter, and in Stata, which does not):

# %%
ex9_5_macro2 = sp.regress("consumption ~ dpi + unemp", mac)
ex9_5_daic = float(ex9_5_macro.diagnostics["AIC"] - ex9_5_macro2.diagnostics["AIC"])
ex9_5_macro2.summary(), ex9_5_daic

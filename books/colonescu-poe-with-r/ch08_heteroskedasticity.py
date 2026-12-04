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
# # Chapter 8 — Heteroskedasticity
#
# Colonescu, *Principles of Econometrics with R*, Chapter 8, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch08.do`](stata/ch08.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `lmtest::bptest(mod)` (studentized) | `sp.estat(mod, "hettest", version="iid")` | `estat hettest, rhs iid` |
# | `coeftest(mod, vcov.=hccm(mod, type="hc1"))` | `sp.regress(..., robust="hc1")` | `vce(robust)` |
# | `hccm(mod)` (default `"hc3"`) | `robust="hc3"` | `vce(hc3)` |
# | `linearHypothesis(mod, h, vcov=...)` | `sp.test` on the robust fit | `test` after `vce(robust)` |
# | `lm(..., weights=w)` | `sp.regress(..., weights="w")` | `[aweight=w]` |
#
# StatsPAI has no Goldfeld–Quandt function; the test is the ratio of the
# error variances of two `sp.regress` fits, as the book computes it by
# hand (`lmtest::gqtest` does the same after sorting).
#
# Original code for this chapter:
# [`ch08_heteroskedasticity.R`](original/ch08_heteroskedasticity.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from rp_data import read_data
from rpfit import scalars

food = read_data("food")
mod1 = sp.regress("food_exp ~ income", data=food)


def s2(m):
    e = np.asarray(m.residuals())
    return float(e @ e / m.df_resid)


# %% [markdown]
# ## 8.2 Heteroskedasticity tests
#
# The Breusch–Pagan test by hand: `N*R²` of the squared residuals on
# income, and on income and its square; then `bptest(mod1)`.

# %%
f = food.assign(ressq=np.asarray(mod1.residuals()) ** 2)
r1 = sp.regress("ressq ~ income", data=f)
r2 = sp.regress("ressq ~ income + I(income**2)", data=f)
N = len(f)
sec8_2_bp = scalars(chisq1=N * r1.r2, p1=1 - stats.chi2.cdf(N * r1.r2, 1), chisqcr=stats.chi2.ppf(0.95, 1),
                    chisq2=N * r2.r2, p2=1 - stats.chi2.cdf(N * r2.r2, 2))
sec8_2_bptest = sp.estat(mod1, "hettest", version="iid", print_results=False)
print(sec8_2_bp.params, sec8_2_bptest["statistic"])

# %% [markdown]
# The Goldfeld–Quandt test of the wage equation in metropolitan and rural
# areas (`cps2`), the two-tail critical values and the right-tail one;
# then the *food* data split at the median income, and
# `gqtest(foodeq, point=0.5, alternative="greater", order.by=income)`,
# which is the same split.

# %%
cps2 = read_data("cps2")
wg1 = sp.regress("wage ~ educ + exper", data=cps2[cps2.metro == 1])
wg0 = sp.regress("wage ~ educ + exper", data=cps2[cps2.metro == 0])
df1, df0 = wg1.df_resid, wg0.df_resid
sec8_2_gq_cps2 = scalars(fstat=s2(wg1) / s2(wg0), Flc=stats.f.ppf(0.025, df1, df0), Fuc=stats.f.ppf(0.975, df1, df0),
                         Fc=stats.f.ppf(0.95, df1, df0))
med = food.income.median()
eqli = sp.regress("food_exp ~ income", data=food[food.income <= med])
eqhi = sp.regress("food_exp ~ income", data=food[food.income >= med])
fstat = s2(eqhi) / s2(eqli)
sec8_2_gq_food = scalars(fstat=fstat, Fc=stats.f.ppf(0.95, eqhi.df_resid, eqli.df_resid),
                         pval=1 - stats.f.cdf(fstat, eqhi.df_resid, eqli.df_resid))
print(sec8_2_gq_cps2.params, sec8_2_gq_food.params)

# %% [markdown]
# ## 8.3 Heteroskedasticity-consistent standard errors
#
# HC1 standard errors in the *food* model, and the test of `price + advert
# = 0` in the *andy* model with HC1 and with the usual covariance.

# %%
sec8_3_hc1 = sp.regress("food_exp ~ income", data=food, robust="hc1")
andy = read_data("andy")
sec8_3_andy_bp = sp.estat(sp.regress("sales ~ price + advert", data=andy), "hettest", version="iid",
                          print_results=False)
sec8_3_lh_robust = sp.test(sp.regress("sales ~ price + advert", data=andy, robust="hc1"), "price + advert = 0")
sec8_3_lh = sp.test(sp.regress("sales ~ price + advert", data=andy), "price + advert = 0")
print(sec8_3_hc1.std_errors, sec8_3_lh_robust["statistic"], sec8_3_lh["statistic"])

# %% [markdown]
# ## 8.4 GLS with a known form of variance
#
# `lm(food_exp ~ income, weights=1/income)`.

# %%
food["w"] = 1 / food.income
sec8_4_wls = sp.regress("food_exp ~ income", data=food, weights="w")

# %% [markdown]
# ## 8.5 Grouped data
#
# The wage equation for rural and metropolitan areas, FGLS with weights
# `1/sigma_R^2` and `1/sigma_M^2`, and OLS with `hccm()`'s default HC3
# standard errors.

# %%
rural = sp.regress("wage ~ educ + exper", data=cps2[cps2.metro == 0])
metro = sp.regress("wage ~ educ + exper", data=cps2[cps2.metro == 1])
cps2["wght"] = np.where(cps2.metro == 0, 1 / s2(rural), 1 / s2(metro))
sec8_5_rural, sec8_5_metro = rural, metro
sec8_5_fgls = sp.regress("wage ~ educ + exper + metro", data=cps2, weights="wght")
sec8_5_hc3 = sp.regress("wage ~ educ + exper + metro", data=cps2, robust="hc3")
print(sp.regtable(rural, metro, sec8_5_fgls, sec8_5_hc3))

# %% [markdown]
# ## 8.6 GLS with an unknown form of variance
#
# Regress `log(ehat^2)` on `log(income)`, use `exp(fitted)` as the
# variance, and re-estimate with weights `1/vari`.

# %%
food["lehatsq"] = np.log(np.asarray(mod1.residuals()) ** 2)
sec8_6_var = sp.regress("lehatsq ~ np.log(income)", data=food)
food["wf"] = 1 / np.exp(np.asarray(sec8_6_var.fitted_values()))
sec8_6_fgls = sp.regress("food_exp ~ income", data=food, weights="wf")
print(sp.regtable(mod1, sec8_3_hc1, sec8_4_wls, sec8_6_fgls))

# %% [markdown]
# ## 8.7 Heteroskedasticity in the linear probability model
#
# The *coke* LPM with HC1 standard errors, and GLS with weights
# `1/(p(1-p))` where the fitted probabilities are truncated to [0.01,
# 0.99], or where the observations outside that range are dropped.

# %%
coke = read_data("coke")
fc = "coke ~ pratio + disp_coke + disp_pepsi"
ols = sp.regress(fc, data=coke)
sec8_7_hc1 = sp.regress(fc, data=coke, robust="hc1")
p = np.asarray(ols.fitted_values())
pt = np.clip(p, 0.01, 0.99)
coke["w_trunc"] = 1 / (pt * (1 - pt))
coke["w_omit"] = np.where((p < 0.01) | (p > 0.99), np.nan, 1 / (p * (1 - p)))
sec8_7_trunc = sp.regress(fc, data=coke, weights="w_trunc")
sec8_7_omit = sp.regress(fc, data=coke.dropna(subset=["w_omit"]), weights="w_omit")
print(sp.regtable(ols, sec8_7_hc1, sec8_7_trunc, sec8_7_omit))

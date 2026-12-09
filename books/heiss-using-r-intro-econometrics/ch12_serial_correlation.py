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
# # Chapter 12 — Serial correlation and heteroskedasticity in time series regressions
#
# Heiss and Brunner, *Using R for Introductory Econometrics* (2nd ed.),
# Chapter 12, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch12.do`](stata/ch12.do).
#
# The book fits the time series regressions with `dynlm` and tests with
# `lmtest` (`bgtest`, `dwtest`, `coeftest`); here the lags are pandas
# `shift` columns and the tests go through `sp.estat` (Stata's `estat`):
# `"bgodfrey"`, `"dwatson"`. The book's `orcutt::cochrane.orcutt` is
# `sp.prais(..., method="corc")`. `Example-ARCH.R` uses share prices from
# Yahoo Finance, which change whenever Yahoo revises its adjusted prices;
# it is not repeated here.
#
# Original code for this chapter:
# [`URfIE-downloads/12/`](original/URfIE-downloads/12/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from hr_data import data

# %% [markdown]
# ## 12.1 Testing for serial correlation of the error term
#
# ### `Example-12-1.R` — the static and the expectations-augmented Phillips curve
#
# Regress the residuals on their first lag (years up to 1996), for the
# static model and for the model of the change in inflation.
#
# Stata: `tsset year`, `regress inf unem if year <= 1996`, `predict u, residuals`,
# `regress u L.u`; the same with `D.inf`.

# %%
phillips = data("phillips")
phillips.index = pd.date_range(start="1948", periods=len(phillips), freq="YE").year
yt96 = phillips[phillips["year"] <= 1996].copy()
static = sp.regress('Q("inf") ~ unem', data=yt96)
yt96["resid_s"] = static.residuals(as_series=True)
yt96["resid_s_lag1"] = yt96["resid_s"].shift(1)
ex12_1_static = sp.regress("resid_s ~ resid_s_lag1", data=yt96)

yt96["inf_diff1"] = yt96["inf"].diff()
expaug = sp.regress("inf_diff1 ~ unem", data=yt96)
yt96["resid_ea"] = expaug.residuals(as_series=True)
yt96["resid_ea_lag1"] = yt96["resid_ea"].shift(1)
ex12_1_expaug = sp.regress("resid_ea ~ resid_ea_lag1", data=yt96)
print(sp.regtable(ex12_1_static, ex12_1_expaug, model_labels=["static", "expectations-augmented"]))

# %% [markdown]
# ### `Example-DWtest.R` — Durbin–Watson statistics of both models
#
# `lmtest::dwtest` also gives an exact p-value; the statistic is Stata's
# `estat dwatson`.

# %%
sec12_1_dw_static = sp.estat(static, "dwatson", print_results=False)
sec12_1_dw_expaug = sp.estat(expaug, "dwatson", print_results=False)
print(f"DW static: {sec12_1_dw_static['statistic']:.4f}, "
      f"DW expectations-augmented: {sec12_1_dw_expaug['statistic']:.4f}")

# %% [markdown]
# ### `Example-12-3.R` — testing for AR(3) serial correlation (barium imports)
#
# The Breusch–Godfrey F test by hand (the book's `dynlm` regression of the
# residuals on three lags drops the first three months, and
# `linearHypothesis` tests the lags) and automatically
# (`bgtest(reg, order=3, type="F")`, which sets the missing lagged residuals
# of the first three months to zero, as Stata's `estat bgodfrey` does).
#
# Stata: `regress lchnimp ...`, then the auxiliary regressions and `test`.

# %%
barium = data("barium")
barium.index = pd.date_range(start="1978-02", periods=len(barium), freq="ME")
f12_3 = ("np.log(chnimp) ~ np.log(chempi) + np.log(gas) + np.log(rtwex) + befile6 + affile6 + "
         "afdec6")
ex12_3 = sp.regress(f12_3, data=barium)
barium["resid"] = ex12_3.residuals(as_series=True)
for k in (1, 2, 3):
    barium[f"resid_lag{k}"] = barium["resid"].shift(k)
ex12_3_manual = sp.regress("resid ~ resid_lag1 + resid_lag2 + resid_lag3 + np.log(chempi) + "
                           "np.log(gas) + np.log(rtwex) + befile6 + affile6 + afdec6", data=barium)
ex12_3_bg_manual = sp.test(ex12_3_manual, ["resid_lag1 = 0", "resid_lag2 = 0", "resid_lag3 = 0"])
ex12_3_bg_manual_pval = ex12_3_bg_manual["pvalue"]
print(f"BG F (manual) = {ex12_3_bg_manual['statistic']:.4f} (p = {ex12_3_bg_manual_pval:.4f})")

ex12_3_bg_auto = sp.estat(ex12_3, "bgodfrey", lags=3, version="fstat", print_results=False)
ex12_3_bg_auto_pval = ex12_3_bg_auto["pvalue"]
print(f"BG F (bgtest) = {ex12_3_bg_auto['statistic']:.4f} (p = {ex12_3_bg_auto_pval:.4f})")

# %% [markdown]
# ## 12.2 FGLS estimation
#
# ### `Example-12-4.R` — Cochrane–Orcutt estimation
#
# `orcutt::cochrane.orcutt` iterates Cochrane–Orcutt to convergence, with ρ
# from the regression of the residuals on their lag; so do
# `sp.prais(..., method="corc")` and Stata's `prais, corc`.
#
# Stata: `prais lchnimp lchempi lgas lrtwex befile6 affile6 afdec6, corc`.

# %%
barium["t"] = np.arange(1, len(barium) + 1)
ex12_4 = sp.prais(f12_3, data=barium, method="corc", time="t")
print(ex12_4.summary())

# %% [markdown]
# ## 12.3 Serial correlation-robust inference with OLS
#
# ### `Example-12-7.R` — the Puerto Rican minimum wage
#
# The book's `coeftest(reg, vcovHAC)` uses `sandwich::vcovHAC`: the
# quadratic spectral kernel with Andrews' (1991) automatic bandwidth (2.28
# here) and the factor n/(n − k). StatsPAI 1.48.0 has it:
# `sp.regress(..., robust="hac", hac_kernel="qs", hac_bandwidth="andrews",
# hac_small=True)`; Stata has no built-in quadratic spectral HAC, so the
# do-file computes it in Mata (`qshac.ado`). The book's `vcovHAC` standard
# errors (from running `Example-12-7.R`) are 0.0461 for `log(mincov)`,
# 0.1035 for `log(prgnp)`, 0.3109 for `log(usgnp)` and 0.0054 for the trend.
# Newey–West with two lags, `sp.regress(..., robust="hac", hac_lags=2,
# hac_small=True)` against Stata's `newey, lag(2)`, is compared too.
#
# Stata: `regress lprepop lmincov lprgnp lusgnp time`, then `qshac`; `newey ..., lag(2)`.

# %%
prminwge = data("prminwge")
prminwge["time"] = prminwge["year"] - 1949  # trend(tsdata): 1, 2, ...
f12_7 = "np.log(prepop) ~ np.log(mincov) + np.log(prgnp) + np.log(usgnp) + time"
ex12_7 = sp.regress(f12_7, data=prminwge)
ex12_7_newey = sp.regress(f12_7, data=prminwge, robust="hac", hac_lags=2, hac_small=True)
ex12_7_vcovhac = sp.regress(f12_7, data=prminwge, robust="hac", hac_kernel="qs",
                            hac_bandwidth="andrews", hac_small=True)
print(sp.regtable(ex12_7, ex12_7_vcovhac, ex12_7_newey,
                  model_labels=["default", "vcovHAC (QS, Andrews)", "Newey-West, 2 lags"]))

# %% [markdown]
# ## 12.4 Autoregressive conditional heteroskedasticity
#
# ### `Example-12-9.R` — ARCH in stock returns
#
# Regress the squared residuals of the AR(1) return equation on their lag.
#
# Stata: `regress return L.return`, `predict u, residuals`,
# `generate u2 = u^2`, `regress u2 L.u2`.

# %%
nyse = data("nyse")
nyse["ret"] = nyse["return"]
nyse["ret_lag1"] = nyse["ret"].shift(1)
ar1 = sp.regress("ret ~ ret_lag1", data=nyse)
nyse["resid_sq"] = ar1.residuals(as_series=True) ** 2
nyse["resid_sq_lag1"] = nyse["resid_sq"].shift(1)
ex12_9 = sp.regress("resid_sq ~ resid_sq_lag1", data=nyse)
print(ex12_9.summary())

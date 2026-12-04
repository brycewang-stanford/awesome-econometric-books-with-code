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
# Heiss and Brunner, *Using Python for Introductory Econometrics* (2nd ed.),
# Chapter 12, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch12.do`](stata/ch12.do).
#
# Tests after a regression go through `sp.estat` (Stata's `estat`):
# `"bgodfrey"`, `"dwatson"`, `"archlm"`. Feasible GLS is `sp.prais`.
# `Example-ARCH.py` uses Apple's returns from Yahoo Finance, which change
# whenever Yahoo revises its adjusted prices; it is not repeated here.
#
# Original code for this chapter: [`12/`](original/12/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from hp_data import data

# %% [markdown]
# ## 12.1 Testing for serial correlation of the error term
#
# ### `Example-12-2-Static.py` — a static Phillips curve
#
# Regress the residuals on their first lag (years up to 1996).
#
# Stata: `tsset year`, `regress inf unem if year <= 1996`, `predict u, residuals`,
# `regress u L.u if year <= 1996`.

# %%
phillips = data("phillips")
phillips.index = pd.date_range(start="1948", periods=len(phillips), freq="YE").year
yt96 = phillips[phillips["year"] <= 1996].copy()
static = sp.regress('Q("inf") ~ unem', data=yt96)
yt96["resid_s"] = static.residuals(as_series=True)
yt96["resid_s_lag1"] = yt96["resid_s"].shift(1)
ex12_2_static = sp.regress("resid_s ~ resid_s_lag1", data=yt96)
print(ex12_2_static.summary())

# %% [markdown]
# ### `Example-12-2-ExpAug.py` — the expectations-augmented Phillips curve
#
# Stata: `regress D.inf unem if year <= 1996`, `predict e, residuals`, `regress e L.e`.

# %%
yt96["inf_diff1"] = yt96["inf"].diff()
expaug = sp.regress("inf_diff1 ~ unem", data=yt96)
yt96["resid_ea"] = expaug.residuals(as_series=True)
yt96["resid_ea_lag1"] = yt96["resid_ea"].shift(1)
ex12_2_expaug = sp.regress("resid_ea ~ resid_ea_lag1", data=yt96)
print(ex12_2_expaug.summary())

# %% [markdown]
# ### `Example-DWtest.py` — Durbin–Watson statistics of both models
#
# Stata: `estat dwatson` after each regression.

# %%
sec12_1_dw_static = sp.estat(static, "dwatson", print_results=False)
sec12_1_dw_expaug = sp.estat(expaug, "dwatson", print_results=False)
print(f"DW static: {sec12_1_dw_static['statistic']:.4f}, "
      f"DW expectations-augmented: {sec12_1_dw_expaug['statistic']:.4f}")

# %% [markdown]
# ### `Example-12-4.py` — testing for AR(3) serial correlation (barium imports)
#
# The Breusch–Godfrey F test, automatic (the missing lagged residuals of
# the first three months set to zero, as `acorr_breusch_godfrey` and
# Stata's `estat bgodfrey` do) and by hand (the book's manual regression
# drops those three months).
#
# Stata: `regress lchnimp ...`, then the auxiliary regressions and `test`.

# %%
barium = data("barium")
barium.index = pd.date_range(start="1978-02", periods=len(barium), freq="ME")
f12_4 = ("np.log(chnimp) ~ np.log(chempi) + np.log(gas) + np.log(rtwex) + befile6 + affile6 + "
         "afdec6")
ex12_4 = sp.regress(f12_4, data=barium)
ex12_4_bg_auto = sp.estat(ex12_4, "bgodfrey", lags=3, version="fstat", print_results=False)
ex12_4_bg_auto_pval = ex12_4_bg_auto["pvalue"]
print(f"BG F (auto) = {ex12_4_bg_auto['statistic']:.4f} (p = {ex12_4_bg_auto_pval:.4f})")

barium["resid"] = ex12_4.residuals(as_series=True)
for k in (1, 2, 3):
    barium[f"resid_lag{k}"] = barium["resid"].shift(k)
ex12_4_manual = sp.regress("resid ~ resid_lag1 + resid_lag2 + resid_lag3 + np.log(chempi) + "
                           "np.log(gas) + np.log(rtwex) + befile6 + affile6 + afdec6", data=barium)
ex12_4_bg_manual = sp.test(ex12_4_manual, ["resid_lag1 = 0", "resid_lag2 = 0", "resid_lag3 = 0"])
ex12_4_bg_manual_pval = ex12_4_bg_manual["pvalue"]
print(f"BG F (manual) = {ex12_4_bg_manual['statistic']:.4f} (p = {ex12_4_bg_manual_pval:.4f})")

# %% [markdown]
# ## 12.2 FGLS estimation
#
# ### `Example-12-5.py` — Cochrane–Orcutt estimation
#
# `sp.prais(..., method="corc")` iterates Cochrane–Orcutt to convergence,
# as Stata's `prais, corc`. The book's `GLSAR.iterative_fit` estimates ρ by
# Yule–Walker instead of the residual regression, so its numbers differ
# slightly from these.
#
# Stata: `prais lchnimp lchempi lgas lrtwex befile6 affile6 afdec6, corc`.

# %%
barium["t"] = np.arange(1, len(barium) + 1)
ex12_5 = sp.prais(f12_4, data=barium, method="corc", time="t")
print(ex12_5.summary())

# %% [markdown]
# ## 12.3 Serial correlation-robust inference with OLS
#
# ### `Example-12-1.py` — the Puerto Rican minimum wage
#
# The book's `fit(cov_type="HAC", cov_kwds={"maxlags": 2})` is the
# Newey–West estimator with two lags and no small-sample correction:
# `sp.regress(..., robust="hac", hac_lags=2)`. Stata's `newey` multiplies
# the variance by n/(n − k); `hac_small=True` does the same.
#
# Stata: `newey lprepop lmincov lprgnp lusgnp time, lag(2)`, rescaled by
# (n − k)/n for the first version.

# %%
prminwge = data("prminwge")
prminwge["time"] = prminwge["year"] - 1949
f12_1 = "np.log(prepop) ~ np.log(mincov) + np.log(prgnp) + np.log(usgnp) + time"
ex12_1 = sp.regress(f12_1, data=prminwge)
ex12_1_hac = sp.regress(f12_1, data=prminwge, robust="hac", hac_lags=2)
ex12_1_newey = sp.regress(f12_1, data=prminwge, robust="hac", hac_lags=2, hac_small=True)
print(sp.regtable(ex12_1, ex12_1_hac, ex12_1_newey,
                  model_labels=["default", "HAC (book)", "HAC (Stata newey)"]))

# %% [markdown]
# ## 12.4 Autoregressive conditional heteroskedasticity
#
# ### `Example-12-9.py` — ARCH in stock returns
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

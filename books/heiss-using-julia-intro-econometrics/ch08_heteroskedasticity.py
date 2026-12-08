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
# Heiss and Brunner, *Using Julia for Introductory Econometrics*,
# Chapter 8, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch08.do`](stata/ch08.do).
#
# The book computes White's original HC0 standard errors by hand
# (`calc-white-se.jl`, and `Example-8-2-manual.jl` once more through the
# partialled-out regressors): `sp.regress(..., robust="hc0")`. Stata has no
# HC0 option, so the do-file rescales `vce(robust)` (HC1) by (n − k)/n.
# The book's weighted least squares multiply every variable, the constant
# included, by $w = 1/\sqrt{h}$ and fit OLS without a constant; that is
# `sp.regress(..., weights=1/h)`, Stata's `[aw = 1/h]`.
#
# Original code for this chapter: [`08/`](original/JlSource/08/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from hj_data import data
from hjfit import scalars

# %% [markdown]
# ## 8.1 Heteroskedasticity-robust inference
#
# ### `Example-8-2.jl`, `Example-8-2-manual.jl` — heteroskedasticity-robust standard errors
#
# Stata: `regress cumgpa sat hsperc tothrs female black white if spring == 1`,
# and with `vce(robust)` rescaled to HC0.

# %%
gpa3 = data("gpa3")
spring = gpa3[gpa3["spring"] == 1]
f8_2 = "cumgpa ~ sat + hsperc + tothrs + female + black + white"
ex8_2 = sp.regress(f8_2, data=spring)
ex8_2_hc0 = sp.regress(f8_2, data=spring, robust="hc0")
print(sp.regtable(ex8_2, ex8_2_hc0, model_labels=["default", "White (HC0)"]))

# %% [markdown]
# ### `Example-8-2-cont.jl` — robust F tests
#
# The joint test of `black` and `white` with the default and the HC0
# variance (the book: GLM.jl's `ftest`, and statsmodels' `f_test` through
# PyCall for HC0).
#
# Stata: `test black white` after each regression.

# %%
hyp = ["black = 0", "white = 0"]
ex8_2_f_default = sp.test(ex8_2, hyp)
ex8_2_f_hc0 = sp.test(ex8_2_hc0, hyp)
ex8_2_p_default, ex8_2_p_hc0 = (t["pvalue"] for t in (ex8_2_f_default, ex8_2_f_hc0))
print(pd.DataFrame({k: [t["statistic"], t["pvalue"]] for k, t in
                    {"default": ex8_2_f_default, "HC0": ex8_2_f_hc0}.items()},
                   index=["F", "p"]))

# %% [markdown]
# ## 8.2 Heteroskedasticity tests
#
# ### `Example-8-4.jl` — heteroskedasticity in housing price equations
#
# The Breusch–Pagan test in its LM form ($nR^2$ of the squared residuals on
# the regressors, Koenker's version, as the book's `WhiteTest(X, u,
# type=:linear)` of HypothesisTests.jl) and its F form.
#
# Stata: `regress price lotsize sqrft bdrms`, `estat hettest, rhs iid`,
# `estat hettest, rhs fstat`.

# %%
hprice1 = data("hprice1")
ex8_4 = sp.regress("price ~ lotsize + sqrft + bdrms", data=hprice1)
ex8_4_bp_lm = sp.estat(ex8_4, "hettest", print_results=False)
ex8_4_bp_lm_pval = ex8_4_bp_lm["pvalue"]
ex8_4_bp_f = sp.estat(ex8_4, "hettest", version="fstat", print_results=False)
ex8_4_bp_f_pval = ex8_4_bp_f["pvalue"]
print(f"BP LM = {ex8_4_bp_lm['statistic']:.4f} (p = {ex8_4_bp_lm_pval:.4f}); "
      f"F = {ex8_4_bp_f['statistic']:.4f} (p = {ex8_4_bp_f_pval:.4f})")

# %% [markdown]
# The F form by hand, as in the book: the overall F of the regression of
# the squared residuals on the regressors.

# %%
hprice1["resid_sq"] = ex8_4.residuals() ** 2
ex8_4_aux = sp.regress("resid_sq ~ lotsize + sqrft + bdrms", data=hprice1)
print(ex8_4_aux.diagnostics["F-statistic"])

# %% [markdown]
# ### `Example-8-5.jl` — BP and White tests in the log housing price equation
#
# The special form of White's test regresses the squared residuals on the
# fitted values and their squares.
#
# Stata: `estat hettest, rhs iid`; `predict yhat`, `regress u2 yhat yhat2`, $nR^2$.

# %%
ex8_5 = sp.regress("np.log(price) ~ np.log(lotsize) + np.log(sqrft) + bdrms", data=hprice1)
ex8_5_bp = sp.estat(ex8_5, "hettest", print_results=False)
ex8_5_bp_pval = ex8_5_bp["pvalue"]
ex8_5_white = sp.estat(ex8_5, "white", variables="fitted", print_results=False)
ex8_5_white_pval = ex8_5_white["pvalue"]
print(f"BP = {ex8_5_bp['statistic']:.4f} (p = {ex8_5_bp_pval:.4f}); "
      f"White = {ex8_5_white['statistic']:.4f} (p = {ex8_5_white_pval:.4f})")

# %% [markdown]
# ## 8.3 Weighted least squares
#
# ### `Example-8-6.jl` — financial wealth equation
#
# Single-person households: OLS with HC0 standard errors, then WLS with
# weights 1/inc (the book's transformation by $1/\sqrt{inc}$).
#
# Stata: `regress nettfa inc agesq25 male e401k if fsize == 1, vce(robust)` (as HC0),
# `regress ... [aw = 1/inc]`.

# %%
k401ksubs = data("401ksubs")
sub = k401ksubs[k401ksubs["fsize"] == 1].copy()
sub["w"] = 1 / sub["inc"]
f8_6 = "nettfa ~ inc + I((age-25)**2) + male + e401k"
ex8_6_ols = sp.regress(f8_6, data=sub, robust="hc0")
ex8_6_wls = sp.regress(f8_6, data=sub, weights="w")
print(sp.regtable(ex8_6_ols, ex8_6_wls, model_labels=["OLS (HC0)", "WLS"]))

# %% [markdown]
# ### `WLS-Robust.jl` — WLS with heteroskedasticity-robust standard errors
#
# The book applies its HC0 function to the transformed regression.
#
# Stata: `regress ... [aw = 1/inc], vce(robust)`, rescaled to HC0.

# %%
sec8_1_wls_default = ex8_6_wls
sec8_1_wls_hc0 = sp.regress(f8_6, data=sub, weights="w", robust="hc0")
print(sp.regtable(sec8_1_wls_default, sec8_1_wls_hc0, model_labels=["default", "HC0"]))

# %% [markdown]
# ### `Example-8-7.jl` — demand for cigarettes: feasible GLS
#
# Regress $\log \hat u^2$ on the regressors; the weights are
# $1/\exp(\widehat{\log u^2})$.
#
# Stata: `regress cigs lincome lcigpric educ age agesq restaurn`,
# `estat hettest, rhs iid`, `generate logu2 = log(u^2)`, `regress logu2 ...`,
# `predict g`, `regress cigs ... [aw = 1/exp(g)]`.

# %%
smoke = data("smoke")
f8_7 = "cigs ~ np.log(income) + np.log(cigpric) + educ + age + I(age**2) + restaurn"
ex8_7_ols = sp.regress(f8_7, data=smoke)
ex8_7_bp = sp.estat(ex8_7_ols, "hettest", print_results=False)
ex8_7_bp_pval = ex8_7_bp["pvalue"]
smoke["logu2"] = np.log(ex8_7_ols.residuals() ** 2)
ex8_7_fgls_aux = sp.regress("logu2 ~ np.log(income) + np.log(cigpric) + educ + age + I(age**2) + restaurn",
                            data=smoke)
smoke["w"] = 1 / np.exp(ex8_7_fgls_aux.fitted_values())
ex8_7_wls = sp.regress(f8_7, data=smoke, weights="w")
print(sp.regtable(ex8_7_ols, ex8_7_fgls_aux, ex8_7_wls, model_labels=["OLS", "log u^2", "FGLS"]))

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
# # Chapter 15 — Instrumental variables estimation and two stage least squares
#
# Heiss and Brunner, *Using R for Introductory Econometrics* (2nd ed.),
# Chapter 15, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch15.do`](stata/ch15.do).
#
# The book's `AER::ivreg(y ~ x2 + x1 | z1 + z2 + x1)` is `sp.ivreg("y ~ x1 + (x2 ~ z1 + z2)", data=...)`: 2SLS with the
# classical variance and the n − k degrees of freedom of Stata's
# `ivregress 2sls ..., small`. StatsPAI lists the instrumented regressors
# after the exogenous ones and Stata lists them first; `endog_first` only
# reorders the terms for the comparison.
#
# Original code for this chapter:
# [`URfIE-downloads/15/`](original/URfIE-downloads/15/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from hr_data import data
from hrfit import endog_first, scalars

# %% [markdown]
# ## 15.1 Instrumental variables in simple regression models
#
# ### `Example-15-1.R` — return to education for married women
#
# The OLS and IV slopes by hand (ratios of sample covariances), then both
# regressions, with the father's education as the instrument.
#
# Stata: `regress lwage educ`, `ivregress 2sls lwage (educ = fatheduc), small`.

# %%
mroz = data("mroz").dropna(subset=["lwage"])
cov_yz = np.cov(mroz["lwage"], mroz["fatheduc"])[1, 0]
cov_xy = np.cov(mroz["educ"], mroz["lwage"])[1, 0]
cov_xz = np.cov(mroz["educ"], mroz["fatheduc"])[1, 0]
var_x = np.var(mroz["educ"], ddof=1)
ex15_1_manual = scalars(b_ols=cov_xy / var_x, b_iv=cov_yz / cov_xz)
print(ex15_1_manual.params)

ex15_1_ols = sp.regress("np.log(wage) ~ educ", data=mroz)
iv15_1 = sp.ivreg("np.log(wage) ~ (educ ~ fatheduc)", data=mroz)
ex15_1_iv = endog_first(iv15_1, "educ")
print(sp.regtable(ex15_1_ols, iv15_1, model_labels=["OLS", "IV"]))

# %% [markdown]
# ### `Example-15-4.R` — using college proximity as an IV for education
#
# The reduced form (is `nearc4` relevant?), OLS and IV.
#
# Stata: `regress educ nearc4 exper expersq ...`, `regress lwage educ exper expersq ...`,
# `ivregress 2sls lwage (educ = nearc4) exper expersq ..., small`.

# %%
card = data("card")
ctrl = ("exper + I(exper**2) + black + smsa + south + smsa66 + reg662 + reg663 + reg664 + reg665 + "
        "reg666 + reg667 + reg668 + reg669")
ex15_4_redf = sp.regress("educ ~ nearc4 + " + ctrl, data=card)
ex15_4_ols = sp.regress("np.log(wage) ~ educ + " + ctrl, data=card)
iv15_4 = sp.ivreg(f"np.log(wage) ~ {ctrl} + (educ ~ nearc4)", data=card)
ex15_4_iv = endog_first(iv15_4, "educ")
print(sp.regtable(ex15_4_redf, ex15_4_ols, iv15_4, model_labels=["reduced form", "OLS", "IV"],
                  keep=["nearc4", "educ", "exper", "black"]))

# %% [markdown]
# ## 15.2 More exogenous regressors
#
# ## 15.3 Two stage least squares
#
# ### `Example-15-5.R` — return to education for working women
#
# The first stage, a second stage on the fitted values by hand (right
# coefficients, wrong standard errors), and 2SLS with both parents'
# education as instruments.
#
# Stata: `regress educ exper expersq motheduc fatheduc`, `predict educ_hat`,
# `regress lwage educ_hat exper expersq`,
# `ivregress 2sls lwage (educ = motheduc fatheduc) exper expersq, small`.

# %%
ex15_5_redf = sp.regress("educ ~ exper + I(exper**2) + motheduc + fatheduc", data=mroz)
mroz["educ_fitted"] = ex15_5_redf.fitted_values()
ex15_5_secstg = sp.regress("np.log(wage) ~ educ_fitted + exper + I(exper**2)", data=mroz)
iv15_5 = sp.ivreg("np.log(wage) ~ exper + I(exper**2) + (educ ~ motheduc + fatheduc)", data=mroz)
ex15_5_iv = endog_first(iv15_5, "educ")
print(sp.regtable(ex15_5_redf, ex15_5_secstg, iv15_5,
                  model_labels=["1st stage", "2nd stage by hand", "2SLS"]))

# %% [markdown]
# ## 15.4 Testing for exogeneity of the regressors
#
# ### `Example-15-7.R` — the regression-based Hausman test
#
# Add the first-stage residuals to the structural equation; their t test
# is the test of exogeneity of `educ`.
#
# Stata: `predict v, residuals` after the first stage, `regress lwage v educ exper expersq`.

# %%
mroz["resid"] = ex15_5_redf.residuals(as_series=True)
ex15_7 = sp.regress("np.log(wage) ~ resid + educ + exper + I(exper**2)", data=mroz)
print(ex15_7.summary())

# %% [markdown]
# ## 15.5 Testing overidentifying restrictions
#
# ### `Example-15-8.R` — Sargan's test
#
# Regress the 2SLS residuals on all exogenous variables; n·R² is χ² with
# one degree of freedom (two instruments, one endogenous regressor).
#
# Stata: `predict u, residuals` after `ivregress`, `regress u exper expersq motheduc fatheduc`;
# `estat overid` gives the same Sargan statistic.

# %%
ex15_8_iv = ex15_5_iv
mroz["resid_iv"] = iv15_5.residuals(as_series=True)
aux = sp.regress("resid_iv ~ exper + I(exper**2) + motheduc + fatheduc", data=mroz)
r2 = aux.r2
n = aux.nobs
teststat = n * r2
pval = 1 - stats.chi2.cdf(teststat, 1)
ex15_8_sargan = scalars(r2=r2, n=n, teststat=teststat, pval=pval)
print(ex15_8_sargan.params)

# %% [markdown]
# ## 15.6 Instrumental variables with panel data
#
# ### `Example-15-10.R` — job training and worker productivity
#
# The book's `plm(log(scrap) ~ hrsemp | grant, model="fd")` on 1987 and
# 1988: IV in first differences, with a constant. Here the differences are
# taken by hand and the change in scrap rates is regressed on the change in
# training hours by `sp.ivreg`, with the change in the grant as the
# instrument.
#
# Stata: `xtset fcode year`, `ivregress 2sls D.lscrap (D.hrsemp = D.grant) if year == 1988, small`.

# %%
jtrain = data("jtrain").dropna(subset=["lscrap"])
jtrain = jtrain[["lscrap", "hrsemp", "grant", "year", "fcode"]]
j8788 = jtrain[jtrain["year"].isin([1987, 1988])].sort_values(["fcode", "year"]).copy()
for v in ["lscrap", "hrsemp", "grant"]:
    j8788[f"{v}_diff1"] = j8788.groupby("fcode")[v].diff()
j8788 = j8788.dropna()
iv15_10 = sp.ivreg("lscrap_diff1 ~ (hrsemp_diff1 ~ grant_diff1)", data=j8788)
ex15_10 = endog_first(iv15_10, "hrsemp_diff1")
print(iv15_10.summary())

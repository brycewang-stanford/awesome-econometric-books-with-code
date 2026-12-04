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
# # Chapter 10 — Endogeneity and instrumental variables
#
# 陈强《计量经济学及Stata应用》(2nd ed., 2023), Chapter 10: the return to
# schooling in Griliches' (1976) data of 758 young men, with IQ, a noisy proxy
# for ability, instrumented by mother's education (`med`) and the score on
# the "Knowledge of the World of Work" test (`kww`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch10.do`](stata/ch10.do) (the author's
# `Chapter_10.do`).
#
# | Stata | StatsPAI |
# |---|---|
# | `ivregress 2sls y x (w = z), r` | `sp.iv("y ~ x + (w ~ z)", robust="robust", small=False)` |
# | `ivregress liml ..., r` | `sp.iv(..., method="liml", robust="robust", small=False)` |
# | `first` | `sp.regress` of the first stage; its F in `model_info["first_stage"]` |
# | `estat overid` (after `, r`) | `sp.estat(fit, "overid")["score"]` |
# | `estat firststage` | `sp.estat(fit, "firststage")` |
# | `hausman iv ols, constant sigmamore` | `sp.hausman(iv, ols, constant=True, sigmamore=True)` |
# | `estat endogenous` | `sp.estat(fit, "endogenous")` |
#
# `ivregress` without `small` reports large-sample statistics (no `N/(N-K)`
# factor); `sp.iv` reports the `small` ones unless `small=False`.
#
# Original code for this chapter: [`Chapter_10.do`](original/Chapter_10.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cq_data import read_data
from cqfit import scalars

g = read_data("grilic")

# %% [markdown]
# ## 10.9 OLS without and with IQ
#
# ```stata
# reg lnw s expr tenure rns smsa,r
# reg lnw s iq expr tenure rns smsa,r
# ```

# %%
sec10_9_ols_no_iq = sp.regress("lnw ~ s + expr + tenure + rns + smsa", data=g, robust="hc1")
sec10_9_ols_with_iq = sp.regress("lnw ~ s + iq + expr + tenure + rns + smsa", data=g, robust="hc1")

# %% [markdown]
# ## 10.9 2SLS with robust standard errors and the over-identification test
#
# ```stata
# ivregress 2sls lnw s expr tenure rns smsa (iq=med kww),r first
# estat overid
# ```
#
# With a robust VCE `estat overid` reports Wooldridge's score test.

# %%
fiv = "lnw ~ s + expr + tenure + rns + smsa + (iq ~ med + kww)"
sec10_9_first = sp.regress("iq ~ s + expr + tenure + rns + smsa + med + kww", data=g, robust="hc1")
sec10_9_tsls = sp.iv(fiv, data=g, robust="robust", small=False)
fs = sec10_9_tsls.model_info["first_stage"][0]
sec10_9_first_test = scalars(F=fs["f_statistic"], df=fs["f_df"][0], df_r=fs["f_df"][1])
ov = sp.estat(sec10_9_tsls, "overid", print_results=False)
sec10_9_overid = scalars(score=ov["score"], df=ov["df"])
print(sec10_9_tsls.summary())
print(f"robust first-stage F = {fs['f_statistic']:.2f}; score chi2(1) = {ov['score']:.4f} (p = {ov['score_pvalue']:.3f})")

# %% [markdown]
# ## 10.9 Weak instruments and LIML
#
# ```stata
# quietly ivregress 2sls lnw s expr tenure rns smsa (iq=med kww)
# estat firststage
# ivregress liml lnw s expr tenure rns smsa (iq=med kww),r
# ```
#
# `sp.estat(..., "firststage")` returns the partial R², F and minimum
# eigenvalue; the first stage's R² and adjusted R² come from its regression.

# %%
sec10_9_iv = sp.iv(fiv, data=g, small=False)
fst = sp.estat(sec10_9_iv, "firststage", print_results=False)
sec10_9_firststage = scalars(r2=sec10_9_first.r2, r2_a=sec10_9_first.r2_adj, partial_r2=fst["partial_r2"],
                             F=fst["statistic"], mineig=fst["minimum_eigenvalue"])
print(fst["interpretation"])
sec10_9_liml = sp.iv(fiv, data=g, method="liml", robust="robust", small=False)

# %% [markdown]
# ## 10.9 Hausman and Durbin-Wu-Hausman tests
#
# ```stata
# qui reg lnw iq s expr tenure rns smsa
# estimates store ols
# qui ivregress 2sls lnw s expr tenure rns smsa (iq=med kww)
# estimates store iv
# hausman iv ols,constant sigmamore
# estat endogenous
# ```

# %%
ols = sp.regress("lnw ~ iq + s + expr + tenure + rns + smsa", data=g)
h = sp.hausman(sec10_9_iv, ols, constant=True, sigmamore=True)
sec10_9_hausman = scalars(chi2=h["statistic"], df=h["df"])
en = sp.estat(sec10_9_iv, "endogenous", print_results=False)
sec10_9_endog = scalars(durbin=en["durbin"], wu=en["statistic"])
print(f"Hausman chi2({h['df']}) = {h['statistic']:.3f}; Durbin = {en['durbin']:.3f}, "
      f"Wu-Hausman {en['statistic_label']} = {en['statistic']:.3f}")

# %% [markdown]
# ## 10.9 The four estimates side by side
#
# ```stata
# estimates table ols_no_iq ols_with_iq tsls liml, b se
# esttab ols_no_iq ols_with_iq tsls liml, se r2 mtitle star(* 0.1 ** 0.05 *** 0.01)
# ```
#
# The numbers are those compared above.

# %%
print(sp.regtable(sec10_9_ols_no_iq, sec10_9_ols_with_iq, sec10_9_tsls, sec10_9_liml,
                  model_labels=["OLS no IQ", "OLS with IQ", "2SLS", "LIML"]))

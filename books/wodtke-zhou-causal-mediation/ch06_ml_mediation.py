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
# # Chapter 6 — Multiply robust and debiased machine-learning estimators
#
# Wodtke and Zhou, *Causal Mediation Analysis* (2026), Chapter 6, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# Table 6.1 introduces the estimators on the simplest target, the ATE of
# college attendance (`att22`) on std. CES-D in the NLSY79 (N = 3,334).
#
# | Book (Stata) | StatsPAI | Stata |
# |---|---|---|
# | `regimp` (regression imputation, pooled model `reg Y D C`) | `sp.g_computation(by_arm=False)` | the book's program |
# | `teffects ra (Y C) (D)` (one model per arm) | `sp.g_computation(by_arm=True)` | `teffects ra` |
# | `teffects ipw (Y) (D C)` | `sp.ipw(cross_fit=False)` | `teffects ipw` |
# | `ipwate` (IPW, weights censored at the 1st/99th centiles within each arm) | `sp.ipw(truncate=(0.01, 0.99), truncate_by="arm", truncate_quantile="centile")` | the book's program |
# | `teffects aipw (Y C) (D C)` | `sp.aipw(cross_fit=False, trim=0.0)` | `teffects aipw` |
# | `drate` (AIPW with the pooled outcome model and censored weights) | `sp.regress` + `sp.logit` | the book's program |
#
# **Not covered.**
# - The forest DML estimator of the ATE (`rforest`, 5-fold cross-fitting):
#   `sp.dml(model="irm")` exists, but with a different forest
#   implementation the numbers cannot match.
# - Tables 6.2–6.5: multiply robust (`cmed mr`, `mrmed`, `mrpath`, the
#   program `mrvent`) and debiased machine-learning (`cmed dml`, `dmlmed`,
#   `dmlpath`, `dmlvent`) estimators of natural, interventional and
#   path-specific effects, on the NLSY79 and the Crimean Tatar data.
#   StatsPAI has no multiply robust or DML **mediation** estimator.
# - The bootstrap intervals (2,000 replications).
#
# Original code: [`original/code/ch6/`](original/code/ch6/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cmfit import scalars, nlsy, NLSY_C

C = NLSY_C
D = "att22"
nl = nlsy("ever_unemp_age3539", "log_faminc_adj_age3539")
print(len(nl))

# %% [markdown]
# ## Regression imputation
#
# `regimp` fits one linear model `reg Y D C`, imputes it at D = 0 and 1 for
# everyone and averages: `sp.g_computation(by_arm=False)`. `teffects ra`
# fits a model per arm: `by_arm=True`.

# %%
ra = sp.g_computation(nl, "y", D, C, n_boot=200, seed=3308004)
ols = sp.regress(f"y ~ {D} + {' + '.join(C)}", nl)
psi = {a: ols.predict(nl.assign(**{D: float(a)})).mean() for a in (0, 1)}
ex6_1_ra = scalars(psi0=psi[0], psi1=psi[1], ATE=ra.estimate)
ra_arm = sp.g_computation(nl, "y", D, C, by_arm=True, n_boot=200, seed=3308004)
ex6_1_teffects_ra = scalars(ATE=ra_arm.estimate, POmean0=ra_arm.model_info["pomean0"])
ex6_1_ra, ex6_1_teffects_ra

# %% [markdown]
# ## Inverse probability weighting
#
# Without censoring, `sp.ipw` (logit propensity on C, normalized weights,
# no cross-fitting) is `teffects ipw`. The book's `ipwate` censors the
# weights at the 1st and 99th centiles **within each arm** (Stata `centile`,
# the (N + 1)p interpolation) and then runs a weighted regression of Y on D:
# `sp.ipw(truncate=(0.01, 0.99), truncate_by="arm",
# truncate_quantile="centile")`. The default `truncate_by="pooled"` takes the
# percentiles over both arms (ATE −0.151 here, against the book's −0.170).
# The censored weights are also built by hand below, for `drate`.

# %%
ipw = sp.ipw(nl, "y", D, C, cross_fit=False, n_bootstrap=200, seed=3308004)
ex6_1_teffects_ipw = scalars(ATE=ipw.estimate)

ps = sp.logit(f"{D} ~ {' + '.join(C)}", nl).predict(nl)
w = np.where(nl[D] == 1, 1 / ps, 1 / (1 - ps))
for a in (0, 1):
    g = nl[D].to_numpy() == a
    lo, hi = np.percentile(w[g], [1, 99], method="weibull")
    w[g] = np.clip(w[g], lo, hi)
ipw_c = sp.ipw(nl, "y", D, C, cross_fit=False, truncate=(0.01, 0.99), truncate_by="arm",
               truncate_quantile="centile", n_bootstrap=200, seed=3308004)
po = ipw_c.model_info["potential_outcome_means"]
ex6_1_ipw_censored = scalars(psi0=po[0], psi1=po[1], ATE=ipw_c.estimate)
print("sp.ipw(truncate=(.01, .99)), pooled:",
      sp.ipw(nl, "y", D, C, cross_fit=False, truncate=(0.01, 0.99), n_bootstrap=50, seed=3308004).estimate)
ex6_1_teffects_ipw, ex6_1_ipw_censored

# %% [markdown]
# ## Doubly robust (AIPW)
#
# `teffects aipw` (per-arm linear outcome models, uncensored weights) is
# `sp.aipw(cross_fit=False, trim=0.0)`; StatsPAI's defaults (`trim=0.01`,
# 5-fold cross-fitting) give −0.160 instead of −0.154. The book's `drate`
# uses the pooled outcome model and the censored weights above:
# ψ_a = mean[ŷ(a) + w 1{D = a} (Y − ŷ)].

# %%
aipw = sp.aipw(nl, "y", D, C, cross_fit=False, trim=0.0)
ex6_1_teffects_aipw = scalars(ATE=aipw.estimate, POmean0=aipw.model_info["potential_outcome_means"][0])
res = nl["y"] - ols.predict(nl)
dr = {a: (ols.predict(nl.assign(**{D: float(a)})) + w * (nl[D] == a) * res).mean() for a in (0, 1)}
ex6_1_dr_censored = scalars(psi0=dr[0], psi1=dr[1], ATE=dr[1] - dr[0])
ex6_1_teffects_aipw, ex6_1_dr_censored

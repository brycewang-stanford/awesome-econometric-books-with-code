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
# # Chapter 3 — Regularization
#
# Matt Taddy, *Business Data Science* (McGraw-Hill, 2019), Chapter 3,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch03.do`](stata/ch03.do) is the Stata reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata reference |
# |---|---|---|
# | `glm(FAIL ~ ., family=binomial)` | `sp.logit` | `logit` |
# | `fdr_cut(pvals)` (with `N + 1`) | `sp.adjust_pvalues(method="bh")` at `q N/(N+1)` | `bh.ado` |
# | K-fold out-of-sample R² loop | `sp.logit` per fold, `r2_dev` | `logit` per fold |
# | `step(null, scope=formula(full), dir="forward")` | `sp.stepwise(method="forward", criterion="aic")` | forward search written out in the do-file |
# | `gamlr(x, y, family=...)`, `cv.gamlr(...)` | `sp.glmnet` on a fixed path with given folds | `lasso linear`; lassopack's `lassologit` (see [`stata/cvlam.ado`](stata/cvlam.ado)) |
#
# **How the numbers compare with the book's.** The regressions, the FDR
# cut and the forward stepwise search use the book's data and rules, so
# they reproduce the book (25 significant signals at FDR 10%, about 70
# variables chosen by forward stepwise). The lasso is where the programs
# differ. The book runs Taddy's `gamlr`, which:
#
# * scales the penalty of each coefficient by the standard deviation of its
#   regressor (as `glmnet`, `sp.glmnet` and Stata's `lasso` do), but
# * chooses the penalty by the corrected AIC (AICc) along the path by
#   default, or by 5-fold cross-validation (`cv.gamlr`), with its own random
#   folds, and
# * also offers a non-convex "gamma lasso" (`gamma=Inf` is the stepwise path
#   of the browser example).
#
# `sp.glmnet` solves the same lasso problem as `gamlr` with `gamma=0`
# (penalty `lambda` on `-loglik/n`). Its path starts at the same
# `lambda_max` and runs down to `lambda.min.ratio = 0.01`, `gamlr`'s
# default. Here the folds are drawn once with NumPy and saved, and the
# cross-validation fits every fold at exactly the full-sample penalties, so
# Stata repeats the whole computation: the cross-validated error curve, the
# selected penalties (CV-min and 1se) and the coefficients there. The
# book's own printed numbers (AICc choices, its random folds) are not
# expected to match: AICc selection is not in StatsPAI, and the folds
# differ.
#
# **Not covered:**
#
# * AICc, AIC and BIC selection along a `gamlr` path (no information
#   criteria on `sp.glmnet`'s path; see the problem report);
# * the gamma lasso (`gamma > 0`, `gamma = Inf` forward stepwise path):
#   StatsPAI's lasso is the convex L1 penalty only;
# * the hockey player model (`hockey.R`): a sparse 69,449 × 2,632 design
#   (goals × game configurations, teams and players). `sp.glmnet` takes
#   dense DataFrame columns (1.5 GB here) and its coordinate descent on it
#   is too slow for a chapter script; its parametric bootstrap and
#   subsampling for lasso uncertainty (100 refits each) likewise.
#
# Original code for this chapter:
# [`semiconductor.R`](original/examples/semiconductor.R),
# [`browsers.R`](original/examples/browsers.R),
# [`hockey.R`](original/examples/hockey.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bds_data import read, save
from bdsfit import cv_summary, deviance, deviance_logit, folds, lasso_cv, nonzero, nums

# %% [markdown]
# ## 3.1 False discovery: 200 signals of semiconductor failure
#
# 1,477 chips, a failure indicator and 200 diagnostic signals. The full
# logistic regression fits well in sample (deviance R² 0.56 in the book).

# %%
SC = read("semiconductor.csv").copy()
sig = [c for c in SC.columns if c != "FAIL"]
sec3_1_full = sp.logit(y="FAIL", x=sig, data=SC)
r2_full = sec3_1_full.model_info["pseudo_r2"]
print(f"in-sample R2 of the full model: {r2_full:.4f}")

# %% [markdown]
# The book's `fdr_cut` for this example compares the ordered p-values with
# `q k / (N + 1)`: that is the Benjamini–Hochberg rule at `q N / (N + 1)`.

# %%
pvals = sec3_1_full.pvalues.drop("Intercept")
q = 0.1 * len(pvals) / (len(pvals) + 1)
disc = sp.adjust_pvalues(pvals.to_numpy(), method="bh") <= q
alpha = float(pvals[disc].max())
signif = list(pvals.index[pvals <= alpha])
sec3_1_fdr = nums(discoveries=len(signif), cutoff=alpha)
print(f"{len(signif)} signals at FDR 10% (p-value cut-off {alpha:.4g})")
plt.hist(pvals, bins=20, color="lightblue")
plt.xlabel("p-value")
plt.show()

# %%
sec3_1_cut = sp.logit(y="FAIL", x=signif, data=SC)
sec3_1_r2 = nums(full=r2_full, cut=sec3_1_cut.model_info["pseudo_r2"])
print(sec3_1_r2.params)

# %% [markdown]
# ## 3.2 Out-of-sample experiment
#
# Ten random folds (drawn with NumPy and saved for Stata). For each fold,
# fit the full and the cut model on the other nine and compute the
# out-of-sample deviance R². The R code's `cutvar` is the list of the 25
# significant signals. The deviance is computed from the linear index (see
# Chapter 2).
#
# Without the first fold the 200 signals separate failures from the rest
# completely: the maximum-likelihood estimates do not exist (`sp.logit`
# says so), and the coefficients, and that fold's huge negative R², are
# wherever the optimizer stopped (Stata's `logit` stops with "convergence
# not achieved"). That fit is kept in the table but not compared.

# %%
foldid = folds(len(SC), 10, seed=3)
save(pd.DataFrame({"fold": foldid}), "sc_folds")
oos = {"full": [], "cut": []}
separated = set()
for k in range(1, 11):
    tr, te = SC[foldid != k], SC[foldid == k]
    for name, xs in [("full", sig), ("cut", signif)]:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            fit = sp.logit(y="FAIL", x=xs, data=tr)
        if any("Complete separation" in str(w.message) for w in caught):
            separated.add(f"{name}{k}")
        eta = fit.params["Intercept"] + te[xs].to_numpy() @ fit.params[xs].to_numpy()
        d0 = deviance(te["FAIL"], np.full(len(te), te["FAIL"].mean()), "binomial")
        oos[name].append(1 - deviance_logit(te["FAIL"], eta) / d0)
OOS = pd.DataFrame(oos, index=range(1, 11))
sec3_2_oos = nums(**{f"{m}{k}": OOS.loc[k, m] for m in ("full", "cut") for k in range(1, 11)
                      if f"{m}{k}" not in separated})
print("no finite MLE (not compared):", sorted(separated))
print(OOS.round(3))
print(OOS.mean().round(3))
OOS.boxplot(color="purple")
plt.ylabel("R2")
plt.show()

# %% [markdown]
# ## 3.2 Forward stepwise regression
#
# The book's `step()` starts from `glm(FAIL ~ 1)` with the Gaussian family:
# a linear probability model, adding at each step the signal that lowers
# the AIC most, until none does.

# %%
fwd = sp.stepwise(SC, "FAIL", sig, method="forward", criterion="aic", verbose=False)
sec3_2_fwd_n = len(fwd.selected)
sec3_2_fwd = sp.regress("FAIL ~ " + " + ".join(fwd.selected), data=SC)
print(f"forward stepwise chooses {sec3_2_fwd_n} signals: {fwd.selected[:8]} ...")

# %% [markdown]
# ## 3.3 The lasso path for the semiconductors
#
# A logistic lasso on the 200 signals (penalties scaled by each signal's
# standard deviation, as in `gamlr`), its path down to 1% of the largest
# penalty, and 5-fold cross-validation (the default of `cv.gamlr`). The book
# reports the CV-min choice (60 to 70 signals at log λ ≈ −4.8) and notes
# that the 1se rule usually keeps none.

# %%
cvfold = folds(len(SC), 5, seed=4)
save(SC.assign(fold=cvfold), "sc_lasso")
sclasso = lasso_cv(SC, "FAIL", sig, cvfold, family="binomial", lambda_min_ratio=0.01)
save(pd.DataFrame({"lambda": sclasso.path["lambda"]}), "sc_lambda")
sec3_3_sc_cv = cv_summary(sclasso)
sec3_3_sc_min = nonzero(sclasso.coef(sclasso.lambda_min))
print(sec3_3_sc_cv.params)
print(f"log lambda.min = {np.log(sclasso.lambda_min):.2f}, log lambda.1se = {np.log(sclasso.lambda_1se):.2f}")

cv = sclasso.cv
plt.errorbar(np.log(cv["lambda"]), cv["cvm"], yerr=cv["cvsd"], fmt="o", ms=3, color="navy")
plt.axvline(np.log(sclasso.lambda_min), ls="--")
plt.axvline(np.log(sclasso.lambda_1se), ls=":")
plt.xlabel("log lambda")
plt.ylabel("binomial deviance")
plt.show()

# %% [markdown]
# ## 3.3 Lasso for online spending (`browsers.R`)
#
# For each of 10,000 households, the share of its web visits that went to
# each of 1,000 sites; the outcome is log total online spending. The
# design matrix is built as `sparseMatrix(...)` builds it (shares in
# percent). The columns are named `s1`–`s1000` (site names contain dots);
# `sites` maps them back.

# %%
web = read("browser-domains.csv")
sites = read("browser-sites.txt")["site"].tolist()
totals = web.groupby("id")["visits"].sum()
web["pct"] = 100 * web["visits"] / web["id"].map(totals)
xweb = np.zeros((totals.size, len(sites)))
xweb[web["id"] - 1, web["site"] - 1] = web["pct"]
scol = [f"s{j + 1}" for j in range(len(sites))]
name_of = dict(zip(scol, sites))
spend = read("browser-totalspend.csv")
B = pd.DataFrame(xweb, columns=scol)
B["lspend"] = np.log(spend["spend"].to_numpy())
bfold = folds(len(B), 5, seed=5)
save(B.assign(fold=bfold), "browser_lasso")
spender = lasso_cv(B, "lspend", scol, bfold, lambda_min_ratio=0.01)
save(pd.DataFrame({"lambda": spender.path["lambda"]}), "browser_lambda")
sec3_3_web_cv = cv_summary(spender, which="1se")
beta1se = spender.coef(spender.lambda_1se)
betamin = spender.coef(spender.lambda_min)
sec3_3_web_1se = nonzero(beta1se)
print(sec3_3_web_cv.params)
two = [scol[sites.index(s)] for s in ("tvguide.com", "americanexpress.com")]
print(pd.DataFrame({"1se": beta1se[two], "min": betamin[two]}).rename(index=name_of))
b = beta1se.drop("intercept")
print(f"lowest coefficient: {name_of[b.idxmin()]} {b.min():.4f}; highest: {name_of[b.idxmax()]} {b.max():.4f}")

fig, ax = plt.subplots()
coefs = spender.coefficients.drop(columns="intercept")
ax.plot(np.log(spender.path["lambda"]), coefs.to_numpy(), lw=0.5)
ax.axvline(np.log(spender.lambda_min), color="blue", ls="--", label="CV.min")
ax.axvline(np.log(spender.lambda_1se), color="purple", ls="--", label="CV.1se")
ax.set_xlabel("log lambda")
ax.set_ylabel("coefficient")
ax.legend()
plt.show()

# %%
PARITY_NOTES = {
    "sec3_3_web_1se": "Same 91 non-zero coefficients at the same penalty; the largest absolute "
                      "difference is 7.1e-6 (the median absolute coefficient is 0.090). Only two small coefficients pass "
                      "1e-4 relative: s275 (0.000605, 6.6e-4) and s295 (-0.01393, 5.1e-4). The "
                      "coordinate descents of sp.glmnet and Stata's lasso stop at slightly "
                      "different points on 1,000 standardized columns.",
}

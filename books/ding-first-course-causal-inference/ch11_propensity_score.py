# %% [markdown]
# # Chapter 11 — The propensity score: stratification and weighting
#
# Peng Ding, *A First Course in Causal Inference* (2024), Chapter 11, redone
# with StatsPAI. The book's R code is
# [`original/chapter11.R`](original/chapter11.R); the Stata reference run is
# [`stata/ch11.do`](stata/ch11.do).
#
# The data are the NHANES school-meal data of the `ATE` package: does taking
# part in the school meal programme change a child's BMI? Eleven covariates,
# standardised with R's `scale()` (sd with n − 1).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

from dn_data import boot_index, data
from dnfit import logit_ps, scalars, vector

warnings.filterwarnings("ignore")

nhanes = data("nhanes_bmi")
xcols = [c for c in nhanes.columns if c not in ("School_meal", "BMI")]
df = nhanes[xcols].copy()
df = (df - df.mean()) / df.std(ddof=1)
df["z"] = nhanes["School_meal"].to_numpy(float)
df["y"] = nhanes["BMI"].to_numpy(float)
z, y, X = df["z"].to_numpy(), df["y"].to_numpy(), df[xcols].to_numpy()
n = len(df)

# %% [markdown]
# ## 11.1.3 Regression estimators, with HC3 standard errors (`car::hccm`)
#
# Stata: `regress y z, vce(hc3)`; `regress y z x*, vce(hc3)`; `regress y z x* c.z#c.(x*), vce(hc3)`

# %%
naive = sp.regress("y ~ z", data=df, robust="hc3")
fisher = sp.regress("y ~ z + " + " + ".join(xcols), data=df, robust="hc3")
lin = sp.lm_lin(df, "y", "z", xcols, vce="hc3")
sec11_1_naive = scalars(est=naive.params["z"], se=naive.std_errors["z"])
sec11_1_fisher = scalars(est=fisher.params["z"], se=fisher.std_errors["z"])
sec11_1_lin = scalars(est=lin.estimate, se=lin.se)
print(pd.DataFrame({"naive": [naive.params["z"], naive.std_errors["z"]],
                    "fisher": [fisher.params["z"], fisher.std_errors["z"]],
                    "lin": [lin.estimate, lin.se]}, index=["est", "se"]).round(3))

# %% [markdown]
# ## Propensity score stratification
#
# The propensity score is the fitted logit of `z` on the covariates; the
# strata are cut at its sample quantiles (R `quantile()`, type 7), and the
# stratified difference in means with Neyman's standard error is
# `sp.difference_in_means(blocks=)`.
#
# Stata: `logit z x*`, `predict ps`, `_pctile`, then the stratified estimator by hand.

# %%
ps_fit = sp.logit("z ~ " + " + ".join(xcols), data=df)
df["ps"] = pscore = np.asarray(ps_fit.fitted_values(), float)

fig, axes = plt.subplots(1, 3, figsize=(10, 3.5))
for ax, b in zip(axes, (5, 10, 30)):
    ax.hist(pscore[z == 1], bins=b, density=True, color="grey", label="treated")
    ax.hist(pscore[z == 0], bins=b, density=True, histtype="step", color="k", label="control")
    ax.set_title(f"breaks = {b}")
axes[0].legend()
plt.tight_layout()
plt.show()


def ps_strata(score: np.ndarray, K: int) -> np.ndarray:
    q = np.quantile(score, np.arange(1, K) / K)          # type 7
    return pd.cut(score, np.r_[0, q, 1], labels=False, right=True) + 1


strat = {}
for K in (5, 10, 20, 50, 80):
    df["stratum"] = ps_strata(pscore, K)
    try:
        r = sp.difference_in_means(df, "y", "z", blocks="stratum")
        strat[K] = (r.estimate, r.se)
    except sp.exceptions.DataInsufficient as err:
        # with K = 80 three strata hold a single treated or control unit: the
        # estimate exists but Neyman's variance does not (R returns NA)
        print(err)
        g = df.groupby("stratum")
        tau = g.apply(lambda d: d.y[d.z == 1].mean() - d.y[d.z == 0].mean())
        strat[K] = ((tau * g.size() / n).sum(), np.nan)
# With K = 80 the book (estimatr before 2.0.0) and the Stata run have no
# standard error; StatsPAI after 1.47.0 pools the small blocks as estimatr
# 2.0.0 does and gives one, which is printed but not compared.
sec11_1_strata = scalars(**{f"{s}{K}": v[i] for K, v in strat.items()
                            for i, s in enumerate(("est", "se"))
                            if not np.isnan(v[i]) and (K, s) != (80, "se")})
print(pd.DataFrame(strat, index=["est", "se"]).round(3))

# %% [markdown]
# ## 11.2.4 Inverse probability weighting
#
# Horvitz–Thompson and Hájek estimators with the propensity score truncated
# (clipped) at `(0, 1)`, `(0.01, 0.99)`, `(0.05, 0.95)` and `(0.1, 0.9)`:
# `sp.ipw(normalize=False / True, trim=)` with the logit fitted on the full
# sample (`cross_fit=False`). The bootstrap standard errors use 500 resamples
# drawn once here and read by the Stata run, so both programs resample the
# same rows.

# %%
B = 500
idx = boot_index("ch11_boot", B, n, seed=11)
X1 = np.column_stack([np.ones(n), X])


def ipw_est(z, y, X1, lo=0.0, hi=1.0):
    e = np.clip(logit_ps(X1, z), lo, hi)
    ht = np.mean(z * y / e - (1 - z) * y / (1 - e))
    hajek = np.mean(z * y / e) / np.mean(z / e) - np.mean((1 - z) * y / (1 - e)) / np.mean((1 - z) / (1 - e))
    return ht, hajek


def ipw_boot(yv, lo=0.0, hi=1.0):
    reps = np.array([ipw_est(z[i], yv[i], X1[i], lo, hi) for i in idx])
    return reps.std(axis=0, ddof=1)


trunc = {"trunc0": 0.0, "trunc01": 0.01, "trunc05": 0.05, "trunc1": 0.1}
ipw_rows = {}
for lab, t in trunc.items():
    ht = sp.ipw(df, "y", "z", xcols, normalize=False, trim=t, cross_fit=False, n_bootstrap=0)
    hj = sp.ipw(df, "y", "z", xcols, normalize=True, trim=t, cross_fit=False, n_bootstrap=0)
    se = ipw_boot(y, t, 1 - t)
    ipw_rows[lab] = [ht.estimate, se[0], hj.estimate, se[1]]
    globals()[f"sec11_2_{lab}"] = scalars(ht=ht.estimate, ht_se=se[0],
                                          hajek=hj.estimate, hajek_se=se[1])
print(pd.DataFrame(ipw_rows, index=["HT", "se", "Hajek", "se"]).round(3))

# %% [markdown]
# ## 11.3.2 Balance checks
#
# Each covariate takes the place of the outcome: the stratified estimator with
# K = 5, and the Hájek estimator with bootstrap standard errors (the same 500
# resamples for every covariate).

# %%
df["stratum"] = ps_strata(pscore, 5)
bal_s, bal_h = [], []
for j, c in enumerate(xcols):
    r = sp.difference_in_means(df, c, "z", blocks="stratum")
    bal_s.append((r.estimate, r.se))
    h = ipw_est(z, X[:, j], X1)[1]
    bal_h.append((h, ipw_boot(X[:, j])[1]))
bal_s, bal_h = np.array(bal_s), np.array(bal_h)
sec11_3_bal_strata_est = vector("x", bal_s[:, 0])
sec11_3_bal_strata_se = vector("x", bal_s[:, 1])
sec11_3_bal_hajek_est = vector("x", bal_h[:, 0])
sec11_3_bal_hajek_se = vector("x", bal_h[:, 1])

fig, axes = plt.subplots(1, 2, figsize=(11, 3.5), sharey=True)
for ax, b, lab in zip(axes, (bal_s, bal_h), ("stratification, K = 5", "Hájek weighting")):
    ax.errorbar(np.arange(1, 12), b[:, 0], yerr=1.96 * b[:, 1], fmt="o", color="k", alpha=.6)
    ax.axhline(0, color="grey", alpha=.4)
    ax.set_xlabel(f"balance check based on {lab}")
plt.tight_layout()
plt.show()
print(pd.DataFrame(np.hstack([bal_s, bal_h]), index=xcols,
                   columns=["strat_est", "strat_se", "hajek_est", "hajek_se"]).round(3))

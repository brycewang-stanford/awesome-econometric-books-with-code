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
# # Chapter 7 — TMLE for the average treatment effect (tmle3)
#
# van der Laan et al., *Targeted Learning in R* (tlverse handbook),
# Chapter 7, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch07.do`](stata/ch07.do).
#
# | R (tmle3, sl3) | StatsPAI | Stata |
# |---|---|---|
# | `process_missing(data, node_list)` | `tlfit.process_missing` | `summarize, detail`; `replace` |
# | `tmle3(tmle_ATE("Nutrition + WSH", "Control"), ...)` | `sp.tmle(d, "whz", "A", W, ...)` | hand-coded TMLE: `regress`, `logit`, `glm ..., family(binomial) offset() noconstant` |
# | `Lrnr_sl$new(learners = list(lrnr_mean, lrnr_rf), ...)` | `outcome_library=[...]`, `propensity_library=[...]` | none |
# | `tmle_TSM_all()` | `sp.tmle(..., estimand="EY1")` per arm | hand-coded, per arm |
# | `Param_delta(..., delta_param_ATE, ...)` | difference of two targeted means, influence functions subtracted | same in Stata |
# | — (context) | `sp.aipw(..., cross_fit=False, se_method="sandwich")` | `teffects aipw` |
#
# **How the numbers compare with the book's.** The book's TMLE starts from
# Super Learner fits (mean and ranger, random) and uses CV-TMLE, so its
# printed numbers cannot be reproduced. The comparison with Stata is made on
# a deterministic core: the same TMLE with initial fits that are GLMs on the
# full sample, passed to `sp.tmle` through its `Q=` and `g1W=` arguments and
# computed step by step in Stata. Both sides scale `whz` to [0, 1] with its
# minimum and maximum (as tmle3 does), bound the scaled initial fit to
# [1e-5, 1 − 1e-5] and the propensity to [0.025, 0.975] (`sp.tmle`'s
# defaults; no fitted propensity comes near the bounds here), fit the
# fluctuation by a logistic regression with an offset, and take the standard
# error as sd(IC)/√n.
#
# tmle3's propensity model is a multinomial over the 7 arms, fitted on all
# rows. `sp.tmle` takes a binary treatment, so the ATE uses the rows of the
# two arms compared (`A` = Nutrition + WSH), and each treatment-specific
# mean uses a logit of "this arm" against the other six on all rows.
#
# **Not covered.** The manual `Targeted_Likelihood` / `fit_tmle3` steps,
# which give the same numbers as the spec-based fit. The Super Learner TMLE
# is run and printed, not compared (random, and Stata has no Super Learner).
#
# Original code for this chapter: [`07-tmle3.R`](original/R_code/07-tmle3.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from sklearn.dummy import DummyClassifier, DummyRegressor
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
from tlfit import Fit, tmle_data, cpp_data

X, names, arms = tmle_data()
arms


# %%
def ols_q(data, y, a, covs):
    """OLS of y on a and covs: predictions at a = 0 and a = 1."""
    fit = sp.regress(f"{y} ~ {a} + " + " + ".join(covs), data=data)
    b = pd.Series(fit.params)
    lin = b["Intercept"] + data[covs].to_numpy() @ b[covs].to_numpy()
    return np.column_stack([lin, lin + b[a]])


def logit_g(data, a, covs):
    # Arm 5 has no child with delta_momage = 0 (18 rows). "keep" gives them a fitted
    # g near 0, as R's glm does; by default sp.logit drops them, as Stata's logit does.
    fit = sp.logit(f"{a} ~ " + " + ".join(covs), data=data, perfect_prediction="keep")
    b = pd.Series(fit.params)
    const = next(t for t in b.index if t in ("Intercept", "const", "_cons"))
    return 1 / (1 + np.exp(-(b[const] + data[covs].to_numpy() @ b[covs].to_numpy())))


# %% [markdown]
# ## Example 7.1 — TMLE of the ATE of Nutrition + WSH vs Control, GLM initial fits
# Q̄ by OLS of `whz` on A and W, g by a logit of A on W, then `sp.tmle` with
# those fits. Stata: the same steps by hand.

# %%
two = X[X["trk"].isin([1, 4])].reset_index(drop=True)
two["A"] = (two["trk"] == 4).astype(float)
Q = ols_q(two, "whz", "A", names)
g = logit_g(two, "A", names)
ex7_1 = sp.tmle(two, "whz", "A", names, Q=Q, g1W=g)
ex7_1.summary()

# %% [markdown]
# ## Example 7.2 — AIPW with the same GLMs (context)
# AIPW and TMLE are asymptotically equivalent, not equal in a sample.
# Stata: `teffects aipw (whz W) (A W, logit)`.

# %%
ex7_2 = sp.aipw(two, "whz", "A", names, cross_fit=False, trim=0, se_method="sandwich")
ex7_2.summary()

# %% [markdown]
# ## Example 7.3 — treatment-specific means of all seven arms, and the ATE as their difference
# For each arm: Q̄ from one OLS of `whz` on the arm dummies and W
# (predicted with every child set to that arm), g from a logit of "this arm"
# on W, then `sp.tmle(..., estimand="EY1")`. The ATE of Nutrition + WSH vs
# Control is the difference of two targeted means; its standard error comes
# from the difference of their influence functions (`Param_delta`).

# %%
armd = [f"arm{k}" for k in range(2, 8)]
for k in range(2, 8):
    X[f"arm{k}"] = (X["trk"] == k).astype(float)
fitq = sp.regress("whz ~ " + " + ".join(armd + names), data=X)
b = pd.Series(fitq.params)
base = b["Intercept"] + X[names].to_numpy() @ b[names].to_numpy()
q_obs = base + X[armd].to_numpy() @ b[armd].to_numpy()
tsm, se, ic = {}, {}, {}
for k in range(1, 8):
    X["Ak"] = (X["trk"] == k).astype(float)
    q_k = base + (b[f"arm{k}"] if k > 1 else 0.0)
    g_k = logit_g(X, "Ak", names)
    r = sp.tmle(X, "whz", "Ak", names, Q=np.column_stack([q_obs, q_k]), g1W=g_k, estimand="EY1")
    tsm[f"TSM_{k}"], se[f"TSM_{k}"] = r.estimate, r.se
    ic[k] = np.asarray(r.model_info["influence_function"])
ex7_3 = Fit(pd.Series(tsm), pd.Series(se), nobs=len(X))
d_ic = ic[4] - ic[1]
ex7_3_ate = Fit(pd.Series({"ATE": tsm["TSM_4"] - tsm["TSM_1"]}),
                pd.Series({"ATE": d_ic.std(ddof=1) / np.sqrt(len(X))}), nobs=len(X))
pd.DataFrame({"arm": arms, "TSM": list(tsm.values()), "se": list(se.values())})

# %% [markdown]
# ## Example 7.4 — the exercise: `cpp`, effect of `parity01` on `haz01`
# A binary outcome; the covariates are a choice made here (the exercise
# leaves them open): `apgar1 apgar5 gagebrth mage meducyrs sexn`, missing
# values imputed as `process_missing` does. Q̄ and g by logit.

# %%
cpp, Wc = cpp_data()
fq = sp.logit("haz01 ~ parity01 + " + " + ".join(Wc), data=cpp)
bq = pd.Series(fq.params)
cq = next(t for t in bq.index if t in ("Intercept", "const", "_cons"))
lin = bq[cq] + cpp[Wc].to_numpy() @ bq[Wc].to_numpy()
Qc = 1 / (1 + np.exp(-np.column_stack([lin, lin + bq["parity01"]])))
ex7_4 = sp.tmle(cpp, "haz01", "parity01", Wc, Q=Qc, g1W=logit_g(cpp, "parity01", Wc))
ex7_4.summary()

# %% [markdown]
# ## The book's TMLE with a Super Learner (printed, not compared)
# Library {mean, random forest} for both Q̄ and g, as in the book, on the
# two arms; CV-TMLE is not used (`sp.tmle`'s `fold_indices=` would do it).

# %%
tmle_sl = sp.tmle(two, "whz", "A", names, n_folds=10, random_state=7,
                  outcome_library=[DummyRegressor(), RandomForestRegressor(n_estimators=300, min_samples_leaf=5, random_state=0)],
                  propensity_library=[DummyClassifier(), RandomForestClassifier(n_estimators=300, min_samples_leaf=5, random_state=0)])
tmle_sl.summary()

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
# # Chapter 6 — Super Learning (sl3)
#
# van der Laan et al., *Targeted Learning in R* (tlverse handbook),
# Chapter 6, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch06.do`](stata/ch06.do).
#
# | R (sl3) | StatsPAI | Stata |
# |---|---|---|
# | `make_sl3_Task(...)` (imputation, `delta_` columns) | `tlfit.process_missing` (pandas) | `summarize, detail`, `count if missing()` |
# | `Lrnr_glm` (gaussian) | `sp.regress` | `regress` |
# | `Lrnr_glm` (binomial) | `sp.logit` | `logit` |
# | `Lrnr_sl$new(learners = stack, metalearner = Lrnr_nnls)` | `sp.super_learner(X, y, library=[...], n_folds=10)` | none |
# | `sl_fit$cv_risk(loss_squared_error)` | `SuperLearner.cv_risks_` | `regress if fold != k`, `predict` |
#
# **How the numbers compare with the book's.** The ensembles are random
# (folds, forests, boosting) and R's draws cannot be reproduced, so the
# Super Learner itself is run and printed but not compared. What is compared
# is the deterministic part: the task's imputation, the GLM learner's full
# fit, and the GLM learner's 10-fold cross-validated risk on folds drawn
# once in Python (`sp.kfold_split(n, 10, seed=4197)`) and read by Stata.
#
# The library: sl3's stack has eleven learners; seven have a scikit-learn
# stand-in here (mean, OLS, ridge and lasso with internal CV, random forest
# for ranger, histogram gradient boosting for xgboost). `Lrnr_polspline`,
# `Lrnr_earth`, `Lrnr_gam`, `Lrnr_bayesglm` and `Lrnr_hal9001` are left out
# (no scikit-learn learner of that kind; StatsPAI's HAL regressor is too slow
# on 4,695 × 55 with second-order interactions).
#
# **Not covered.** Variable importance (`importance()`), screeners
# (`Lrnr_screener_*`), learner pipelines and the parallel (`future`) runs:
# StatsPAI has no counterpart. Counterfactual predictions from the ensemble
# are shown, not compared. Plots.
#
# Original code for this chapter: [`06-sl3.R`](original/R_code/06-sl3.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from sklearn.dummy import DummyClassifier, DummyRegressor
from sklearn.ensemble import HistGradientBoostingRegressor, RandomForestClassifier, RandomForestRegressor
from sklearn.linear_model import LassoCV, LinearRegression, LogisticRegression, RidgeCV
from tlv_data import read
from tlfit import sl3_task, washb, scalars, COVARS_SL3

# %% [markdown]
# ## Example 6.1 — what the task does to missing covariates
# `momage` (18 missing) and `momheight` (31 missing) are imputed with their
# medians, and `delta_momage`, `delta_momheight` (1 = observed) are added.
# Stata: `summarize, detail` (median), `count if missing()`.

# %%
raw = washb()
X, names, fold = sl3_task()
ex6_1 = scalars(
    momage_median=X.loc[X["delta_momage"] == 0, "momage"].iloc[0],
    momheight_median=X.loc[X["delta_momheight"] == 0, "momheight"].iloc[0],
    momage_nmiss=(X["delta_momage"] == 0).sum(),
    momheight_nmiss=(X["delta_momheight"] == 0).sum(),
    momage_mean_imp=X["momage"].mean(),
    momheight_mean_imp=X["momheight"].mean(),
)
ex6_1

# %% [markdown]
# ## Example 6.2 — the GLM learner's full fit
# `Lrnr_glm` on the task: OLS of `whz` on the 27 covariates (factors
# dummy-coded, 55 columns). Stata: `regress whz <design columns>`.

# %%
formula = "whz ~ " + " + ".join(names)
ex6_2 = sp.regress(formula, data=X)
ex6_2.summary()

# %% [markdown]
# ## Example 6.3 — the GLM learner's cross-validated risk
# The mean squared error of the out-of-fold predictions over 10 folds, as
# `sl_fit$cv_risk(loss_squared_error)` reports it for `Lrnr_glm`.

# %%
def predict(fit, data):
    b = pd.Series(fit.params)
    const = next(t for t in b.index if t in ("Intercept", "const", "_cons"))
    cols = [t for t in b.index if t != const]
    return b[const] + data[cols].to_numpy() @ b[cols].to_numpy()


sq = np.empty(len(X))
for k in range(10):
    tr, va = fold != k, fold == k
    fit = sp.regress(formula, data=X[tr].reset_index(drop=True))
    sq[va] = (predict(fit, X[va]) - X.loc[va, "whz"]) ** 2
ex6_3 = scalars(cv_risk=sq.mean(), cv_se=sq.std(ddof=1) / np.sqrt(len(sq)))
ex6_3

# %% [markdown]
# ## The Super Learner (printed, not compared)
# `sp.super_learner` with an NNLS metalearner over seven learners and the
# same 10-fold split size; `random_state=4197` stands in for `set.seed(4197)`.

# %%
Xm, y = X[names].to_numpy(), X["whz"].to_numpy()
library = [
    LinearRegression(), DummyRegressor(), RidgeCV(alphas=np.logspace(-3, 3, 25)),
    LassoCV(cv=5, random_state=0), RandomForestRegressor(n_estimators=300, min_samples_leaf=5, random_state=0),
    HistGradientBoostingRegressor(random_state=0),
]
sl = sp.super_learner(Xm, y, library=library, n_folds=10, random_state=4197, meta="nnls")
sl_table = pd.DataFrame({"learner": [type(m).__name__ for m in library], "cv_risk": sl.cv_risks_,
                         "weight": sl.weights_})
sl_table

# %% [markdown]
# The discrete Super Learner (`Lrnr_cv_selector`) picks the learner with the
# smallest cross-validated risk: `sp.super_learner(meta="discrete")` on the
# same folds.

# %%
sl_d = sp.super_learner(Xm, y, library=library, n_folds=10, random_state=4197, meta="discrete")
pd.DataFrame({"learner": [type(m).__name__ for m in library], "cv_risk": sl_d.cv_risks_, "weight": sl_d.weights_})

# %% [markdown]
# Counterfactual predictions (Section 6.3): the ensemble's mean prediction
# when every child is assigned to the control arm, and when every child is
# assigned to Nutrition + WSH.

# %%
cf = {}
for arm in ["Control", "Nutrition + WSH"]:
    Xc = X.copy()
    for nm in [n for n in names if n.startswith("tr_")]:
        Xc[nm] = 0.0
    k = sorted(raw["tr"].unique()).index(arm) + 1
    if k > 1:
        Xc[f"tr_{k}"] = 1.0
    cf[arm] = float(sl.predict(Xc[names].to_numpy()).mean())
cf

# %% [markdown]
# ## Example 6.4 — the exercise: `chspred`, outcome `mi`
# The GLM learners of the exercise key: `Lrnr_glm` with all covariates
# (logit) and the curated `mi ~ smoke + beta`. Stata: `logit`. (The key's
# `covariates = colnames(chspred)[-1]` drops `waist` and keeps the outcome
# `mi` among the covariates; here the covariates are every column but `mi`.)

# %%
chs = read("chspred").astype(float)
cov = [c for c in chs.columns if c != "mi"]
ex6_4 = sp.logit("mi ~ " + " + ".join(cov), data=chs)
ex6_4_curated = sp.logit("mi ~ smoke + beta", data=chs)
ex6_4.summary()

# %% [markdown]
# A Super Learner for `mi` (printed, not compared): mean, logit, random forest.

# %%
sl_mi = sp.super_learner(chs[cov].to_numpy(), chs["mi"].to_numpy(), task="classification", n_folds=10,
                         library=[DummyClassifier(), LogisticRegression(max_iter=5000, C=1e6),
                                  RandomForestClassifier(n_estimators=300, min_samples_leaf=5, random_state=0)],
                         random_state=4197)
pd.DataFrame({"learner": ["mean", "logit", "random forest"], "cv_risk": sl_mi.cv_risks_, "weight": sl_mi.weights_})

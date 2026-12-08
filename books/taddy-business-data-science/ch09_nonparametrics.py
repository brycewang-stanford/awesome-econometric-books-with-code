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
# # Chapter 9 — Nonparametrics
#
# Matt Taddy, *Business Data Science* (McGraw-Hill, 2019), Chapter 9,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch09.do`](stata/ch09.do) is the Stata reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata reference |
# |---|---|---|
# | `cv.gamlr(XXca, y, standardize=FALSE)` and `cv.gamlr(XXca, y)` | `sp.glmnet` on a fixed path with given folds | `lasso linear` ([`stata/cvlam.ado`](stata/cvlam.ado)) |
# | out-of-sample loop over 10 random training sets (lasso part) | `sp.glmnet` per training set | `lasso linear` per training set |
# | `laGP` Gaussian process for `mcycle` | `sp.gp_regress` (shown, not compared) | – |
# | `tree()`, `cv.tree()`, `prune.tree()`, `ranger()`, `causalTree()` | – | – |
#
# **How the numbers compare with the book's.** The California housing data
# and the lasso design (all variables, scaled, interacted with longitude,
# latitude and their product) are the book's; the folds and the ten
# training sets are drawn with NumPy and saved, so Stata repeats every fit.
#
# **Not covered:**
#
# * classification and regression trees (`tree`, `cv.tree`,
#   `prune.tree`: the California and prostate cancer trees) and the random
#   forest (`ranger`, `randomForest`): StatsPAI has no CART tree and no
#   Breiman random forest. Its `sp.regression_forest` is the honest
#   generalized random forest of Athey, Tibshirani and Wager, a different
#   estimator, so it is not put in their place; the tree and forest columns
#   of the out-of-sample comparison are left out;
# * the causal tree of `ORhealth.R` (`causalTree`): not in StatsPAI;
# * the Gaussian process of `lagp.R` has no Stata counterpart: `sp.gp_regress`
#   is shown, not compared (its kernel and hyperparameter estimation are
#   not `laGP`'s either).
#
# Original code for this chapter: [`calhomes.R`](original/examples/calhomes.R),
# [`prostate_cancer.R`](original/examples/prostate_cancer.R),
# [`lagp.R`](original/examples/lagp.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bds_data import read, save
from bdsfit import cv_summary, folds, lasso_cv, nonzero, nums

# %% [markdown]
# ## 9.2 California housing: the lasso with location interactions
#
# 20,640 census tracts. The response is the log median home value; the
# predictors (average bedrooms, rooms and occupancy per household instead
# of the totals) are scaled and interacted with longitude, latitude and
# their product: 31 columns.

# %%
ca = read("CAhousing.csv")
ca["AveBedrms"] = ca["totalBedrooms"] / ca["households"]
ca["AveRooms"] = ca["totalRooms"] / ca["households"]
ca["AveOccupancy"] = ca["population"] / ca["households"]
logMedVal = np.log(ca["medianHouseValue"])
ca = ca.drop(columns=["totalRooms", "totalBedrooms", "medianHouseValue"])
z = (ca - ca.mean()) / ca.std()
others = [c for c in z.columns if c not in ("longitude", "latitude")]
cols = {"longitude": z["longitude"], "latitude": z["latitude"]}
cols.update({c: z[c] for c in others})
cols["lon_lat"] = z["longitude"] * z["latitude"]
for c in others:
    cols[f"{c}_lon"] = z[c] * z["longitude"]
for c in others:
    cols[f"{c}_lat"] = z[c] * z["latitude"]
for c in others:
    cols[f"{c}_lon_lat"] = z[c] * z["longitude"] * z["latitude"]
XX = pd.DataFrame(cols)
xx = list(XX.columns)
XX["y"] = logMedVal
print(XX.shape)

# %% [markdown]
# Without standardization (`standardize=FALSE`, path to `lmr = 1e-6`) the
# 1se choice (`coef()`'s default) keeps a complicated model; then with
# standardization (`lmr = 1e-5`). The interactions are nearly collinear,
# and the coordinate descent needs a tighter tolerance than the 1e-12 used
# elsewhere: at 1e-12 the coefficients are 0.3% from the minimum of the
# objective (which Stata's `lasso` reaches), at 1e-16 within 1e-5.

# %%
cafold = folds(len(XX), 5, seed=91)
save(XX.assign(fold=cafold), "ca_lasso")
capen = lasso_cv(XX, "y", xx, cafold, standardize=False, lambda_min_ratio=1e-6, tol=1e-16)
calasso = lasso_cv(XX, "y", xx, cafold, lambda_min_ratio=1e-5, tol=1e-16)
save(pd.DataFrame({"lambda": capen.path["lambda"]}), "ca_lambda_unstd")
save(pd.DataFrame({"lambda": calasso.path["lambda"]}), "ca_lambda_std")
sec9_2_capen_cv = cv_summary(capen, "1se")
sec9_2_capen_1se = nonzero(capen.coef(capen.lambda_1se))
sec9_2_calasso_cv = cv_summary(calasso, "1se")
sec9_2_calasso_1se = nonzero(calasso.coef(calasso.lambda_1se))
print(pd.DataFrame({"unstandardized": sec9_2_capen_cv.params, "standardized": sec9_2_calasso_cv.params}))
print(capen.coef(capen.lambda_1se).round(2).to_dict())

fig, axes = plt.subplots(1, 2, figsize=(10, 4))
for ax, fit, title in [(axes[0], capen, "standardize=FALSE"), (axes[1], calasso, "standardized")]:
    ax.errorbar(np.log(fit.cv["lambda"]), fit.cv["cvm"], yerr=fit.cv["cvsd"], fmt="o", ms=2)
    ax.set_title(title)
    ax.set_xlabel("log lambda")
axes[0].set_ylabel("mean squared error")
plt.show()

# %% [markdown]
# Residuals of the lasso fit (CV-min) by location.

# %%
yhat = np.asarray(calasso.predict(XX, s=calasso.lambda_min), float)
rl = logMedVal - yhat
plt.scatter(ca["longitude"], ca["latitude"], s=np.abs(rl) * 3,
            c=np.where(rl > 0, "gray", "black"), alpha=0.5)
plt.xlabel("longitude")
plt.ylabel("latitude")
plt.title("lasso residuals")
plt.show()

# %% [markdown]
# Out-of-sample: ten random training sets of 5,000 tracts; the lasso
# (path to `lmr = 1e-4`, 5-fold CV inside the training set, CV-min) is
# fitted on each, and the mean squared error is the variance of the
# prediction errors on the other 15,640 tracts.

# %%
rng = np.random.default_rng(92)
mse, tr_cols = {}, {}
for i in range(1, 11):
    train = np.zeros(len(XX), dtype=int)
    train[rng.choice(len(XX), 5000, replace=False)] = 1
    tfold = np.zeros(len(XX), dtype=int)
    tfold[train == 1] = folds(5000, 5, seed=100 + i)
    tr_cols[f"fold{i}"] = tfold
    lin = lasso_cv(XX[train == 1].reset_index(drop=True), "y", xx, tfold[train == 1], lambda_min_ratio=1e-4,
                   tol=1e-16)
    save(pd.DataFrame({"lambda": lin.path["lambda"]}), f"ca_lambda_oos{i}")
    pred = np.asarray(lin.predict(XX[train == 0], s=lin.lambda_min), float)
    mse[f"mse{i}"] = np.var(XX["y"].to_numpy()[train == 0] - pred, ddof=1)
save(pd.DataFrame(tr_cols), "ca_oos_folds")
sec9_2_oos = nums(**mse)
print(sec9_2_oos.params.round(5))
plt.boxplot(np.log(list(mse.values())), tick_labels=["LASSO"])
plt.ylabel("log(MSE)")
plt.show()

# %% [markdown]
# ## 9.3 Gaussian process regression: the motorcycle data
#
# Head acceleration after a simulated motorcycle crash against time. The
# book fits `laGP`'s Gaussian process (isotropic Gaussian kernel, length
# scale and nugget by maximum likelihood); `sp.gp_regress` fits a squared
# exponential kernel by restricted maximum likelihood (shown).

# %%
mc = read("mcycle")
gp = sp.gp_regress("accel ~ times", data=mc, seed=93)
grid = pd.DataFrame({"times": np.linspace(mc["times"].min(), mc["times"].max(), 100)})
pg = gp.predict(grid, noise=True)  # predictive band with the noise, as predGP
print(gp.summary())
plt.scatter(mc["times"], mc["accel"], color="gray", s=10)
plt.plot(grid["times"], pg["mean"], color="black")
plt.plot(grid["times"], pg["lower"], "r--")
plt.plot(grid["times"], pg["upper"], "r--")
plt.xlabel("time")
plt.ylabel("acceleration")
plt.show()

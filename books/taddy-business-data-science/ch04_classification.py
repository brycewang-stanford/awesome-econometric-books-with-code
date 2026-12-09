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
# # Chapter 4 — Classification
#
# Matt Taddy, *Business Data Science* (McGraw-Hill, 2019), Chapter 4,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch04.do`](stata/ch04.do) is the Stata reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata reference |
# |---|---|---|
# | `cv.gamlr(credx, default, family="binomial")` | `sp.glmnet(family="binomial")` on a fixed path with given folds | lassopack's `lassologit` ([`stata/cvlam.ado`](stata/cvlam.ado)) |
# | misclassification rates at a cut-off | pandas on the fitted probabilities | `predict` and `count` |
# | `roc()` (the book's `roc.R`) | `sp.roc_curve` | `roctab` |
# | `knn(train, test, cl, k)` | `sp.discrim(method="knn", k=k)`, `.predict()` | `discrim knn`, `predict` |
# | `cv.glmnet(xfgl, gtype, family="multinomial")`, `dmr()` | – | – |
#
# **How the numbers compare with the book's.** The German credit data and
# the design (all two-way interactions, with missing as the reference level
# of each factor: `naref`) are the book's. The book selects the penalty of
# the logistic lasso by AICc (`gamlr`'s default) or by cross-validation with
# random folds; here the folds are drawn once with NumPy and saved, the
# path is fitted at fixed penalties, and the probabilities, error rates and
# ROC areas below are computed at the CV-min penalty, in both programs.
#
# The `naref` design has exactly collinear columns (every level of a
# factor gets a dummy, so the dummies of a factor sum to one, and the
# interactions with them sum to the other variable). The lasso's fitted
# values are unique, its coefficients on such columns need not be: two
# programs can split a coefficient differently between two collinear
# columns. The comparison therefore uses what the fit predicts (the
# cross-validated deviance, fitted probabilities, error rates, ROC areas),
# not the coefficients.
#
# The ten glass fragments that `glass.R` classifies by their nearest
# neighbours are drawn with NumPy (the book's `sample()` has no seed) and
# saved for Stata.
#
# **Not covered:**
#
# * The multinomial logistic lasso (`cv.glmnet(..., family="multinomial")`)
#   and distributed multinomial regression (`distrom::dmr`): `sp.glmnet`
#   fits Gaussian and binomial outcomes only (Stata's `lasso` has no
#   multinomial model either).
#
# Original code for this chapter: [`credit.R`](original/examples/credit.R),
# [`naref.R`](original/examples/naref.R), [`roc.R`](original/examples/roc.R),
# [`glass.R`](original/examples/glass.R)
# ([sources and licence](original/README.md)).

# %%
from itertools import combinations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bds_data import read, save
from bdsfit import folds, lasso_cv, nums

# %% [markdown]
# ## 4.2 German credit: the design
#
# `credit.R` merges the credit-history categories into good, poor and
# terrible, turns `foreign` and renting into factors and the purpose into
# five categories (vacations, `A47`, become missing). `naref()` makes
# missing the reference level of every factor, so each real level gets a
# dummy; `sparse.model.matrix(Default ~ .^2)` adds all two-way products.

# %%
credit = read("credit.csv")
hist_map = {"A30": "good", "A31": "good", "A32": "poor", "A33": "poor", "A34": "terrible"}
purp_map = {"A40": "newcar", "A41": "usedcar", "A42": "goods", "A43": "goods", "A44": "goods",
            "A45": "goods", "A46": "edu", "A47": None, "A48": "edu", "A49": "biz", "A410": "biz"}
factors = {
    "history": (credit["history"].map(hist_map), ["good", "poor", "terrible"]),
    "purpose": (credit["purpose"].map(purp_map), ["newcar", "usedcar", "goods", "edu", "biz"]),
    "foreign": (credit["foreign"].map({"A201": "foreign", "A202": "german"}), ["foreign", "german"]),
    "rent": ((credit["housing"] == "A151").map({False: "no", True: "yes"}), ["no", "yes"]),
}
blocks = {v: credit[[v]].astype(float) for v in ["duration", "amount", "installment", "age"]}
for v, (s, levels) in factors.items():
    blocks[v] = pd.DataFrame({f"{v[0]}_{lev}": (s == lev).astype(float) for lev in levels})
order = ["duration", "amount", "installment", "age", "history", "purpose", "foreign", "rent"]
inter = {f"{ca}X{cb}": blocks[a][ca] * blocks[b][cb]
         for a, b in combinations(order, 2) for ca in blocks[a] for cb in blocks[b]}
credx = pd.concat([blocks[v] for v in order] + [pd.DataFrame(inter)], axis=1)
credx["Default"] = credit["Default"].astype(float)
xcols = [c for c in credx.columns if c != "Default"]
print(f"design: {len(credit)} loans x {len(xcols)} columns")

# %% [markdown]
# ## 4.2 Logistic lasso with 5-fold cross-validation
#
# `cv.gamlr` (5 folds); the path down to 1% of the largest penalty, as
# `gamlr`'s default. The out-of-sample R² is one minus the CV deviance at
# the minimum over the CV deviance of the null model (the first penalty).

# %%
cfold = folds(len(credx), 5, seed=6)
save(credx.assign(fold=cfold), "credit_lasso")
credscore = lasso_cv(credx, "Default", xcols, cfold, family="binomial", lambda_min_ratio=0.01)
save(pd.DataFrame({"lambda": credscore.path["lambda"]}), "credit_lambda")
cvm = credscore.cv["cvm"].to_numpy()
imin = int(np.argmin(cvm))
sec4_2_credit_cv = nums(lambda_min=credscore.lambda_min, cvm_min=cvm[imin],
                        lambda_1se=credscore.lambda_1se, oos_r2=1 - cvm[imin] / cvm[0])
print(sec4_2_credit_cv.params)
print(f"non-zero coefficients: {int(credscore.cv['nzero'].iloc[imin])} at the CV minimum, "
      f"{int(credscore.cv.set_index('lambda').loc[credscore.lambda_1se, 'nzero'])} at 1se")

# %% [markdown]
# In-sample probabilities of default at the CV-min penalty, and the error
# rates of the rule "predict default when p > 1/5".

# %%
pred = np.asarray(credscore.predict(credx, s=credscore.lambda_min, type="response"), float)
default = credx["Default"].to_numpy()
rule = 1 / 5
rates = dict(
    fpr=((pred > rule) & (default == 0)).sum() / (pred > rule).sum(),
    fnr=((pred < rule) & (default == 1)).sum() / (pred < rule).sum(),
    sensitivity=((pred > rule) & (default == 1)).sum() / (default == 1).sum(),
    specificity=((pred < rule) & (default == 0)).sum() / (default == 0).sum(),
)
sec4_2_credit_rates = nums(mean_p=pred.mean(), **rates)
print(sec4_2_credit_rates.params.round(4))
plt.boxplot([pred[default == 0], pred[default == 1]], tick_labels=["0", "1"])
plt.xlabel("default")
plt.ylabel("prob of default")
plt.show()

# %% [markdown]
# ## 4.2 ROC curves, in and out of sample
#
# The in-sample ROC curve of these probabilities, and an out-of-sample one:
# refit on a random half of the loans (500 drawn with NumPy and saved) at
# the same penalty and predict the other half. The book's half-sample fit
# uses `gamlr`'s AICc choice instead.

# %%
roc_in = sp.roc_curve(default, pred)
rng = np.random.default_rng(7)
test = np.zeros(len(credx), dtype=int)
test[rng.choice(len(credx), 500, replace=False)] = 1
save(pd.DataFrame({"test": test}), "credit_test")
half = sp.glmnet(credx[test == 0], "Default", xcols, family="binomial",
                 lambda_=credscore.path["lambda"].to_numpy(), cv=False)
predoos = np.asarray(half.predict(credx[test == 1], s=credscore.lambda_min, type="response"), float)
roc_oos = sp.roc_curve(default[test == 1], predoos)
sec4_2_credit_auc = nums(auc_in=roc_in.auc, se_in=roc_in.auc_se, auc_oos=roc_oos.auc, se_oos=roc_oos.auc_se)
print(sec4_2_credit_auc.params)

fig, axes = plt.subplots(1, 2, figsize=(9, 4))
for ax, r, p, y, title in [(axes[0], roc_in, pred, default, "in-sample"),
                           (axes[1], roc_oos, predoos, default[test == 1], "out-of-sample")]:
    ax.plot(r.fpr, r.tpr)
    ax.plot([0, 1], [0, 1], ls="--", color="gray")
    for cut, col in [(0.2, "red"), (0.5, "blue")]:
        ax.scatter(1 - np.mean((p < cut)[y == 0]), np.mean((p > cut)[y == 1]), color=col)
    ax.set_title(title)
    ax.set_xlabel("1 - specificity")
    ax.set_ylabel("sensitivity")
plt.show()

# %% [markdown]
# ## 4.1 Forensic glass: k nearest neighbours
#
# ```r
# x <- scale(fgl[,1:9]) # column 10 is the class label
# test <- sample(1:214,10)
# nearest1 <- knn(train=x[-test,], test=x[test,], cl=fgl$type[-test], k=1)
# nearest5 <- knn(train=x[-test,], test=x[test,], cl=fgl$type[-test], k=5)
# ```
#
# `class::knn` classifies by a majority vote of the k nearest training rows
# (Euclidean distance on the standardized chemistry). `sp.discrim` and
# Stata's `discrim knn` give each group the posterior q_g k_g / n_g; with
# the group shares as priors (`priors="proportional"`) that is the share of
# the votes. A tied vote, which `knn` breaks at random, goes to the group of
# the nearest tied neighbour (`ties="nearest"`, Stata `ties(nearest)`).
# Compared: the class (1–6, groups in alphabetical order) of each test row
# for k = 1 and k = 5, and the k = 5 posteriors.

# %%
fgl = read("fgl").reset_index(drop=True)
chem = ["RI", "Na", "Mg", "Al", "Si", "K", "Ca", "Ba", "Fe"]
glass = (fgl[chem] - fgl[chem].mean()) / fgl[chem].std()
glass["type"] = fgl["type"].astype(str)
gtest = np.zeros(len(glass), dtype=int)
gtest[np.random.default_rng(214).choice(len(glass), 10, replace=False)] = 1
glass["test"] = gtest
save(glass, "fgl_knn")
groups = sorted(glass["type"].unique())
train_g, test_g = glass[glass.test == 0], glass[glass.test == 1]
knn = {}
for k in (1, 5):
    fit = sp.discrim(train_g, "type", chem, method="knn", k=k, priors="proportional", ties="nearest")
    knn[k] = (fit.predict(test_g, type="class"), fit.predict(test_g, type="posterior"))
sec4_1_glass_knn = nums(**{f"k{k}_r{i + 1}": groups.index(c) + 1
                           for k in (1, 5) for i, c in enumerate(knn[k][0])})
post5 = knn[5][1]
sec4_1_glass_knn5_post = nums(**{f"r{i + 1}_g{j + 1}": post5.iloc[i, j]
                                 for i in range(len(test_g)) for j in range(len(groups))})
pd.DataFrame({"true": test_g["type"].to_numpy(), "nearest1": np.asarray(knn[1][0]),
              "nearest5": np.asarray(knn[5][0])})

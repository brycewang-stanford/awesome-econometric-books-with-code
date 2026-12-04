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
# # Chapter 5 — Resampling methods (lab 5.3)
#
# ISLP, lab of Chapter 5, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch05.do`](stata/ch05.do).
#
# The regressions are StatsPAI fits. The splits, folds and bootstrap
# samples are drawn as in the lab (scikit-learn's `train_test_split`,
# `KFold` and `ShuffleSplit`, NumPy's `default_rng`) and saved, so that the
# Stata run uses the very same rows.
#
# Original code for this chapter:
# [`Ch05-resample-lab.ipynb`](original/Ch05-resample-lab.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from sklearn.model_selection import KFold, ShuffleSplit, train_test_split
from isl_data import data, save_csv
from islfit import OrthoPoly, scalars, vector

Auto = data("Auto").reset_index(drop=True)
n = len(Auto)


def poly_frame(fit_x, x, degree):
    """poly('horsepower', degree) fitted on fit_x, evaluated at x."""
    return OrthoPoly(degree).fit(fit_x).frame(x, "hp")


def eval_mse(degree, train, test):
    """The lab's evalMSE: fit on train, mean squared error on test."""
    tr = pd.concat([Auto.loc[train, ["mpg"]].reset_index(drop=True),
                    poly_frame(Auto.horsepower[train], Auto.horsepower[train], degree)], axis=1)
    te = poly_frame(Auto.horsepower[train], Auto.horsepower[test], degree)
    fit = sp.regress("mpg ~ " + " + ".join(te.columns), data=tr)
    pred = fit.predict(data=te)
    return np.mean((Auto.mpg[test].to_numpy() - np.asarray(pred)) ** 2)


# %% [markdown]
# ## 5.3.1 The validation set approach
#
# Half of the 392 cars for testing (`random_state=0`, then 3), polynomial
# degrees 1–3. Stata: `regress` on the training rows, `predict` on the
# others.

# %%
splits = {}
for rs in (0, 3):
    tr, te = train_test_split(np.arange(n), test_size=196, random_state=rs)
    train = np.zeros(n, bool)
    train[tr] = True
    splits[f"train_rs{rs}"] = train.astype(int)
    if rs == 0:
        sec5_3_1_valid_rs0 = vector("degree", [eval_mse(d, train, ~train) for d in (1, 2, 3)])
    else:
        sec5_3_1_valid_rs3 = vector("degree", [eval_mse(d, train, ~train) for d in (1, 2, 3)])
save_csv("auto_validation", splits)
print(sec5_3_1_valid_rs0.params, sec5_3_1_valid_rs3.params, sep="\n")

# %% [markdown]
# ## 5.3.2 Cross-validation
#
# Leave-one-out CV for degrees 1–5 (`cross_validate(..., cv=392)` in the
# lab). For least squares the LOOCV error has the closed form (5.2),
# mean((yᵢ − ŷᵢ)/(1 − hᵢ))², which gives the same number as 392 refits.
# Stata: the 392 refits, one row left out at a time.

# %%
def loocv(degree):
    P = poly_frame(Auto.horsepower, Auto.horsepower, degree)
    df = pd.concat([Auto[["mpg"]], P], axis=1)
    fit = sp.regress("mpg ~ " + " + ".join(P.columns), data=df)
    X = np.column_stack([np.ones(n), P])
    h = np.einsum("ij,ji->i", X, np.linalg.solve(X.T @ X, X.T))
    return np.mean((fit.residuals() / (1 - h)) ** 2)


sec5_3_2_loocv = vector("degree", [loocv(d) for d in range(1, 6)])
print(sec5_3_2_loocv.params)

# %% [markdown]
# Ten-fold CV with `KFold(n_splits=10, shuffle=True, random_state=0)`; the
# folds are saved for Stata.

# %%
fold = np.zeros(n, int)
for k, (_, te) in enumerate(KFold(n_splits=10, shuffle=True, random_state=0).split(np.arange(n))):
    fold[te] = k + 1
save_csv("auto_kfold", {"fold": fold})


def kfold_cv(degree):
    errs = []
    for k in range(1, 11):
        errs.append(eval_mse(degree, fold != k, fold == k))
    return np.mean(errs)


sec5_3_2_kfold = vector("degree", [kfold_cv(d) for d in range(1, 6)])
print(sec5_3_2_kfold.params)

# %% [markdown]
# `ShuffleSplit(n_splits=10, test_size=196, random_state=0)`: the mean and
# the standard deviation (divisor n, NumPy's default) of the ten
# validation errors of the linear model; the first split alone is the
# lab's `n_splits=1` result.

# %%
shuffle = {}
mses = []
for k, (tr, te) in enumerate(ShuffleSplit(n_splits=10, test_size=196, random_state=0).split(np.arange(n))):
    test = np.zeros(n, bool)
    test[te] = True
    shuffle[f"test{k + 1}"] = test.astype(int)
    mses.append(eval_mse(1, ~test, test))
save_csv("auto_shuffle", shuffle)
sec5_3_2_shuffle = scalars(first=mses[0], mean=np.mean(mses), sd=np.std(mses))
print(sec5_3_2_shuffle.params)

# %% [markdown]
# ## 5.3.3 The bootstrap
#
# The lab's `alpha_func` on `Portfolio` (the variance-minimizing share),
# then `boot_SE` with B = 1000 and `seed=0`: the standard deviation (divisor
# B) of the bootstrap replicates. Each draw `rng.choice(n, n, replace=True)`
# is saved as a column of frequency weights; Stata recomputes every
# replicate with `[fweight=]`.

# %%
Portfolio = data("Portfolio")


def alpha_func(D, idx):
    cov_ = np.cov(D[["X", "Y"]].loc[idx], rowvar=False)
    return (cov_[1, 1] - cov_[0, 1]) / (cov_[0, 0] + cov_[1, 1] - 2 * cov_[0, 1])


def boot_draws(n, B, seed):
    rng = np.random.default_rng(seed)
    return [rng.choice(n, n, replace=True) for _ in range(B)]


def save_weights(name, draws, n):
    save_csv(name, {f"w{b + 1}": np.bincount(idx, minlength=n) for b, idx in enumerate(draws)})


draws = boot_draws(100, 1000, 0)
save_weights("portfolio_boot", draws, 100)
alphas = np.array([alpha_func(Portfolio, idx) for idx in draws])
sec5_3_3_alpha = scalars(alpha_hat=alpha_func(Portfolio, range(100)), boot_se=alphas.std())
print(sec5_3_3_alpha.params)

# %% [markdown]
# Bootstrap standard errors of the linear regression of `mpg` on
# `horsepower` (B = 1000, `seed=10`) and of the quadratic one in raw powers
# (the lab leaves `seed` at its default, 0), against the usual OLS standard
# errors. Stata: `regress` with `[fweight=]`, then `regress`.

# %%
Auto["hp2"] = Auto.horsepower ** 2
draws = boot_draws(n, 1000, 10)
save_weights("auto_boot10", draws, n)
lin = np.array([sp.regress("mpg ~ horsepower", data=Auto.loc[idx]).params.to_numpy() for idx in draws])
draws = boot_draws(n, 1000, 0)
save_weights("auto_boot0", draws, n)
quad = np.array([sp.regress("mpg ~ horsepower + hp2", data=Auto.loc[idx]).params.to_numpy() for idx in draws])
sec5_3_3_boot_lin = scalars(intercept=lin[:, 0].std(), horsepower=lin[:, 1].std())
sec5_3_3_boot_quad = scalars(intercept=quad[:, 0].std(), horsepower=quad[:, 1].std(), hp2=quad[:, 2].std())
sec5_3_3_ols_lin = sp.regress("mpg ~ horsepower", data=Auto)
sec5_3_3_ols_quad = sp.regress("mpg ~ horsepower + hp2", data=Auto)
print(sec5_3_3_boot_lin.params, sec5_3_3_boot_quad.params, sep="\n")
print(sec5_3_3_ols_lin.std_errors, sec5_3_3_ols_quad.std_errors, sep="\n")

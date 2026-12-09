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
# # Chapter 6 — Linear model selection and regularization (lab 6.5)
#
# ISLP, lab of Chapter 6, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch06.do`](stata/ch06.do).
#
# Ridge and lasso fits are `sp.glmnet`, principal components `sp.pca`,
# least squares fits `sp.regress`, forward selection by Cp `sp.stepwise`,
# partial least squares `sp.pls`.
#
# Original code for this chapter:
# [`Ch06-varselect-lab.ipynb`](original/Ch06-varselect-lab.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from sklearn.model_selection import KFold, ShuffleSplit
from isl_data import data, save_csv
from islfit import scalars, vector

Hitters = data("Hitters").dropna().reset_index(drop=True)
print(Hitters.shape)
terms = [c for c in Hitters.columns if c != "Salary"]
# the lab's design: each factor is one 0/1 column in place (League[N], Division[W], NewLeague[N])
D = pd.DataFrame({t: (Hitters[t] == Hitters[t].cat.categories[1]).astype(float)
                  if isinstance(Hitters[t].dtype, pd.CategoricalDtype) else Hitters[t].astype(float)
                  for t in terms})
X, Y = D.to_numpy(), Hitters.Salary.to_numpy()
n, p = X.shape
kfold = KFold(5, random_state=0, shuffle=True)
fold = np.zeros(n, int)
for k, (_, te) in enumerate(kfold.split(Y)):
    fold[te] = k + 1
save_csv("hitters_kfold", {"fold": fold})

# %% [markdown]
# ## 6.5.1 Subset selection methods
#
# Forward stepwise selection scored by Mallows' Cp:
# `sp.stepwise(method="forward", criterion="cp", path=True)` (StatsPAI
# 1.48.0). At each step the candidate with the smallest RSS enters; the
# search stops at the first step that does not lower Cp
# (`Stepwise.first_peak`). StatsPAI reports leaps' Cp, RSS/σ̂² − n + 2p with
# σ̂² from the full model and p the number of columns (intercept included);
# the lab's (RSS + 2 p σ̂²)/n is σ̂²(Cp + n)/n, the same ranking. Stata: the
# same search in Mata, then `regress`.

# %%
DY = D.assign(Salary=Y)
step = sp.stepwise(DY, "Salary", terms, method="forward", criterion="cp", path=True, verbose=False)
selected = [t for t in terms if t in step.selected]
print(selected)
sec6_5_1_forward_cp = sp.regress("Salary ~ " + " + ".join(selected), data=DY)
k_cp = len(step.selected)
sigma2 = step.path.rss.iloc[-1] / (n - p - 1)
sec6_5_1_cp = scalars(n_terms=k_cp, cp=sigma2 * (step.path.cp.iloc[k_cp] + n) / n)

# %% [markdown]
# The whole forward path (0 to 19 terms, `step.path`): in-sample MSE, and
# the 5-fold cross-validated MSE with the path re-searched on each training
# fold (`KFold(5, random_state=0, shuffle=True)`; the folds are saved for
# Stata).

# %%
def path_predictions(train, test):
    """Predictions at the test rows of the 20 models of the forward path
    searched on the training rows."""
    path = sp.stepwise(DY.loc[train], "Salary", terms, method="forward", criterion="cp",
                       path=True, verbose=False).path
    return np.column_stack([np.asarray(sp.regress("Salary ~ " + (" + ".join(v) if len(v) else "1"),
                                                  data=DY.loc[train]).predict(data=DY.loc[test]))
                            for v in path.variables])


allrows = np.ones(n, bool)
sec6_5_1_insample_mse = vector("step", ((path_predictions(allrows, allrows) - Y[:, None]) ** 2).mean(0))
cv_mse = np.array([((path_predictions(fold != k, fold == k) - Y[fold == k, None]) ** 2).mean(0)
                   for k in range(1, 6)])
sec6_5_1_cv_mse = vector("step", cv_mse.mean(0))
print(sec6_5_1_cv_mse.params.round(1).to_numpy())

# %% [markdown]
# The lab's best-subset search uses the `l0bnb` package; it is not ported.
#
# ## 6.5.2 Ridge regression and the lasso
#
# The predictors standardized with divisor n (`Xs`), the lab's grid
# `lambdas = 10**linspace(8, -2, 100) / Y.std()`. The lab's
# `ElasticNet.path` minimizes RSS/(2n) + λ‖β‖²/2. `sp.glmnet` follows R's
# glmnet, which scales the outcome by its standard deviation (divisor n)
# before fitting, so for a ridge penalty its λ is the lab's λ times that
# standard deviation (for the lasso the two are the same). Stata: the
# closed form (Xs'Xs/n + λI)⁻¹Xs'(y − ȳ)/n in Mata.

# %%
Xs = (X - X.mean(0)) / X.std(0)
xs = [f"x{j + 1}" for j in range(p)]
S = pd.DataFrame(Xs, columns=xs).assign(Salary=Y)
lambdas = 10 ** np.linspace(8, -2, 100) / Y.std()


def ridge(frame, lam, rows=None):
    """sp.glmnet ridge at the lab's lambda (rows: training rows)."""
    f = frame if rows is None else frame.loc[rows]
    return sp.glmnet(f, "Salary", list(f.columns.drop("Salary")), alpha=0,
                     lambda_=lam * f.Salary.std(ddof=0), standardize=False, cv=False)


for j in (39, 59):
    b = ridge(S, lambdas[j]).params[xs]
    globals()[f"sec6_5_2_ridge_l{j}"] = scalars(**dict(zip(terms, b)), norm=np.linalg.norm(b))
    print(lambdas[j], np.linalg.norm(b))

# %% [markdown]
# Validation-set error of ridge on the raw predictors (no scaler in the
# lab's `cross_validate(ridge, X, Y, cv=validation)`), half the rows for
# testing (`ShuffleSplit(n_splits=1, test_size=0.5, random_state=0)`), with
# λ = 0.01 and λ = 10¹⁰. For λ = 0.01 the book prints 134214.0: scikit-learn's
# coordinate descent stops at its default tolerance on the unscaled
# predictors; with `tol=1e-12, max_iter=10**7` it gives 134521.25, the
# exact minimizer that `sp.glmnet` and Stata's closed form find.

# %%
tr, te = next(ShuffleSplit(n_splits=1, test_size=0.5, random_state=0).split(Y))
half = np.zeros(n, int)
half[te] = 1
save_csv("hitters_half", {"test": half})
R = D.copy()
R.columns = xs
R["Salary"] = Y
val = {}
for name, lam in (("lam_0_01", 0.01), ("lam_1e10", 1e10)):
    g = ridge(R, lam, rows=half == 0)
    val[name] = np.mean((Y[half == 1] - g.predict(R.loc[half == 1])) ** 2)
sec6_5_2_ridge_valid = scalars(**val)
print(val)

# %% [markdown]
# `ElasticNetCV(alphas=lambdas, l1_ratio=0, cv=kfold)` after a scaler fitted
# on all rows: for each λ the mean over the five folds of the test MSE (the
# folds are not re-standardized). The smallest mean and the λ where it is
# reached.

# %%
def cv_path(alpha, grid):
    mse = np.zeros((5, len(grid)))
    for k in range(1, 6):
        trn = S.loc[fold != k]
        scale = trn.Salary.std(ddof=0) if alpha == 0 else 1.0
        g = sp.glmnet(trn, "Salary", xs, alpha=alpha, lambda_=list(grid * scale), standardize=False, cv=False)
        for j, lam in enumerate(grid):
            mse[k - 1, j] = np.mean((Y[fold == k] - g.predict(S.loc[fold == k], s=lam * scale)) ** 2)
    return mse.mean(0)


ridge_cv = cv_path(0, lambdas)
sec6_5_2_ridge_cv = scalars(min_mse=ridge_cv.min(), lambda_min=lambdas[ridge_cv.argmin()])
print(sec6_5_2_ridge_cv.params)

# %% [markdown]
# The lasso with `ElasticNetCV(n_alphas=100, l1_ratio=1, cv=kfold)`: its
# grid runs from λ_max = max|Xs'(y − ȳ)|/n down to λ_max/1000 in 100
# log-steps. The smallest mean CV error, the λ where it is reached
# (`alpha_` = 3.14724, as in the book), and the lasso fitted on all rows at
# that λ. StatsPAI and Stata agree on a smallest error of 114660.09; the
# book prints 114690.73, presumably scikit-learn's default stopping
# tolerance again. Stata: `lasso
# linear ..., selection(none) lambda()` per fold. Stata standardizes the
# predictors again (divisor n) and rescales penalty weights to sum to the
# number of predictors, so the do-file passes weights 1/sd and multiplies λ
# by their mean, which gives the unstandardized penalty of the lab.

# %%
lam_max = np.abs(Xs.T @ (Y - Y.mean())).max() / n
lasso_grid = np.logspace(np.log10(lam_max), np.log10(lam_max * 1e-3), 100)
save_csv("hitters_lasso_grid", {"lambda": lasso_grid})
lasso_cv = cv_path(1, lasso_grid)
lam_best = lasso_grid[lasso_cv.argmin()]
sec6_5_2_lasso_cv = scalars(min_mse=lasso_cv.min(), lambda_min=lam_best)
b = sp.glmnet(S, "Salary", xs, alpha=1, lambda_=lam_best, standardize=False, cv=False).params[xs]
sec6_5_2_lasso_coef = scalars(**dict(zip(terms, b)))
print(sec6_5_2_lasso_cv.params, b, sep="\n")

# %% [markdown]
# ## 6.5.3 PCR and PLS regression
#
# Principal components regression with two components on the standardized
# predictors: the regression coefficients on the two score vectors and the
# shares of variance explained. The scores are the standardized predictors
# (divisor n, the lab's `StandardScaler`) times the loadings. The sign of a
# principal component is arbitrary; both sides report the components with a
# positive first loading. Stata: `pca` (correlation matrix), scores from the
# loadings, `regress`.

# %%
pca = sp.pca(D)
V = pca.loadings.to_numpy() * np.sign(pca.loadings.to_numpy()[[0], :])
Z = Xs @ V[:, :2]
pcr2 = sp.regress("Salary ~ z1 + z2", data=pd.DataFrame(Z, columns=["z1", "z2"]).assign(Salary=Y))
sec6_5_3_pcr2 = scalars(z1=pcr2.params["z1"], z2=pcr2.params["z2"],
                        evr1=pca.eigenvalues.proportion.iloc[0], evr2=pca.eigenvalues.proportion.iloc[1])
print(sec6_5_3_pcr2.params)

# %% [markdown]
# 5-fold CV of PCR with 1 to 19 components (scaler and PCA fitted on each
# training fold, as in the lab's pipeline), and of the intercept-only model.

# %%
def pcr_cv(m):
    errs = []
    for k in range(1, 6):
        trn, tst = fold != k, fold == k
        mu, sd = X[trn].mean(0), X[trn].std(0)
        A, B = (X[trn] - mu) / sd, (X[tst] - mu) / sd
        comp = sp.pca(pd.DataFrame(X[trn], columns=terms), n_components=m).loadings.to_numpy()
        fit = sp.regress("y ~ " + " + ".join(f"z{j + 1}" for j in range(m)),
                         data=pd.DataFrame(A @ comp, columns=[f"z{j + 1}" for j in range(m)]).assign(y=Y[trn]))
        pred = fit.predict(data=pd.DataFrame(B @ comp, columns=[f"z{j + 1}" for j in range(m)]))
        errs.append(np.mean((Y[tst] - np.asarray(pred)) ** 2))
    return np.mean(errs)


sec6_5_3_pcr_cv = vector("m", [pcr_cv(m) for m in range(1, 20)])
sec6_5_3_null_cv = np.mean([np.mean((Y[fold == k] - Y[fold != k].mean()) ** 2) for k in range(1, 6)])
print(sec6_5_3_pcr_cv.params.round(1).to_numpy(), sec6_5_3_null_cv)

# %% [markdown]
# Partial least squares (the lab's `PLSRegression(n_components=2,
# scale=True)`): `sp.pls` (StatsPAI 1.48.0, R `pls::plsr`), with the
# predictors scaled by their standard deviations (divisor n − 1). Compared:
# the coefficients of the two-component fit in the predictors' units
# (scikit-learn's `coef_`) and the intercept on that scale (scikit-learn's
# `intercept_` is the mean of `Salary`, the intercept of the centred
# predictors). Then the lab's 5-fold CV over 1 to 19 components (equal
# weight per fold, as `GridSearchCV`; `sp.pls(foldid=)` pools the folds'
# squared errors instead, so the folds are looped). Stata has no PLS
# command: the do-file runs NIPALS in Mata.

# %%
pls = sp.pls(DY, "Salary", terms, n_components=2)
sec6_5_3_pls2 = scalars(**pls.coefficients["2 comps"].to_dict(), intercept=pls.intercept["2 comps"])
print(sec6_5_3_pls2.params)
pls_folds = {k: sp.pls(DY.loc[fold != k], "Salary", terms, n_components=19) for k in range(1, 6)}
pls_cv = [np.mean([np.mean((Y[fold == k] - np.asarray(pls_folds[k].predict(DY.loc[fold == k], n_components=m))) ** 2)
                   for k in range(1, 6)]) for m in range(1, 20)]
sec6_5_3_pls_cv = vector("m", pls_cv)
print(np.round(pls_cv, 1))

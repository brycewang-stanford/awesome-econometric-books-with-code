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
# # Chapter 24 — Prediction with Many Regressors and Big Data
#
# Doğan and Taşpınar, *Introduction to Econometrics with Python*,
# [Chapter 24](https://osmdogan.github.io/Python_Book/Chapter14-BigData.html)
# (Stock and Watson, 4th ed., Chapter 14): predicting school test scores in
# California with OLS, ridge, lasso and principal components regression,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch24.do`](stata/ch24.do).
#
# `sp.shrinkage` fits all four predictors. Its penalty is stated on the sum
# of squared residuals: ridge minimises `SSR + penalty * sum(b**2)`, the
# same number as scikit-learn's `Ridge(alpha=...)`; the lasso minimises
# `SSR + penalty * sum(|b|)`, so `penalty = 2 n alpha` for scikit-learn's
# `Lasso(alpha=...)`. In Stata, where the predictors are standardised with
# divisor n inside the command, the same fits are
# `elasticnet linear ..., alpha(0) lambda(penalty / (n - 1))` and
# `lasso linear ..., lambda(penalty / (2 sqrt(n (n - 1))))`.
#
# **Cross-validation differs from the book's code.** The book standardises
# the predictors once, on the whole estimation sample, fits without an
# intercept in every fold, and averages the ten fold RMSEs (or MSEs).
# `sp.shrinkage` standardises again within every training fold, keeps the
# intercept and pools the squared errors of the ten held-out folds, as Key
# Concept 21.1 (Stock and Watson's 14.1) defines the cross-validation MSPE.
# The folds are the same ten consecutive blocks (scikit-learn's `KFold`).
# The chosen penalties and numbers of components therefore differ a little
# from the book's (1413, 0.9 and 51 in the large case); the fits at the
# book's own choices are shown as well. The book reads its cross-validated
# models from pickled files; here every model is fitted again.
#
# Original code for this chapter:
# [`Chapter14-BigData.qmd`](original/Chapter14-BigData.qmd)
# ([sources and licence](original/README.md)).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from dg_data import read
from dgfit import Fit, scalars

warnings.simplefilter("ignore", pd.errors.PerformanceWarning)

insample = read("ca_school_testscore_insample.dta")
outofsample = read("ca_school_testscore_outofsample.dta")
data = pd.concat([insample, outofsample], ignore_index=True)
ins = np.arange(len(data)) < 1966  # the first 1966 schools are the estimation sample
N_IN = int(ins.sum())
FOLDS = np.array_split(np.arange(N_IN), 10)  # scikit-learn KFold(10): consecutive blocks


def z_in(v: pd.Series) -> pd.Series:
    """Standardise with the in-sample mean and standard deviation (divisor n - 1)."""
    return (v - v[ins].mean()) / v[ins].std()


def path_fit(table: pd.DataFrame, key: str, prefix: str, rows=None) -> Fit:
    """The cross-validation table of ``sp.shrinkage`` as one example: RMSPE per
    candidate (``rows``: the positions to keep, counted from 1)."""
    rows = list(range(1, len(table) + 1)) if rows is None else list(rows)
    idx = [f"{prefix}{j}" for j in rows]
    vals = table["rmspe"].to_numpy()[[j - 1 for j in rows]]
    return Fit(pd.Series(vals, index=idx), pd.Series(0.0, index=idx))


def lasso_grid(train: pd.DataFrame, x) -> np.ndarray:
    """The first 75 of ``sp.shrinkage``'s 100 default lasso penalties: log-spaced
    from the smallest penalty that sets every coefficient to zero,
    2 max|Z'(y - ybar)|, down to a thousandth of it."""
    Z = train[x].to_numpy()
    Z = (Z - Z.mean(axis=0)) / Z.std(axis=0, ddof=1)
    yc = train["testscore"].to_numpy() - train["testscore"].mean()
    top = 2 * np.abs(Z.T @ yc).max()
    return np.logspace(np.log10(top), np.log10(top) - 3, 100)[:75]


def summary_row(fit, test: pd.DataFrame, **extra) -> Fit:
    return scalars(**extra, rmspe_in=fit.rmspe_in, rmspe_oos=fit.rmspe(test),
                   **({} if fit.cv_rmspe is None else {"rmspe_cv": fit.cv_rmspe}))


# %% [markdown]
# ## Principal components regression — Figure 24.3
#
# Two correlated predictors and their principal components (a picture only).

# %%
np.random.seed(124)
X = np.random.multivariate_normal([0, 0], [[1, 0.7], [0.7, 1]], 200)
fig, ax = plt.subplots(figsize=(5, 5))
ax.scatter(X[:, 0], X[:, 1], color="steelblue", s=15)
xv = np.linspace(X[:, 0].min() + 1.5, X[:, 0].max() - 1.5, 100)
ax.plot(xv, -xv, color="black", linewidth=1.5, alpha=0.5)
ax.plot(xv, -xv + stats.norm.pdf(xv, scale=0.5), color="black", linewidth=2, alpha=0.5)
xv = np.linspace(X[:, 0].min() + 0.8, X[:, 0].max() - 0.8, 100)
ax.plot(xv, xv, color="steelblue", linewidth=1.5)
ax.plot(xv, xv + stats.norm.pdf(xv, scale=0.5), color="steelblue", linewidth=2)
ax.text(1.5, 2, r"$PC_1 = \frac{X_1 + X_2}{\sqrt{2}}$", fontsize=12, color="steelblue")
ax.text(-1.9, 0.7, r"$PC_2 = \frac{X_1 - X_2}{\sqrt{2}}$", fontsize=12)
ax.axhline(0, color="gray", linewidth=1)
ax.axvline(0, color="gray", linewidth=1)
ax.axis("off")
ax.set_xlim(-2, 2)
ax.set_ylim(-2, 2)
plt.show()

# %% [markdown]
# ## The small case (k = 4)
#
# Standardised student–teacher ratio, median income, teachers' experience and
# instructional expenditure; the test score demeaned with its in-sample mean.

# %%
small_vars = ["str_s", "med_income_z", "te_avgyr_s", "exp_1000_1999_d"]
small = pd.DataFrame({f"s_x_{i + 1}": z_in(data[c]) for i, c in enumerate(small_vars)})
mean_testscore = data.loc[ins, "testscore"].mean()
small["testscore"] = data["testscore"]
small["testscore_dm"] = data["testscore"] - mean_testscore
sx = list(small.columns[:4])

# Stata: regress testscore_dm s_x_1 s_x_2 s_x_3 s_x_4 if insample, noconstant
sec24_1_ols = sp.regress("testscore_dm ~ s_x_1 + s_x_2 + s_x_3 + s_x_4 - 1", data=small[ins])
print(sec24_1_ols.summary())

# %% [markdown]
# In-sample and out-of-sample root MSPE, and two 10-fold cross-validation
# estimates: the book's (no intercept, the mean of the ten fold RMSEs) and
# `sp.shrinkage`'s (pooled over the held-out folds).

# %%
pred = mean_testscore + small[sx].to_numpy() @ sec24_1_ols.params[sx].to_numpy()
err2 = (small["testscore"] - pred) ** 2
fold_rmse = []
train_small = small[ins].reset_index(drop=True)
for held in FOLDS:
    rest = train_small.drop(index=held)
    # Stata: regress testscore_dm s_x_* if insample & fold != k, noconstant
    m = sp.regress("testscore_dm ~ s_x_1 + s_x_2 + s_x_3 + s_x_4 - 1", data=rest)
    e = train_small.loc[held, "testscore_dm"] - train_small.loc[held, sx].to_numpy() @ m.params[sx].to_numpy()
    fold_rmse.append(np.sqrt(np.mean(e ** 2)))
small_ols = sp.shrinkage(small[ins], "testscore", sx, method="ols")
sec24_1_rmspe = scalars(rmspe_in=np.sqrt(err2[ins].mean()), rmspe_oos=np.sqrt(err2[~ins].mean()),
                        rmspe_cv_book=np.mean(fold_rmse), rmspe_cv=small_ols.cv_rmspe)
print(sec24_1_rmspe.params.round(2))

# %% [markdown]
# ## The large case (k = 817)
#
# The 38 main predictors, their squares and cubes and all their pairwise
# interactions, each standardised with in-sample moments. The interaction of
# the student–teacher ratio with the number of teachers (`sS_xx_1_19`) is
# dropped, as in the book: it is collinear with enrollment, so 816
# predictors remain.

# %%
large_vars = [
    "str_s", "med_income_z", "te_avgyr_s", "exp_1000_1999_d", "frpm_frac_s",
    "ell_frac_s", "freem_frac_s", "enrollment_s", "fep_frac_s", "edi_s",
    "re_aian_frac_s", "re_asian_frac_s", "re_baa_frac_s", "re_fil_frac_s",
    "re_hl_frac_s", "re_hpi_frac_s", "re_tom_frac_s", "re_nr_frac_s",
    "te_fte_s", "te_1yr_frac_s", "te_2yr_frac_s", "te_tot_fte_rat_s",
    "exp_2000_2999_d", "exp_3000_3999_d", "exp_4000_4999_d", "exp_5000_5999_d",
    "exp_6000_6999_d", "exp_7000_7999_d", "exp_8000_8999_d", "expoc_1000_1999_d",
    "expoc_2000_2999_d", "expoc_3000_3999_d", "expoc_4000_4999_d",
    "expoc_5000_5999_d", "revoc_8010_8099_d", "revoc_8100_8299_d",
    "revoc_8300_8599_d", "revoc_8600_8799_d",
]


def predictors(cont, binary=(), school=()) -> pd.DataFrame:
    """The book's standardised predictors: levels, products (squares included),
    cubes, then binary indicators and their interactions with school variables."""
    cols = {f"sS_x_{i + 1}": z_in(data[c]) for i, c in enumerate(cont)}
    for i in range(len(cont)):
        for j in range(i, len(cont)):
            cols[f"sS_xx_{i + 1}_{j + 1}"] = z_in(data[cont[i]] * data[cont[j]])
    for i, c in enumerate(cont):
        cols[f"sS_xxx_{i + 1}"] = z_in(data[c] ** 3)
    for i, b in enumerate(binary):
        cols[f"sS_bx_{i + 1}"] = z_in(data[b])
    for i, b in enumerate(binary):
        for j, s in enumerate(school):
            cols[f"sS_bxy_{i + 1}_{j + 1}"] = z_in(data[b] * data[s])
    out = pd.DataFrame(cols).drop(columns="sS_xx_1_19")
    out["testscore"] = data["testscore"]
    return out


L = predictors(large_vars)
xl = [c for c in L.columns if c.startswith("sS_")]
train, test = L[ins], L[~ins]
print(len(xl), "predictors")

# %% [markdown]
# ### OLS

# %%
# Stata: regress testscore sS_* if insample (and the same by fold)
large_ols = sp.shrinkage(train, "testscore", xl, method="ols")
sec24_2_large_ols = summary_row(large_ols, test)
print(sec24_2_large_ols.params.round(2))

# %% [markdown]
# ### Principal components regression
#
# The number of components p is searched over 1–60 (the book: 1–59).

# %%
# Stata: pca sS_* if train; predict pc*, score; regress testscore pc1-pc`p' (by fold)
large_pcr = sp.shrinkage(train, "testscore", xl, method="pcr", n_components=list(range(1, 61)))
sec24_3_large_pcr_cv = path_fit(large_pcr.cv, "n_components", "p")
sec24_3_large_pcr = summary_row(large_pcr, test, p=large_pcr.n_components)
print(large_pcr.summary())

fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(large_pcr.cv["n_components"], large_pcr.cv["mspe"])
ax.set_xlabel("Number of principal components (p)")
ax.set_ylabel("The 10-fold cross-validation estimate of MSPE")
plt.show()

# %%
# The book's choice, p = 51
large_pcr51 = sp.shrinkage(train, "testscore", xl, method="pcr", n_components=51, n_folds=None)
sec24_3_large_pcr51 = summary_row(large_pcr51, test)

# Scree plot. Stata: pca sS_* if insample
large_pca = sp.pca(train, xl)
share = large_pca.eigenvalues["proportion"]
sec24_3_large_scree = Fit(pd.Series(share.iloc[:20].to_numpy(), index=[f"pc{j}" for j in range(1, 21)]),
                          pd.Series(0.0, index=[f"pc{j}" for j in range(1, 21)]))
fig, ax = plt.subplots(figsize=(6, 4))
ax.bar(np.arange(1, 52), share.iloc[:51])
ax.set_xlabel("Number of principal components")
ax.set_ylabel("Fraction of total variance of X explained")
plt.show()

# %% [markdown]
# ### Ridge regression
#
# The book's grid of 16 penalties, log-spaced from 10^3 to 10^3.75.

# %%
ridge_grid = np.logspace(3, 3.75, 16)
# Stata: elasticnet linear testscore sS_*, alpha(0) lambda(penalty / (n - 1)) (by fold)
large_ridge = sp.shrinkage(train, "testscore", xl, method="ridge", penalty=ridge_grid)
sec24_4_large_ridge_cv = path_fit(large_ridge.cv, "penalty", "a")
sec24_4_large_ridge = summary_row(large_ridge, test, penalty=large_ridge.penalty)
print(large_ridge.summary())

# the book's choice, 10^3.15 = 1413
large_ridge_book = sp.shrinkage(train, "testscore", xl, method="ridge", penalty=ridge_grid[3], n_folds=None)
sec24_4_large_ridge_book = summary_row(large_ridge_book, test)

# %% [markdown]
# ### Lasso
#
# The default grid of `sp.shrinkage` (and of scikit-learn's `LassoCV`) has
# 100 penalties, log-spaced from the smallest one that sets every coefficient
# to zero down to a thousandth of it. Only its first 75 points are searched
# here, down to 1/176 of the largest: the cross-validated minimum lies near
# point 55, and the smallest penalties take most of the computing time, in
# Python and in Stata alike.

# %%
# Stata: lasso linear testscore sS_*, selection(none) lambda(penalty / (2 sqrt(n (n - 1)))) (by fold)
large_lasso = sp.shrinkage(train, "testscore", xl, method="lasso", penalty=lasso_grid(train, xl))
sec24_5_large_lasso_cv = path_fit(large_lasso.cv, "penalty", "l")
sec24_5_large_lasso = summary_row(large_lasso, test, penalty=large_lasso.penalty, nonzero=large_lasso.n_nonzero)
print(large_lasso.summary())
print(f"in scikit-learn's units: alpha = {large_lasso.penalty / (2 * N_IN):.3f}")

fig, ax = plt.subplots(figsize=(6, 4))
ax.semilogx(large_lasso.cv["penalty"] / (2 * N_IN), large_lasso.cv["mspe"], color="black")
ax.axvline(large_lasso.penalty / (2 * N_IN), linestyle="--", color="black")
ax.set_xlabel(r"$\lambda$ (scikit-learn's alpha)")
ax.set_ylabel("MSPE")
plt.show()

# %% [markdown]
# Three of the 75 cross-validated RMSPEs differ from Stata's by more than
# 1e-4 (the third penalty by 9e-4): `sp.shrinkage` solves the lasso of every
# training fold at scikit-learn's default tolerance (1e-4 on the duality gap)
# while it searches the grid. Solved at 1e-10 instead, the third point is
# Stata's 62.864844 to all digits. The chosen penalty is the same.

# %%
PARITY_REF = {"sec24_8_vlarge_lasso": "r"}
PARITY_NOTES = {
    "sec24_8_vlarge_lasso": "the reference is R's glmnet (r/ch24.R). Six of the 2059 predictors are exact linear "
    "combinations of others: scikit-learn (the book), glmnet and sp.shrinkage keep them, Stata's lasso "
    "drops them first and reports 36.714317 in sample and 39.065664 out of sample, whatever its "
    "tolerance. Its penalised sum of squares is higher (3109479 against 3108547), and scikit-learn "
    "on Stata's 2053 columns gives Stata's numbers",
}

# %% [markdown]
# ## The very large case (k = 2065)
#
# 60 continuous predictors with their squares, cubes and interactions
# (60 + 1830 + 60), five binary indicators and their interactions with 21
# school characteristics (5 + 105); again without `sS_xx_1_19`, so 2059
# predictors for 1966 schools. (The book's text counts 22 school variables
# and k = 2065; its code, like this one, builds 2059.) OLS is not defined.

# %%
vl_vars = [
    "str_s", "te_avgyr_s", "exp_1000_1999_d", "med_income_z", "frpm_frac_s",
    "ell_frac_s", "freem_frac_s", "enrollment_s", "fep_frac_s", "edi_s",
    "re_aian_frac_s", "re_asian_frac_s", "re_baa_frac_s", "re_fil_frac_s",
    "re_hl_frac_s", "re_hpi_frac_s", "re_tom_frac_s", "re_nr_frac_s",
    "te_fte_s", "te_1yr_frac_s", "te_2yr_frac_s", "te_tot_fte_rat_s",
    "exp_2000_2999_d", "exp_3000_3999_d", "exp_4000_4999_d", "exp_5000_5999_d",
    "exp_6000_6999_d", "exp_7000_7999_d", "exp_8000_8999_d", "expoc_1000_1999_d",
    "expoc_2000_2999_d", "expoc_3000_3999_d", "expoc_4000_4999_d",
    "expoc_5000_5999_d", "revoc_8010_8099_d", "revoc_8100_8299_d",
    "revoc_8300_8599_d", "revoc_8600_8799_d", "age_frac_5_17_z",
    "age_frac_18_24_z", "age_frac_25_34_z", "age_frac_35_44_z",
    "age_frac_45_54_z", "age_frac_55_64_z", "age_frac_65_74_z",
    "age_frac_75_older_z", "pop_1_older_z", "sex_frac_male_z",
    "ms_frac_now_married_z", "ms_frac_now_divorced_z",
    "ms_frac_now_widowed_z", "ed_frac_hs_z", "ed_frac_sc_z",
    "ed_frac_ba_z", "ed_frac_grd_z", "hs_frac_own_z",
    "moved_frac_samecounty_z", "moved_frac_difcounty_z",
    "moved_frac_difstate_z", "moved_frac_abroad_z",
]
vl_binary = ["charter_s", "yrcal_s", "unified_d", "la_unified_d", "sd_unified_d"]
vl_school = [
    "str_s", "te_avgyr_s", "exp_1000_1999_d", "frpm_frac_s", "ell_frac_s",
    "freem_frac_s", "enrollment_s", "fep_frac_s", "edi_s",
    "re_aian_frac_s", "re_asian_frac_s", "re_baa_frac_s", "re_fil_frac_s",
    "re_hl_frac_s", "re_hpi_frac_s", "re_tom_frac_s", "re_nr_frac_s",
    "te_fte_s", "te_1yr_frac_s", "te_2yr_frac_s", "te_tot_fte_rat_s",
]
V = predictors(vl_vars, vl_binary, vl_school)
xv = [c for c in V.columns if c.startswith("sS_")]
vtrain, vtest = V[ins], V[~ins]
print(len(xv), "predictors")

# %% [markdown]
# ### Principal components regression (p from 1 to 70)

# %%
vl_pcr = sp.shrinkage(vtrain, "testscore", xv, method="pcr", n_components=list(range(1, 71)))
sec24_6_vlarge_pcr_cv = path_fit(vl_pcr.cv, "n_components", "p")
sec24_6_vlarge_pcr = summary_row(vl_pcr, vtest, p=vl_pcr.n_components)
print(vl_pcr.summary())
vl_pcr54 = sp.shrinkage(vtrain, "testscore", xv, method="pcr", n_components=54, n_folds=None)
sec24_6_vlarge_pcr54 = summary_row(vl_pcr54, vtest)

# Scree plot. Stata: pca sS_* if insample. sp.pca refuses more variables than
# rows (1966 < 2059), although the correlation matrix (of rank 1965) still has
# its eigenvalues: here they are the squared singular values of the
# standardised predictors.
Zv = vtrain[xv].to_numpy()
Zv = (Zv - Zv.mean(axis=0)) / Zv.std(axis=0, ddof=1)
ev = np.linalg.svd(Zv, compute_uv=False) ** 2
vshare = pd.Series(ev / ev.sum())
sec24_6_vlarge_scree = Fit(pd.Series(vshare.iloc[:20].to_numpy(), index=[f"pc{j}" for j in range(1, 21)]),
                           pd.Series(0.0, index=[f"pc{j}" for j in range(1, 21)]))
fig, ax = plt.subplots(figsize=(6, 4))
ax.bar(np.arange(1, 55), vshare.iloc[:54])
ax.set_xlabel("Principal component number")
ax.set_ylabel("Fraction of total variance of X explained")
plt.show()

# %% [markdown]
# ### Ridge regression

# %%
vl_ridge = sp.shrinkage(vtrain, "testscore", xv, method="ridge", penalty=ridge_grid)
sec24_7_vlarge_ridge_cv = path_fit(vl_ridge.cv, "penalty", "a")
sec24_7_vlarge_ridge = summary_row(vl_ridge, vtest, penalty=vl_ridge.penalty)
print(vl_ridge.summary())

# %% [markdown]
# ### Lasso

# %%
vl_lasso = sp.shrinkage(vtrain, "testscore", xv, method="lasso", penalty=lasso_grid(vtrain, xv))
# Stata checks the cross-validation path at grid points 50-62 only, around the
# minimum: the whole path takes hours there.
sec24_8_vlarge_lasso_cv = path_fit(vl_lasso.cv, "penalty", "l", rows=range(50, 63))
sec24_8_vlarge_lasso = summary_row(vl_lasso, vtest, penalty=vl_lasso.penalty, nonzero=vl_lasso.n_nonzero)
print(vl_lasso.summary())
print(f"in scikit-learn's units: alpha = {vl_lasso.penalty / (2 * N_IN):.3f}")

# %% [markdown]
# ## Estimation results — Table 24.1
#
# Penalties in scikit-learn's units as in the book (ridge: alpha = penalty;
# lasso: alpha = penalty / 2n).

# %%
def col(fit, test, label=None):
    return [label if label is not None else "-", f"{fit.rmspe_in:.1f}", f"{fit.rmspe(test):.1f}"]


blank = ["-", "-", "-"]
rows = ["Estimated λ or p", "In-sample RMSPE", "Out-of-sample RMSPE"]
table = pd.DataFrame(
    {
        "OLS": col(small_ols, small[~ins]) + col(large_ols, test) + blank,
        "Ridge": blank + col(large_ridge, test, f"{large_ridge.penalty:.0f}")
        + col(vl_ridge, vtest, f"{vl_ridge.penalty:.0f}"),
        "Lasso": blank + col(large_lasso, test, f"{large_lasso.penalty / (2 * N_IN):.2f}")
        + col(vl_lasso, vtest, f"{vl_lasso.penalty / (2 * N_IN):.2f}"),
        "PCs": blank + col(large_pcr, test, str(large_pcr.n_components))
        + col(vl_pcr, vtest, str(vl_pcr.n_components)),
    },
    index=pd.MultiIndex.from_product([["Small (k=4)", "Large (k=816)", "Very large (k=2059)"], rows]),
)
table

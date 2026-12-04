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
# # Module AC2 — DML with instruments
#
# Chernozhukov et al., *Applied Causal Inference Powered by ML and AI*,
# notebooks of module AC2 (book Chapter 13) with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
#
# * `python-debiased-ml-for-partially-linear-iv-model.ipynb` (Section 10.1):
#   institutions and growth (Acemoglu, Johnson and Robinson), partially linear
#   IV model;
# * `python-dml-401k-IV.ipynb` (Section 10.2): 401(k) participation
#   instrumented by eligibility, partially linear and interactive IV models;
# * `python-weak-iv-experiments.ipynb` (Section 10.3): the IV estimator under
#   a weak instrument.
#
# Stata reference: [`stata/ch10.do`](stata/ch10.do); run this script first, it
# writes the designs, folds and draws to the data cache.
#
# Original code for this chapter: [`AC2/`](original/AC2/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import patsy
import statspai as sp
from scipy import stats
from sklearn.compose import ColumnTransformer
from sklearn.pipeline import make_pipeline
from cml_data import read, save
from cmfit import Logit, RLasso, crossfit, est, kfold_ids, scalars, standardize


def ar_set(rY, rD, rZ, grid, alpha=0.05):
    """The notebooks' DML Anderson–Rubin set: grid points with n·mean(ψ)²/var(ψ) below χ²₁."""
    n = len(rY)
    keep = []
    for g in grid:
        t = (rY - g * rD) * rZ
        if n * np.mean(t) ** 2 / np.var(t) < stats.chi2.ppf(1 - alpha, 1):
            keep.append(g)
    return min(keep), max(keep)


def pliv(resy, resd, resz):
    point = np.mean(resy * resz) / np.mean(resd * resz)
    eps = resy - point * resd
    var = np.mean(eps ** 2 * resz ** 2) / np.mean(resd * resz) ** 2
    return point, np.sqrt(var / len(resy))


# %% [markdown]
# ## 10.1 Institutions and growth (AJR)
#
# Outcome log GDP per capita, treatment expropriation risk, instrument log
# settler mortality; controls: latitude, latitude², four continent dummies
# and their pairwise interactions (columns that are identically zero
# dropped). Five folds (`KFold(5, shuffle=True, random_state=123)`); the
# rigorous post-lasso (`post=True`, lassopack scheme; Stata `rlasso, robust`
# with `predict, xb ols`) for all three nuisances.

# %%
ajr = read("AJR.csv")
x = patsy.dmatrix("-1 + (Latitude + Latitude2 + Africa + Asia + Namer + Samer)**2", ajr, return_type="dataframe")
x = x.loc[:, x.std() > 0]
x.columns = [f"x{j}" for j in range(1, x.shape[1] + 1)]
fold_ajr = kfold_ids(len(ajr), 5, 123)
dfa = pd.concat([ajr[["GDP", "Exprop", "logMort"]].set_axis(["y", "d", "z"], axis=1), x], axis=1)
dfa["fold"] = fold_ajr
save(dfa, "ch10_ajr")
ya, da, za = dfa["y"].to_numpy(), dfa["d"].to_numpy(), dfa["z"].to_numpy()
ry = ya - crossfit(RLasso(post=True), x, ya, fold_ajr)
rd = da - crossfit(RLasso(post=True), x, da, fold_ajr)
rz = za - crossfit(RLasso(post=True), x, za, fold_ajr)
r_pliv = sp.dml(dfa, y="y", treat="d", covariates=list(x.columns), model="pliv", instrument="z",
                ml_g=RLasso(post=True), ml_m=RLasso(post=True), ml_r=RLasso(post=True), fold_indices=fold_ajr)
b, se = pliv(ry, rd, rz)
print("book formula:", b, se, "| sp.dml pliv:", r_pliv.estimate, r_pliv.se)
sec10_1_pliv_rlasso = est(r_pliv.estimate, r_pliv.se, rmse_y=np.sqrt(np.mean(ry ** 2)),
                          rmse_z=np.sqrt(np.mean(rz ** 2)), rmse_d=np.sqrt(np.mean(rd ** 2)))
sec10_1_pliv_rlasso.params

# %% [markdown]
# First stage on the residuals (HC3) and the weak-instrument-robust
# Anderson–Rubin set over the grid −2, −1.99, …, 1.99.

# %%
sec10_1_first_stage = sp.regress("rd ~ rz", data=pd.DataFrame({"rd": rd, "rz": rz}), robust="hc3")
lb, ub = ar_set(ry, rd, rz, np.arange(-2, 2, 0.01))
sec10_1_ar = scalars(lb=lb, ub=ub)
print(sec10_1_first_stage.params.round(4).to_dict(), sec10_1_ar.params.to_dict())

# %% [markdown]
# The book (hdm's rigorous lasso):

# %%
hdm = [v - crossfit(RLasso(post=True, iteration="hdm"), x, v, fold_ajr) for v in (ya, da, za)]
print("hdm:", pliv(*hdm), ar_set(*hdm, np.arange(-2, 2, 0.01)))

# %% [markdown]
# ## 10.2 401(k) participation instrumented by eligibility
#
# Outcome net financial assets, treatment participation `p401`, instrument
# eligibility `e401`; controls as in Section 4.1 (the 25 standardised
# polynomial columns `w`, and the ten raw covariates `p` for the logits).
# Three folds (`KFold(3, shuffle=True, random_state=123)`). The notebook's
# learners are cross-validated lasso / logistic regression and trees; here
# the rigorous lasso (`post=False`) and an unpenalised logit (on the raw
# covariates, see Section 4.1) are compared.

# %%
k401 = read("401k.csv")
y = k401["net_tfa"].to_numpy()
Z = k401["e401"].to_numpy()
D = k401["p401"].to_numpy()
cols = {}
for v, deg in [("age", 6), ("inc", 8), ("educ", 4), ("fsize", 2)]:
    for k in range(1, deg + 1):
        cols[f"{v}{k}"] = k401[v].astype(float) ** k
for v in ["male", "marr", "twoearn", "db", "pira", "hown"]:
    cols[v] = k401[v].astype(float)
W = standardize(pd.DataFrame(cols))
W.columns = [f"w{j}" for j in range(1, W.shape[1] + 1)]
P = standardize(k401[["age", "inc", "educ", "fsize", "male", "marr", "twoearn", "db", "pira", "hown"]])
P.columns = [f"p{j}" for j in range(1, P.shape[1] + 1)]
f3 = kfold_ids(len(y), 3, 123)
dfk = pd.concat([pd.DataFrame({"y": y, "d": D, "z": Z, "fold": f3}), W, P], axis=1)
save(dfk, "ch10_401k")
XP = dfk[list(W.columns) + list(P.columns)]
iw, ip = list(range(W.shape[1])), list(range(W.shape[1], W.shape[1] + P.shape[1]))


def on(idx, model):
    return make_pipeline(ColumnTransformer([("cols", "passthrough", idx)]), model)


def pliv401(md, mz, proba):
    resy = y - crossfit(on(iw, RLasso()), XP, y, f3)
    resd = D - crossfit(md, XP, D, f3, proba=proba)
    resz = Z - crossfit(mz, XP, Z, f3, proba=proba)
    b, se = pliv(resy, resd, resz)
    extra = dict(rmse_y=np.sqrt(np.mean(resy ** 2)), rmse_d=np.sqrt(np.mean(resd ** 2)),
                 rmse_z=np.sqrt(np.mean(resz ** 2)), acc_d=np.mean(np.abs(resd) < .5),
                 acc_z=np.mean(np.abs(resz) < .5))
    return est(b, se, **extra), (resy, resd, resz)


sec10_2_pliv_rlasso, res_l = pliv401(on(iw, RLasso()), on(iw, RLasso()), False)
sec10_2_pliv_rlasso_logit, res_ll = pliv401(on(ip, Logit()), on(ip, Logit()), True)
r_sp = sp.dml(dfk, y="y", treat="d", covariates=list(XP.columns), model="pliv", instrument="z",
              ml_g=on(iw, RLasso()), ml_m=on(ip, Logit()), ml_r=on(ip, Logit()), fold_indices=f3, n_folds=3)
print("sp.dml pliv:", r_sp.estimate, r_sp.se, "| book formula:", sec10_2_pliv_rlasso_logit.params["b"])
pd.DataFrame({"rlasso": sec10_2_pliv_rlasso.params, "rlasso/logit": sec10_2_pliv_rlasso_logit.params})

# %% [markdown]
# Weak-instrument-robust region over `np.linspace(0, 20000, 10000)` for the
# rlasso/logit fit, and the first-stage t statistic of the residualised
# instrument (HC0, no constant; the notebook computes it on its in-sample
# lasso residuals, here on the cross-fitted ones).

# %%
lb, ub = ar_set(*res_ll, np.linspace(0, 20000, 10000))
rz_, rd_ = res_ll[2], res_ll[1]
beta = np.mean(rz_ * rd_) / np.mean(rz_ ** 2)
se_beta = np.sqrt(np.mean((rd_ - beta * rz_) ** 2 * rz_ ** 2) / np.mean(rz_ ** 2) ** 2 / len(rd_))
sec10_2_robust = scalars(lb=lb, ub=ub, first_stage_t=abs(beta) / se_beta)
sec10_2_robust.params

# %% [markdown]
# Interactive IV model (LATE): outcome and participation regressions on the
# Z = 0 and Z = 1 rows of the training folds; nobody participates without
# eligibility, so E[D | Z = 0, X] = 0; the eligibility propensity is clipped
# to [0.01, 0.99].

# %%
yhat0, yhat1, Dhat1 = np.zeros(len(y)), np.zeros(len(y)), np.zeros(len(y))
Wv, Pv = W.to_numpy(), P.to_numpy()
assert D[Z == 0].max() == 0
for k in range(1, 4):
    tr, te = f3 != k, f3 == k
    yhat0[te] = RLasso().fit(Wv[tr & (Z == 0)], y[tr & (Z == 0)]).predict(Wv[te])
    yhat1[te] = RLasso().fit(Wv[tr & (Z == 1)], y[tr & (Z == 1)]).predict(Wv[te])
    Dhat1[te] = Logit().fit(Pv[tr & (Z == 1)], D[tr & (Z == 1)]).predict_proba(Pv[te])[:, 1]
Dhat0 = np.zeros(len(y))
Zhat = np.clip(crossfit(Logit(), Pv, Z, f3, proba=True), 0.01, 0.99)
yhat = yhat0 * (1 - Z) + yhat1 * Z
Dhat = Dhat0 * (1 - Z) + Dhat1 * Z
HZ = Z / Zhat - (1 - Z) / (1 - Zhat)
drZ = yhat1 - yhat0 + (y - yhat) * HZ
drD = Dhat1 - Dhat0 + (D - Dhat) * HZ
point = np.mean(drZ) / np.mean(drD)
psi = drZ - point * drD
sec10_2_iivm = est(point, np.sqrt(np.mean(psi ** 2) / np.mean(drD) ** 2 / len(y)),
                   rmse_y=np.sqrt(np.mean((y - yhat) ** 2)), rmse_d=np.sqrt(np.mean((D - Dhat) ** 2)),
                   rmse_z=np.sqrt(np.mean((Z - Zhat) ** 2)))
sec10_2_iivm.params

# %% [markdown]
# ## 10.3 Weak instruments
#
# n = 100, D = 0.1·Z + U, Y = D + U (true effect 1). One draw: the first
# stage and 2SLS (classical standard errors with n − k); then 10,000 draws
# of the no-constant IV estimate Σ ZY / Σ ZD and how often the nominal 5%
# test of the true value rejects. The draws (seed 123) are saved for Stata.

# %%
np.random.seed(123)
n, beta = 100, 0.1
U = stats.norm.rvs(size=n)
Zw = stats.norm.rvs(size=n)
Dw = beta * Zw + U
Yw = Dw + U
weak = pd.DataFrame({"y": Yw, "d": Dw, "z": Zw})
save(weak, "ch10_weak_one")
sec10_3_first_stage = sp.regress("d ~ z", data=weak)
sec10_3_iv = sp.iv("y ~ (d ~ z)", data=weak)
print(sec10_3_first_stage.params.round(4).to_dict(), sec10_3_iv.params.round(4).to_dict())
np.random.seed(123)
B = 10000
draws = np.empty((B, 2, n))
IVEst = np.zeros(B)
for i in range(B):
    U = stats.norm.rvs(size=n)
    Zi = stats.norm.rvs(size=n)
    Di = beta * Zi + U
    Yi = Di + U
    draws[i] = (U, Zi)
    IVEst[i] = np.sum(Zi * Yi) / np.sum(Zi * Di)
save(pd.DataFrame({"u": draws[:, 0, :].ravel(), "z": draws[:, 1, :].ravel()}), "ch10_weak_reps")
sd = np.sqrt((1 / beta ** 2) * (1 / n))
sec10_3_mc = scalars(rejection_frequency=np.mean(np.abs(IVEst - 1) / sd > 1.96), median_bias=np.median(IVEst) - 1)
sec10_3_mc.params

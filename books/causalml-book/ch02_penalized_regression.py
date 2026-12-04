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
# # Module PM2 — Prediction and inference with penalized linear regression
#
# Chernozhukov et al., *Applied Causal Inference Powered by ML and AI*,
# notebooks of module PM2 (book Chapters 3–4) with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
#
# * `python_linear_penalized_regs.ipynb` (Section 2.1)
# * `python_ml_for_wage_prediction.ipynb` (Section 2.2)
# * `python_heterogeneous_wage_effects.ipynb` (Section 2.3)
# * `python_convergence_hypothesis_double_lasso.ipynb` (Section 2.4)
# * `python_experiment_non_orthogonal.ipynb` (Section 2.5)
# * `python_orthogonal_orig.ipynb` (Section 2.6)
#
# Stata reference: [`stata/ch02.do`](stata/ch02.do); run this script first, it
# writes the simulated data, splits and folds to the data cache.
#
# **The rigorous lasso.** The notebooks use `hdmpy`, a port of R's
# `hdm::rlasso`; `sp.rlasso` reproduces `hdm` to all digits. Stata's `rlasso`
# (lassopack) iterates the penalty loadings in another way, and
# `sp.rlasso(..., control={"iteration": "lassopack"})` follows it. The
# compared numbers use that scheme: `post=False` is Stata's
# `rlasso, robust lassopsi` with `predict, xb lasso`, `post=True` is
# `rlasso, robust` with `predict, xb ols`. Where the two schemes give
# different numbers, the book's (hdm) number is printed as well.
#
# Original code for this chapter: [`PM2/`](original/PM2/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import patsy
import statspai as sp
from cml_data import read, save
from cmfit import RLasso, crossfit, est, kfold_ids, plr, scalars


def r2_score(y, yhat):
    y, yhat = np.asarray(y, float), np.asarray(yhat, float)
    return 1 - np.sum((y - yhat) ** 2) / np.sum((y - y.mean()) ** 2)


# %% [markdown]
# ## 2.1 Penalized regressions on simulated data
#
# n = 100 observations, p = 400 uniform regressors, three regimes for the
# coefficients: sparse (β_j = 7 / j²), dense (β_j ~ N(0, 0.35²)) and
# approximately sparse (both). The notebook seeds Python's `random` module,
# which NumPy does not use; here `np.random.seed(1)` makes the draws
# reproducible. Each regime draws a training sample, a test sample and a
# "population" of 100,000.
#
# The cross-validated lasso, ridge and elastic net (`sp.shrinkage`) and the
# population R² are shown; the test-sample R² of the rigorous lasso and of
# post-lasso OLS are compared with Stata. (Lava, a grid search over 400
# penalty pairs, is left out.)


# %%
def gen_data(n, p, regime):
    if regime == "sparse":
        beta = ((1 / np.arange(1, p + 1)) ** 2) * 7
    elif regime == "dense":
        beta = np.random.normal(0, 1, p) * 0.35
    else:
        beta = ((1 / np.arange(1, p + 1)) ** 2) * 5 + np.random.normal(0, 1, p) * 0.25
    X = np.random.uniform(-.5, .5, size=(n, p))
    y = X @ beta + np.random.normal(0, 1, size=n)
    Xtest = np.random.uniform(-.5, .5, size=(n, p))
    ytest = Xtest @ beta + np.random.normal(0, 1, size=n)
    Xpop = np.random.uniform(-.5, .5, size=(100000, p))
    ypop = Xpop @ beta + np.random.normal(0, 1, size=100000)
    return X, y, Xtest, ytest, Xpop, ypop


np.random.seed(1)
pen = {}
for regime in ("sparse", "dense", "sparsedense"):
    X, y, Xtest, ytest, Xpop, ypop = gen_data(100, 400, regime)
    d = pd.DataFrame(np.vstack([X, Xtest]), columns=[f"x{j + 1}" for j in range(400)])
    d.insert(0, "y", np.r_[y, ytest])
    d.insert(0, "test", np.r_[np.zeros(100), np.ones(100)])
    save(d, f"ch02_pen_{regime}")
    train = d[d.test == 0]
    rows = {}
    for name, post in (("rlasso", False), ("rlasso_post", True)):
        m = RLasso(post=post).fit(X, y)
        rows[name] = (r2_score(ytest, m.predict(Xtest)), r2_score(ypop, m.predict(Xpop)))
    for method in ("lasso", "ridge"):
        s = sp.shrinkage(train, "y", list(d.columns[2:]), method=method, n_folds=5)
        rows[method + " (CV)"] = (np.nan, r2_score(ypop, s.intercept + Xpop @ np.asarray(s.params)))
    pen[regime] = pd.DataFrame(rows, index=["test R2", "population R2"]).T
    globals()[f"sec2_1_{regime}"] = scalars(rlasso=rows["rlasso"][0], rlasso_post=rows["rlasso_post"][0])
pd.concat(pen, axis=1).round(4)

# %% [markdown]
# ## 2.2 Wage prediction
#
# Basic model on a 75/25 split (`random_state=123`), then 5-fold
# cross-validated R² (`KFold(5, shuffle=True, random_state=123)`; R² of each
# held-out fold around the fold's own mean, as `cross_val_score` computes it)
# for OLS on the basic and the flexible design and for the rigorous
# post-lasso on the flexible design.

# %%
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import train_test_split

data = read("wage2015_subsample_inference.csv")
y = np.log(data["wage"]).to_numpy()
Z = data.drop(columns=["wage", "lwage"])
Zbase = patsy.dmatrix("0 + sex + exp1 + shs + hsg + scl + clg + mw + so + we + C(occ2) + C(ind2)",
                      Z, return_type="dataframe")
Zflex = patsy.dmatrix("0 + sex + (exp1+exp2+exp3+exp4)*(shs+hsg+scl+clg+C(occ2)+C(ind2)+mw+so+we)",
                      Z, return_type="dataframe")
tr_idx, te_idx = train_test_split(np.arange(len(y)), test_size=0.25, random_state=123)
folds = kfold_ids(len(y), 5, 123)
save(pd.DataFrame({"test": np.isin(np.arange(len(y)), te_idx).astype(int), "fold": folds}), "ch02_wage_split")
zb = Zbase.copy()
zb.columns = [f"b{j + 1}" for j in range(zb.shape[1])]
zf = Zflex.copy()
zf.columns = [f"f{j + 1}" for j in range(zf.shape[1])]
save(pd.concat([pd.Series(y, name="y"), zb, zf], axis=1), "ch02_wage_design")


def ols_r2_split(Zm):
    m = sp.regress("y ~ " + " + ".join(Zm.columns), data=pd.concat([pd.Series(y, name="y"), Zm], axis=1)
                   .iloc[tr_idx])
    test = Zm.iloc[te_idx]
    return r2_score(y[te_idx], m.predict(test))


def cv_r2(model, Zm):
    yhat = crossfit(model, Zm, y, folds)
    return np.array([r2_score(y[folds == k], yhat[folds == k]) for k in range(1, 6)])


sec2_2_base_test = ols_r2_split(zb)
cv_base = cv_r2(LinearRegression(), zb)
cv_flex = cv_r2(LinearRegression(), zf)
cv_rlasso = cv_r2(RLasso(post=True), zf)
sec2_2_cv_base = scalars(**{f"fold{k + 1}": v for k, v in enumerate(cv_base)}, mean=cv_base.mean())
sec2_2_cv_flex = scalars(**{f"fold{k + 1}": v for k, v in enumerate(cv_flex)}, mean=cv_flex.mean())
sec2_2_cv_rlasso = scalars(**{f"fold{k + 1}": v for k, v in enumerate(cv_rlasso)}, mean=cv_rlasso.mean())
pd.DataFrame({"basic OLS": cv_base, "flexible OLS": cv_flex, "flexible rlasso (post)": cv_rlasso},
             index=[f"fold {k}" for k in range(1, 6)]).T.assign(mean=lambda t: t.mean(axis=1))

# %% [markdown]
# `LinearRegression` here is scikit-learn's (the learner of the cross-fit);
# the flexible design has full sets of dummies and an intercept, so it is
# collinear, and the held-out predictions are the same whichever columns are
# dropped. The notebook's other learners (`LassoCV`, `RidgeCV`,
# `ElasticNetCV`, lava) pick penalties by inner cross-validation and are not
# compared.
#
# ## 2.3 Heterogeneous wage effects: the gender gap by group
#
# The effect of `sex` and of its interactions with education, region and
# experience, each estimated by partialling out with the rigorous lasso (the
# other 980 columns of the design are the controls). The standard errors use
# the joint covariance of the 12 estimates as in the notebook.

# %%
Xh = patsy.dmatrix("0 + (shs+hsg+scl+clg+C(occ2)+C(ind2)+mw+so+we+exp1+exp2+exp3+exp4)**2 "
                   "+ sex + sex:(shs+hsg+scl+clg+mw+so+we+exp1+exp2+exp3+exp4)",
                   Z, return_type="dataframe")
inter = [c for c in Xh.columns if c.startswith("sex")]
Xs = Xh.copy()
Xs.columns = [f"h{j + 1}" for j in range(Xs.shape[1])]
save(pd.concat([pd.Series(y, name="y"), Xs], axis=1), "ch02_het_design")
pos = [list(Xh.columns).index(c) + 1 for c in inter]
print("targets (columns of the design):", dict(zip(inter, pos)))

alpha, res_D, eps = {}, {}, {}
for c in inter:
    D = Xh[c].to_numpy()
    W = Xh.drop(columns=[c]).to_numpy()
    ry = y - RLasso().fit(W, y).predict(W)
    rd = D - RLasso().fit(W, D).predict(W)
    alpha[c] = np.sum(ry * rd) / np.sum(rd ** 2)
    res_D[c], eps[c] = rd, ry - alpha[c] * rd
n = len(y)
V = np.array([[np.mean(res_D[a] * eps[a] * eps[b] * res_D[b]) / (np.mean(res_D[a] ** 2) * np.mean(res_D[b] ** 2))
               for b in inter] for a in inter])
het = pd.DataFrame({"estimate": pd.Series(alpha), "se": pd.Series(np.sqrt(np.diag(V) / n), index=inter)})
names = [f"t{j + 1}" for j in range(len(inter))]
sec2_3_effects = type(sec2_2_cv_base)(pd.Series(het.estimate.to_numpy(), index=names),
                                      pd.Series(het.se.to_numpy(), index=names))
het

# %% [markdown]
# The notebook's simultaneous 95% bands use 10,000 draws from the estimated
# joint normal distribution (`np.random.seed(123)`); shown, not compared.

# %%
Dinv = np.diag(1 / np.sqrt(np.diag(V)))
np.random.seed(123)
U = np.random.multivariate_normal(np.zeros(len(inter)), Dinv @ V @ Dinv, size=10000)
c = np.percentile(np.max(np.abs(U), axis=1), 95)
het.assign(lower=het.estimate - c * het.se, upper=het.estimate + c * het.se).assign(c=c)

# %% [markdown]
# ## 2.4 The convergence hypothesis: OLS and double lasso
#
# Barro–Lee growth data, 90 countries, 60 controls: the effect of initial GDP
# (`gdpsh465`) on growth. OLS with HC1 standard errors and a t-based 95%
# interval, then partialling out with the rigorous lasso.

# %%
growth = read("GrowthData.csv").drop(columns=["Unnamed: 0"])
controls = [c for c in growth.columns if c not in ("Outcome", "intercept", "gdpsh465")]
ols = sp.regress("Outcome ~ gdpsh465 + " + " + ".join(controls), data=growth, robust="hc1")
lo, hi = ols.conf_int().loc["gdpsh465"]
sec2_4_ols = est(ols.params["gdpsh465"], ols.std_errors["gdpsh465"], lower=lo, upper=hi)

W, yg, Dg = growth[controls].to_numpy(), growth.Outcome.to_numpy(), growth.gdpsh465.to_numpy()
ry = yg - RLasso().fit(W, yg).predict(W)
rd = Dg - RLasso().fit(W, Dg).predict(W)
dl = sp.regress("ry ~ rd - 1", data=pd.DataFrame({"ry": ry, "rd": rd}), robust="hc1")
lo, hi = dl.conf_int().loc["rd"]
sec2_4_double_lasso = est(dl.params["rd"], dl.std_errors["rd"], lower=lo, upper=hi)
hdm = sp.rlasso_effect(W, yg, Dg, method="partialling out", post=False)
pd.DataFrame({"OLS": sec2_4_ols.params, "double lasso (lassopack)": sec2_4_double_lasso.params})

# %% [markdown]
# With the hdm iteration (the book's `hdmpy`), the double-lasso estimate is
# printed below; `sp.rlasso_effect` is the one-call version (its standard
# error is hdm's, not the notebook's HC1).

# %%
print(f"hdm double lasso: {hdm.alpha:.6f} (se {hdm.se:.6f})")

# %% [markdown]
# ## 2.5 Non-orthogonal vs orthogonal estimation in an experiment
#
# A randomized treatment (probability 0.2) with 100 observations and 100
# covariates, of which only the first matters. One draw (`seed 123`): the
# difference in means and the double lasso with treatment interactions as
# controls.


# %%
def gen_rct(n, d, p, delta, base):
    X = np.random.normal(0, 1, size=(n, d))
    D = np.random.binomial(1, p, size=(n,))
    y0 = base - X[:, 0] + np.random.normal(0, .1, size=(n,))
    y1 = delta + base - X[:, 0] + np.random.normal(0, .1, size=(n,))
    return y1 * D + y0 * (1 - D), D, X


def twomeans(y, D):
    hat = y[D == 1].mean() - y[D == 0].mean()
    V0 = np.var(y[D == 0]) / np.mean(1 - D)
    V1 = np.var(y[D == 1]) / np.mean(D)
    return hat, np.sqrt((V0 + V1) / len(y))


def double_lasso(y, D, W):
    yres = y - RLasso().fit(W, y).predict(W)
    Dres = D - RLasso().fit(W, D).predict(W)
    return plr(yres, Dres)


def partialling_out(y, D, W):
    yres = y - LinearRegression().fit(W, y).predict(W)
    Dres = D - LinearRegression().fit(W, D).predict(W)
    return plr(yres, Dres)


np.random.seed(123)
y1, D1, X1 = gen_rct(100, 100, .2, 1.0, .3)
save(pd.DataFrame(np.column_stack([y1, D1, X1]), columns=["y", "d"] + [f"x{j + 1}" for j in range(100)]),
     "ch02_rct_one")
sec2_5_twomeans = est(*twomeans(y1, D1))
sec2_5_double_lasso = est(*double_lasso(y1, D1, np.hstack([D1[:, None] * X1, X1])))
pd.DataFrame({"two means": sec2_5_twomeans.params.to_numpy(),
              "double lasso": sec2_5_double_lasso.params.to_numpy()}, index=["estimate"])

# %% [markdown]
# ### 100 replications
#
# The notebook's replications: the difference in means (the draws continue
# after the first one), then, with seeds 0–99, the double lasso, the lasso
# coefficient of `D` in a lasso of `y` on (`D`, X), and post-lasso OLS on the
# covariates that lasso selects. Then a design where `D` depends on the first
# covariate, where the naive post-lasso estimate is biased and the double
# lasso is not. (The notebook's OLS partialling out on all 100 covariates has
# no residual degrees of freedom and is left out.) Each block reports the
# coverage of the 95% interval, the mean and standard deviation of the
# estimates and the mean standard error.


# %%
def summarize(hats, ses=None):
    hats = np.asarray(hats)
    out = {"mean": hats.mean(), "sd": hats.std()}
    if ses is not None:
        ses = np.asarray(ses)
        out["cover"] = np.mean((hats - 1.96 * ses <= 1) & (1 <= hats + 1.96 * ses))
        out["mean_se"] = ses.mean()
    return scalars(**out)


tm = []
for _ in range(100):
    yy, DD, _X = gen_rct(100, 100, .2, 1.0, .3)
    tm.append((yy, DD, *twomeans(yy, DD)))
save(pd.DataFrame({"rep": np.repeat(np.arange(1, 101), 100), "y": np.concatenate([t[0] for t in tm]),
                   "d": np.concatenate([t[1] for t in tm])}), "ch02_rct_twomeans")
sec2_5_sim_twomeans = summarize([t[2] for t in tm], [t[3] for t in tm])


def gen_corr(n, d, p, delta, base):
    X = np.random.normal(0, 1, size=(n, d))
    D = X[:, 0] + np.random.normal(0, 1 / 4, size=(n,))
    y = delta * D + base - X[:, 0] + np.random.normal(0, 1, size=(n,))
    return y, D, X


def replications(gen):
    draws, dl, lasso_d, naive = [], [], [], []
    for it in range(100):
        np.random.seed(it)
        yy, DD, XX = gen(100, 100, .2, 1.0, .3)
        draws.append(np.column_stack([np.full(100, it + 1), yy, DD, XX]))
        dl.append(double_lasso(yy, DD, XX))
        coefs = RLasso().fit(np.hstack([DD[:, None], XX]), yy).coef_
        lasso_d.append(coefs[0])
        sel = np.abs(coefs[1:]) > 0
        Dc = DD - DD.mean() if gen is gen_rct else DD
        naive.append(partialling_out(yy, Dc, XX[:, sel]) if sel.any() else plr(yy - yy.mean(), Dc - Dc.mean()))
    return np.vstack(draws), np.array(dl), np.array(lasso_d), np.array(naive)


draws, dl, lasso_d, naive = replications(gen_rct)
save(pd.DataFrame(draws, columns=["rep", "y", "d"] + [f"x{j + 1}" for j in range(100)]), "ch02_rct_reps")
sec2_5_sim_double_lasso = summarize(dl[:, 0], dl[:, 1])
sec2_5_sim_lasso_d = summarize(lasso_d)
sec2_5_sim_post_lasso = summarize(naive[:, 0], naive[:, 1])

draws, dl, _, naive = replications(gen_corr)
save(pd.DataFrame(draws, columns=["rep", "y", "d"] + [f"x{j + 1}" for j in range(100)]), "ch02_corr_reps")
sec2_5_corr_post_lasso = summarize(naive[:, 0], naive[:, 1])
sec2_5_corr_double_lasso = summarize(dl[:, 0], dl[:, 1])
pd.DataFrame({k: globals()[k].params for k in
              ["sec2_5_sim_twomeans", "sec2_5_sim_double_lasso", "sec2_5_sim_lasso_d",
               "sec2_5_sim_post_lasso", "sec2_5_corr_post_lasso", "sec2_5_corr_double_lasso"]}).T

# %% [markdown]
# ## 2.6 Naive vs orthogonal estimation (Monte Carlo)
#
# `D = Xγ + e/4`, `Y = D + Xβ + u`, γ_j = β_j = 1/j², n = p = 100. The naive
# estimator regresses `Y` on `D` and the covariates that a post-lasso of `Y`
# on (`D`, X) selects; the orthogonal one regresses the post-lasso residual of
# `Y` on that of `D`. The notebook runs 10,000 replications; 100 (seeds
# 0–99) are run and compared here.


# %%
def orthogonal_exp(it):
    np.random.seed(it)
    n, p = 100, 100
    g = (1 / np.arange(1, p + 1) ** 2).reshape(p, 1)
    X = np.random.normal(0, 1, n * p).reshape(n, p)
    D = X @ g + np.random.normal(0, 1, n).reshape(n, 1) / 4
    Y = D + X @ g + np.random.normal(0, 1, n).reshape(n, 1)
    D, Y = D.ravel(), Y.ravel()
    sel = np.abs(RLasso(post=True).fit(np.hstack([D[:, None], X]), Y).coef_[1:]) > 0
    Xn = np.column_stack([np.ones(n), D, X[:, sel]])
    naive = np.linalg.lstsq(Xn, Y, rcond=None)[0][1]
    ry = Y - RLasso(post=True).fit(X, Y).predict(X)
    rd = D - RLasso(post=True).fit(X, D).predict(X)
    orth = np.polyfit(rd, ry, 1)[0]
    return naive, orth, np.column_stack([np.full(n, it + 1), Y, D, X])


res = [orthogonal_exp(it) for it in range(100)]
save(pd.DataFrame(np.vstack([r[2] for r in res]), columns=["rep", "y", "d"] + [f"x{j + 1}" for j in range(100)]),
     "ch02_orth_reps")
naive_b = np.array([r[0] for r in res]) - 1
orth_b = np.array([r[1] for r in res]) - 1
sec2_6_bias = scalars(naive_mean=naive_b.mean(), naive_sd=naive_b.std(),
                      orth_mean=orth_b.mean(), orth_sd=orth_b.std())
sec2_6_bias.params

# %%
import matplotlib.pyplot as plt

fig, ax = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
ax[0].hist(naive_b, bins=20, color="green")
ax[0].set_title("Naive")
ax[1].hist(orth_b, bins=20, color="blue")
ax[1].set_title("Orthogonal")
for a in ax:
    a.set_xlabel("Bias")
plt.show()

# %%
PARITY_NOTES = {
    "sec2_2_cv_flex": "Not a StatsPAI problem: the flexible design (246 columns) is nearly singular, and "
                      "in folds 3 and 4 the training rows have rank 245, so out-of-fold OLS predictions are "
                      "not identified. scikit-learn's LinearRegression (the notebook's learner) takes the "
                      "minimum-norm solution, Stata's regress drops columns; the fold R2 differ "
                      "(fold 3: 0.2099 against 0.1322).",
    "sec2_2_cv_rlasso": "StatsPAI problem (minor): in fold 1 the lassopack-scheme rlasso keeps 23 columns "
                        "(adds f4) where Stata's rlasso keeps 22; R2 0.25723 against 0.25527. The other four "
                        "folds agree to 1e-6.",
    "sec2_3_effects": "Twelve rigorous lassos on 990 columns each: small differences in the penalty "
                      "loadings' iteration move a few coefficients by up to 0.5%.",
}

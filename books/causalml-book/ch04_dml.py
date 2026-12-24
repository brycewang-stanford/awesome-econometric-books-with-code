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
# # Module PM4 — Double/debiased machine learning
#
# Chernozhukov et al., *Applied Causal Inference Powered by ML and AI*,
# notebooks of module PM4 (book Chapters 9–10) with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
#
# * `python-dml-401k.ipynb` (Section 4.1): effect of 401(k) eligibility on
#   net financial assets, partially linear model (PLR) and interactive model
#   (IRM);
# * `python_debiased_ml_for_partially_linear_model_growth.ipynb` (Section 4.2):
#   the convergence hypothesis by DML;
# * `python_dml_inference_for_gun_ownership.ipynb` (Section 4.3): effect of
#   gun ownership on homicide rates.
#
# `python-identification-analysis-of-401-k-example-w-dags.ipynb` only checks
# back-door sets in two DAGs (no estimate) and is not ported.
#
# Stata reference: [`stata/ch04.do`](stata/ch04.do); run this script first, it
# writes the designs and the fold labels to the data cache.
#
# **Folds.** The notebooks' `dml` functions split with
# `KFold(nfolds, shuffle=True, random_state=123)`; `kfold_ids` gives the same
# split as one label per row, which `sp.dml(fold_indices=...)` and the
# do-file use. **Learners compared**: least squares, the rigorous lasso
# (Stata's lassopack scheme, see Module PM2) and an unpenalised logit.
# The notebooks' cross-validated lasso / logistic regression, random forests,
# trees, boosting, neural nets and AutoML are run where cheap and shown, not
# compared: their tuning (CV grids, bootstrap draws) has no Stata twin.
#
# Original code for this chapter: [`PM4/`](original/PM4/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
from sklearn.linear_model import LassoCV, LinearRegression, LogisticRegressionCV
from sklearn.model_selection import KFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from cml_data import read, save
from cmfit import LeastSquares, Logit, PinvLS, RLasso, crossfit, est, kfold_ids, ls_rankdef, plr, scalars, standardize

# %% [markdown]
# ## 4.1 401(k) eligibility and net financial assets
#
# Raw differences in means first.

# %%
data = read("401k.csv")
y = data["net_tfa"].to_numpy()
D = data["e401"].to_numpy()
sec4_1_diff = scalars(
    e401=data.loc[data.e401 == 1, "net_tfa"].mean() - data.loc[data.e401 == 0, "net_tfa"].mean(),
    p401=data.loc[data.p401 == 1, "net_tfa"].mean() - data.loc[data.p401 == 0, "net_tfa"].mean(),
)
print(sec4_1_diff.params.round(0))

# %% [markdown]
# The controls: raw polynomials of age (6), income (8), education (4) and
# family size (2) plus six indicators, the notebook's `FormulaTransformer`.
# The notebook standardises inside every learner (`StandardScaler`); the
# rigorous lasso (penalty loadings) is invariant to that, so the columns are
# standardised once here.
#
# **Learners compared.** The rigorous lasso for the outcome and for
# eligibility (a linear probability model, like the notebook's "double
# lasso" row), and a logit for the propensity score. An unpenalised logit on
# the 25 polynomial columns is numerically degenerate (coefficients in the
# thousands; Stata's `logit` does not converge), so the logit uses the ten
# raw covariates (standardised); the notebook's penalised
# `LogisticRegressionCV` on the polynomials is shown below. Least squares on
# the polynomials extrapolates wildly out of fold (outcome RMSE above
# 200,000) and is not used.

# %%
cols = {}
for v, deg in [("age", 6), ("inc", 8), ("educ", 4), ("fsize", 2)]:
    for k in range(1, deg + 1):
        cols[f"{v}{k}"] = data[v].astype(float) ** k
for v in ["male", "marr", "twoearn", "db", "pira", "hown"]:
    cols[v] = data[v].astype(float)
W = standardize(pd.DataFrame(cols))
W.columns = [f"w{j}" for j in range(1, W.shape[1] + 1)]
P = standardize(data[["age", "inc", "educ", "fsize", "male", "marr", "twoearn", "db", "pira", "hown"]])
P.columns = [f"p{j}" for j in range(1, P.shape[1] + 1)]
folds401 = kfold_ids(len(y), 5, 123)
df401 = pd.concat([pd.DataFrame({"y": y, "d": D, "fold": folds401}), W, P], axis=1)
save(df401, "ch04_401k")
wcols, pcols = list(W.columns), list(P.columns)
XP = df401[wcols + pcols]
iw, ip = list(range(len(wcols))), list(range(len(wcols), len(wcols) + len(pcols)))


def on(idx, model):
    """A learner that sees only the given columns of [W, P]."""
    return make_pipeline(ColumnTransformer([("cols", "passthrough", idx)]), model)


def summary(point, se, resy, resd, *, classifier=True):
    extra = dict(rmse_y=np.sqrt(np.mean(resy ** 2)), rmse_d=np.sqrt(np.mean(resd ** 2)))
    if classifier:
        extra["acc_d"] = np.mean(np.abs(resd) < 0.5)
    return est(point, se, **extra)


def plr_fit(modely, modeld, classifier):
    """sp.dml (PLR, the book's partialling-out score) and the residuals of the book's dml()."""
    r = sp.dml(df401, y="y", treat="d", covariates=wcols + pcols, model="plr",
               ml_g=modely, ml_m=modeld, fold_indices=folds401)
    resy = y - crossfit(modely, XP, y, folds401)
    resd = D - crossfit(modeld, XP, D, folds401, proba=classifier)
    point, se = plr(resy, resd)
    assert abs(point - r.estimate) < 1e-6 * max(1, abs(point)), (point, r.estimate)
    return summary(r.estimate, r.se, resy, resd, classifier=classifier)


sec4_1_plr_rlasso = plr_fit(on(iw, RLasso()), on(iw, RLasso()), False)
sec4_1_plr_rlasso_logit = plr_fit(on(iw, RLasso()), on(ip, Logit()), True)
pd.DataFrame({k: v.params for k, v in [("rlasso", sec4_1_plr_rlasso),
                                       ("rlasso/logit", sec4_1_plr_rlasso_logit)]}).T

# %% [markdown]
# Interactive regression model (doubly robust score, propensities clipped
# to [0.01, 0.99]): outcome regressions fitted separately on the treated and
# the untreated rows of the training folds.

# %%
r_irm = sp.dml(df401, y="y", treat="d", covariates=wcols + pcols, model="irm",
               ml_g=on(iw, RLasso()), ml_m=on(ip, Logit()), fold_indices=folds401, trimming_threshold=0.01)
# the notebook's dr(), for the RMSE columns (and as a check of sp.dml)
yhat0, yhat1 = np.zeros(len(y)), np.zeros(len(y))
Wv = W.to_numpy()
for k in range(1, 6):
    tr, te = folds401 != k, folds401 == k
    yhat0[te] = RLasso().fit(Wv[tr & (D == 0)], y[tr & (D == 0)]).predict(Wv[te])
    yhat1[te] = RLasso().fit(Wv[tr & (D == 1)], y[tr & (D == 1)]).predict(Wv[te])
Dhat = np.clip(crossfit(Logit(), P, D, folds401, proba=True), 0.01, 0.99)
yhat = yhat0 * (1 - D) + yhat1 * D
drhat = yhat1 - yhat0 + (y - yhat) * (D / Dhat - (1 - D) / (1 - Dhat))
print("dr():", drhat.mean(), np.sqrt(np.var(drhat) / len(y)), "| sp.dml:", r_irm.estimate, r_irm.se)
sec4_1_irm_rlasso_logit = summary(r_irm.estimate, r_irm.se, y - yhat, D - Dhat)
sec4_1_irm_rlasso_logit.params

# %% [markdown]
# The notebook's own learners (cross-validated lasso and logistic regression,
# random forests), shown only: their tuning has no Stata counterpart.

# %%
cv = KFold(n_splits=5, shuffle=True, random_state=123)
shown = {}
for name, my, md in [
    ("lasso/logistic (CV)", make_pipeline(StandardScaler(), LassoCV(cv=cv)),
     make_pipeline(StandardScaler(), LogisticRegressionCV(cv=cv))),
    ("random forest", RandomForestRegressor(n_estimators=100, min_samples_leaf=10, ccp_alpha=.001, random_state=1),
     RandomForestClassifier(n_estimators=100, min_samples_leaf=10, ccp_alpha=.001, random_state=1)),
]:
    r = sp.dml(df401, y="y", treat="d", covariates=wcols, model="plr", ml_g=my, ml_m=md,
               fold_indices=folds401)
    shown[name] = (r.estimate, r.se)
pd.DataFrame(shown, index=["estimate", "se"]).T

# %% [markdown]
# ## 4.2 The convergence hypothesis by DML
#
# Barro–Lee growth data: 90 countries, 60 controls. Ten folds; least squares
# and the rigorous lasso (`post=False`) as learners; the final step is the
# notebook's `resy ~ 1 + resD` with classical standard errors. The least
# squares learner is `sp.regress` (`LeastSquares` in [`cmfit.py`](cmfit.py)):
# the 60 controls are nearly collinear, and recent versions of scikit-learn's
# `LinearRegression` drop the singular values below 1e-6 of the largest one,
# which moves the estimate from 0.0130 to −0.0267.

# %%
g = read("GrowthData.csv")
g = g.loc[:, ~g.columns.str.contains("^Unnamed")]
gy = g["Outcome"].to_numpy()
gd = g["gdpsh465"].to_numpy()
gx = g[g.columns[~g.columns.isin(["gdpsh465", "intercept", "Outcome"])]]
gfolds = kfold_ids(len(gy), 10, 123)
save(pd.DataFrame({"fold": gfolds}), "ch04_growth_folds")

naive = sp.regress("Outcome ~ gdpsh465 + " + " + ".join(gx.columns), data=g)
sec4_2_naive = est(naive.params["gdpsh465"], naive.std_errors["gdpsh465"])


def dml_final(resy, resd):
    r = sp.regress("resy ~ resd", data=pd.DataFrame({"resy": resy, "resd": resd}))
    return est(r.params["resd"], r.std_errors["resd"],
               rmse_y=np.sqrt(np.mean(resy ** 2)), rmse_d=np.sqrt(np.mean(resd ** 2)))


def dml_growth(model):
    return dml_final(gy - crossfit(model, gx, gy, gfolds), gd - crossfit(model, gx, gd, gfolds))


sec4_2_ols = dml_growth(LeastSquares())
sec4_2_rlasso = dml_growth(RLasso())
rf = RandomForestRegressor(n_estimators=100, min_samples_leaf=5, random_state=123)
shown_growth = {"RF (shown)": dml_growth(rf).params["b"]}
print("naive OLS", sec4_2_naive.params["b"], "| DML OLS", sec4_2_ols.params["b"],
      "| DML rlasso", sec4_2_rlasso.params["b"], shown_growth)

# %% [markdown]
# The book (hdm's rigorous lasso) for comparison:

# %%
book_hdm = dml_growth(RLasso(iteration="hdm"))
print("hdm:", book_hdm.params.round(5).to_dict())

# %% [markdown]
# ## 4.3 Gun ownership and homicides
#
# County panel 1980–1999 (195 counties × 20 years). The notebook builds
# `usedata`: the outcome, treatment and controls, each control's 1980
# value (`…0`), and its projections on county dummies (`…J`) and on the
# population-weighted time dummies (`…T`).

# %%
gun = read("gun_clean.csv")
county_vars = gun.filter(like="X_J")
time_vars = gun.filter(like="X_T")
popweights = time_vars.sum(axis=1)
time_vars = time_vars.div(popweights, axis=0)
time_vars = time_vars.loc[:, (time_vars != 0).any(axis=0)]
time_ind = (time_vars * np.arange(1, 21)).sum(axis=1)

census = []
for pattern in ["^AGE", "^BN", "^BP", "^BZ", "^ED", "^EL", "^HI", "^HS",
                "^INC", "^LF", "^LN", "^PI", "^PO", "^PP", "^PV", "^SPR", "^VS"]:
    census += [c for c in gun.select_dtypes(include="number").columns if pd.Series(c).str.contains(pattern).iloc[0]]
X1 = ["logrobr", "logburg", "burg_missing", "robrate_missing"]
X2 = ["newblack", "newfhh", "newmove", "newdens", "newmal"]
d, yv = "logfssl", "logghomr"

usedata = pd.DataFrame({"time.ind": time_ind, "weights": popweights})
varlist_all = [yv, d] + X1 + X2 + census
for v in varlist_all:
    usedata[v] = gun[v]
for v in [yv] + X1 + X2 + census:
    usedata[f"{v}0"] = np.kron(usedata.loc[usedata["time.ind"] == 1, v], np.ones(20))
CJ, CT = county_vars.to_numpy(float), time_vars.to_numpy(float)
PJ, PT = np.linalg.pinv(CJ), np.linalg.pinv(CT)
for v in varlist_all:
    usedata[f"{v}J"] = CJ @ (PJ @ usedata[v].to_numpy(float))
for v in varlist_all:
    usedata[f"{v}T"] = CT @ (PT @ usedata[v].to_numpy(float))
usedata.columns = [c.replace(".", "_") for c in usedata.columns]
print(usedata.shape)

# %% [markdown]
# Least squares with HC3 standard errors: no controls, the controls, the
# controls and their county / time means, everything in `usedata`.
# The designs are rank deficient (time-invariant census variables equal
# their county means), and many columns are collinear only up to rounding, so
# the coefficient of `logfssl` depends on how a program treats them. The
# notebook's statsmodels keeps every column (the pseudo-inverse), and so does
# this chapter. Stata's `regress` drops columns and gives 0.3108, 0.1576 and
# 0.1788 for the three designs with controls; the reference is therefore the
# pseudo-inverse computed in Mata ([`stata/mnls.ado`](stata/mnls.ado)), with the
# `regress` commands kept in the do-file as comments.

# %%
Xbase = [d] + X1 + X2 + census
Xmeans = Xbase + [f"{v}{s}" for v in X1 + X2 + census for s in ("J", "T")]
Xall = [c for c in usedata.columns if c != yv]
save(usedata[[yv] + Xall], "ch04_gun")
gfold5 = kfold_ids(len(usedata), 5, 123)
save(pd.DataFrame({"fold": gfold5}), "ch04_gun_folds")


def ols_hc3(cols):
    if len(cols) == 1:
        r = sp.regress(f"{yv} ~ {d}", data=usedata, robust="hc3")
        return est(r.params[d], r.std_errors[d])
    # the designs with controls are rank deficient: sp.regress(collinear="pinv")
    # has no HC3 variance there
    Xm = np.column_stack([np.ones(len(usedata)), usedata[cols].to_numpy(float)])
    b, se = ls_rankdef(usedata[yv], Xm, "hc3")
    return est(b[1], se[1])


sec4_3_lm0 = ols_hc3([d])
sec4_3_lmC = ols_hc3(Xbase)
sec4_3_lmM = ols_hc3(Xmeans)
sec4_3_lmA = ols_hc3([d] + [c for c in Xall if c != d])
pd.DataFrame({k: v.params.tolist() + v.std_errors.tolist()[:1] for k, v in
              [("baseline", sec4_3_lm0), ("controls", sec4_3_lmC), ("averages", sec4_3_lmM),
               ("all", sec4_3_lmA)]}, index=["b", "se"]).T

# %% [markdown]
# DML with least squares learners and five folds (final step
# `resy ~ 1 + resD`, classical standard errors): no controls (a constant
# only), the basic controls, and the controls with their means. The learner is
# the pseudo-inverse here too, in Python and in the do-file.

# %%
Yg = usedata[yv].to_numpy(float)
Dg = usedata[d].to_numpy(float)


def dml_gun(cols):
    Z = np.ones((len(Yg), 1)) if not cols else usedata[cols].to_numpy(float)
    model = LinearRegression() if not cols else PinvLS()
    return dml_final(Yg - crossfit(model, Z, Yg, gfold5), Dg - crossfit(model, Z, Dg, gfold5))


sec4_3_dml_none = dml_gun([])
sec4_3_dml_basic = dml_gun(X1 + X2 + census)
sec4_3_dml_all = dml_gun(Xmeans[1:])
pd.DataFrame({k: v.params for k, v in [("no controls", sec4_3_dml_none), ("basic", sec4_3_dml_basic),
                                       ("all", sec4_3_dml_all)]}).T

# %% [markdown]
# The notebook's random forest learner on all controls (shown only):

# %%
rfg = RandomForestRegressor(n_estimators=100, min_samples_leaf=5, random_state=123)
Zall = usedata[Xmeans[1:]].to_numpy(float)
rf_gun = dml_final(Yg - crossfit(rfg, Zall, Yg, gfold5), Dg - crossfit(rfg, Zall, Dg, gfold5))
print("RF (shown):", rf_gun.params.round(4).to_dict())

# %%
_MN = "pseudo-inverse (minimum-norm least squares) in both (Stata: Mata, stata/mnls.ado), not regress"
PARITY_NOTES = {k: _MN for k in ("sec4_3_lmC", "sec4_3_lmM", "sec4_3_lmA", "sec4_3_dml_basic", "sec4_3_dml_all")}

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
# # Module AC1 — Sensitivity analysis and proxy controls
#
# Chernozhukov et al., *Applied Causal Inference Powered by ML and AI*,
# notebooks of module AC1 (book Chapter 12) with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
#
# * `python-sensitivity-analysis-with-sensmakr-and-debiased-ml.ipynb`
#   (Section 9.1): the Darfur survey — were those directly harmed by violence
#   more in favour of peace?
# * `python-proxy-controls.ipynb` (Section 9.2): DML with a treatment proxy
#   and an outcome proxy for an unobserved confounder.
#
# Stata reference: [`stata/ch09.do`](stata/ch09.do); run this script first, it
# writes the designs, the fold labels and the simulated data to the cache.
#
# Original code for this chapter: [`AC1/`](original/AC1/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import patsy
import statspai as sp
from scipy import stats
from cml_data import read, save
from cmfit import RLasso, crossfit, est, kfold_ids, scalars

# %% [markdown]
# ## 9.1 Darfur: partialling out village effects
#
# Every variable is residualised on village dummies (the within-village
# deviation); then OLS of the outcome residual on the treatment residual and
# the covariate residuals, clustered by village.

# %%
data = read("darfur.csv")
cols = {"peacefactor": "peacefactorR", "directlyharmed": "directlyharmedR", "female": "femaleR",
        "age": "ageR", "farmer_dar": "farmerR", "herder_dar": "herderR", "pastvoted": "pastvotedR",
        "hhsize_darfur": "hhsizeR"}
R = pd.DataFrame({new: data[old] - data.groupby("village")[old].transform("mean") for old, new in cols.items()})
R["village"] = data["village"]
ctrl = ["femaleR", "ageR", "farmerR", "herderR", "pastvotedR", "hhsizeR"]
sec9_1_model1 = sp.regress("peacefactorR ~ directlyharmedR + " + " + ".join(ctrl), data=R, cluster="village")
sec9_1_model2 = sp.regress("peacefactorR ~ " + " + ".join(ctrl), data=R, cluster="village")
sec9_1_model3 = sp.regress("directlyharmedR ~ " + " + ".join(ctrl), data=R, cluster="village")
sec9_1_model1.params["directlyharmedR"], sec9_1_model1.std_errors["directlyharmedR"]

# %% [markdown]
# The Cinelli–Hazlett sensitivity analysis behind the notebook (its R version
# runs `sensemakr`): village fixed effects as dummies, `female` as the
# benchmark, kd = 1, 2, 3.

# %%
village_d = pd.get_dummies(data["village"], prefix="v", drop_first=True, dtype=float)
village_d.columns = [f"v{j}" for j in range(1, village_d.shape[1] + 1)]
dd = pd.concat([data[["peacefactor", "directlyharmed", "age", "farmer_dar", "herder_dar", "pastvoted",
                      "hhsize_darfur", "female"]].astype(float), village_d], axis=1)
sm = sp.sensemakr(dd, y="peacefactor", treat="directlyharmed",
                  controls=["age", "farmer_dar", "herder_dar", "pastvoted", "hhsize_darfur", "female"]
                  + list(village_d.columns), benchmark=["female"], kd=[1, 2, 3])
sec9_1_sensemakr = scalars(estimate=sm["beta_treat"], se=sm["se_treat"], t=sm["t_treat"],
                           partial_r2_yd=sm["partial_r2_yd"], rv_q=sm["rv_q"], rv_qa=sm["rv_qa"])
print(sec9_1_sensemakr.params.round(5).to_dict())
bt = sm["benchmark_table"]
sec9_1_sensemakr_kd = scalars(**{f"kd{int(r.kd)}_{c}": r[c] for _, r in bt.iterrows()
                                 for c in ["r2dz_x", "r2yz_dx", "adjusted_estimate", "adjusted_se",
                                           "adjusted_lower_CI", "adjusted_upper_CI"]})
bt

# %% [markdown]
# Double lasso: the outcome and treatment residuals on all interactions of
# the six covariate residuals up to third order (41 columns), rigorous lasso
# with `post=False` on the full sample (lassopack scheme, see Module PM2),
# then `resY ~ resD` clustered by village; and the bound on the bias for a
# confounder with partial R² 0.16 (outcome) and 0.01 (treatment).

# %%
Z = R[ctrl]
controls = patsy.dmatrix("0 + (femaleR + ageR + farmerR + herderR + pastvotedR + hhsizeR)**3", Z,
                         return_type="dataframe")
controls.columns = [f"c{j}" for j in range(1, controls.shape[1] + 1)]
yR, dR = R["peacefactorR"].to_numpy(), R["directlyharmedR"].to_numpy()
save(pd.concat([R[["peacefactorR", "directlyharmedR"]].set_axis(["y", "d"], axis=1),
                data[["village"]], controls], axis=1), "ch09_darfur_design")
resY = yR - RLasso().fit(controls, yR).predict(controls)
resD = dR - RLasso().fit(controls, dR).predict(controls)
dml_model = sp.regress("resY ~ resD", data=pd.DataFrame({"resY": resY, "resD": resD, "village": R["village"]}),
                       cluster="village")
R2_YC, R2_DC = 0.16, 0.01
kappa = (R2_YC * R2_DC) / (1 - R2_DC)
variance_ratio = np.mean(np.asarray(dml_model.residuals()) ** 2) / np.mean(resD ** 2)
sec9_1_double_lasso = est(dml_model.params["resD"], dml_model.std_errors["resD"],
                          r2_y=1 - np.var(resY) / np.var(yR), r2_d=1 - np.var(resD) / np.var(dR),
                          bias=np.sqrt(kappa * variance_ratio))
sec9_1_double_lasso.params


# %% [markdown]
# The notebook's DML sensitivity bounds for the partially linear moment:
# θ ± S·sqrt(C_a² C_g²) with S² = σ²/ν², C_a² = η_a²/(1 − η_a²), C_g² = η_y²,
# and, with sampling uncertainty, the bounds widened by z·(influence-function
# standard error).

# %%
def bounds(yres, Tres, eta_ysq, eta_asq, alpha=None):
    nusq = np.mean(Tres ** 2)
    theta = np.mean(yres * Tres) / nusq
    sigmasq = np.mean((yres - Tres * theta) ** 2)
    S = np.sqrt(sigmasq / nusq)
    Casq, Cgsq = eta_asq / (1 - eta_asq), eta_ysq
    error = S * np.sqrt(Casq * Cgsq)
    lower, upper = theta - error, theta + error
    if alpha is None:
        return lower, upper
    psi_theta = (yres - Tres * theta) * Tres / nusq
    corr = (np.sqrt(Casq * Cgsq) / (2 * S)) * (-(sigmasq / nusq ** 2) * (Tres ** 2 - nusq)
                                                + (1 / nusq) * ((yres - Tres * theta) ** 2 - sigmasq))
    se_plus = np.sqrt(np.mean((psi_theta + corr) ** 2) / len(yres))
    se_minus = np.sqrt(np.mean((psi_theta - corr) ** 2) / len(yres))
    z = stats.norm.ppf(1 - alpha / 2)
    return lower - z * se_minus, upper + z * se_plus


lo, up = bounds(resY, resD, 0.16, 0.01)
lo_a, up_a = bounds(resY, resD, 0.16, 0.01, alpha=0.05)
sec9_1_bounds_lasso = scalars(lower=lo, upper=up, lower_ci=lo_a, upper_ci=up_a)
sec9_1_bounds_lasso.params

# %% [markdown]
# Cross-fitted version: ten folds (`KFold(10, shuffle=True,
# random_state=123)`) with the rigorous lasso on the six covariate residuals.
# The notebook repeats it five times with the same folds, so the five
# results coincide and their median is the single run. (Its `dml` function
# regresses the global `resY` from the full-sample lasso instead of the
# cross-fitted outcome residual when it clusters; here the cross-fitted
# residual is used, as the function intends.)

# %%
folds10 = kfold_ids(len(yR), 10, 123)
save(pd.DataFrame({"fold": folds10}), "ch09_darfur_folds")
cy = yR - crossfit(RLasso(), Z, yR, folds10)
cd = dR - crossfit(RLasso(), Z, dR, folds10)
r_cf = sp.regress("ry ~ rd", data=pd.DataFrame({"ry": cy, "rd": cd, "village": R["village"]}), cluster="village")
lo, up = bounds(cy, cd, 0.16, 0.01)
lo_a, up_a = bounds(cy, cd, 0.16, 0.01, alpha=0.05)
sec9_1_dml_lasso = est(r_cf.params["rd"], r_cf.std_errors["rd"], rmse_y=np.sqrt(np.mean(cy ** 2)),
                       rmse_d=np.sqrt(np.mean(cd ** 2)), lower=lo, upper=up, lower_ci=lo_a, upper_ci=up_a)
sec9_1_dml_lasso.params

# %% [markdown]
# ## 9.2 Proxy controls
#
# Simulated data (n = 5,000; seed 1234, the second draw of the notebook):
# an unobserved confounder A, a treatment proxy Q and an outcome proxy S.
# The technical treatments are W = (D, S), the technical instruments
# V = (D, Q); after partialling out X, θ solves the just-identified IV
# moment E[resV (resy − resW θ)] = 0, with the sandwich standard error.
# The notebook partials out with cross-validated lasso (shown); least
# squares learners on three folds (`KFold(3, shuffle=True, random_state=123)`)
# give the compared numbers.

# %%
def gen_data(n, ate):
    X = np.random.normal(0, 1, size=(n, 10))
    A = 2 * X[:, [0]] + np.random.normal(0, 1, size=(n, 1))
    Q = 10 * A + 2 * X[:, [0]] + np.random.normal(0, 1, size=(n, 1))
    S = 5 * A + X[:, [0]] + np.random.normal(0, 1, size=(n, 1))
    D = Q - A + 2 * X[:, [0]] + np.random.normal(0, 1, size=(n, 1))
    Y = ate * D + 5 * A + 2 * S + 0.5 * X[:, [0]] + np.random.normal(0, 1, size=(n, 1))
    return [X, A, Q, S, D, Y.flatten()]


np.random.seed(1234)
gen_data(5000, 2)  # the notebook's first (in-sample) illustration
X, A, Q, S, D, y = gen_data(5000, 2)
folds3 = kfold_ids(5000, 3, 123)
save(pd.DataFrame(np.column_stack([y, D, Q, S, X, folds3]),
                  columns=["y", "d", "q", "s"] + [f"x{j}" for j in range(1, 11)] + ["fold"]), "ch09_proxy")


def proxydml(model):
    W = np.hstack([D, S])
    V = np.hstack([D, Q])
    resy = y - crossfit(model, X, y, folds3)
    resW = W - np.column_stack([crossfit(model, X, W[:, j], folds3) for j in range(2)])
    resV = V - np.column_stack([crossfit(model, X, V[:, j], folds3) for j in range(2)])
    resZ = resV @ np.linalg.lstsq(resV, resW, rcond=None)[0]
    n = len(y)
    Jinv = np.linalg.inv(resZ.T @ resW / n)
    params = Jinv @ (resZ.T @ resy / n)
    eps = resy - resW @ params
    Sigma = (resZ * eps[:, None] ** 2).T @ resZ / n
    Vm = Jinv @ Sigma @ Jinv.T
    return params[0], np.sqrt(Vm[0, 0] / n), resy, resW, resV


from sklearn.linear_model import LassoCV, LinearRegression  # noqa: E402
from sklearn.model_selection import KFold  # noqa: E402
from sklearn.pipeline import make_pipeline  # noqa: E402
from sklearn.preprocessing import StandardScaler  # noqa: E402

b, se, resy, resW, resV = proxydml(LinearRegression())
sec9_2_proxy_ols = est(b, se, rmse_y=np.sqrt(np.mean(resy ** 2)), rmse_w=np.sqrt(np.mean(resW ** 2)),
                       rmse_v=np.sqrt(np.mean(resV ** 2)))
cv = KFold(n_splits=5, shuffle=True, random_state=123)
b_cv, se_cv, *_ = proxydml(make_pipeline(StandardScaler(), LassoCV(cv=cv)))
print("OLS learners:", round(b, 4), round(se, 4), "| LassoCV (shown):", round(b_cv, 4), round(se_cv, 4))

# %%
PARITY_ZERO = {"sec9_1_double_lasso": {"r2_d": "r2_y"}}
PARITY_NOTES = {
    "sec9_1_double_lasso": "r2_d: the lasso selects no control for the treatment, so the share explained is "
                           "zero by construction (0 here, -2.2e-16 in Stata): its difference is divided "
                           "by r2_y, the same share for the outcome.",
}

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
# # Chapter 4 — Multiple-equation GMM: interrelated factor demands
#
# Hayashi, *Econometrics* (2000), Section 4.7 (the translog cost function
# of Christensen and Greene, 99 US utilities in 1970) and the empirical
# exercise of Chapter 4 (the Griliches wage equations for the first
# interview and 1980 as a system), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch04.do`](stata/ch04.do).
#
# | R (hayashir vignette) / Stata | StatsPAI |
# |---|---|
# | `systemfit(method = "SUR")` / `sureg (eq1) (eq2)` | `sp.sureg({"eq1": (y, [x...]), ...}, data)` |
# | `systemfit(..., restrict.matrix = ...)` / `sureg ..., constraints(1)` | `sp.gmm` with the SUR weight $(\hat\Sigma \otimes S_{xx})^{-1}$ (see below) |
# | `systemfit(method = "OLS")$residCov` | `sp.regress` per equation, residual covariance |
# | `reg3 (eq1) (eq2), endog() exog()` (3SLS) | `sp.three_sls({...}, data, instruments=[...])` |
# | `gmm (eq1) (eq2), instruments() twostep` | `sp.gmm(..., method="twostep")` |
# | `lincom`, `test` | `sp.lincom`, `sp.test` |
#
# **SUR with the symmetry restriction.** `sp.sureg` has no way to impose a
# cross-equation restriction. Hayashi shows (Section 4.5) that SUR is
# multiple-equation GMM with the regressors as instruments and the weight
# $(\hat\Sigma \otimes S_{xx})^{-1}$; with the restriction written into the
# parameter vector, `sp.gmm` gives the restricted SUR estimator. As Stata's
# `sureg, constraints()` does, $\hat\Sigma$ comes from the residuals of the
# restricted system estimated by OLS (the same GMM problem with weight
# $(I \otimes S_{xx})^{-1}$).
#
# **The Griliches system.** The exercise's specification is ours: in each
# year log wage on schooling, IQ, experience, tenure, `RNS` and `SMSA`
# (no year dummies); IQ endogenous; the instruments, common to both
# equations, are every exogenous variable of the system plus `MED`, `KWW`,
# `AGE` and `MRT` (as `reg3` builds them).
#
# Original code for this chapter:
# [`chapter-04.Rmd`](original/vignettes/chapter-04.Rmd)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp

from hy_data import read
from hyfit import Fit, coefs, scalars, summ

d = read("greene")
n = len(d)
d["lpl_pf"] = np.log(d["price_labor"] / d["price_fuel"])
d["lpk_pf"] = np.log(d["price_capital"] / d["price_fuel"])
d["lq"] = np.log(d["output"])
d["lpl"] = np.log(d["price_labor"])
d["lpk"] = np.log(d["price_capital"])
d["lpf"] = np.log(d["price_fuel"])
d["output_k"] = d["output"] / 1e3

# %% [markdown]
# ## Table 4.3 — summary statistics
# Stata: `summarize output_k labor_share capital_share fuel_share`

# %%
sec4_7_summ = summ(d, ["output_k", "labor_share", "capital_share", "fuel_share"])
sec4_7_summ

# %% [markdown]
# ## SUR of the labor and capital share equations, without the restriction
# Two-step and iterated (maximum likelihood).
# Stata: `sureg (labor_share lpl_pf lpk_pf lq) (capital_share lpl_pf lpk_pf lq)`; the same with `isure`

# %%
sur = sp.sureg({"labor_share": ("labor_share", ["lpl_pf", "lpk_pf", "lq"]),
                "capital_share": ("capital_share", ["lpl_pf", "lpk_pf", "lq"])}, data=d)
sec4_7_sur = Fit(sur.params, sur.std_errors, nobs=n)

# Iterated to convergence (the maximum-likelihood estimator). Stata: sureg ..., isure
isur = sp.sureg({"labor_share": ("labor_share", ["lpl_pf", "lpk_pf", "lq"]),
                 "capital_share": ("capital_share", ["lpl_pf", "lpk_pf", "lq"])}, data=d,
                method="iterative", tol=1e-12, maxiter=1000)
sec4_7_isur = Fit(isur.params, isur.std_errors, nobs=n)
sec4_7_sur

# %% [markdown]
# ## Table 4.4 — SUR with the symmetry restriction $\gamma_{12} = \gamma_{21}$
# Parameters: $\gamma_{11}, \gamma_{12}, \beta_{1Q}, \alpha_1$ (labor) and
# $\gamma_{22}, \beta_{2Q}, \alpha_2$ (capital); the capital equation's
# coefficient of $\log(p_L/p_F)$ is $\gamma_{12}$.
# Stata: `constraint 1 [labor_share]lpk_pf = [capital_share]lpl_pf`;
# `sureg (...) (...), constraints(1)`

# %%
Xs = np.column_stack([d["lpl_pf"], d["lpk_pf"], d["lq"], np.ones(n)])
Ys = d[["labor_share", "capital_share"]].to_numpy(float)
names7 = ["g11", "g12", "b1q", "a1", "g22", "b2q", "a2"]
# full coefficient vector (Stata's order) from the 7 parameters
A = np.zeros((8, 7))
A[0, 0] = A[1, 1] = A[2, 2] = A[3, 3] = 1      # labor: lpl_pf lpk_pf lq _cons
A[4, 1] = A[5, 4] = A[6, 5] = A[7, 6] = 1      # capital: lpl_pf (= g12) lpk_pf lq _cons
full_names = [f"{e}:{v}" for e in ("labor_share", "capital_share")
              for v in ("lpl_pf", "lpk_pf", "lq", "_cons")]


def share_moments(theta, data=None):
    b = A @ theta
    e1 = Ys[:, 0] - Xs @ b[:4]
    e2 = Ys[:, 1] - Xs @ b[4:]
    return np.column_stack([e1[:, None] * Xs, e2[:, None] * Xs])


Sxx_inv = np.linalg.inv(Xs.T @ Xs / n)
step1 = sp.gmm(share_moments, np.zeros(7), W=np.kron(np.eye(2), Sxx_inv),
               method="onestep", param_names=names7)
b1 = A @ step1.params.to_numpy(float)
E = np.column_stack([Ys[:, 0] - Xs @ b1[:4], Ys[:, 1] - Xs @ b1[4:]])
Sigma = E.T @ E / n
# se="unadjusted" is (D'WD)^-1/n, the SUR variance under conditional homoskedasticity.
# sp.gmm warns that W is not the inverse of the robust S; that is intended here.
with warnings.catch_warnings():
    warnings.filterwarnings("ignore", message=r"gmm\(se='unadjusted'\)")
    sur_r = sp.gmm(share_moments, np.zeros(7), W=np.linalg.inv(np.kron(Sigma, Xs.T @ Xs / n)),
                   method="onestep", se="unadjusted", param_names=names7)
# A only selects parameters, so each coefficient's s.e. is its parameter's
sec4_7_sur_r = Fit(pd.Series(A @ sur_r.params.to_numpy(float), index=full_names),
                   pd.Series(A @ sur_r.std_errors.to_numpy(float), index=full_names), nobs=n)
sec4_7_sur_r

# %% [markdown]
# The coefficients of the fuel equation follow from adding up, homogeneity
# and symmetry, e.g. $\hat\gamma_{33} = \hat\gamma_{11} + 2\hat\gamma_{12} + \hat\gamma_{22}$.
# Stata: `lincom [labor_share]lpl_pf + 2*[labor_share]lpk_pf + [capital_share]lpk_pf`
#
# `sp.lincom` needs the covariance matrix of the estimates. StatsPAI 1.47.0
# does not store it in an `sp.gmm` result (its `vcov()` raises); the fix is
# on StatsPAI's main branch, not yet released. Until then the estimate is
# computed from the parameters and its standard error is missing.

# %%
from statspai.exceptions import MethodIncompatibility

try:
    sec4_7_gamma33 = sp.lincom(sur_r, "g11 + 2*g12 + g22")
    sec4_7_gamma33_se = sec4_7_gamma33["se"]
except MethodIncompatibility as err:  # StatsPAI 1.47.0
    print("sp.lincom after sp.gmm:", str(err).splitlines()[0])
    p = sur_r.params
    sec4_7_gamma33 = {"estimate": p["g11"] + 2 * p["g12"] + p["g22"]}
sec4_7_gamma33["estimate"]

# %% [markdown]
# ## Table 4.5 — substitution elasticities
# $\eta_{jk} = (\gamma_{jk} + s_j s_k)/(s_j s_k)$ at the fitted shares of
# each firm, averaged over the 99 firms (as the vignette does for
# $\eta_{12}$); $\gamma_{13} = -\gamma_{11} - \gamma_{12}$,
# $\gamma_{23} = -\gamma_{12} - \gamma_{22}$, $s_3 = 1 - s_1 - s_2$.
# Stata: `predict s1, equation(labor_share)` and so on

# %%
b = A @ sur_r.params.to_numpy(float)
s1, s2 = Xs @ b[:4], Xs @ b[4:]
s3 = 1 - s1 - s2
g11, g12, g22 = sur_r.params[["g11", "g12", "g22"]]
g13, g23 = -g11 - g12, -g12 - g22
sec4_7_eta = scalars(eta12=np.mean((g12 + s1 * s2) / (s1 * s2)),
                     eta13=np.mean((g13 + s1 * s3) / (s1 * s3)),
                     eta23=np.mean((g23 + s2 * s3) / (s2 * s3)))
sec4_7_eta

# %% [markdown]
# ## The residual covariance of the three share equations (vignette)
# Each share on the four log prices... the vignette's `eq1a`–`eq3a`: log
# prices of labor, capital and fuel and log output. The residuals sum to
# zero across the three equations, so $\hat\Sigma$ is singular; systemfit
# divides by $n - 5$.
# Stata: `regress` per equation, `predict, resid`, `correlate, covariance`

# %%
res = {}
for v in ("labor_share", "capital_share", "fuel_share"):
    r = sp.regress(f"{v} ~ lpl + lpk + lpf + lq", data=d)
    res[v] = np.asarray(r.residuals(), float)
R = np.column_stack(list(res.values()))
C = R.T @ R / (n - 5)
sec4_7_pooled_cov = scalars(s11=C[0, 0], s12=C[0, 1], s13=C[0, 2],
                            s22=C[1, 1], s23=C[1, 2], s33=C[2, 2])
sec4_7_pooled_cov

# %% [markdown]
# ## Exercise — the Griliches wage equations of the two years as a system
# 3SLS (Stata: `reg3 (log_wage ...) (log_wage_80 ...), endog(iq_score)
# exog(mothers_educ kww_score age married)`), efficient two-step
# multiple-equation GMM with the same instruments (Stata: `gmm`, first step
# equation-by-equation 2SLS, `winitial(unadjusted, independent)`), its
# $J$ statistic, and the Wald test that the return to schooling is the same
# in both years.

# %%
g = read("griliches")
ng = len(g)
x1 = ["education", "iq_score", "experience", "tenure", "southern_residence", "lives_metro"]
x2 = ["education_80", "iq_score", "experience_80", "tenure_80", "southern_residence_80",
      "lives_metro_80"]
zlist = (["education", "experience", "tenure", "southern_residence", "lives_metro"]
         + ["education_80", "experience_80", "tenure_80", "southern_residence_80", "lives_metro_80"]
         + ["mothers_educ", "kww_score", "age", "married"])
Z = np.column_stack([g[zlist].to_numpy(float), np.ones(ng)])
X1 = np.column_stack([g[x1].to_numpy(float), np.ones(ng)])
X2 = np.column_stack([g[x2].to_numpy(float), np.ones(ng)])
y1, y2 = g["log_wage"].to_numpy(float), g["log_wage_80"].to_numpy(float)
k1 = X1.shape[1]
gmm_names = [f"lw:{v}" for v in x1 + ["_cons"]] + [f"lw80:{v}" for v in x2 + ["_cons"]]


def wage_moments(theta, data=None):
    e1 = y1 - X1 @ theta[:k1]
    e2 = y2 - X2 @ theta[k1:]
    return np.column_stack([e1[:, None] * Z, e2[:, None] * Z])


ex4_1_3sls = sp.three_sls(
    {"log_wage": ("log_wage", [v for v in x1 if v != "iq_score"], ["iq_score"]),
     "log_wage_80": ("log_wage_80", [v for v in x2 if v != "iq_score"], ["iq_score"])},
    data=g, instruments=zlist)
print(ex4_1_3sls.summary())

# %% [markdown]
# StatsPAI has no estimator for linear multiple-equation GMM; `sp.gmm` with
# the stacked moments $z_i e_{i1}$, $z_i e_{i2}$ is it. Its first step is
# equation-by-equation 2SLS (weight $(I \otimes S_{zz})^{-1}$), as Stata's
# `winitial(unadjusted, independent)`.

# %%
Szz_inv = np.linalg.inv(Z.T @ Z / ng)
W2sls = np.kron(np.eye(2), Szz_inv)
ex4_1_gmm = sp.gmm(wage_moments, np.zeros(2 * k1), W=W2sls, method="twostep",
                   sandwich_weight="estimation", param_names=gmm_names)
ex4_1_j = float(ex4_1_gmm.diagnostics["J_stat"])
try:  # needs the covariance matrix: StatsPAI 1.47.0 has none after sp.gmm (see above)
    ex4_1_wald = sp.test(ex4_1_gmm, "lw:education = lw80:education_80")
except MethodIncompatibility as err:
    print("sp.test after sp.gmm:", str(err).splitlines()[0])
print(ex4_1_gmm.summary())

# %%
PARITY_NOTES = {
    "sec4_7_gamma33_se": "StatsPAI 1.47.0: an sp.gmm result stores no covariance matrix, so sp.lincom "
                         "cannot give the standard error; with StatsPAI main (not yet released) it gives "
                         "0.02318041, Stata 0.02318041",
    "ex4_1_wald": "StatsPAI 1.47.0: an sp.gmm result stores no covariance matrix, so sp.test cannot "
                  "run; with StatsPAI main (not yet released) it gives 25.515637, Stata 25.515638",
}

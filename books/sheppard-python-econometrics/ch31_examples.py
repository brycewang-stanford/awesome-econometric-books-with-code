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
# # Chapter 31 — Examples: GJR-GARCH, Fama-MacBeth and GMM estimates of risk premia
#
# Sheppard, *Introduction to Python for Econometrics, Statistics and Data
# Analysis*, 5th ed. (2021), Chapter 31, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch31.do`](stata/ch31.do).
#
# | Notes (NumPy/SciPy) | StatsPAI | Stata |
# |---|---|---|
# | `gjr_garch_likelihood` minimised by `fmin_slsqp`, sandwich covariance from numerical scores and Hessian | `sp.garch(model="gjr", vce="robust")` | `arch r, arch(1) tarch(1) garch(1) vce(robust)`, then `nlcom` |
# | time-series regressions `sm.OLS(excessReturns, X)` | `sp.regress` per portfolio | `regress` per portfolio |
# | cross-section regression `sm.OLS(avgExcessReturns.T, beta.T)` | `sp.regress("avg ~ 0 + VWMe + SMB + HML")` | `regress ..., nocons` |
# | the GMM covariance of the two-pass estimates (moments, Jacobian `G`, `inv(G.T) * S * inv(G) / T`) | `sp.gmm(moments, method="onestep")` | `gmm` with a moment-evaluator program, `onestep` |
# | `gmm_objective` minimised twice by `fmin_bfgs` | `sp.gmm(moments, method="twostep", center=True)` | `gmm ..., twostep center` |
#
# **How these numbers compare with the notes'.**
#
# * GJR-GARCH. The notes start the variance recursion at the sample
#   variance and let the first return enter it; Stata's `arch` (and
#   `sp.garch`'s default `presample="stata"`) set the pre-sample ε² and σ²
#   to the mean squared residual. The estimates differ in the third digit
#   from the notes'; StatsPAI and Stata use the same likelihood. Stata
#   writes the threshold term on positive shocks, so the notes' α and γ
#   are Stata's `arch + tarch` and `−tarch` (`nlcom`).
# * Fama-MacBeth. The notes estimate the covariance of the moments with
#   `np.cov` (divisor T − 1); `sp.gmm` and Stata's `gmm` divide by T, so
#   their standard errors are the notes' times sqrt((T − 1)/T).
# * GMM. The notes' final covariance re-evaluates the weight at the second-step
#   estimate, `inv(G inv(S) G')/T`; Stata's `gmm` documents the sandwich with
#   the weight the second step was minimised with, which `sp.gmm` gives with
#   `sandwich_weight="estimation"`. Both centre the moments (`center`), as the
#   notes' `np.cov` does.
#
# **Not covered.** §31.4, writing the tables as LaTeX; the volatility plot.
#
# Original code for this chapter:
# [`examples_basic.py`](original/code_from_notes/examples_basic.py) and the
# notebooks in [`original/examples/`](original/examples/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from pye_data import read
from pyefit import Fit, ff_excess, scalars

# %% [markdown]
# ## 31.1 — Estimating the parameters of a GJR-GARCH model
#
# ```python
# FTSE = read_csv('FTSE_1984_2012.csv', parse_dates=[0])
# FTSE.index = FTSE.pop('Date')
# FTSE = FTSE.iloc[::-1]
# FTSEprice = FTSE['Adj Close']
# FTSEreturn = 100 * FTSEprice.pct_change().dropna()
# estimates = fmin_slsqp(gjr_garch_likelihood, startingVals, f_ieqcons=gjr_constraint, bounds=bounds, args=args)
# vcv = Jinv*mat(I)*Jinv/T
# ```
#
# σ²ₜ = ω + α ε²ₜ₋₁ + γ ε²ₜ₋₁ 1[εₜ₋₁ < 0] + β σ²ₜ₋₁, with the
# Bollerslev–Wooldridge sandwich covariance.

# %%
ftse = read("ftse")
ftse_return = (100 * ftse["Adj Close"].pct_change()).dropna()
gjr = sp.garch(ftse_return.to_numpy(), model="gjr", vce="robust", ssc="stata")
terms = ["mu", "omega", "alpha1", "gamma1", "beta1"]
sec31_1_gjr = Fit(pd.Series(gjr.params.to_numpy(), index=terms),
                  pd.Series(gjr.std_errors.to_numpy(), index=terms), len(ftse_return))
sec31_1_gjr_ll = scalars(ll=gjr.log_likelihood)
gjr.summary()

# %% [markdown]
# ## 31.2 — Risk premia by Fama-MacBeth regressions
#
# The monthly excess returns of the 25 size/value portfolios on the three
# Fama-French factors, July 1926 – December 2011.
#
# ```python
# X = sm.add_constant(factors)
# ts_res = sm.OLS(excessReturns, X).fit()
# alpha = ts_res.params[0]
# beta = ts_res.params[1:]
# avgExcessReturns = mean(excessReturns, 0)
# cs_res = sm.OLS(avgExcessReturns.T, beta.T).fit()
# riskPremia = cs_res.params
# ```
#
# First the 25 time-series regressions (OLS standard errors), then the
# cross-section regression of the average excess returns on the betas.

# %%
factors, excess = ff_excess()
data = pd.concat([factors, excess], axis=1)
ts = {}
for p in excess.columns:
    ts[p] = sp.regress(f"{p} ~ VWMe + SMB + HML", data=data)
    globals()[f"sec31_2_ts_{p}"] = ts[p]
betas = pd.DataFrame({p: ts[p].params[["VWMe", "SMB", "HML"]] for p in excess.columns}).T
cs = betas.assign(avg=excess.mean())
sec31_2_cs = sp.regress("avg ~ 0 + VWMe + SMB + HML", data=cs)
sec31_2_cs.summary()

# %% [markdown]
# ## 31.2 — The GMM covariance of the Fama-MacBeth estimates and the J test
#
# The two passes solve a just-identified GMM problem: for each portfolio
# E[(rᵢₜ − αᵢ − βᵢ'fₜ)(1, fₜ')] = 0, and E[Σᵢ (rᵢₜ − βᵢ'λ) βᵢ] = 0 for the
# risk premia λ. The notes build the moments and their Jacobian by hand;
# `sp.gmm` takes the moment function (103 parameters, 103 moments) and
# returns the sandwich covariance.
#
# The notes' J test of the 25 alphas is the Wald statistic
# `alpha @ inv(vcvAlpha) @ alpha.T` on the GMM covariance:
# `sp.test(gmm, "a1 a2 ... a25")`, Stata's `test` after `gmm`.

# %%
f = factors.to_numpy()
r = excess.to_numpy()
T, N = r.shape
K = f.shape[1]
X = np.column_stack([np.ones(T), f])
names = ([nm for i in range(1, N + 1) for nm in (f"a{i}", f"b{i}_1", f"b{i}_2", f"b{i}_3")]
         + [f"lam{k}" for k in range(1, K + 1)])


def fm_moments(theta, data=None):
    P = theta[:N * (K + 1)].reshape(N, K + 1).T      # (K+1) x N: alpha and betas
    lam = theta[N * (K + 1):]
    e = r - X @ P
    m1 = (e[:, :, None] * X[:, None, :]).reshape(T, N * (K + 1))
    u = r - (lam @ P[1:])[None, :]
    return np.column_stack([m1, u @ P[1:].T])


theta0 = np.r_[np.column_stack([[ts[p].params[c] for p in excess.columns]
                                for c in ("Intercept", "VWMe", "SMB", "HML")]).ravel(),
               sec31_2_cs.params.to_numpy()]
sec31_2_gmm = sp.gmm(fm_moments, theta0, method="onestep", param_names=names, small=False)
print(f"annualised risk premia {12 * sec31_2_gmm.params[-3:].to_numpy()}")
sec31_2_gmm.params[-3:], sec31_2_gmm.std_errors[-3:]

# %% [markdown]
# The J test that the 25 alphas are zero:
#
# ```python
# vcvAlpha = vcv[0:N * K + N:4, 0:N * K + N:4]
# J = alpha @ inv(vcvAlpha) @ alpha.T
# Jpval = 1 - chi2(25).cdf(J)
# ```

# %%
jt = sp.test(sec31_2_gmm, " ".join(f"a{i}" for i in range(1, N + 1)))
sec31_2_gmm_j = scalars(J=jt["statistic"], df=jt["df1"], p=jt["pvalue"])
sec31_2_gmm_j

# %% [markdown]
# ## 31.3 — Risk premia by two-step GMM
#
# Every second portfolio (13), the moments E[(rᵢₜ − βᵢ'fₜ) fₜ] = 0 and
# E[rᵢₜ − βᵢ'λ] = 0 (52 moments, 42 parameters); the first step uses the
# identity weight, the second the inverse of the (centred) covariance of the
# first-step moments.
#
# ```python
# step1opt = fmin_bfgs(gmm_objective, startingVals, args=args, callback=iter_print)
# out = gmm_objective(step1opt, excessRet, factors, Winv, out=True)
# S = np.cov(out[1].T)
# Winv2 = inv(S)
# step2opt = fmin_bfgs(gmm_objective, step1opt, args=args, callback=iter_print)
# ```

# %%
r13 = r[:, ::2]
N13 = r13.shape[1]
ff = f.T @ f / T


def gmm_moments(theta, data=None):
    b = theta[:N13 * K].reshape(N13, K)
    lam = theta[N13 * K:]
    e = r13 - f @ b.T
    m1 = (e[:, :, None] * f[:, None, :]).reshape(T, N13 * K)
    return np.column_stack([m1, r13 - (b @ lam)[None, :]])


def gmm_jacobian(theta, data=None):
    """Derivative of the average moments (the notes' gmm_G, transposed)."""
    b = theta[:N13 * K].reshape(N13, K)
    lam = theta[N13 * K:]
    D = np.zeros((N13 * K + N13, N13 * K + K))
    D[:N13 * K, :N13 * K] = -np.kron(np.eye(N13), ff)
    D[N13 * K:, :N13 * K] = -np.kron(np.eye(N13), lam[None, :])
    D[N13 * K:, N13 * K:] = -b
    return D


b13 = np.array([ts[p].params[["VWMe", "SMB", "HML"]].to_numpy() for p in excess.columns[::2]])
lam13 = np.linalg.lstsq(b13, r13.mean(0), rcond=None)[0]
names13 = [f"b{i}_{k}" for i in range(1, N13 + 1) for k in range(1, K + 1)] + [f"lam{k}" for k in range(1, K + 1)]
sec31_3_gmm = sp.gmm(gmm_moments, np.r_[b13.ravel(), lam13], method="twostep", center=True,
                     sandwich_weight="estimation", jacobian=gmm_jacobian, param_names=names13, small=False)
sec31_3_gmm_j = scalars(J=sec31_3_gmm.diagnostics["J_stat"], p=sec31_3_gmm.diagnostics["J_p"])
print("converged:", sec31_3_gmm.diagnostics["converged"])
sec31_3_gmm.params[-3:], sec31_3_gmm.std_errors[-3:]

# %%
PARITY_NOTES = {
    "sec31_1_gjr": "the threshold term puts a kink in the likelihood. At its default difference steps Stata's arch gives"
                    " standard errors or estimates up to 7e-5 off. The do-file takes the last Newton steps from Stata's "
                    "own estimates with smaller difference steps (stata/tsfine.ado). Stata's vce(robust) carries N/(N-1),"
                    " hence ssc='stata' (without it 1e-4 off)",
    "sec31_3_gmm": "sp.gmm reports converged=False (no warning) although it is at the minimum: its Gauss-Newton "
                   "finish asks for a relative step below 1e-14, which the second step never reaches here, so it "
                   "stops after 100 steps. Stata's gmm needs conv_ptol(1e-10) conv_vtol(1e-14) to reach the same "
                   "minimum (140 steps); with its defaults it stops at a criterion 5e-7 higher",
}

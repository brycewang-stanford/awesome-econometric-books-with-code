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
# # Chapter 5 — GMM: Hansen and Singleton (1982)
#
# Sargent and Stachurski, *Intermediate Quantitative Economics with Python*
# (QuantEcon), lecture "Hansen and Singleton (1982)"
# (`hansen_singleton_1982.md`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# | Lecture (NumPy/SciPy) | StatsPAI | Stata |
# |---|---|---|
# | `two_step_gmm(data, n_lags, ma_order=0)`: identity first step, then S⁻¹ with uncentred S | `sp.gmm(moments, theta0, W=I, method="twostep")` | `gmm (...), instruments(L(1/p).R L(1/p).gc) winitial(identity) twostep wmatrix(robust)` |
# | s.e. from (D′ S(b̂₂)⁻¹ D)⁻¹ / T | `sp.gmm` default (`sandwich_weight="reestimated"`) | Mata, from Stata's b̂₂ |
# | — | `sp.gmm(..., sandwich_weight="estimation")` | `gmm`'s own `vce(robust)` |
# | J = T ḡ′ S(b̂₂)⁻¹ ḡ | `diagnostics["J_stat"]` | Mata (and `estat overid`) |
#
# The moment conditions are E[(β (C_{t+1}/C_t)^{-γ} R_{t+1} − 1) z_t] = 0
# with z_t a constant and p lags of the gross real return and of gross
# consumption growth (NLAG p = 1, 2, 4, 6), February 1959 to December 1978.
# The lecture reports α = −γ to match the paper's Table I.
#
# **How the lecture's numbers compare.** The lecture minimises with
# L-BFGS-B from a grid of starting values inside bounds and adds a ridge of
# 1e-8 to S; StatsPAI and Stata minimise without bounds or ridge from
# (γ, β) = (1, 0.99), so the lecture's own digits can differ in the last
# places. The comparison here is StatsPAI against Stata on the same
# estimator.
#
# **Not covered.** The simulation study (Euler-consistent samples drawn with
# Numba; the same estimator) and the HAC variant fitted with statsmodels'
# `NonlinearIVGMM` on those simulated samples; the GMM criterion surfaces.
#
# Original code for this chapter:
# [`hansen_singleton_1982.md`](original/lecture-python.myst/hansen_singleton_1982.md)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from qel_data import read
from qelfit import scalars

hs = read("hansen_singleton_1982")
hs["date"] = pd.to_datetime(hs["date"])
hs = hs[(hs["date"] >= "1959-02-28") & (hs["date"] <= "1978-12-31")].reset_index(drop=True)
data = hs[["gross_real_return", "gross_cons_growth"]].to_numpy()
print(len(hs), hs["date"].iloc[0].date(), hs["date"].iloc[-1].date())
pd.Series({"mean net return %": (data[:, 0].mean() - 1) * 100,
           "sd net return %": data[:, 0].std() * 100,
           "mean net cons. growth %": (data[:, 1].mean() - 1) * 100,
           "sd net cons. growth %": data[:, 1].std() * 100})

# %% [markdown]
# ## 5.1 — Table I by lag length
#
# ```python
# instruments[:, 0] = 1.0
# instruments[:, 2j+1:2j+3] = data[n_lags - 1 - j : t_obs - 1 - j, :]     # lag j + 1
# err = β * gross_cons_growth ** (-γ) * gross_return - 1.0
# step1 = minimize(objective, ..., W = I); S = m1.T @ m1 / T; step2 with pinv(S)
# cov_hat = np.linalg.pinv(d_hat.T @ w_opt2 @ d_hat) / n_obs     # S at step 2
# ```

# %%
def arrays(data, p):
    t_obs = data.shape[0]
    exog = data[p:, :]
    z = [np.ones(t_obs - p)]
    for j in range(p):
        z += [data[p - 1 - j:t_obs - 1 - j, 0], data[p - 1 - j:t_obs - 1 - j, 1]]
    return exog, np.column_stack(z)


def euler_moments(theta, d):
    gamma, beta = theta
    err = beta * d["exog"][:, 1] ** (-gamma) * d["exog"][:, 0] - 1.0
    return err[:, None] * d["z"]


def euler_jacobian(theta, d):
    gamma, beta = theta
    g, r = d["exog"][:, 1], d["exog"][:, 0]
    common = beta * g ** (-gamma) * r
    de = np.column_stack([-common * np.log(g), g ** (-gamma) * r])
    return d["z"].T @ de / len(g)


fits, fits_est = {}, {}
for p in (1, 2, 4, 6):
    exog, z = arrays(data, p)
    d = {"exog": exog, "z": z}
    kw = dict(theta0=np.array([1.0, 0.99]), data=d, W=np.eye(z.shape[1]), method="twostep",
              param_names=["gamma", "beta"], jacobian=euler_jacobian, small=False, tol=1e-12, maxiter=1000)
    fits[p] = sp.gmm(euler_moments, **kw)
    fits_est[p] = sp.gmm(euler_moments, sandwich_weight="estimation", **kw)

sec5_1_nlag1, sec5_1_nlag2, sec5_1_nlag4, sec5_1_nlag6 = (fits[p] for p in (1, 2, 4, 6))
sec5_1_nlag1_vcerobust, sec5_1_nlag2_vcerobust, sec5_1_nlag4_vcerobust, sec5_1_nlag6_vcerobust = (
    fits_est[p] for p in (1, 2, 4, 6))
sec5_1_j = scalars(**{f"J{p}": fits[p].diagnostics["J_stat"] for p in (1, 2, 4, 6)},
                   **{f"df{p}": fits[p].diagnostics["J_df"] for p in (1, 2, 4, 6)})
table_i = pd.DataFrame({p: {"alpha": -f.params["gamma"], "se(alpha)": f.std_errors["gamma"],
                            "beta": f.params["beta"], "se(beta)": f.std_errors["beta"],
                            "chi2": f.diagnostics["J_stat"], "DF": f.diagnostics["J_df"],
                            "Prob": 1 - f.diagnostics["J_p"], "N": f.nobs}
                        for p, f in fits.items()}).T.rename_axis("NLAG")
table_i

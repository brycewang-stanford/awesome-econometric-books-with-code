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
# # Chapter 5 — Bayesian VARs with the Minnesota prior
#
# Paccagnini, *Macroeconometrics*, Chapter 5, the author's
# `example_bvar_minnesota.py`: GDP growth, GDP-deflator inflation and the
# funds rate, 1970Q1–2007Q4, VAR(4), $\lambda_1 = 0.2$. Stata reference:
# [`stata/ch05.do`](stata/ch05.do).
#
# Only the deterministic parts are compared: the posterior mean and scale
# matrix of the book's dummy-observation prior, and the closed-form
# posterior of StatsPAI's Litterman (fixed-covariance) Minnesota BVAR. The
# book's 2,500 Normal–inverse-Wishart draws and the credible bands built
# from them are random and are run but not compared.
#
# | Book | StatsPAI | Stata |
# |---|---|---|
# | dummy observations + OLS on the stacked data | `sp.regress` on the stacked data | Mata, $(X_*'X_*)^{-1}X_*'Y_*$ |
# | Litterman prior, $\Sigma$ fixed | `sp.bvar(data, lags=4, lambda1=0.2)` | Mata, Theil mixed estimation (the closed form of `bayes, minnfixedcovprior: var`) |
#
# **About the book's prior.** `create_minnesota_prior_dummies` differs from
# the textbook Bańbura–Giannone–Reichlin dummies in three ways, all kept
# here because they are what the book's numbers come from: the lag
# dummies give *every* own lag a prior mean of one (not only the first);
# $\lambda_2$ is accepted but never used, so there is no extra
# cross-variable shrinkage; and the constant's dummy row is $\lambda_4 =
# 10^5$ (rather than $1/\lambda_4$), which pins the constants to zero.
#
# Original code for this chapter: [`Chapter5/`](original/Chapter5/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import invwishart
from pa_data import fred3
from pafit import Fit, scalars

pd.set_option("display.width", 160)
VARS = ["gdp_growth", "inflation", "fedfunds"]
f3 = fred3()
data = pd.DataFrame({"q": f3.q, "gdp_growth": 400 * np.log(f3.GDPC1).diff(),
                     "inflation": 400 * np.log(f3.GDPDEF).diff(), "fedfunds": f3.FEDFUNDS}).dropna()
data = data[(data.q >= 40) & (data.q <= 191)].reset_index(drop=True)
Y = data[VARS].to_numpy()
T, K = Y.shape
p, lambda1, lambda3, lambda4 = 4, 0.2, 1.0, 1e5
print(T, "quarters")

# %% [markdown]
# ## The book's dummy-observation prior
#
# The scale $\sigma_i$ is the standard error (divisor $n - 2$) of an AR(1)
# with constant fitted to each series.

# %%
sig = np.zeros(K)
for i, x in enumerate(VARS):
    ar = sp.regress("y ~ ylag", data=pd.DataFrame({"y": Y[1:, i], "ylag": Y[:-1, i]}))
    sig[i] = np.sqrt(ar.data_info["rss"] / (T - 1 - 2))
ex5_1_ar_sigma = scalars(**dict(zip(VARS, sig)))

Yd = np.zeros((K * p + K + 1, K))
Xd = np.zeros((K * p + K + 1, 1 + K * p))
row = 0
for l in range(1, p + 1):
    for i in range(K):
        Yd[row, i] = sig[i] / (lambda1 * l ** lambda3)
        Xd[row, 1 + (l - 1) * K + i] = sig[i] / (lambda1 * l ** lambda3)
        row += 1
for i in range(K):
    Yd[row, i] = sig[i] / lambda1
    for l in range(1, p + 1):
        Xd[row, 1 + (l - 1) * K + i] = sig[i] / lambda1
    row += 1
Xd[row, 0] = lambda4

X = np.column_stack([np.ones(T - p)] + [Y[p - l:T - l] for l in range(1, p + 1)])
names = ["c"] + [f"L{l}_{x}" for l in range(1, p + 1) for x in VARS]
stack = pd.DataFrame(np.vstack([Xd, X]), columns=names)
B_post = np.zeros((1 + K * p, K))
for i, e in enumerate(VARS):
    st = stack.assign(y=np.r_[Yd[:, i], Y[p:, i]])
    r = sp.regress("y ~ 0 + " + " + ".join(names), data=st)
    B_post[:, i] = r.params[names].to_numpy()
    # the constant (pinned to zero, ~1e-10) is not compared
    globals()[f"ex5_2_dummy_{e}"] = scalars(**dict(zip(names[1:], B_post[1:, i])))
Xs, Ys = stack[names].to_numpy(), np.vstack([Yd, Y[p:]])
S_post = (Ys - Xs @ B_post).T @ (Ys - Xs @ B_post)
nu_post = len(Ys) - Xs.shape[1]
Sigma_bvar = S_post / (nu_post - K - 1)
ex5_2_sigma = scalars(nu=nu_post, **{f"s{i + 1}{j + 1}": Sigma_bvar[i, j] for i in range(K) for j in range(i + 1)})

B_ols = np.linalg.lstsq(X, Y[p:], rcond=None)[0]
print(pd.DataFrame({"OLS": [B_ols[1 + i, i] for i in range(K)], "BVAR": [B_post[1 + i, i] for i in range(K)]},
                   index=VARS).round(4))
print("constants:", B_post[0].round(6))

# %% [markdown]
# The book then draws $\Sigma \sim IW(\nu, S)$ and
# $B \mid \Sigma \sim N(\hat B, \Sigma \otimes (X_*'X_*)^{-1})$ 2,500 times
# and plots the median Cholesky responses with 68% and 90% bands; run here
# with the book's draw code (not compared).

# %%
rng = np.random.default_rng(42)
V_post = np.linalg.inv(Xs.T @ Xs)
L_V = np.linalg.cholesky(V_post)
H = 40


def chol_irf(B, S):
    P = np.linalg.cholesky(S)
    A = np.zeros((K * p, K * p))
    for l in range(p):
        A[:K, l * K:(l + 1) * K] = B[1 + l * K:1 + (l + 1) * K, :].T
    A[K:, :K * (p - 1)] = np.eye(K * (p - 1))
    out, Ah = np.zeros((H + 1, K, K)), np.eye(K * p)
    out[0] = P
    for h in range(1, H + 1):
        Ah = Ah @ A
        out[h] = Ah[:K, :K] @ P
    return out


draws = []
for d_ in range(2500):
    S_d = invwishart.rvs(df=nu_post, scale=S_post, random_state=rng)
    B_d = B_post + L_V @ rng.standard_normal(B_post.shape) @ np.linalg.cholesky(S_d).T
    if d_ >= 500:
        draws.append(chol_irf(B_d, S_d)[:, :, 2])
draws = np.array(draws)
print(pd.DataFrame(np.median(draws, axis=0)[[0, 4, 8, 12, 20]], columns=VARS, index=[0, 4, 8, 12, 20]).round(3))

# %% [markdown]
# ## StatsPAI's Minnesota BVAR
#
# `sp.bvar` is Litterman's original prior with the error covariance fixed
# at the diagonal of univariate AR(4) residual variances, the formulation
# of Stata's `bayes, minnfixedcovprior: var`. Its posterior is normal and
# in closed form; Stata only samples from it by MCMC, so the do-file
# computes the closed form in Mata (Theil's mixed estimator, equation by
# equation): $\bar b_i = (X'X/s_i^2 + V_i^{-1})^{-1}(X'y_i/s_i^2 + V_i^{-1} m_i)$.

# %%
bv = sp.bvar(data[VARS], lags=4, lambda1=0.2, lambda2=0.5, lambda3=1.0, lambda4=100.0)
for i, e in enumerate(VARS):
    globals()[f"ex5_3_minn_{e}"] = Fit(pd.Series(bv.coef[:, i], index=bv.coef_names),
                                       pd.Series(bv.coef_sd[:, i], index=bv.coef_names), nobs=int(bv.n))
ex5_3_ar_var = scalars(**dict(zip(VARS, bv.ar_variances)))
print(pd.DataFrame(bv.coef, index=bv.coef_names, columns=VARS).round(4))

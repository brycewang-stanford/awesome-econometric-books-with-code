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
# # Chapter 2 — Statistical tools: ridge regression
#
# Gaillac and L'Hour, *Machine Learning for Econometrics*, the note on
# ridge regression (Lemma 2.1), from the authors' notebook
# [`ch02_statistical_tools/ridge_regression.ipynb`](https://github.com/jeremylhour/ml4econometrics/blob/f82e49d03675a7a16fd7446e8dc1a2c85b559faf/ch02_statistical_tools/ridge_regression.ipynb).
# Stata reference: [`stata/ch02.do`](stata/ch02.do).
#
# 1,000 draws of 500 covariates with correlation 0.25^|j-k|, every second
# one turned into a dummy; the first 250 enter the outcome with
# coefficients (-1)^(j+1)/(j+1)^2 scaled to an R-squared of 0.1. The
# notebook sets no seed; here NumPy's seed is 99999 (the seed of the
# book's other notebooks), and the draw is written to the data cache for
# `stata/ch02.do`.
#
# The ridge path: `sp.shrinkage(..., method="ridge", penalty=a,
# standardize=False)` minimises `SSR + a * sum(b**2)` with an unpenalised
# intercept on the centred, unscaled covariates, which is scikit-learn's
# `Ridge(alpha=a)`, the book's call. Stata has no ridge with a fixed penalty
# on unscaled covariates (`elasticnet` standardises them), so the do-file
# solves the normal equations `(X'X + a I) b = X'y` (centred data) in Mata.
# `sp.ridge` is the other ridge of StatsPAI, in `MASS::lm.ridge`'s
# parameterisation on scaled covariates; it is run at the end.
#
# Original code for this chapter:
# [`ridge_regression.ipynb`](original/ch02_statistical_tools/ridge_regression.ipynb)
# ([sources and licence](original/README.md)).

# %%
from dataclasses import dataclass

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import multivariate_normal
from sklearn.linear_model import Ridge

import gl_data
from glfit import Fit, pick, vec

np.random.seed(99999)


@dataclass
class DGP:
    n: int = 1_000
    p: int = 500
    r_y: float = .1
    rho: float = .25

    def __post_init__(self):
        p = self.p
        self.sigma = np.array([[self.rho ** np.abs(k - j) for k in range(p)] for j in range(p)])
        beta = np.zeros(p)
        for j in range(p // 2):
            beta[j] = (-1) ** (j + 1) / (j + 1) ** 2
        beta *= np.sqrt(self.r_y / (1 - self.r_y) / (beta.T @ self.sigma @ beta))
        self.beta = beta
        self.even = np.arange(1, p + 1) % 2 == 0

    def generate(self):
        X = multivariate_normal(mean=np.zeros(self.p), cov=self.sigma).rvs(size=self.n)
        X[:, self.even] = np.where(X[:, self.even] > 0, 1, 0)
        y = X @ self.beta + np.random.randn(self.n)
        return X, y


X, y = DGP().generate()
cols = [f"x{j}" for j in range(1, 501)]
df = pd.DataFrame(X, columns=cols).assign(y=y)
gl_data.csv("sim/ch02_ridge", df)

# %% [markdown]
# ## The penalty in the ridge regression
#
# The coefficients of the first ten covariates for `a = 10^-4 ... 10^5`.
# Each example holds those ten coefficients and the intercept (last).
# `sp.shrinkage`'s `intercept` is the intercept of the centred predictors
# (the mean of `y`); the intercept on the original scale, which Stata and
# scikit-learn report, is `mean(y) - mean(X) b`.

# %%
path = {}
for i in range(-4, 6):
    r = sp.shrinkage(df, "y", cols, method="ridge", penalty=10.0 ** i, standardize=False, n_folds=2)
    coef = np.asarray(r.params, float)
    path[i] = coef
    tag = f"m{-i}" if i < 0 else str(i)
    b0 = r.intercept - df[cols].mean().to_numpy() @ coef
    globals()[f"ex2_1_ridge_{tag}"] = vec(np.r_[coef[:10], b0])
    sk = Ridge(alpha=10.0 ** i).fit(X, y)
    assert np.allclose(sk.coef_, coef, rtol=1e-6, atol=1e-9), "sp.shrinkage differs from Ridge"
results = pd.DataFrame(path).T
results.index = [10.0 ** i for i in results.index]
plt.plot(results.iloc[:, :10])
plt.xscale("log")
plt.title("Coefficient of the first 10 covariates as the penalty increases")
plt.show()

# %% [markdown]
# ## OLS, ridge and ridgeless regression (Lemma 2.1)
#
# As the penalty goes to zero the ridge solution tends to the least-squares
# solution with the Moore–Penrose inverse of `X'X`; with n = 1,000 > p =
# 500 that is OLS (`sp.regress`, Stata `regress`). Its first ten
# coefficients, then the five largest and five smallest singular values of
# `X`, which the book plots against the ridge shrinkage `s / (s^2 + a)`.

# %%
ols = sp.regress("y ~ " + " + ".join(cols), data=df)
ex2_2_ols = pick(ols, cols[:10])
print("largest gap between OLS and the ridge at 1e-4:", np.abs(np.asarray(ols.params[cols]) - path[-4]).max())

u, s, vt = np.linalg.svd(X)
ex2_2_sv = vec(np.r_[s[:5], s[-5:]])
fig, ax = plt.subplots(figsize=(8, 4))
ax.hist(1 / s, bins=30, alpha=.5, label="OLS: 1/s")
ax.hist(s / (s ** 2 + 10), bins=30, alpha=.5, label="ridge, a = 10")
ax.hist(s / (s ** 2 + 100), bins=30, alpha=.5, label="ridge, a = 100")
ax.set_title("Distribution of the inverse singular values")
ax.legend()
plt.show()

# %% [markdown]
# `sp.ridge` (penalty by generalised cross-validation, on covariates scaled
# to unit root-mean-square deviation): not compared.

# %%
rg = sp.ridge(data=df, y="y", x=cols)
print(f"sp.ridge: GCV penalty {rg.lambda_ if hasattr(rg, 'lambda_') else ''}")

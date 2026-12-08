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
# # Chapter 1 — Introduction: a classifier and its ROC curve
#
# Gaillac and L'Hour, *Machine Learning for Econometrics* (Oxford University
# Press, 2025), Figure 1.1, from the authors' notebook
# [`ch01_introduction/roc_curve.ipynb`](https://github.com/jeremylhour/ml4econometrics/blob/f82e49d03675a7a16fd7446e8dc1a2c85b559faf/ch01_introduction/roc_curve.ipynb),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch01.do`](stata/ch01.do).
#
# Fifteen correlated Gaussian covariates (correlation 0.5^|j-k|), a binary
# outcome `y = 1{U > Λ(Xβ)}`; a logit is fitted on 10,000 draws and its
# ROC curve drawn on 1,000 fresh draws. The draws are the book's own: the
# same seed (99999) and the same calls to NumPy, with SciPy's
# `multivariate_normal(...).rvs()` written out in `gl_data.mvn` so that the
# signs of the SVD factor, which depend on the platform's LAPACK, are fixed
# and the draws are the same on macOS and Linux. They are written to the data
# cache, and `stata/ch01.do` reads them.
#
# The book fits scikit-learn's `LogisticRegression(C=1e6)`, a logit with an
# L2 penalty of 1e-6; here the unpenalised logit `sp.logit` (Stata
# `logit`). The ROC curve and the area under it, with DeLong's standard
# error, come from `sp.epi.roc_curve` (Stata `roctab`, which also uses
# DeLong's standard error). The function sits in StatsPAI's epidemiology
# module and is not exported at the top level (`sp.roc_curve` does not
# exist in 1.47.0).
#
# Original code for this chapter:
# [`roc_curve.ipynb`](original/ch01_introduction/roc_curve.ipynb)
# ([sources and licence](original/README.md)).

# %%
from dataclasses import dataclass

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from sklearn.linear_model import LogisticRegression

import gl_data
from glfit import est

np.random.seed(99999)


@dataclass
class DGP:
    """The book's design: n draws of p covariates, R-squared r2 of the index."""
    n: int = 1_000
    p: int = 15
    rho: float = .5
    r2: float = .6

    def __post_init__(self):
        self.sigma = np.array([[self.rho ** np.abs(k - j) for k in range(self.p)] for j in range(self.p)])
        beta = np.array([(-1) ** (j + 1) / (j + 1) ** 2 for j in range(self.p)])
        beta *= np.sqrt(self.r2 / (1 - self.r2) / (beta.T @ self.sigma @ beta))
        self.beta = beta

    def generate(self, n=None):
        n = self.n if n is None else n
        X = gl_data.mvn(self.sigma, n)
        eps = np.random.random(size=(n,))
        y = 1 * (eps > 1 / (1 + np.exp(-X @ self.beta)))
        return X, y


dgp = DGP()
X_train, y_train = dgp.generate(n=10_000)
X_test, y_test = dgp.generate(n=1000)
cols = [f"x{j}" for j in range(1, 16)]
train = pd.DataFrame(X_train, columns=cols).assign(y=y_train)
test = pd.DataFrame(X_test, columns=cols).assign(y=y_test)
gl_data.csv("sim/ch01_train", train)
gl_data.csv("sim/ch01_test", test)

# %% [markdown]
# ## The logit on the training sample
# ```stata
# logit y x1-x15
# ```

# %%
logit = sp.logit("y ~ " + " + ".join(cols), data=train)
sec1_1_logit = logit
print(logit.summary())

# %% [markdown]
# ## ROC curve and AUC on the test sample
# ```stata
# predict p, pr
# roctab y p
# ```


# %%
b = logit.params
p_hat = 1 / (1 + np.exp(-(b["Intercept"] + test[cols].to_numpy() @ b[cols].to_numpy())))
roc = sp.epi.roc_curve(test["y"].to_numpy(), p_hat)
sec1_1_auc = est(roc.auc, roc.auc_se)
fpr, tpr = np.asarray(roc.fpr), np.asarray(roc.tpr)
book = LogisticRegression(C=1e6).fit(X_train, y_train)
print(f"AUC, sp.logit: {roc.auc:.6f} ({roc.auc_se:.6f}); scikit-learn C=1e6 (the book): "
      f"{sp.epi.roc_curve(y_test, book.predict_proba(X_test)[:, 1]).auc:.6f}")

fig, ax = plt.subplots(figsize=(6, 6))
ax.plot(fpr, tpr, color="black", label=f"Logit classifier (AUC = {roc.auc:.2f})")
ax.axline([0, 0], [1, 1], linestyle="--", color="grey", label="Random (AUC = 0.5)")
ax.set(xlabel="False positive rate", ylabel="True positive rate", xlim=(0, 1), ylim=(0, 1))
ax.legend()
plt.show()

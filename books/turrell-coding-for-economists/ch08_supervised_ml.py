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
# # Chapter 8 — Supervised machine learning: penalised regression
#
# Arthur Turrell, *Coding for Economists*,
# [Supervised Machine Learning](https://aeturrell.github.io/coding-for-economists/ml-sup.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch08.do`](stata/ch08.do).
#
# The book fits scikit-learn's lasso, ridge and elastic net at fixed
# penalties to simulated data and compares their mean squared errors in
# and out of sample. StatsPAI fits the same objectives; Stata's `lasso`
# and `elasticnet` standardise the predictors and choose their own
# penalty grid, so the Stata reference solves the book's objectives
# directly in Mata (coordinate descent for the lasso and the elastic net,
# the closed form for the ridge).
#
# | Example | Book (scikit-learn) | StatsPAI | Stata |
# |---|---|---|---|
# | `sec8_1_lasso` | `Lasso(alpha=0.1)` | `sp.glmnet(alpha=1, lambda_=0.1, standardize=False)` | Mata |
# | `sec8_2_ridge` | `Ridge(alpha=0.1)` | `sp.shrinkage("ridge", penalty=0.1, standardize=False)` | Mata |
# | `sec8_3_enet` | `ElasticNet(alpha=0.1, l1_ratio=0.7, fit_intercept=False)` | `sp.glmnet` (penalty translated) | Mata |
# | `sec8_4_mse` | `mean_squared_error` | the predictions | Mata |
#
# The support vector regression, Gaussian process and support vector
# classifier later in the chapter have no StatsPAI counterpart and are
# left out.
#
# Original code for this chapter: [`ml-sup.ipynb`](original/ml-sup.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import tc_data
from tcfit import coefs, scalars

# %% [markdown]
# 500 observations of six standard normal features and a linear target
# with noise 0.5 (`make_regression(random_state=42)`), split 80/20 with
# `train_test_split(random_state=42)`; `tc_data.py` records the split.

# %%
data = tc_data.load("ml_sup")
X = [f"x{j}" for j in range(6)]
train = data[data["train"] == 1].sort_values("order")
test = data[data["train"] == 0]
train.shape, test.shape

# %% [markdown]
# ## Lasso
#
# scikit-learn's lasso minimises $\frac{1}{2n}\lVert y - a - Xb\rVert^2
# + \alpha \lVert b\rVert_1$, the objective of `sp.glmnet` with
# $\lambda = \alpha$ when the predictors are not standardised.

# %%
lasso = sp.glmnet(train, "y", X, alpha=1.0, lambda_=0.1, cv=False, standardize=False)
sec8_1_lasso = coefs(pd.concat([lasso.params, pd.Series({"Intercept": lasso.intercept})]))
sec8_1_lasso.params

# %% [markdown]
# ## Ridge
#
# scikit-learn's ridge minimises $\lVert y - a - Xb\rVert^2 + \alpha
# \lVert b\rVert^2$, the penalty on the sum of squares: `sp.shrinkage`'s
# ridge (`sp.ridge` puts the penalty on standardised coefficients, as R's
# `lm.ridge`). `sp.shrinkage` centres the predictors and reports the mean
# of $y$ as its `intercept`, the intercept for centred predictors; the
# intercept in the original units, $\bar y - \bar x'b$, is the prediction
# at $x = 0$.

# %%
ridge = sp.shrinkage(train, "y", X, method="ridge", penalty=0.1, standardize=False)
ridge_a = float(ridge.predict(pd.DataFrame(0.0, index=[0], columns=X))[0])
sec8_2_ridge = coefs(pd.concat([ridge.params, pd.Series({"Intercept": ridge_a})]))
sec8_2_ridge.params

# %% [markdown]
# ## Elastic net
#
# scikit-learn's elastic net minimises $\frac{1}{2n}\lVert y - Xb\rVert^2
# + \alpha\rho \lVert b\rVert_1 + \frac{\alpha(1-\rho)}{2}\lVert b\rVert^2$
# ($\alpha = 0.1$, $\rho = 0.7$, no intercept). `sp.glmnet` follows R's
# `glmnet`, which rescales the outcome before penalising: in the original
# units its ridge term is $\lambda(1-\alpha)/(2 s_y)$ times
# $\lVert b\rVert^2$. In a model without an intercept $s_y$ is the root
# mean square of $y$, $\sqrt{\sum y^2/n}$ (with an intercept, its standard
# deviation, divisor $n$). The book's penalties therefore translate to
# $\lambda = 0.07 + 0.03\, s_y$ and $\alpha_{\text{glmnet}} = 0.07/\lambda$.

# %%
s_y = np.sqrt(np.mean(train["y"] ** 2))  # no intercept: not centred
lam = 0.1 * 0.7 + 0.1 * 0.3 * s_y
enet = sp.glmnet(train, "y", X, alpha=0.07 / lam, lambda_=lam, cv=False,
                 standardize=False, intercept=False)
sec8_3_enet = coefs(enet.params)
naive = sp.glmnet(train, "y", X, alpha=0.7, lambda_=0.1, cv=False,
                  standardize=False, intercept=False)
pd.DataFrame({"translated": enet.params, "lambda=0.1, alpha=0.7": naive.params})

# %% [markdown]
# ## Mean squared errors
#
# In-sample (training set) and out-of-sample (test set) mean squared
# error of each model.

# %%
def mse(params, intercept, frame):
    pred = intercept + frame[X].to_numpy() @ params[X].to_numpy()
    return float(np.mean((frame["y"].to_numpy() - pred) ** 2))


fits = {"lasso": (lasso.params, lasso.intercept), "ridge": (ridge.params, ridge_a),
        "enet": (enet.params, 0.0)}
table = pd.DataFrame({name: {"in-sample": mse(b, a, train), "out-of-sample": mse(b, a, test)}
                      for name, (b, a) in fits.items()})
sec8_4_mse = scalars(**{f"{n}_{s}": table.loc[k, n] for n in fits
                        for s, k in (("in", "in-sample"), ("out", "out-of-sample"))})
table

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
# # Chapter 3 — Linear regression (lab 3.6)
#
# James, Witten, Hastie, Tibshirani and Taylor, *An Introduction to
# Statistical Learning with Applications in Python* (2023), lab of
# Chapter 3, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch03.do`](stata/ch03.do).
#
# The lab builds design matrices with `ISLP.models.ModelSpec` and fits them
# with statsmodels `OLS`; here the same models are StatsPAI formulas.
#
# Original code for this chapter:
# [`Ch03-linreg-lab.ipynb`](original/Ch03-linreg-lab.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from isl_data import data
from islfit import OrthoPoly, scalars, vector

Boston = data("Boston")

# %% [markdown]
# ## 3.6.2 Simple linear regression
#
# `medv` on `lstat`. Stata: `regress medv lstat`.

# %%
sec3_6_2_lstat = sp.regress("medv ~ lstat", data=Boston)
print(sec3_6_2_lstat.summary())

# %% [markdown]
# Predictions at `lstat` = 5, 10, 15 with 95% confidence and prediction
# intervals (`get_prediction` in the lab). Stata: `predict, xb`, `stdp`,
# `stdf` and `invttail`.

# %%
new = pd.DataFrame({"lstat": [5, 10, 15]})
ci = sec3_6_2_lstat.predict(data=new, what="confidence")
pi = sec3_6_2_lstat.predict(data=new, what="prediction")
print(ci, pi, sep="\n")
sec3_6_2_predict = scalars(**{f"{k}{j + 1}": v for j in range(3) for k, v in
                              [("fit", ci.yhat[j]), ("ci_lo", ci.lower[j]), ("ci_hi", ci.upper[j]),
                               ("pi_lo", pi.lower[j]), ("pi_hi", pi.upper[j])]})

# %% [markdown]
# Leverage: the observation with the largest hat value (`OLSInfluence`
# in the lab; 0-based position 374). Stata: `predict, leverage`.

# %%
X = np.column_stack([np.ones(len(Boston)), Boston.lstat])
h = np.einsum("ij,ji->i", X, np.linalg.solve(X.T @ X, X.T))
sec3_6_2_leverage = scalars(argmax=np.argmax(h), max=h.max())
print(np.argmax(h), h.max())

# %% [markdown]
# ## 3.6.3 Multiple linear regression
#
# Stata: `regress medv lstat age`, then all twelve predictors, then all but
# `age`.

# %%
sec3_6_3_lstat_age = sp.regress("medv ~ lstat + age", data=Boston)
terms = [c for c in Boston.columns if c != "medv"]
sec3_6_3_all = sp.regress("medv ~ " + " + ".join(terms), data=Boston)
sec3_6_3_minus_age = sp.regress("medv ~ " + " + ".join(t for t in terms if t != "age"), data=Boston)
print(sec3_6_3_all.summary())

# %% [markdown]
# ## 3.6.4 Multivariate goodness of fit
#
# R², residual standard error and the variance inflation factors of the
# full model. Stata: `e(r2)`, `e(rmse)`, `estat vif`.

# %%
full = sec3_6_3_all
sec3_6_4_fit = scalars(r2=full.r2, rse=np.sqrt((full.residuals() ** 2).sum() / full.df_resid))
vif = sp.vif(Boston, terms)
print(vif)
sec3_6_4_vif = scalars(**dict(zip(vif.variable, vif.VIF)))

# %% [markdown]
# ## 3.6.5 Interaction terms
#
# Stata: `regress medv c.lstat##c.age`.

# %%
sec3_6_5_interaction = sp.regress("medv ~ lstat + age + lstat:age", data=Boston)
print(sec3_6_5_interaction.summary())

# %% [markdown]
# ## 3.6.6 Non-linear transformations of the predictors
#
# `poly('lstat', degree=2)` is an orthogonal polynomial (R's `poly()`);
# StatsPAI has no `poly()`, so `OrthoPoly` in `islfit.py` builds the same
# columns. `anova_lm(results1, results3)` compares the model with `lstat`
# and `age` with the quadratic one. Stata: the same orthogonal columns
# from `isl_poly()` (Gram–Schmidt in Mata), `regress`, and the F test of the
# added column.

# %%
B2 = pd.concat([Boston, OrthoPoly(2).fit(Boston.lstat).frame(Boston.lstat, "lstat_p")], axis=1)
sec3_6_6_poly2 = sp.regress("medv ~ lstat_p1 + lstat_p2 + age", data=B2)
print(sec3_6_6_poly2.summary())
rss1 = (sec3_6_3_lstat_age.residuals() ** 2).sum()
rss3 = (sec3_6_6_poly2.residuals() ** 2).sum()
df3 = sec3_6_6_poly2.df_resid
sec3_6_6_anova = {"statistic": (rss1 - rss3) / (rss3 / df3)}
print(sec3_6_6_anova)

# %% [markdown]
# ## 3.6.7 Qualitative predictors
#
# `Carseats`: all predictors plus `Income:Advertising` and `Price:Age`.
# The categorical predictors (`ShelveLoc`, `Urban`, `US`) drop their first
# level, as `ModelSpec` does; StatsPAI lists them first. Stata:
# `regress Sales i.ShelveLoc i.Urban i.US CompPrice ... c.Income#c.Advertising c.Price#c.Age`.

# %%
Carseats = data("Carseats")
allvars = [c for c in Carseats.columns if c != "Sales"]
sec3_6_7_carseats = sp.regress("Sales ~ " + " + ".join(allvars) + " + Income:Advertising + Price:Age",
                               data=Carseats)
print(sec3_6_7_carseats.summary())

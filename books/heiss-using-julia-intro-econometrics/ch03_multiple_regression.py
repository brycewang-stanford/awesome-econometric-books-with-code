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
# # Chapter 3 — Multiple regression analysis: estimation
#
# Heiss and Brunner, *Using Julia for Introductory Econometrics*,
# Chapter 3, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch03.do`](stata/ch03.do).
#
# Original code for this chapter: [`03/`](original/JlSource/03/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from hj_data import data
from hjfit import Fit, scalars

# %% [markdown]
# ## 3.1 Multiple regression in practice
#
# ### `Example-3-1.jl` — determinants of college GPA
#
# Stata: `regress colGPA hsGPA ACT`.

# %%
gpa1 = data("gpa1")
ex3_1 = sp.regress("colGPA ~ hsGPA + ACT", data=gpa1)
print(ex3_1.summary())

# %% [markdown]
# ### `Example-3-2.jl` — hourly wage equation
#
# Stata: `regress lwage educ exper tenure`.

# %%
wage1 = data("wage1")
ex3_2 = sp.regress("np.log(wage) ~ educ + exper + tenure", data=wage1)
print(ex3_2.summary())

# %% [markdown]
# ### `Example-3-3.jl` — participation in 401(k) pension plans
#
# Stata: `regress prate mrate age`.

# %%
k401k = data("401k")
ex3_3 = sp.regress("prate ~ mrate + age", data=k401k)
print(ex3_3.summary())

# %% [markdown]
# ### `Example-3-5a.jl`, `Example-3-5b.jl` — explaining arrest records
#
# Stata: `regress narr86 pcnv ptime86 qemp86`, then with `avgsen`.

# %%
crime1 = data("crime1")
ex3_5a = sp.regress("narr86 ~ pcnv + ptime86 + qemp86", data=crime1)
ex3_5b = sp.regress("narr86 ~ pcnv + avgsen + ptime86 + qemp86", data=crime1)
print(sp.regtable(ex3_5a, ex3_5b))

# %% [markdown]
# ### `Example-3-6.jl` — hourly wage equation with education only
#
# Stata: `regress lwage educ`.

# %%
ex3_6 = sp.regress("np.log(wage) ~ educ", data=wage1)
print(ex3_6.summary())

# %% [markdown]
# ## 3.2 OLS in matrix form
#
# ### `OLS-Matrices.jl`, `OLS-Matrices-Formula.jl`
#
# $\hat\beta = (X'X)^{-1}X'y$, $\hat\sigma^2 = \hat u'\hat u/(n-k-1)$ and
# $\widehat{\mathrm{Var}}(\hat\beta) = \hat\sigma^2 (X'X)^{-1}$, in NumPy as the
# book does it with Julia's `LinearAlgebra` (`OLS-Matrices-Formula.jl` builds
# $X$ from a formula with the helper `getMats.jl`); `sp.regress` above gives
# the same (Example 3.1).
#
# Stata: `regress colGPA hsGPA ACT`, `display e(rmse)`.

# %%
n, k = len(gpa1), 2
X = np.column_stack([np.ones(n), gpa1["hsGPA"], gpa1["ACT"]])
y = gpa1["colGPA"].to_numpy().reshape(n, 1)
b = np.linalg.inv(X.T @ X) @ X.T @ y
u_hat = y - X @ b
sigsq_hat = (u_hat.T @ u_hat) / (n - k - 1)
se = np.sqrt(np.diagonal(sigsq_hat * np.linalg.inv(X.T @ X)))
names = ["const", "hsGPA", "ACT"]
sec3_1_ols_matrices = Fit(pd.Series(b.ravel(), index=names), pd.Series(se, index=names), n)
sec3_1_ser = float(np.sqrt(sigsq_hat).item())
print(pd.DataFrame({"b": b.ravel(), "se": se}, index=names), f"SER: {sec3_1_ser}", sep="\n")

# %% [markdown]
# ## 3.3 Ceteris paribus interpretation and omitted variable bias
#
# ### `Omitted-Vars.jl`
#
# The slope of `ACT` without `hsGPA` equals
# $\tilde\beta_1 = \hat\beta_1 + \hat\beta_2 \tilde\delta_1$, where
# $\tilde\delta_1$ is the slope of `hsGPA` on `ACT`.
#
# Stata: `regress colGPA ACT hsGPA`, `regress hsGPA ACT`, `regress colGPA ACT`.

# %%
sec3_2_full = sp.regress("colGPA ~ ACT + hsGPA", data=gpa1)
sec3_2_delta = sp.regress("hsGPA ~ ACT", data=gpa1)
sec3_2_b1_tilde = sec3_2_full.params["ACT"] + sec3_2_full.params["hsGPA"] * sec3_2_delta.params["ACT"]
sec3_2_omitted = sp.regress("colGPA ~ ACT", data=gpa1)
print(f"b1_tilde: {sec3_2_b1_tilde}")
print(sec3_2_omitted.params)

# %% [markdown]
# ## 3.4 Standard errors, multicollinearity, and VIF
#
# ### `MLR-SE.jl` — the standard error of `hsGPA` from the VIF
#
# $\mathrm{se}(\hat\beta_j) = \frac{1}{\sqrt n} \frac{\hat\sigma}{\mathrm{sd}(x_j)} \sqrt{\mathrm{VIF}_j}$,
# with the standard deviation that divides by $n$.
#
# Stata: `regress colGPA hsGPA ACT`, `estat vif`.

# %%
SER = np.sqrt(np.sum(ex3_1.residuals() ** 2) / ex3_1.df_resid)
R2_hsGPA = sp.regress("hsGPA ~ ACT", data=gpa1).r2
VIF_hsGPA = 1 / (1 - R2_hsGPA)
n = ex3_1.nobs
sdx = np.std(gpa1["hsGPA"], ddof=1) * np.sqrt((n - 1) / n)
sec3_3_mlr_se = scalars(VIF_hsGPA=VIF_hsGPA, SE_hsGPA=1 / np.sqrt(n) * SER / sdx * np.sqrt(VIF_hsGPA))
print(sec3_3_mlr_se.params)

# %% [markdown]
# ### `MLR-VIF.jl` — variance inflation factors of the wage equation
#
# The book computes each VIF as $1/(1-R^2_j)$ from three auxiliary
# regressions; `sp.vif` and Stata's `estat vif` give the same numbers.
#
# Stata: `regress lwage educ exper tenure`, `estat vif`.

# %%
vif = sp.vif(wage1, ["educ", "exper", "tenure"])
print(vif)
sec3_4_mlr_vif = scalars(**dict(zip(vif["variable"], vif["VIF"])))

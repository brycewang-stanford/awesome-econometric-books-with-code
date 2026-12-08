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
# # Chapter 3 — Linear regression: Acemoglu, Johnson and Robinson (2001)
#
# Sargent and Stachurski, *Intermediate Quantitative Economics with Python*
# (QuantEcon), lecture "Linear Regression in Python" (`ols.md`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# | Lecture (statsmodels / linearmodels) | StatsPAI | Stata |
# |---|---|---|
# | `sm.OLS(y, X, missing='drop').fit()` | `sp.regress` | `regress` |
# | `results.predict(exog=[1, mean_expr])` | b̂₀ + b̂₁·mean | `lincom _cons + mean*avexpr` |
# | first and second stage by hand | `sp.regress` twice | `regress`, `predict`, `regress` |
# | `IV2SLS(...).fit(cov_type='unadjusted')` | `sp.ivreg("y ~ (x ~ z)", small=False)` | `ivregress 2sls`, without `small` |
# | Hausman (Wu) test: residual of the first stage added to OLS | `sp.regress` | `regress` |
# | `np.linalg.solve(X.T @ X, X.T @ y)` (exercise 2) | NumPy | (same as 3.1) |
#
# Data: AJR's `maketable1.dta`, `maketable2.dta` and `maketable4.dta`, as
# the lecture reads them from QuantEcon's data repository.
#
# **How the lecture's numbers compare.** statsmodels' OLS standard errors are
# the classical ones, as `regress` reports them. linearmodels' `IV2SLS` with
# `cov_type='unadjusted'` divides σ̂² by n, not n − k: that is
# `ivregress 2sls` without `small`, and `sp.ivreg(..., small=False)`
# (`sp.ivreg`'s default is `small=True`, the n − k version).
# The hand-made second stage has the wrong standard errors (the lecture says
# so); they are compared anyway, since both programs compute the same
# regression.
#
# **Not covered.** The scatter plots.
#
# Original code for this chapter:
# [`ols.md`](original/lecture-python.myst/ols.md)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from qel_data import read
from qelfit import scalars

# %% [markdown]
# ## 3.1 — Log GDP per capita on the expropriation-risk index (Table 1 data)
#
# ```python
# reg1 = sm.OLS(endog=df1['logpgp95'], exog=df1[['const', 'avexpr']], missing='drop')
# mean_expr = np.mean(df1_subset['avexpr'])   # baseco == 1
# results.predict(exog=[1, mean_expr])
# ```

# %%
df1 = read("maketable1")
sec3_1 = sp.regress("logpgp95 ~ avexpr", data=df1)
sub = df1.dropna(subset=["logpgp95", "avexpr"])
mean_expr = sub.loc[sub["baseco"] == 1, "avexpr"].mean()
b = sec3_1.params
sec3_1_predict = scalars(mean_expr=mean_expr, yhat=b["Intercept"] + b["avexpr"] * mean_expr)
print(sec3_1_predict)
sec3_1.summary()

# %% [markdown]
# Exercise 2 computes the same coefficients with the normal equations.

# %%
X = np.column_stack([np.ones(len(sub)), sub["avexpr"]])
beta_hat = np.linalg.solve(X.T @ X, X.T @ sub["logpgp95"].to_numpy())
sec3_1_numpy = scalars(b0=beta_hat[0], b1=beta_hat[1])
sec3_1_numpy

# %% [markdown]
# ## 3.2 — Table 2: adding latitude and continent dummies
#
# ```python
# X1 = ['const', 'avexpr']; X2 = ['const', 'avexpr', 'lat_abst']
# X3 = ['const', 'avexpr', 'lat_abst', 'asia', 'africa', 'other']
# reg1 = sm.OLS(df2['logpgp95'], df2[X1], missing='drop').fit()
# ```

# %%
df2 = read("maketable2")
sec3_2_m1 = sp.regress("logpgp95 ~ avexpr", data=df2)
sec3_2_m2 = sp.regress("logpgp95 ~ avexpr + lat_abst", data=df2)
sec3_2_m3 = sp.regress("logpgp95 ~ avexpr + lat_abst + asia + africa + other", data=df2)
sp.esttab(sec3_2_m1, sec3_2_m2, sec3_2_m3, se=True)

# %% [markdown]
# ## 3.3 — Two-stage least squares with settler mortality (`baseco == 1`)
#
# ```python
# df4 = df4[df4['baseco'] == 1]
# results_fs = sm.OLS(df4['avexpr'], df4[['const', 'logem4']], missing='drop').fit()
# df4['predicted_avexpr'] = results_fs.predict()
# results_ss = sm.OLS(df4['logpgp95'], df4[['const', 'predicted_avexpr']]).fit()
# iv = IV2SLS(dependent=df4['logpgp95'], exog=df4['const'], endog=df4['avexpr'],
#             instruments=df4['logem4']).fit(cov_type='unadjusted')
# ```

# %%
df4 = read("maketable4")
base = df4[df4["baseco"] == 1].copy()
sec3_3_first = sp.regress("avexpr ~ logem4", data=base)
fb = sec3_3_first.params
base["predicted_avexpr"] = fb["Intercept"] + fb["logem4"] * base["logem4"]
sec3_3_second = sp.regress("logpgp95 ~ predicted_avexpr", data=base)
sec3_3_iv = sp.ivreg("logpgp95 ~ (avexpr ~ logem4)", data=base, small=False)
sp.esttab(sec3_3_first, sec3_3_second, sec3_3_iv, se=True)

# %% [markdown]
# ## 3.4 — Testing for endogeneity (exercise 1)
#
# The residual of the first stage (on all of `maketable4`, rows with missing
# values dropped) is added to the OLS regression; a significant coefficient
# on it rejects exogeneity of `avexpr`.
#
# ```python
# reg1 = sm.OLS(endog=df4['avexpr'], exog=df4[['const', 'logem4']], missing='drop').fit()
# df4['resid'] = reg1.resid
# reg2 = sm.OLS(endog=df4['logpgp95'], exog=df4[['const', 'avexpr', 'resid']], missing='drop').fit()
# ```

# %%
first_all = sp.regress("avexpr ~ logem4", data=df4)
fa = first_all.params
df4["resid"] = df4["avexpr"] - (fa["Intercept"] + fa["logem4"] * df4["logem4"])
sec3_4_first = first_all
sec3_4 = sp.regress("logpgp95 ~ avexpr + resid", data=df4)
sec3_4.summary()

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
# # Chapter 15 — Regression with a Single Regressor: Hypothesis Tests and Confidence Intervals
#
# Doğan and Taşpınar, *Introduction to Econometrics with Python*,
# [Chapter 15](https://osmdogan.github.io/Python_Book/Chapter5-LinearRegressionOneRegressorInference.html)
# (Stock and Watson, Chapter 5), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch15.do`](stata/ch15.do).
#
# Critical values and p-values from the normal and t distributions are
# plain `scipy.stats` arithmetic (Stata's `invnormal`, `normal`, `ttail`).
#
# Original code for this chapter:
# [`Chapter5-LinearRegressionOneRegressorInference.qmd`](original/Chapter5-LinearRegressionOneRegressorInference.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from dg_data import read
from dgfit import scalars

# %% [markdown]
# ## Testing hypotheses about one of the regression parameters

# %%
# Stata: display invnormal(0.025), invnormal(0.975)
left_critical = stats.norm.ppf(0.025)
right_critical = stats.norm.ppf(0.975)
sec15_1_crit = scalars(left=left_critical, right=right_critical)
# Stata: display 2*normal(-abs(-2.5))
t_calc = -2.5
sec15_1_p = scalars(p=2 * stats.norm.cdf(-abs(t_calc)))
print(np.round([left_critical, right_critical], 2), round(sec15_1_p.params["p"], 4))

# %% [markdown]
# ## Application to the test score example

# %%
# Stata: import excel caschool.xlsx, firstrow
CAschool = read("caschool.xlsx")

# Stata: regress testscr str
sec15_2_ols = sp.regress("testscr ~ str", data=CAschool)
print(sec15_2_ols.summary())

# %%
critical = stats.norm.ppf(0.975)
t = sec15_2_ols.tvalues["str"]
p_normal = 2 * stats.norm.cdf(-abs(t))             # the large-sample p-value
p_t418 = 2 * stats.t.cdf(-abs(t), df=sec15_2_ols.df_resid)
print("t:", sec15_2_ols.tvalues.round(4).to_dict())
print("p (normal):", p_normal, " p (t, 418 df):", p_t418)
print("p-values reported by the fit (t, 418 df):", sec15_2_ols.pvalues.to_dict())
# Stata: _b/_se, 2*normal(-abs(t)), 2*ttail(e(df_r), abs(t))
sec15_2_tests = scalars(t_cons=sec15_2_ols.tvalues["Intercept"], t_str=t, p_normal=p_normal,
                        p_t_str=sec15_2_ols.pvalues["str"], p_t_cons=sec15_2_ols.pvalues["Intercept"])

# %% [markdown]
# ## Confidence intervals for a regression parameter
#
# The book's interval uses the normal critical value 1.96; the fit's
# `conf_int()` uses the t distribution with 418 degrees of freedom, as
# Stata's `regress` does.

# %%
b, se = sec15_2_ols.params["str"], sec15_2_ols.std_errors["str"]
sec15_3_ci_normal = scalars(lo=b - critical * se, hi=b + critical * se)
print(np.round([b - critical * se, b + critical * se], 6))
ci = sec15_2_ols.conf_int()
print(ci)
# Stata: matrix r(table), rows ll and ul
sec15_3_ci_t = scalars(lo_str=ci.loc["str"].iloc[0], hi_str=ci.loc["str"].iloc[1],
                       lo_cons=ci.loc["Intercept"].iloc[0], hi_cons=ci.loc["Intercept"].iloc[1])

# %% [markdown]
# ## Regression when $X$ is a binary variable

# %%
# Stata: gen D = str < 20
CAschool["D"] = CAschool["str"] < 20
print(CAschool[["testscr", "str", "D"]].head())

rng = np.random.default_rng(0)
jittered_D = CAschool["D"] + rng.normal(0, 0.02, size=len(CAschool))
fig, axs = plt.subplots(1, 2, figsize=(9, 3))
axs[0].scatter(CAschool["D"], CAschool.testscr, s=1.5, c="steelblue")
axs[1].scatter(jittered_D, CAschool.testscr, s=4, c="steelblue")
for ax in axs:
    ax.set(xlabel="D", ylabel="Test Score")
plt.show()

# %%
# Stata: regress testscr D
sec15_4_dummy = sp.regress("testscr ~ D", data=CAschool)
print(sec15_4_dummy.summary())
print("mean test score, D = 1 minus D = 0:",
      CAschool.testscr[CAschool.D].mean() - CAschool.testscr[~CAschool.D].mean())

fig, ax = plt.subplots(figsize=(5, 3))
ax.scatter(jittered_D, CAschool.testscr, s=4, c="steelblue")
ax.plot(CAschool["D"], np.asarray(sec15_4_dummy.fitted_values()), color="black", linewidth=1)
ax.set(xlabel="D", ylabel="Test Score")
plt.show()

# %% [markdown]
# ## Heteroskedasticity versus homoskedasticity

# %%
# Stata: regress testscr str, vce(robust)
sec15_5_hc1 = sp.regress("testscr ~ str", data=CAschool, robust="hc1")
print(sec15_5_hc1.summary())
print(sp.regtable(sec15_2_ols, sec15_5_hc1, model_labels=["Homoskedastic Model", "Heteroskedastic Model"]))

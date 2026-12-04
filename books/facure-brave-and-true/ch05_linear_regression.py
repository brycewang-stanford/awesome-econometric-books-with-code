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
# # Chapter 5 — The Unreasonable Effectiveness of Linear Regression
#
# Facure, *Causal Inference for the Brave and True*,
# [Chapter 5](https://matheusfacure.github.io/python-causality-handbook/05-The-Unreasonable-Effectiveness-of-Linear-Regression.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# `smf.ols` becomes `sp.regress`; the book's matrix algebra (the normal
# equations, the Frisch–Waugh–Lovell residual regression) is kept where it
# is the point of the section.
#
# Original code for this chapter:
# [`05-The-Unreasonable-Effectiveness-of-Linear-Regression.ipynb`](original/causal-inference-for-the-brave-and-true/05-The-Unreasonable-Effectiveness-of-Linear-Regression.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from fb_data import read
from fbfit import scalars

# %% [markdown]
# ## Regression for A/B tests
#
# ```stata
# regress falsexam format_ol if format_blended == 0
# ```

# %%
data = read("online_classroom.csv").query("format_blended==0")
ex5_1 = sp.regress("falsexam ~ format_ol", data=data)
print(ex5_1.summary())
print(data.groupby("format_ol")["falsexam"].mean())

# %% [markdown]
# The same coefficients from the normal equations, and the slope as
# Cov(Y, T) / Var(T). The residuals are orthogonal to the regressors.

# %%
X = data[["format_ol"]].assign(intercep=1)
y = data["falsexam"]
beta = np.linalg.solve(X.T @ X, X.T @ y)
kappa = data["falsexam"].cov(data["format_ol"]) / data["format_ol"].var()
e = y - X @ beta
print(beta, kappa)
print("Orthogonality imply that the dot product is zero:", np.dot(e, X))
ex5_2 = scalars(slope=beta[0], intercept=beta[1], kappa=kappa)

# %% [markdown]
# ## Regression theory: education and wages
#
# ```stata
# drop if missing(...)        // wage.dropna()
# gen loghwage = log(wage/hours)
# regress loghwage educ
# ```

# %%
wage = read("wage.csv").dropna()
wage = wage.assign(hwage=wage["wage"] / wage["hours"])
ex5_3 = sp.regress("np.log(hwage) ~ educ", data=wage)
print(ex5_3.summary())

x = np.array(range(5, 20))
plt.plot(x, np.exp(ex5_3.params["Intercept"] + ex5_3.params["educ"] * x))
plt.xlabel("Years of Education")
plt.ylabel("Hourly Wage")
plt.title("Impact of Education on Hourly Wage")
plt.show()

# %% [markdown]
# ## Omitted variable bias and Frisch–Waugh–Lovell
#
# Regress education on the controls, keep the residual, and regress the
# outcome on it: the slope is the coefficient of education in the long
# regression.
#
# ```stata
# regress educ IQ exper tenure age married black south urban sibs brthord meduc feduc
# predict t_tilde, residuals
# correlate t_tilde lhwage, covariance        // Cov / Var
# regress lhwage educ IQ exper ... feduc
# ```

# %%
controls = ['IQ', 'exper', 'tenure', 'age', 'married', 'black',
            'south', 'urban', 'sibs', 'brthord', 'meduc', 'feduc']
aux = sp.regress("educ ~ " + " + ".join(controls), data=wage)
t_tilde = wage["educ"] - aux.fitted_values()
kappa = t_tilde.cov(wage["lhwage"]) / t_tilde.var()
print(kappa)

ex5_4 = sp.regress("lhwage ~ educ + " + " + ".join(controls), data=wage)
print(ex5_4.summary())
ex5_4_fwl = scalars(kappa=kappa)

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
# # Chapter 1 — Simple linear regression
#
# Sargent and Stachurski, *A First Course in Quantitative Economics with
# Python* (QuantEcon intro series), lecture "Simple Linear Regression Model"
# (`simple_linear_regression.md`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch01.do`](stata/ch01.do).
#
# | Lecture (pandas/NumPy) | StatsPAI | Stata |
# |---|---|---|
# | α̂, β̂ from the closed-form OLS formulas | `sp.regress("Y ~ X", data)` | `regress Y X` |
#
# Data: the lecture's ten days of ice-cream sales and temperatures (typed in
# the lecture), and Our World in Data's life expectancy and GDP per capita,
# 2018, with GDP per capita in base-10 logs, as the lecture's exercise does.
#
# **How the lecture's numbers compare.** The lecture computes α̂ and β̂ from
# the formulas; they are the least-squares coefficients `sp.regress` and
# `regress` report, which also give standard errors (homoskedastic).
#
# **Not covered.** The lecture's grid plots of the sum of absolute errors
# over α and β (an illustration, not an estimate).
#
# Original code for this chapter:
# [`simple_linear_regression.md`](original/lecture-python-intro/simple_linear_regression.md)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from qel_data import read
from qelfit import scalars

# %% [markdown]
# ## 1.1 — Ice-cream sales and temperature
#
# ```python
# x = [32, 21, 24, 35, 10, 11, 22, 21, 27, 2]
# y = [2000,1000,1500,2500,500,900,1100,1500,1800, 250]
# β = df['num'].sum() / df['den'].sum(); α = y_bar - β * x_bar
# ```

# %%
ice = pd.DataFrame({"X": [32, 21, 24, 35, 10, 11, 22, 21, 27, 2],
                    "Y": [2000, 1000, 1500, 2500, 500, 900, 1100, 1500, 1800, 250]}, dtype=float)
x_bar, y_bar = ice["X"].mean(), ice["Y"].mean()
beta = ((ice["X"] * ice["Y"] - y_bar * ice["X"]).sum()
        / (ice["X"] ** 2 - x_bar * ice["X"]).sum())
alpha = y_bar - beta * x_bar
sec1_1_formulas = scalars(alpha_hat=alpha, beta_hat=beta)
sec1_1 = sp.regress("Y ~ X", data=ice)
print(sec1_1_formulas)
sec1_1.summary()

# %% [markdown]
# ## 1.2 — Life expectancy and log GDP per capita, 2018 (exercise)
#
# ```python
# df = pd.read_csv(data_url, usecols=cols); df.columns = ["cntry", "year", "life_expectancy", "gdppc"]
# df.dropna(inplace=True); df = df[df.year == 2018]
# df['log_gdppc'] = df['gdppc'].apply(np.log10)
# ```

# %%
le = read("life_expectancy")[["Code", "Year", "Life expectancy at birth (historical)", "GDP per capita"]]
le.columns = ["cntry", "year", "life_expectancy", "gdppc"]
le = le.dropna()
le = le[le["year"] == 2018].reset_index(drop=True).copy()
le["log_gdppc"] = np.log10(le["gdppc"])
x_bar, y_bar = le["log_gdppc"].mean(), le["life_expectancy"].mean()
beta = ((le["log_gdppc"] * le["life_expectancy"] - y_bar * le["log_gdppc"]).sum()
        / (le["log_gdppc"] ** 2 - x_bar * le["log_gdppc"]).sum())
sec1_2_formulas = scalars(alpha_hat=y_bar - beta * x_bar, beta_hat=beta)
sec1_2 = sp.regress("life_expectancy ~ log_gdppc", data=le)
print(len(le), sec1_2_formulas)
sec1_2.summary()

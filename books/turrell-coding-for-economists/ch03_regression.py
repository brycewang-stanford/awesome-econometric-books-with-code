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
# # Chapter 3 — Regression
#
# Arthur Turrell, *Coding for Economists*,
# [Regression](https://aeturrell.github.io/coding-for-economists/econmt-regression.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# The book fits every model with **pyfixest**. Here `sp.regress` fits the
# models without fixed effects (formula transforms such as `C()`,
# `np.log()` and `np.power()` work there) and `sp.feols` the ones with
# absorbed fixed effects or instruments. StatsPAI 1.48.0's own `feols`
# kernel evaluates `C()`, `np.log()` and `I()` terms itself, so the
# cigarette models keep the book's formulas; `vcov="HC2"` is still handed
# to pyfixest, which is not installed here.
#
# | Example | Book (pyfixest) | Stata |
# |---|---|---|
# | `sec3_1`–`sec3_2` | `pf.feols("mass ~ height")` | `regress` |
# | `sec3_3_hc2` | `vcov="HC2"` | `regress, vce(hc2)` |
# | `sec3_4_crv1` | `vcov={"CRV1": "homeworld"}` | `regress, vce(cluster)` |
# | `sec3_5_twoway` | `vcov={"CRV1": "homeworld + species"}` | `reghdfe, noabsorb vce(cluster hw sp)` |
# | `sec3_6`–`sec3_12` | `C(cyl)`, `np.log`, `np.arcsinh`, powers, interactions | `regress` with factor variables |
# | `sec3_13_hdfe` | `y ~ exog_0 + exog_1 \| state_id + firm_id` | `reghdfe, absorb(state_id firm_id)` |
# | `sec3_14_sw*`, `sec3_15_csw*` | `sw()`, `csw()` | one `regress` each |
# | `sec3_16_iv` | `... \| year + state \| log(rprice) ~ taxs` | `ivreghdfe, absorb(year state)` |
# | `sec3_17_cigs_ols` | `... \| year + state` | `reghdfe, absorb(year state)` |
#
# Original code for this chapter:
# [`econmt-regression.ipynb`](original/econmt-regression.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import tc_data
from tcfit import coefs, model

# %% [markdown]
# ## Ordinary least squares
#
# Mass on height for the Star Wars characters (rows with a missing value
# dropped: 59 characters).

# %%
df = pd.read_csv(tc_data.path("starwars.csv"), index_col=0)
sec3_1_sw = sp.regress("mass ~ height", df)
sec3_1_sw.summary()

# %% [markdown]
# Without Jabba the Hutt, the outlier.

# %%
sec3_2_no_jabba = sp.regress("mass ~ height", df[~df["name"].str.contains("Jabba")])
sec3_2_no_jabba.params

# %% [markdown]
# ## Standard errors
#
# Heteroskedasticity-robust (HC2), clustered by home world, and clustered
# two ways by home world and species (on the rows where both are known).
# For the two-way case the book's pyfixest and StatsPAI apply the
# small-sample factor $G/(G-1)$ with the smaller number of clusters, as
# `reghdfe` does.

# %%
sec3_3_hc2 = sp.regress("mass ~ height", df, robust="hc2")
xf = df.dropna(subset=["homeworld", "mass", "height", "species"])
sec3_4_crv1 = sp.regress("mass ~ height", xf, cluster="homeworld")
sec3_5_twoway = sp.regress("mass ~ height", xf, cluster=["homeworld", "species"])
pd.DataFrame({"HC2": sec3_3_hc2.std_errors, "CRV1": sec3_4_crv1.std_errors,
              "two-way": sec3_5_twoway.std_errors})

# %% [markdown]
# ## Categorical regressors and transformations
#
# The `mtcars` data from LOST-STATS, with the number of cylinders as a
# category: with an intercept, and without one (a mean for each category).

# %%
mpg = pd.read_csv(tc_data.path("mtcars.csv"),
                  dtype={"model": str, "mpg": float, "hp": float, "disp": float, "cyl": "category"})
sec3_6_cyl = sp.regress("mpg ~ hp + C(cyl)", mpg)
sec3_7_cyl_nocons = sp.regress("mpg ~ hp + C(cyl) - 1", mpg)
sec3_7_cyl_nocons.params

# %% [markdown]
# Transformations inside the formula: logarithm, inverse hyperbolic sine,
# a square, an interaction with its main effects and an interaction alone.

# %%
sec3_8_log = sp.regress("mpg ~ np.log(hp)", mpg)
sec3_9_asinh = sp.regress("mpg ~ np.arcsinh(hp)", mpg)
sec3_10_poly = sp.regress("mpg ~ hp + np.power(hp, 2)", mpg)
sec3_11_inter = sp.regress("mpg ~ hp * disp", mpg)
sec3_12_only_inter = sp.regress("mpg ~ hp : disp", mpg)
sp.esttab([sec3_8_log, sec3_10_poly, sec3_11_inter])

# %% [markdown]
# ## Fixed effects
#
# One million simulated workers in 50 states and 200,000 firms, with state
# and firm effects (the book draws them without a seed; `tc_data.py` uses
# the book's usual seed 78557 so that Stata sees the same panel). Both
# effects absorbed; the standard errors clustered by state, pyfixest's
# default with fixed effects. Singletons are dropped, as `reghdfe` does.

# %%
sim = pd.read_csv(tc_data.path("hdfe_sim.csv"))
sec3_13_hdfe = sp.feols("y ~ exog_0 + exog_1 | state_id + firm_id", sim, cluster="state_id")
sec3_13_hdfe.summary()

# %% [markdown]
# ## Stepwise specifications
#
# `sw()` fits one model per regressor, `csw()` adds them cumulatively
# (iris, with sepal length as $y$).

# %%
iris = tc_data.load("iris")
iris.columns = ["y", "x1", "x2", "x3", "species", "id"]
sec3_14_sw1, sec3_14_sw2, sec3_14_sw3 = sp.feols("y ~ sw(x1, x2, x3)", iris)
sec3_15_csw1, sec3_15_csw2, sec3_15_csw3 = sp.feols("y ~ csw(x1, x2, x3)", iris)
sp.esttab([sec3_15_csw1, sec3_15_csw2, sec3_15_csw3])

# %% [markdown]
# ## Instrumental variables
#
# Cigarette demand across US states in 1985 and 1995: log packs per
# capita on the log real price, instrumented by the sales tax, with log
# real income, state and year effects. The book clusters by year, which
# has two values. With year effects absorbed, the residuals and the
# demeaned regressors (or instruments) sum to zero within each year, so
# each cluster's score is zero and the clustered standard errors are zero
# up to rounding (StatsPAI and Stata both print numbers of order
# $10^{-15}$). Only the coefficients are compared.

# %%
dfiv = pd.read_csv(tc_data.path("CigarettesSW.csv"),
                   dtype={"state": "category", "year": "category"}).assign(
    rprice=lambda x: x["price"] / x["cpi"],
    rincome=lambda x: x["income"] / x["population"] / x["cpi"],
)
logs = {"np.log(rprice)": "lrprice", "np.log(rincome)": "lrincome"}  # the Stata names
res_iv = sp.feols("np.log(packs) ~ np.log(rincome) | year + state | np.log(rprice) ~ taxs", dfiv,
                  cluster="year")
sec3_16_iv = coefs(res_iv.params.rename(logs)[["lrprice", "lrincome"]], res_iv.nobs)
res_iv.summary()

# %%
res_ols = sp.feols("np.log(packs) ~ np.log(rprice) + np.log(rincome) | year + state", dfiv, cluster="year")
sec3_17_cigs_ols = coefs(res_ols.params.rename(logs), res_ols.nobs)
pd.DataFrame({"IV": res_iv.params, "OLS": res_ols.params,
              "IV se": res_iv.std_errors, "OLS se": res_ols.std_errors})

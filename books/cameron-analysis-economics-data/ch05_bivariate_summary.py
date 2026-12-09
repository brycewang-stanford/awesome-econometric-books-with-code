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
# # Chapter 5 — Bivariate data summary
#
# Cameron, *Analysis of Economics Data* (2022), Chapter 5, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI): house price and
# size in Davis, California: summary statistics, a two-way table, covariance
# and correlation, the regression of price on size, prediction, the reverse
# regression, a small worked example, and a local linear fit. The Stata
# reference run is [`stata/ch05.do`](stata/ch05.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `summarize x, detail`, `mean x` | `sp.sumstats(..., percentile_method="stata")`, `sp.ci(d, ["x"])` |
# | `tabulate r c, row expected` | `sp.tab(d, "r", "c")` (counts and Pearson χ²) |
# | `correlate x y, covariance` | `sp.pwcorr` / pandas `cov` |
# | `regress price size` | `sp.regress("price ~ size", data=d)` |
# | `regress price` | `sp.regress("price ~ 1", data=d)` |
# | `predict yhat` | `m.predict(d)` |
# | `lpoly price size, degree(1) bw(300)` | `sp.lpoly(d, "price", "size", degree=1, kernel="epanechnikov", bandwidth=√5·300)` |
# | `lowess price size` | `sp.lowess(d, "price", "size")` (Stata's convention, bandwidth 0.8) |
#
# The numbers are the book's (Table 5.5: slope 73.77 with standard error
# 11.17, intercept 115,017, R² 0.6175).
#
# **Not covered.** The scatter plots are not redrawn. The do-file's
# `generate double resid = y - yhat` refers to a variable `y` the house data
# do not have; the residual here is `price - yhat`.
#
# Original code for this chapter: [`aed_ch05.do`](original/stata/aed_ch05.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from aed_data import read
from aedfit import detail, fitstats, mean_ci, scalars, summ, vec

# %% [markdown]
# ## 5.1 House price and size: Tables 5.1 and 5.2

# %%
house = read("house")
sec5_1_summ = summ(house, ["price", "size", "bedrooms", "bathrooms", "lotsize", "age", "monthsold", "list"])
sec5_1_price = scalars(**detail(house, "price"))
sec5_1_size = scalars(**detail(house, "size"))
sec5_1_meanprice = mean_ci(sp.ci(house, ["price"], stat="means"), "price")
sec5_1_meansize = mean_ci(sp.ci(house, ["size"], stat="means"), "size")
print(house.sort_values("price"))

# %% [markdown]
# ## 5.2 Two-way tabulation: Tables 5.3 and 5.4
#
# Price ranges (below and above $250,000) against size ranges (below 1,800,
# 1,800–2,399, 2,400 and more square feet), with the Pearson χ² test of
# independence.

# %%
house["pricerange"] = np.where(house["price"] <= 249999, 1, 2)
house["sizerange"] = np.select([house["size"] <= 1799, house["size"] <= 2399], [1, 2], 3)
print(sp.tab(house, "pricerange", "sizerange", output="text"))
cross = sp.tab(house, "pricerange", "sizerange", output="dataframe", test=False)
counts = cross.drop(index="Total", columns="Total").to_numpy(float)
sec5_2_tab = vec(counts[counts > 0])
expected = counts.sum(1, keepdims=True) * counts.sum(0, keepdims=True) / counts.sum()
print("expected frequencies:\n", expected.round(2))
chi2 = ((counts - expected) ** 2 / expected).sum()
sec5_2_chi2 = scalars(chi2=chi2)

# %% [markdown]
# ## 5.4 Covariance and correlation

# %%
cov = house[["price", "size"]].cov()
corr = sp.pwcorr(house, ["price", "size"], output="dataframe", stars=False)
print(corr)
sec5_4_cov = scalars(var_price=cov.loc["price", "price"], cov=cov.loc["price", "size"],
                     var_size=cov.loc["size", "size"], corr=corr.loc["price", "size"])

# %% [markdown]
# ## 5.5–5.7 Regression of price on size (Table 5.5)

# %%
sec5_5_reg = sp.regress("price ~ size", data=house)
print(sec5_5_reg.summary())
sec5_5_fit = fitstats(sec5_5_reg)

# %%
# Stata: regress price   (the intercept-only regression is the sample mean)
sec5_5_mean = sp.regress("price ~ 1", data=house)

# %% [markdown]
# ## 5.8 Prediction

# %%
m = sec5_5_reg
yhat = np.asarray(m.predict(house), float)
house["yhat"] = yhat
house["resid"] = house["price"] - yhat
sec5_8_pred2000 = scalars(yhat=float(np.asarray(m.predict(pd.DataFrame({"size": [2000]})))[0]))
sec5_8_summ = summ(house, ["price", "yhat"])
# the residuals average to zero (1e-11 here, exactly 0 in Stata): compare their spread
r = house["resid"]
sec5_8_resid = scalars(sd=r.std(), min=r.min(), max=r.max())

# %% [markdown]
# ## 5.10 Causation: the reverse regression

# %%
sec5_10_reverse = sp.regress("size ~ price", data=house)

# %% [markdown]
# ## 5.11 Regression computation: five observations

# %%
art = pd.DataFrame({"x": [1, 2, 3, 4, 5.0], "y": [1, 2, 2, 2, 3.0]})
sec5_11_reg = sp.regress("y ~ x", data=art)
sec5_11_fit = fitstats(sec5_11_reg)
sec5_11_r = scalars(corr=art["y"].corr(art["x"]))

# %% [markdown]
# ## 5.12 Nonparametric regression (Figure 5.7)
#
# Local linear regression of price on size with bandwidth 300 and Stata's
# default kernel (`epanechnikov`, written as `epan2` with bandwidth √5·300),
# evaluated at the 29 house sizes. At the largest size (3,300 square feet) only
# that house is inside the window and the local line is not defined (missing in
# both); the other 28 points are compared.

# %%
grid = np.sort(house["size"].to_numpy(float))
lp = sp.lpoly(house, "price", "size", degree=1, kernel="epanechnikov", bandwidth=np.sqrt(5) * 300,
              grid=grid, ci=False)
fitted = np.asarray(lp.fitted, float)
sec5_12_lpoly = vec(fitted[~np.isnan(fitted)])

# %% [markdown]
# Lowess with Stata's default bandwidth 0.8 (`lowess price size`), the
# third line of Figure 5.7, at each of the 29 houses in order of size.
# Lowess fits on neighbourhoods of a fixed number of points, so where
# several houses have the same size the fit depends on their order; both
# programs sort by size, then price.

# %%
by_size = house.sort_values(["size", "price"])
sec5_12_lowess = vec(sp.lowess(by_size, "price", "size").fitted)

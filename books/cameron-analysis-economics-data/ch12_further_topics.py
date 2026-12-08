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
# # Chapter 12 — Further topics in multiple regression
#
# Cameron, *Analysis of Economics Data* (2022), Chapter 12, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
# heteroskedasticity-robust standard errors, autocorrelation and
# Newey–West (HAC) standard errors for the mean of GDP growth, the
# prediction of a conditional mean and of an actual value with their
# standard errors, and a first look at Bayesian regression. The Stata
# reference run is [`stata/ch12.do`](stata/ch12.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `regress ..., vce(robust)` | `sp.regress(..., robust="hc1")` |
# | `regress growth`, `mean growth` | `sp.regress("growth ~ 1", data=d)`, `sp.ci(d, ["growth"])` |
# | `pwcorr growth l.growth ...`, `corrgram growth, lag(10)` | `sp.corrgram(d, "growth", lags=10)` |
# | `newey growth, lag(5)` | `sp.regress("growth ~ 1", data=d, robust="newey", hac_lags=5)` |
# | `lincom _cons + size*2000` | `sp.lincom(m, "Intercept + 2000*size")` |
# | `bayes, rseed(10101): regress price size` | `sp.bayes_regress("price ~ size", data=d, prior_var=10000, sigma2_prior=(0.02, 0.02), burnin=2500)` |
#
# The numbers are the book's (mean growth 1.990 with standard error 0.140,
# Newey–West with 5 lags 0.226; predicted price of a 2,000 square foot
# house 262,559 with standard error 6,349 for the conditional mean and
# 24,385 for the actual value).
#
# **Bayesian regression.** Stata's `bayes: regress` puts normal(0, 10000)
# priors on the coefficients and igamma(0.01, 0.01) on σ²; in
# `sp.bayes_regress` the same priors are `prior_var=10000` and
# `sigma2_prior=(0.02, 0.02)` (σ² ~ IG(α₀/2, δ₀/2)). Both run 2,500
# burn-in and 10,000 kept draws, Stata with adaptive Metropolis–Hastings,
# StatsPAI with Gibbs sampling, so the posterior means are compared within
# Monte Carlo error (🎲).
#
# **Not covered.** The figures.
#
# Original code for this chapter: [`aed_ch12.do`](original/stata/aed_ch12.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from aed_data import read
from aedfit import cg, lc, mean_ci, scalars

X = ["size", "bedrooms", "bathrooms", "lotsize", "age", "monthsold"]
house = read("house")

# %% [markdown]
# ## 12.1 Robust standard errors for the multiple regression

# %%
sec12_1_robust = sp.regress("price ~ " + " + ".join(X), data=house, robust="hc1")
print(sec12_1_robust.summary())

# %% [markdown]
# ## 12.1 Autocorrelation: the mean of quarterly GDP growth
#
# Growth is autocorrelated, so the default standard error of the mean
# understates its precision; Newey–West with 0 lags is the
# heteroskedasticity-robust standard error.

# %%
gdp = read("realgdppc").sort_values("quarter").reset_index(drop=True)
sec12_1_mean = mean_ci(sp.ci(gdp, ["growth"], stat="means"), "growth")
sec12_1_growth = sp.regress("growth ~ 1", data=gdp)
g = gdp["growth"].astype(float)
sec12_1_lag1 = scalars(corr=g.corr(g.shift(1)))
sec12_1_pwcorr = scalars(**{f"l{k}": g.corr(g.shift(k)) for k in range(1, 6)})
sec12_1_corrgram = cg(sp.corrgram(gdp, "growth", lags=10))
print(sp.corrgram(gdp, "growth", lags=10).round(3))
sec12_1_newey0 = sp.regress("growth ~ 1", data=gdp, robust="newey", hac_lags=0)
sec12_1_newey5 = sp.regress("growth ~ 1", data=gdp, robust="newey", hac_lags=5)
print(sp.regtable(sec12_1_growth, sec12_1_newey0, sec12_1_newey5))

# %% [markdown]
# ## 12.2 Prediction: bivariate regression
#
# The conditional mean of price at size = 2,000 and its standard error, and
# the standard error for the actual value, s_e √(1 + 1/n + (x − x̄)²/Σ(x − x̄)²).

# %%
m = sp.regress("price ~ size", data=house)
cm = sp.lincom(m, "Intercept + 2000*size")
sec12_2_cm = lc(cm)
n = m.nobs
s_e = np.sqrt(m.data_info["rss"] / m.df_resid)
x = house["size"].astype(float)
sxx = ((x - x.mean()) ** 2).sum()
s_f = s_e * np.sqrt(1 + 1 / n + (2000 - x.mean()) ** 2 / sxx)
tcrit = stats.t.ppf(0.975, n - 2)
sec12_2_forecast = scalars(s_cm=cm["se"], s_f=s_f, lb=cm["estimate"] - tcrit * s_f,
                           ub=cm["estimate"] + tcrit * s_f)
print(f"conditional mean {cm['estimate']:.2f} (se {cm['se']:.2f}); actual value se {s_f:.2f}")

# %% [markdown]
# ## 12.2 Prediction: multiple regression, default and robust

# %%
expr = "Intercept + 2000*size + 4*bedrooms + 2*bathrooms + 2*lotsize + 40*age + 6*monthsold"
mm = sp.regress("price ~ " + " + ".join(X), data=house)
cm = sp.lincom(mm, expr)
sec12_2_cm_mult = lc(cm)
s_e = np.sqrt(mm.data_info["rss"] / mm.df_resid)
s_f = np.sqrt(s_e ** 2 + cm["se"] ** 2)
tcrit = stats.t.ppf(0.975, mm.df_resid)
sec12_2_forecast_mult = scalars(s_f=s_f, lb=cm["estimate"] - tcrit * s_f, ub=cm["estimate"] + tcrit * s_f)
cmr = sp.lincom(sp.regress("price ~ " + " + ".join(X), data=house, robust="hc1"), expr)
sec12_2_cm_mult_rob = lc(cmr)
sec12_2_forecast_mult_rob = scalars(s_f=np.sqrt(s_e ** 2 + cmr["se"] ** 2))

# %% [markdown]
# ## 12.8 Bayesian methods
#
# With price in thousands of dollars the normal(0, 10000) prior is
# uninformative and the posterior means are close to OLS; with price in
# dollars the same prior is informative and pulls the intercept to zero.

# %%
house["pricenew"] = house["price"] / 1000
sec12_8_bayes_k = sp.bayes_regress("pricenew ~ size", data=house, prior_var=10000, sigma2_prior=(0.02, 0.02),
                                   draws=10000, burnin=2500, seed=10101)
sec12_8_bayes = sp.bayes_regress("price ~ size", data=house, prior_var=10000, sigma2_prior=(0.02, 0.02),
                                 draws=10000, burnin=2500, seed=10101)
print(sec12_8_bayes_k.summary())
print(sec12_8_bayes.params)

PARITY_MCMC = {"sec12_8_bayes_k": True, "sec12_8_bayes": True}

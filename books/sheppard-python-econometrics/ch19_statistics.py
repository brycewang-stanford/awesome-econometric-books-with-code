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
# # Chapter 19 — Probability and statistics functions
#
# Sheppard, *Introduction to Python for Econometrics, Statistics and Data
# Analysis*, 5th ed. (2021), §19.1, 19.3 and 19.4, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch19.do`](stata/ch19.do).
#
# | Notes (NumPy/SciPy) | StatsPAI | Stata |
# |---|---|---|
# | `mean`, `median`, `var`, `stats.skew`, `stats.kurtosis` | `sp.sumstats(stats=["mean", "median", "variance", "skewness", "kurtosis"])` | `summarize, detail` |
# | `stats.pearsonr(x, y)` | `sp.pwcorr` (the p-value is that of the slope in `sp.regress`) | `correlate`, `regress` |
# | `stats.spearmanr(x, y)` | `sp.spearman` | `spearman` |
# | `stats.kendalltau(x, y)` | `sp.ktau` | `ktau` |
# | `stats.linregress(x, y)` | `sp.regress("y ~ x")` | `regress` |
# | `stats.kstest(x, 'norm')`, `kstest(x, 'gamma', (2,))` | `sp.ksmirnov(cdf=...)` | `ksmirnov x = normal(x)`, `ksmirnov g = gammap(2, g)` |
#
# The notes draw their data with `randn` and no seed, so their printed
# numbers cannot be reproduced. Here the draws come from NumPy's
# `default_rng` with a fixed seed (`pye_data.draws_ch19()`): 1,000 standard
# normals for the moments, ten pairs (x, y = x + noise) for the
# correlations and the regression, and a 10 × 3 standard normal matrix for
# Spearman's rank correlation; the do-file reads the same numbers.
#
# Stata's `summarize` reports the unbiased variance; `numpy.var` divides by
# n. `stats.skew` and `stats.kurtosis(fisher=False)` are the moment ratios
# m₃/m₂^1.5 and m₄/m₂² that `summarize, detail` reports. `kendalltau`
# returns τ_b with an exact p-value for these ten pairs, Stata's `ktau` (and
# `sp.ktau`) the normal approximation with a continuity correction.
# `spearmanr` and `sp.spearman` take the p-value from the t distribution,
# Stata's `r(p_tdist)`; Stata 18 prints `r(p)`, from a beta distribution
# fitted to four moments (0.5504 here, against 0.5563).
# `stats.kstest` gives the exact p-value of the one-sample
# Kolmogorov-Smirnov statistic for n = 100; Stata's `ksmirnov` and
# `sp.ksmirnov` give the large-sample one (`sp.ksmirnov(exact=True)` adds the
# exact p-value, printed beside it).
#
# **Not covered.**
# * §19.2, the distribution objects of `scipy.stats` (pdf, cdf, ppf,
#   moments of the gamma distribution) and `gamma.fit`: no StatsPAI
#   counterpart (functions of distributions, maximum likelihood fits of a
#   univariate distribution).
# * `histogram`, `stats.mode`, `corrcoef` of a whole matrix: NumPy
#   bookkeeping.
#
# Original code for this chapter:
# [`probability_and_statistics_functions_basic.py`](original/code_from_notes/probability_and_statistics_functions_basic.py)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from pye_data import draws_ch19
from pyefit import scalars

d = draws_ch19()
pairs = d[["x10", "y10"]].dropna()
z = d[["z1", "z2", "z3"]].dropna()

# %% [markdown]
# ## 19.1 and 19.3 — Mean, median, variance, skewness and kurtosis of 1,000 standard normals
#
# ```python
# x = randn(1000)
# moment(x,2) - moment(x,1)**2
# var(x)
# skew(x)
# kurtosis(x)
# kurtosis(x, fisher=False)
# ```

# %%
s = sp.sumstats(d, vars=["x"], stats=["n", "mean", "median", "variance", "skewness", "kurtosis"],
                output="numeric").loc["x"]
n = s["N"]
sec19_3_moments = scalars(n=n, mean=s["Mean"], median=s["Median"], variance=s["Variance"],
                          skewness=s["Skewness"], kurtosis=s["Kurtosis"])
print(f"numpy var (divisor n) = {s['Variance'] * (n - 1) / n:.6f}; excess kurtosis = {s['Kurtosis'] - 3:.6f}")
s

# %% [markdown]
# ## 19.3 — Pearson's correlation and its p-value
#
# ```python
# x = randn(10)
# y = x + randn(10)
# corr, pval = pearsonr(x, y)
# ```

# %%
rho = sp.pwcorr(pairs, output="dataframe").loc["x10", "y10"]
slope = sp.regress("y10 ~ x10", data=pairs)
sec19_3_pearson = scalars(corr=rho, p=slope.pvalues["x10"])
sec19_3_pearson

# %% [markdown]
# ## 19.3 — Spearman's rank correlation
#
# ```python
# x = randn(10,3)
# rho, pval = spearmanr(x[:,1],x[:,2])
# ```

# %%
sp_rho = sp.spearman(z, "z2", "z3")
sec19_3_spearman = scalars(corr=sp_rho.statistic, p=sp_rho.pvalue)
sp_rho

# %% [markdown]
# ## 19.3 — Kendall's τ
#
# ```python
# tau, pval = kendalltau(x,y)
# ```

# %%
kt = sp.ktau(pairs, "x10", "y10")
sec19_3_kendall = scalars(tau_a=kt.estimates["tau_a"], tau_b=kt.statistic, score=kt.estimates["score"],
                          se_score=kt.estimates["se_score"], p=kt.pvalue)
kt

# %% [markdown]
# ## 19.3 — `linregress`: slope, intercept, R² and the slope's p-value and standard error
#
# ```python
# slope, intercept, rvalue, pvalue, stderr = linregress(x,y)
# rsquare = rvalue**2
# ```

# %%
sec19_3_linregress = slope
sec19_3_linregress_fit = scalars(r2=slope.r2, p=slope.pvalues["x10"])
slope.summary()

# %% [markdown]
# ## 19.4 — One-sample Kolmogorov-Smirnov tests against the normal and the Gamma(2) distribution
#
# ```python
# x = randn(100)
# stat, pval = kstest(x, 'norm')
# x = gamma.rvs(2, size = 100)
# kstest(x, 'gamma', (2,)) # (2,) contains the shape parameter
# ```
#
# The one-sided rows are D⁺ (the sample's distribution function above the
# stated one) and D⁻ (below it, negative), as Stata prints them.

# %%
from scipy import stats

for name, col, cdf in [("normal", "x100", "normal"), ("gamma", "g100", stats.gamma(2))]:
    ks = sp.ksmirnov(d[[col]].dropna(), col, cdf=cdf, exact=True)
    tab = ks.table
    globals()[f"sec19_4_ks_{name}"] = scalars(
        D=tab.loc["combined", "D"], p=tab.loc["combined", "pvalue"],
        D_plus=tab.loc[col, "D"], p_plus=tab.loc[col, "pvalue"],
        D_minus=tab.loc["Cumulative", "D"], p_minus=tab.loc["Cumulative", "pvalue"])
    print(f"{name}: D = {ks.statistic:.6f}, large-sample p = {tab.loc['combined', 'pvalue']:.6f}, "
          f"exact p = {ks.estimates['p_exact']:.6f}")
sec19_4_ks_normal, sec19_4_ks_gamma

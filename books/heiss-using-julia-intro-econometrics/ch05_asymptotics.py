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
# # Chapter 5 — Multiple regression analysis: OLS asymptotics
#
# Heiss and Brunner, *Using Julia for Introductory Econometrics*,
# Chapter 5, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch05.do`](stata/ch05.do).
#
# Original code for this chapter: [`05/`](original/JlSource/05/)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from hj_data import data, save_draws
from hjfit import ols_slr, scalars

# %% [markdown]
# ## 5.1 Simulation exercises
#
# $y = 1 + 0.5x + u$ with $x \sim N(4, 1)$, 10,000 replications of $n = 100$,
# and four kinds of error: standard normal, standardized $\chi^2_1$
# (skewed), standard normal with `x` drawn anew in each replication, and
# uniform on $(-\sqrt 3, \sqrt 3)$. The book plots the density of the slope
# estimates; the numbers compared with Stata are the mean and variance of
# the 10,000 slopes. The draws use the book's seed with NumPy's generator
# (so the numbers differ slightly from the book's Julia draws), in the
# book's order, and are saved for the Stata run; each replication is a simple regression,
# computed in closed form (`ols_slr`, identical to `sp.regress`).
#
# ### `Sim-Asy-OLS-norm.jl`, `Sim-Asy-OLS-chisq.jl`, `Sim-Asy-OLS-uncond.jl`, `Sim-Asy-OLS-unif.jl`

# %%
n, r, beta0, beta1, sx, ex = 100, 10000, 1, 0.5, 1, 4


def simulate(kind):
    np.random.seed(12345)
    X = np.empty((r, n))
    U = np.empty((r, n))
    if kind != "uncond":
        X[:] = stats.norm.rvs(ex, sx, size=n)
    for i in range(r):
        if kind == "norm":
            U[i] = stats.norm.rvs(0, 1, size=n)
        elif kind == "chisq":
            U[i] = (stats.chi2.rvs(1, size=n) - 1) / np.sqrt(2)
        elif kind == "uncond":
            X[i] = stats.norm.rvs(ex, sx, size=n)
            U[i] = stats.norm.rvs(0, 1, size=n)
        else:
            U[i] = np.random.uniform(-np.sqrt(3), np.sqrt(3), n)
    save_draws(f"ch05_{kind}", X, U)
    b0, b1 = ols_slr(beta0 + beta1 * X + U, X)
    return b1


b1 = {kind: simulate(kind) for kind in ["norm", "chisq", "uncond", "unif"]}
sec5_1_sim_norm = scalars(b1_mean=b1["norm"].mean(), b1_var=b1["norm"].var(ddof=1))
sec5_2_sim_chisq = scalars(b1_mean=b1["chisq"].mean(), b1_var=b1["chisq"].var(ddof=1))
sec5_3_sim_uncond = scalars(b1_mean=b1["uncond"].mean(), b1_var=b1["uncond"].var(ddof=1))
sec5_4_sim_unif = scalars(b1_mean=b1["unif"].mean(), b1_var=b1["unif"].var(ddof=1))
print(pd.DataFrame({k: [v.mean(), v.var(ddof=1)] for k, v in b1.items()}, index=["mean", "var"]))

# %% [markdown]
# ### `Sim-Asy-OLS-norm-fig.jl`, `Sim-Asy-OLS-chisq-fig.jl`, `Sim-Asy-OLS-uncond-fig.jl`
#
# The book's figures: the density of the slope estimates for $n = 5, 10,
# 100, 1000$ against the normal density with the conditional standard
# error. Plots only.

# %%
x_range = np.linspace(-4, 4, num=100)
plt.plot(x_range, stats.norm.pdf(x_range), linestyle="--", color="black", label="standard normal")
plt.plot(x_range, stats.chi2.pdf(x_range * np.sqrt(2) + 1, 1) * np.sqrt(2), color="black",
         label="standardized chi squared[1]")
plt.ylim(0, 1)
plt.legend()
plt.show()

fig, ax = plt.subplots(3, 4, figsize=(14, 9))
for row, kind in zip(ax, ["norm", "chisq", "uncond"]):
    np.random.seed(12345678 if kind == "uncond" else 12345)
    for a, j in zip(row, [5, 10, 100, 1000]):
        b1j = np.empty(r)
        if kind != "uncond":
            x = stats.norm.rvs(ex, sx, size=j)
        for i in range(r):
            if kind == "uncond":
                x = stats.norm.rvs(ex, sx, size=j)
            u = (stats.norm.rvs(0, 1, size=j) if kind != "chisq"
                 else (stats.chi2.rvs(1, size=j) - 1) / np.sqrt(2))
            xd = x - x.mean()
            b1j[i] = (xd * (beta0 + beta1 * x + u)).sum() / (xd ** 2).sum()
        X = np.column_stack([np.ones(j), x])
        se = np.sqrt(np.diagonal(sx * np.linalg.inv(X.T @ X)))
        xr = np.linspace(b1j.min(), b1j.max())
        a.plot(xr, stats.gaussian_kde(b1j)(xr), color="black")
        a.plot(xr, stats.norm.pdf(xr, beta1, se[1]), linestyle="--", color="black")
        a.set_title(f"{kind}, n = {j}")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## 5.2 LM test
#
# ### `Example-5-3.jl` — economic model of crime
#
# The LM statistic: regress the residuals of the restricted model on all
# regressors; $LM = nR^2 \sim \chi^2_2$. Then the F test of the same
# restrictions.
#
# Stata: `regress narr86 pcnv ptime86 qemp86`, `predict utilde, residuals`,
# `regress utilde pcnv ptime86 qemp86 avgsen tottime`, then
# `regress narr86 pcnv ptime86 qemp86 avgsen tottime`, `test avgsen tottime`.

# %%
crime1 = data("crime1")
fit_r = sp.regress("narr86 ~ pcnv + ptime86 + qemp86", data=crime1)
crime1["utilde"] = fit_r.residuals()
fit_LM = sp.regress("utilde ~ pcnv + ptime86 + qemp86 + avgsen + tottime", data=crime1)
LM = fit_LM.r2 * fit_LM.nobs
ex5_3_lm = scalars(r2_r=fit_r.r2, r2_LM=fit_LM.r2, LM=LM, cv=stats.chi2.ppf(1 - 0.10, 2),
                   pval=1 - stats.chi2.cdf(LM, 2))
print(ex5_3_lm.params)

ex5_3 = sp.regress("narr86 ~ pcnv + ptime86 + qemp86 + avgsen + tottime", data=crime1)
ex5_3_f = sp.test(ex5_3, ["avgsen = 0", "tottime = 0"])
ex5_3_fpval = ex5_3_f["pvalue"]
print(ex5_3_f)

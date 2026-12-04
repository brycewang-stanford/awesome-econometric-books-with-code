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
# # Chapter 1 — Ordinary Least Squares
#
# Adams, *Learning Microeconometrics with R*, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch01.do`](stata/ch01.do).
#
# **Random numbers.** The book draws with R's `set.seed(123456789)`. NumPy
# cannot reproduce R's generator, so every draw is made here once
# (`numpy.random.default_rng`, fixed seed) and written to the data cache;
# the do-file reads the same draws. The numbers therefore differ from the
# printed ones by sampling noise, but Python and Stata see identical data.
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `lm(y ~ x)` | `sp.regress("y ~ x", data=df)` | `regress y x` |
# | `solve(t(X)%*%X)%*%t(X)%*%y` | the same in NumPy | `mata: invsym(X'X)*X'y` |
# | bootstrap loop over `round(runif(N, 1, N))` | the same indices, `sp.regress` per sample | the same indices in Mata |
#
# Original code for this chapter:
# [`LMMwR.R`, lines 47–269](original/LMMwR.R#L47-L269)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from adm_data import read, sim
from admfit import bs_index, q7, scalars

rng = np.random.default_rng(123456789)

# %% [markdown]
# ## 1.2 Simulation of the causal effect
#
# R: `x <- runif(N); u <- rnorm(N); y <- a + b*x + u` with `N = 100`,
# `a = 2`, `b = 3`; then the "averaging" estimate
# `mean(y[x > 0.95]) - mean(y[x < 0.05])`.

# %%
N, a, b = 100, 2, 3
d = sim("ch01_sim", pd.DataFrame({"x": rng.uniform(size=N), "u": rng.normal(size=N)}))
d["y"] = a + b * d.x + d.u
x, u, y = d.x.to_numpy(), d.u.to_numpy(), d.y.to_numpy()

plt.scatter(x, y, s=10)
plt.plot([0, 1], [2, 5], color="k")
plt.show()

sec1_2_avg = scalars(diff=y[x > 0.95].mean() - y[x < 0.05].mean())
print(sec1_2_avg.params)

# %% [markdown]
# ## 1.3 Matrix algebra of the OLS model
#
# R: the algebraic estimator `(mean(y) - 2)/mean(x)`, the matrix estimator
# $\hat\beta = (X'X)^{-1}X'y$, and the error term $(X'X)^{-1}X'u$.

# %%
X = np.column_stack([np.ones(N), x])
beta_hat = np.linalg.solve(X.T @ X, X.T @ y)
bias = np.linalg.solve(X.T @ X, X.T @ u)
sec1_3_algebra = scalars(b_hat=(y.mean() - 2) / x.mean(), a_mat=beta_hat[0], b_mat=beta_hat[1],
                         a_err=bias[0], b_err=bias[1])
print(sec1_3_algebra.params)

# %% [markdown]
# ## 1.4 Least squares
#
# R: `optimize()` of the sum of squares in $b$ with $a = 2$ fixed (its
# minimum has the closed form `(mean(x*y) - 2*mean(x))/mean(x*x)`, which the
# book also prints), and `lm(y ~ x)`.

# %%
sec1_4_ls = scalars(b=((x * y).mean() - 2 * x.mean()) / (x * x).mean())
sec1_4_lm = sp.regress("y ~ x", data=d)
print(sec1_4_lm.summary())

# %% [markdown]
# ## 1.5 Measuring uncertainty
#
# R: 1,000 simulated samples of 100 with `u ~ N(0, 2^2)`; the table of the
# estimates (`summary(sim_res)`: min, quartiles, mean, max). Then 1,000
# bootstrap samples of `data1`, the rows drawn with
# `round(runif(N, min=1, max=N))`: mean, standard deviation, and 2.5% and
# 97.5% quantiles (R's type 7).

# %%
K = 1000
xs = rng.uniform(size=(K, N))
us = rng.normal(0, 2, size=(K, N))
sim("ch01_mc_x", pd.DataFrame(xs.T, columns=[f"x{k}" for k in range(1, K + 1)]))
sim("ch01_mc_u", pd.DataFrame(us.T, columns=[f"u{k}" for k in range(1, K + 1)]))
sim_res = np.empty((K, 2))
for k in range(K):
    dk = pd.DataFrame({"x": xs[k], "y": a + b * xs[k] + us[k]})
    sim_res[k] = sp.regress("y ~ x", data=dk).params.to_numpy()


def summary_row(v):
    return dict(min=v.min(), q1=q7(v, .25), med=q7(v, .5), mean=v.mean(), q3=q7(v, .75), max=v.max())


sec1_5_sim_a = scalars(**summary_row(sim_res[:, 0]))
sec1_5_sim_b = scalars(**summary_row(sim_res[:, 1]))
print(pd.DataFrame({"Est of a": sec1_5_sim_a.params, "Est of b": sec1_5_sim_b.params}))

idx = bs_index(rng, N, K)
sim("ch01_bs", pd.DataFrame(idx.T, columns=[f"i{k}" for k in range(1, K + 1)]))
bs_mat = np.empty((K, 2))
for k in range(K):
    bs_mat[k] = sp.regress("y ~ x", data=d.iloc[idx[k] - 1]).params.to_numpy()
sec1_5_bs = scalars(mean_a=bs_mat[:, 0].mean(), mean_b=bs_mat[:, 1].mean(),
                    sd_a=bs_mat[:, 0].std(ddof=1), sd_b=bs_mat[:, 1].std(ddof=1),
                    lo_a=q7(bs_mat[:, 0], .025), hi_a=q7(bs_mat[:, 0], .975),
                    lo_b=q7(bs_mat[:, 1], .025), hi_b=q7(bs_mat[:, 1], .975))
print(sec1_5_bs.params)

# %% [markdown]
# ## 1.6 Returns to schooling
#
# R: Card's NLSM extract (`nls.csv`), the rows with a log wage in 1976,
# `lm(lwage76 ~ ed76)`, and the implied percentage return,
# `exp(log(mean(wage76)) + b)/mean(wage76)`.

# %%
nls = read("nls.csv", na_values=".")
x1 = nls[nls.lwage76.notna()].copy()
sec1_6_lm = sp.regress("lwage76 ~ ed76", data=x1)
print(sec1_6_lm.summary())
sec1_6_return = scalars(ratio=np.exp(np.log(x1.wage76.mean()) + sec1_6_lm.params["ed76"]) / x1.wage76.mean())
print(sec1_6_return.params)

plt.scatter(x1.ed76, x1.lwage76, s=4)
g = np.array([0, 18])
plt.plot(g, sec1_6_lm.params.iloc[0] + sec1_6_lm.params.iloc[1] * g, lw=3, color="k")
plt.xlabel("Years of Education")
plt.ylabel("Log Wages (1976)")
plt.show()

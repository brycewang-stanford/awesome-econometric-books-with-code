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
# # Chapter 2 — Random Variables
#
# Hansen, *Probability and Statistics for Economists*, Chapter 2: the
# distribution of education and of hourly wages in the March 2009 CPS
# (all 50,742 wage earners). The numbers are those behind Figures 2.2 and
# 2.4–2.8 (programs `figure2_2.R` … `figure2_8.R`); the do-file
# [`stata/ch02.do`](stata/ch02.do) computes them in Stata. Each example is
# named after its figure.
#
# Original code for this chapter: the figure programs
# [`figure2_*.R`](original/) ([sources and licence](original/README.md)).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from hps_data import cps
from hpsfit import scalars, series

warnings.filterwarnings("ignore")

d = cps()
print(len(d))

# %% [markdown]
# ## Figure 2.2 — Probability mass function of education
#
# ```r
# y <- c(8,9,10,11,12,13,14,16,18,20)
# p[1] <- mean(education <= y[1]); p[i] <- mean(education == y[i])
# ```
# ```stata
# gen byte e8 = education <= 8
# summarize e8 e9 ...
# ```
# The probabilities are means of indicators, from `sp.sumstats`.

# %%
levels = [8, 9, 10, 11, 12, 13, 14, 16, 18, 20]
ind = pd.DataFrame({f"e{y}": (d.education <= 8) if y == 8 else (d.education == y) for y in levels}).astype(float)
pmf = sp.sumstats(ind, vars=list(ind.columns), output="numeric", stats=["mean"])["Mean"].to_numpy()
ex2_2_pmf = series(pmf, "p")
print(pd.Series(pmf, index=levels).round(4))

# %% [markdown]
# ## Figure 2.4 — Distribution function of education

# %%
ex2_4_cdf = series(np.cumsum(pmf), "F")
print(np.cumsum(pmf).round(4))

# %% [markdown]
# ## Figures 2.5 and 2.6 — Distribution function and quartiles of wages
#
# ```r
# hrwage <- dat[,5]/(dat[,6]*dat[,7]); F[i] <- mean(hrwage <= x[i])  # x = 0, 2, ..., 60
# q <- quantile(hrwage, c(.25,.5,.75))
# ```
# ```stata
# count if wage <= `x'
# ```
# Quartiles are R's default (type 7), `sp.sumstats(percentile_method="linear")`.

# %%
grid = np.arange(0, 61, 2)
F = np.array([(d.wage <= x).mean() for x in grid])
ex2_5_cdf = series(F, "F")
ex2_5_cdf10 = series([(d.wage <= y).mean() for y in (10, 20, 30, 40, 50)], "F")
q = sp.sumstats(d, vars=["wage"], output="numeric", stats=["p25", "median", "p75"],
                percentile_method="linear").loc["wage"]
ex2_6_quartiles = scalars(q25=q["P25"], q50=q["Median"], q75=q["P75"])
print(ex2_6_quartiles.params)

fig, ax = plt.subplots(figsize=(5, 3))
ax.step(grid, F, where="post")
ax.set_xlabel("hourly wage")
ax.set_ylabel("F(x)")
plt.show()

# %% [markdown]
# ## Figures 2.7 and 2.8 — Densities of wages and of log wages
#
# ```r
# den <- density(hrwage, from=0, to=100, adjust=2)
# den <- density(lnwage, from=0, to=6, adjust=2)
# ```
# R's `density()` uses a Gaussian kernel with bandwidth
# `adjust * bw.nrd0(x)` = 2 × 0.9 min(sd, IQR/1.34) n^(−1/5) and evaluates it
# on a grid by binning and FFT. `sp.kdensity` computes the exact kernel sums
# (its `bw_method="silverman"` is `bw.nrd0`); they are evaluated at chosen
# points and compared with Stata's `kdensity, kernel(gaussian) bwidth() at()`.

# %%
h_w = 2 * sp.kdensity(d, "wage", bw_method="silverman").bandwidth
h_l = 2 * sp.kdensity(d, "lwage", bw_method="silverman").bandwidth
xw = np.arange(0, 71, 5.0)
xl = np.arange(0, 6.01, 0.5)
fw = sp.kdensity(d, "wage", bandwidth=h_w, grid=xw).density
fl = sp.kdensity(d, "lwage", bandwidth=h_l, grid=xl).density
ex2_7_bw = scalars(h_wage=h_w, h_lwage=h_l)
ex2_7_density = series(fw, "f")
ex2_8_density = series(fl, "f")
print(ex2_7_bw.params)

fig, axes = plt.subplots(1, 2, figsize=(9, 3))
g = np.linspace(0, 70, 300)
axes[0].plot(g, sp.kdensity(d, "wage", bandwidth=h_w, grid=g).density)
axes[0].set_xlabel("hourly wage")
g = np.linspace(0, 6, 300)
axes[1].plot(g, sp.kdensity(d, "lwage", bandwidth=h_l, grid=g).density)
axes[1].set_xlabel("log hourly wage")
plt.show()

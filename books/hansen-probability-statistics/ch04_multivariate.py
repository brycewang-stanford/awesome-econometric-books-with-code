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
# # Chapter 4 — Multivariate Distributions
#
# Hansen, *Probability and Statistics for Economists*, Chapter 4: the joint
# distribution of wages and experience, and the distribution, mean and
# variance of wages conditional on education or experience, in the March
# 2009 CPS. The numbers are those behind Figures 4.3, 4.7, 4.8 and 4.10–4.12
# (`figure4_3.R` …); the do-file [`stata/ch04.do`](stata/ch04.do) computes
# them in Stata. The figures evaluate the functions on fine grids; the
# examples compare them on coarser grids of the same functions.
#
# Original code for this chapter: the figure programs
# [`figure4_*.R`](original/) ([sources and licence](original/README.md)).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from hps_data import cps
from hpsfit import est, scalars, series

warnings.filterwarnings("ignore")

d = cps()
wage, ex, ed = d.wage.to_numpy(), d.experience.to_numpy(), d.education.to_numpy()
n = len(d)
n6 = n ** (-1 / 6)
phi = lambda u: np.exp(-0.5 * u ** 2) / np.sqrt(2 * np.pi)

# %% [markdown]
# ## Figure 4.3 — Joint distribution function of wage and experience
#
# ```r
# F <- function(x, y) mean((wage <= x)*(ex <= y))
# ```

# %%
xs, ys = [10, 20, 30, 40, 50, 60], [0, 10, 20, 30, 40, 50]
Fxy = [((wage <= x) & (ex <= y)).mean() for x in xs for y in ys]
ex4_3_joint_cdf = series(Fxy, "F")
print(np.array(Fxy).reshape(6, 6).round(4))

# %% [markdown]
# ## Figure 4.7 — Joint density of wage and experience
#
# A bivariate Gaussian product-kernel estimate with bandwidths
# 1.1 sd(wage) n^(−1/6) and 1.5 sd(ex) n^(−1/6).

# %%
hw, he = 1.1 * wage.std(ddof=1) * n6, 1.5 * ex.std(ddof=1) * n6
fxy = [np.mean(phi((ex - y) / he) * phi((wage - x) / hw)) / hw / he for x in [10, 20, 30, 40] for y in [0, 10, 20, 30, 40]]
ex4_7_joint_density = series(fxy, "f")
ex4_7_bw = scalars(h_wage=hw, h_exp=he)
print(np.array(fxy).reshape(4, 5))

# %% [markdown]
# ## Figure 4.8 — Wage distribution and density given education
#
# Distribution functions for 12, 16, 18 and 20 years of education, and
# Gaussian kernel densities with bandwidth `adjust * bw.nrd0` (adjust 2.5, 2,
# 2 and 1, as in the program).

# %%
grid = np.arange(0, 81, 10.0)
pts = np.arange(5, 61, 5.0)
cdfs, dens = [], []
for e, adj in [(12, 2.5), (16, 2), (18, 2), (20, 1)]:
    w = wage[ed == e]
    cdfs += [(w <= x).mean() for x in grid]
    dw = d[d.education == e]
    h = adj * sp.kdensity(dw, "wage", bw_method="silverman").bandwidth  # adjust * bw.nrd0
    dens += list(sp.kdensity(dw, "wage", bandwidth=h, grid=pts).density)
ex4_8_cond_cdf = series(cdfs, "F")
ex4_8_cond_density = series(dens, "f")
fig, ax = plt.subplots(figsize=(5, 3))
g = np.linspace(0, 80, 300)
for e, adj in [(12, 2.5), (16, 2), (18, 2), (20, 1)]:
    dw = d[d.education == e]
    h = adj * sp.kdensity(dw, "wage", bw_method="silverman").bandwidth
    ax.plot(g, sp.kdensity(dw, "wage", bandwidth=h, grid=g).density, label=f"education = {e}")
ax.legend()
plt.show()

# %% [markdown]
# ## Figure 4.10 — Wage density given experience
#
# $\hat f(y \mid x) = \hat f(x, y)/\hat f(x)$ with bandwidths
# 0.9 sd(wage) n^(−1/6) and 1.5 sd(ex) n^(−1/6), at experience 0, 8 and 20.

# %%
hw2 = 0.9 * wage.std(ddof=1) * n6
fyx = []
for x in (0, 8, 20):
    k = phi((ex - x) / he)
    fyx += [np.mean(k * phi((wage - y) / hw2)) / hw2 / k.mean() for y in (10, 20, 30, 40)]
ex4_10_cond_density = series(fyx, "f")

# %% [markdown]
# ## Figures 4.11 and 4.12 — Conditional mean and variance of wages
#
# By education (8 or less, 9, …, 20 years): the group means are the
# coefficients of a regression on education dummies without a constant
# (`sp.regress`), against Stata's `regress wage ibn.edc, noconstant`; the
# group variances come from `sp.sumstats(by=)`. By experience: Nadaraya–
# Watson kernel estimates with bandwidths 2 sd(ex) n^(−1/6) (mean) and
# 4 sd(ex) n^(−1/6) (variance), at 0, 5, …, 50 years.

# %%
d["edc"] = np.where(d.education <= 8, 8, d.education)
means = sp.regress("wage ~ C(edc) - 1", data=d)
print(means.params.round(3))
ex4_11_means = means
v = sp.sumstats(d, vars=["wage"], by="edc", output="numeric", stats=["variance"])
print(v)
# one row per variable, one (group, statistic) column per group, groups in sorted order
ex4_12_vars = series(v.loc["wage"].to_numpy(), "v")

xe = np.arange(0, 51, 5.0)
hm, hv = 2 * ex.std(ddof=1) * n6, 4 * ex.std(ddof=1) * n6
m_nw, v_nw = [], []
for x in xe:
    k = phi((ex - x) / hm)
    m_nw.append(np.sum(k * wage) / np.sum(k))
    k = phi((ex - x) / hv)
    m1, m2 = np.sum(k * wage) / np.sum(k), np.sum(k * wage ** 2) / np.sum(k)
    v_nw.append(m2 - m1 ** 2)
ex4_11_nw = series(m_nw, "m")
ex4_12_nw = series(v_nw, "v")

fig, axes = plt.subplots(1, 2, figsize=(9, 3))
axes[0].plot(xe, m_nw)
axes[0].set_title("E[wage | experience]")
axes[1].plot(xe, v_nw)
axes[1].set_title("var[wage | experience]")
plt.show()

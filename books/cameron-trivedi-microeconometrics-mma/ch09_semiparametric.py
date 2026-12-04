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
# # Chapter 9 — Semiparametric Methods: kernel density and nonparametric regression
#
# Cameron and Trivedi, *Microeconometrics: Methods and Applications*
# (2005), Sections 9.2–9.5, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The authors'
# programs are `mma09p1np.do`, `mma09p2npmore.do` and `mma09p3kernels.do`;
# the Stata reference run is [`stata/ch09.do`](stata/ch09.do).
#
# The chapter is mostly figures. They are compared through their numbers:
# the densities and regression curves on fixed grids. The book smooths with
# Stata's `lowess` (and the user-written `knnreg` and `kernreg`); StatsPAI
# has no lowess or k-nearest-neighbour smoother, so the regressions are
# compared as local-constant (Nadaraya–Watson) and local-linear `lpoly` fits
# (`sp.lpoly`), which is what `kernreg` computes.
#
# Original code for this chapter: [`mma09p1np.do`](original/mma09p1np.do),
# [`mma09p2npmore.do`](original/mma09p2npmore.do) and
# [`mma09p3kernels.do`](original/mma09p3kernels.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mma_data import read
from mmafit import Fit, scalars, stata_pctile

names = "intnum persnum age educatn earnings hours sex married hwage lnhwage".split()
w = read("mma09p1np.asc", names=names)
print(w[["educatn", "hours", "hwage", "lnhwage"]].describe().T)

# %% [markdown]
# ## 9.2 Figures 9.1–9.3 — kernel density of the log hourly wage
#
# The bandwidth is Silverman's plug-in $1.3643\,\delta\, \min(s, IQR/1.349)\,
# N^{-1/5}$ with the kernel constant $\delta$ (1.7188 for the Epanechnikov,
# 0.7764 Gaussian, 2.0362 biweight, 1.3510 uniform). Stata's `epan2` is
# `sp.kdensity`'s `"epanechnikov"` (support $[-1, 1]$).

# %%
n = len(w)
sadj = min(w.lnhwage.std(ddof=1), (stata_pctile(w.lnhwage, 75) - stata_pctile(w.lnhwage, 25)) / 1.349)
bw = {"epan2": 1.3643 * 1.7188 * sadj / n ** 0.2, "gauss": 1.3643 * 0.7764 * sadj / n ** 0.2,
      "biweight": 1.3643 * 2.0362 * sadj / n ** 0.2, "rectangle": 0.5 * 1.3643 * 1.3510 * sadj / n ** 0.2}
sec9_2_bandwidths = scalars(sadj=sadj, **bw)
print(sec9_2_bandwidths.params.round(4))

grid = 0.25 * np.arange(1, 19)
specs = [("epanechnikov", bw["epan2"]), ("epanechnikov", 0.5 * bw["epan2"]), ("epanechnikov", 2 * bw["epan2"]),
         ("gaussian", bw["gauss"]), ("biweight", bw["biweight"]), ("uniform", bw["rectangle"])]
dens = {}
for j, (k, h) in enumerate(specs, start=1):
    kd = sp.kdensity(w, x="lnhwage", kernel=k, bandwidth=h, grid=grid)
    f = pd.Series(np.asarray(kd.density), index=[f"f{i}" for i in range(1, 19)])
    globals()[f"sec9_2_kdensity_{j}"] = Fit(f, pd.Series(0.0, index=f.index), n)
    dens[f"{k} h={h:.3f}"] = f.values
ax = pd.DataFrame(dens, index=grid).plot(title="Kernel density estimates of log hourly wage")

# %% [markdown]
# ## 9.4 — log wage on years of schooling
#
# Stata: `lpoly lnhwage educatn, degree(0|1) kernel(epan2) bwidth(3)`,
# evaluated at 8, 9, ..., 18 years.

# %%
eg = 7.0 + np.arange(1, 12)
for deg in (0, 1):
    lp = sp.lpoly(w, y="lnhwage", x="educatn", degree=deg, kernel="epanechnikov", bandwidth=3, grid=eg, ci=False)
    m = pd.Series(np.asarray(lp.fitted), index=[f"m{i}" for i in range(1, 12)])
    globals()[f"sec9_4_lpoly_deg{deg}"] = Fit(m, pd.Series(0.0, index=m.index))
print(pd.DataFrame({"local constant": sec9_4_lpoly_deg0.params.values,
                    "local linear": sec9_4_lpoly_deg1.params.values}, index=eg).round(4))

# %% [markdown]
# ## 9.4–9.5 — generated data: cubic regression, moving average and kernel regression
#
# $y = 150 + 6.5x - 0.15x^2 + 0.001x^3 + u$, $x = 1, \dots, 100$.

# %%
g = read("mma09p2npmore.asc", names=["y", "x"])
g["xsquared"], g["xcubed"] = g.x ** 2, g.x ** 3
sec9_4_cubic = sp.regress("y ~ x + xsquared + xcubed", data=g)

y = g.y.to_numpy()
ma5 = pd.Series(y).rolling(5, center=True).mean().to_numpy().copy()
ma5[0], ma5[1] = y[:3].mean(), y[:4].mean()
ma5[98], ma5[99] = y[-4:].mean(), y[-3:].mean()
sec9_4_ma5 = scalars(mean=ma5.mean(), sd=ma5.std(ddof=1), y1=ma5[0], y2=ma5[1], y50=ma5[49], y99=ma5[98],
                     y100=ma5[99])

xg = 10.0 * np.arange(1, 11)
for k, kname in [("rectangle", "uniform"), ("epan2", "epanechnikov")]:
    for deg in (0, 1):
        lp = sp.lpoly(g, y="y", x="x", degree=deg, kernel=kname, bandwidth=12, grid=xg, ci=False)
        m = pd.Series(np.asarray(lp.fitted), index=[f"m{i}" for i in range(1, 11)])
        globals()[f"sec9_5_lpoly_{k}_deg{deg}"] = Fit(m, pd.Series(0.0, index=m.index))
print(pd.DataFrame({k: globals()[k].params.values for k in
                    ["sec9_5_lpoly_rectangle_deg0", "sec9_5_lpoly_rectangle_deg1", "sec9_5_lpoly_epan2_deg1"]},
                   index=xg).round(3))

# %% [markdown]
# The uniform-kernel fits differ from Stata's at grid points whose distance
# to some $x$ is exactly the bandwidth (here $x$ is an integer, the grid
# points are multiples of 10 and $h = 12$): Stata's `rectangle` kernel is
# $1/2$ for $|z| < 1$, `sp.lpoly`'s `"uniform"` for $|z| \le 1$, so the
# observations at $x = g \pm 12$ enter StatsPAI's average and not Stata's.

# %%
x, yv = g.x.to_numpy(), g.y.to_numpy()
print("local mean at x = 10, |z| < 1:", yv[np.abs(x - 10) / 12 < 1].mean(),
      " |z| <= 1:", yv[np.abs(x - 10) / 12 <= 1].mean())

PARITY_NOTES = {
    "sec9_5_lpoly_rectangle_deg0": "StatsPAI's uniform kernel includes |z| = 1, Stata's rectangle kernel "
                                   "does not; with integer x and h = 12 the points x = g ± 12 tie",
    "sec9_5_lpoly_rectangle_deg1": "same boundary convention of the uniform kernel as the local constant fit",
}

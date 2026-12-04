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
# # Chapter 3 — Bounds Estimation
#
# Adams, *Learning Microeconometrics with R*, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# The natural (worst-case) bounds are Manski's, `sp.manski_bounds`; the
# bounds with exogenous variation and with the book's monotonicity
# assumptions are the book's own formulas, computed by hand on both sides.
# The do-file computes every bound from cell means, as the book does.
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | natural bounds `(EY_X1 - minY)*PX1 + (maxY - EY_X0)*PX0` | `sp.manski_bounds(df, "Y", "X")` (`y_lower=`, `y_upper=` for known limits) | cell means from `summarize` |
# | exogenous-variation and monotonicity bounds | the book's formulas | the same formulas |
#
# **Skipped.** The "nudges" savings experiment (Ashraf, Karlan and Yin)
# uses `seedanalysis_011204_080404.dta`, which is not public; its
# Kolmogorov bounds are not reproduced. The Kolmogorov bounds of the
# simulated data are drawn (not compared: R's `optimize` searches a step
# function and its answer depends on the starting bracket).
#
# Original code for this chapter:
# [`LMMwR.R`, lines 527–758](original/LMMwR.R#L527-L758)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from adm_data import read, sim
from admfit import scalars

rng = np.random.default_rng(30303)

# %% [markdown]
# ## 3.2 Potential outcomes — simulation of impossible data
#
# R: `N = 200`, `b ~ N(2, 3^2)`, `y = 2 + b*[0, 1] + u`: both potential
# outcomes of every person.

# %%
N = 200
s = sim("ch03_sim", pd.DataFrame({"b": rng.normal(2, 3, N), "u": rng.normal(size=N),
                                  "r1": rng.uniform(size=N), "z": np.rint(rng.uniform(size=N)),
                                  "u_2": rng.normal(size=N)}))
y0 = 2 + s.u.to_numpy()
y1 = 2 + s.b.to_numpy() + s.u.to_numpy()

fig, ax = plt.subplots(2, 1, figsize=(6, 6))
for v, lw, lab in ((y0, 4, "No College"), (y1, 2, "College")):
    ax[0].hist(v, bins=30, density=True, histtype="step", lw=lw, label=lab)
    ax[1].step(np.sort(v), np.arange(1, N + 1) / N, lw=lw)
ax[0].legend()
plt.show()

# %% [markdown]
# ## 3.3 Average treatment effect
#
# R: the mean difference of potential outcomes; then a random 30%
# treatment, `X <- runif(N) < 0.3`, and the difference in observed means.

# %%
X = (s.r1 < 0.3).to_numpy().astype(float)
Y = (1 - X) * y0 + X * y1
sec3_3_ate = scalars(ate=(y1 - y0).mean(), diff=Y[X == 1].mean() - Y[X == 0].mean())
print(sec3_3_ate.params)

# %% [markdown]
# ## 3.4 Kolmogorov bounds (simulated data, drawn only)
#
# The lower and upper bounds on the distribution of the treatment effect,
# `FL` and `FU` in the book, evaluated over a grid; the supremum and infimum
# are taken over the observed outcomes rather than with `optimize`.

# %%
grid = np.sort(np.concatenate([y0, y1]))


def FL(b):
    return max(max((y1 < g).mean() - (y0 < g - b).mean() for g in grid), 0)


def FU(b):
    return 1 + min(min((y1 < g).mean() - (y0 < g - b).mean() for g in grid), 0)


K = 50
lo, hi = y0.min() - y1.max(), y0.max() - y1.min()
y_K = lo + np.arange(1, K + 1) * (hi - lo) / K
te = np.sort(y1 - y0)
plt.step(te, np.arange(1, N + 1) / N, lw=3)
plt.plot(y_K, [FL(v) for v in y_K], ls="--", lw=3)
plt.plot(y_K, [FU(v) for v in y_K], ls=":", lw=3)
plt.axvline(0, ls="--")
plt.show()

# %% [markdown]
# ## 3.6 Manski bounds — simulation
#
# R: a confounded treatment, `X <- (-1 + 2*u + 4*Z + u_2) > 0`, with
# instrument `Z <- round(runif(N))`.

# %%
Z = s.z.to_numpy()
X = ((-1 + 2 * s.u + 4 * Z + s.u_2) > 0).to_numpy().astype(float)
Y = (1 - X) * y0 + X * y1
sec3_6_diff = scalars(diff=Y[X == 1].mean() - Y[X == 0].mean())
print(sec3_6_diff.params)


def cells(Y, X, Z, minY, maxY):
    """The book's cell means and the three sets of bounds."""
    PX1, PX0 = (X == 1).mean(), (X == 0).mean()
    EY_X1, EY_X0 = Y[X == 1].mean(), Y[X == 0].mean()
    up, lo = [], []
    for z in (1, 0):
        k = Z == z
        p1, p0 = (X[k] == 1).mean(), (X[k] == 0).mean()
        e1, e0 = Y[(X == 1) & k].mean(), Y[(X == 0) & k].mean()
        up.append((e1 - minY) * p1 + (maxY - e0) * p0)
        lo.append((e1 - maxY) * p1 + (minY - e0) * p0)
    return dict(PX1=PX1, PX0=PX0, EY_X1=EY_X1, EY_X0=EY_X0, iv_upper=min(up), iv_lower=max(lo))


df = pd.DataFrame({"Y": Y, "X": X})
nat = sp.manski_bounds(df, "Y", "X", n_bootstrap=50)
sec3_6_natural = scalars(upper=nat.model_info["upper_bound"], lower=nat.model_info["lower_bound"])
print(sec3_6_natural.params)

c = cells(Y, X, Z, Y.min(), Y.max())
sec3_6_iv = scalars(upper=c["iv_upper"], lower=c["iv_lower"])
sec3_6_monotone = scalars(upper=(Y.max() - c["EY_X0"]) * c["PX0"], lower=(c["EY_X1"] - Y.max()) * c["PX1"])
print(pd.DataFrame({"natural": sec3_6_natural.params, "exogenous Z": sec3_6_iv.params,
                    "monotonicity": sec3_6_monotone.params}))

# %% [markdown]
# ## 3.7 More guns, less crime?
#
# R: Lott's state panel (`UpdatedStateLevelData-2010.dta`). For each state
# (skipping the first sorted value, the blank state), `X` is whether it ever
# had a right-to-carry law (`shalll`), `Y` the mean aggravated-assault rate
# after 1990 (`rataga`), and `Z` whether its area exceeds 53,960 square
# miles.

# %%
x = read("UpdatedStateLevelData-2010.dta")
rows = []
for st in sorted(x.state.unique())[1:]:
    a = x[x.state == st]
    p = a[a.year > 1990]
    rows.append((st, float(a.shalll.sum() > 0), p.rataga.mean(), float(p.area.mean() > 53960)))
cr = pd.DataFrame(rows, columns=["state", "X", "Y", "Z"])
Yc, Xc, Zc = cr.Y.to_numpy(), cr.X.to_numpy(), cr.Z.to_numpy()

c = cells(Yc, Xc, Zc, 0, 100000)
sec3_7_ate = scalars(diff=c["EY_X1"] - c["EY_X0"], n=len(cr))
nat_wide = sp.manski_bounds(cr, "Y", "X", y_lower=0, y_upper=100000, n_bootstrap=50)
sec3_7_natural_wide = scalars(upper=nat_wide.model_info["upper_bound"], lower=nat_wide.model_info["lower_bound"])
nat = sp.manski_bounds(cr, "Y", "X", n_bootstrap=50)
sec3_7_natural = scalars(upper=nat.model_info["upper_bound"], lower=nat.model_info["lower_bound"])
c = cells(Yc, Xc, Zc, Yc.min(), Yc.max())
sec3_7_iv = scalars(upper=c["iv_upper"], lower=c["iv_lower"])
sec3_7_monotone = scalars(upper=(c["EY_X1"] - Yc.min()) * c["PX1"], lower=(Yc.min() - c["EY_X0"]) * c["PX0"])
print(sec3_7_ate.params)
print(pd.DataFrame({"natural [0, 100000]": sec3_7_natural_wide.params, "natural": sec3_7_natural.params,
                    "exogenous Z": sec3_7_iv.params, "monotonicity": sec3_7_monotone.params}))

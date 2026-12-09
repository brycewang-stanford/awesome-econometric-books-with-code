# %% [markdown]
# # Chapter 2 — Univariate Density Estimation
#
# Henderson and Parmeter, *Applied Nonparametric Econometrics* (Cambridge,
# 2015), Chapter 2, re-run with StatsPAI. Stata reference:
# [`stata/ch02.do`](stata/ch02.do).
#
# Data: `hp.data`, complete cases; output per worker y/l divided by its mean
# over all years, for 1960, 1975, 1990 and 2005, sorted.
#
# | Book (R, authors' code) | StatsPAI | Stata |
# |---|---|---|
# | `kdensity(x, kernel="epanechnikov")` | `sp.kdensity(..., kernel="epanechnikov", bandwidth=h)` | `kdensity x, kernel(epan2) bwidth(h)` |
# | `kdensity(x, kernel="biweight")` | `sp.kdensity(..., kernel="biweight", bandwidth=h)` | `kdensity x, kernel(biweight) bwidth(h)` |
# | `kdensity(x, kernel="gaussian")` | `sp.kdensity(..., kernel="gaussian", bandwidth=h)` | `kdensity x, kernel(gaussian) bwidth(h)` |
# | rule-of-thumb bandwidth c·sd·n^(−1/5), c = 2.345, 2.778, 1.059 | `hpfit.rot` (NumPy), passed to both | the same number |
# | `lcv`, `lscv` with `bobyqa`; `dpi` | `hpfit.lcv_bw`, `hpfit.lscv_bw`, `hpfit.dpi_bw` (NumPy translations), passed to both | the same numbers |
#
# The book's Epanechnikov kernel, 0.75(1 − u²) on |u| ≤ 1, is StatsPAI's
# `"epanechnikov"` and Stata's `epan2` (Stata's `epanechnikov` is the
# √5-rescaled kernel).
#
# **How these numbers compare with the book's.** The authors' `kdensity()`
# divides by (n − 1)·h without leaving the own observation out, so their
# densities are n/(n − 1) times the usual estimate that StatsPAI and Stata
# compute (the leave-one-out version inside `lcv` is correct). The authors'
# criteria are translated to NumPy and their minimisers handed to both
# sides. `bobyqa` searches locally from the rule of thumb; the NumPy version
# walks downhill from the rule of thumb on a grid over (0, 5·sd] and refines
# the minimum it reaches. StatsPAI 1.48.0's `sp.kdensity(bw_method="lscv" |
# "lcv")` minimises the same criteria, but not locally from the rule of
# thumb: it gives the same bandwidth (to 2·10⁻⁶) in 13 of the 16 cases and
# another minimum in the other 3, all Epanechnikov (shown below). Stata has no LSCV or likelihood-CV bandwidth for `kdensity`, so
# these bandwidths are not compared; the densities at them are. StatsPAI
# has no plug-in selector of the authors' kind.
#
# **Not covered:** the triweight kernel (StatsPAI 1.48.0's
# `sp.kdensity(kernel="triweight")` has it, but Stata's `kdensity` does not,
# so there is no reference); the histograms (plots).
#
# Original code for this chapter: [`chapter2.replicate.R`](original/chapter2.replicate.R),
# [`sourcecode/chapter2.code.R`](original/sourcecode/chapter2.code.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from anp_data import read
from hpfit import ROT_C, dpi_bw, lcv_bw, lscv_bw, rot, save_derived, vec

hp = read("hp.data").dropna()
y = hp["y"] / hp["l"]
y = y / y.mean()
years = (1960, 1975, 1990, 2005)
ys = {yr: np.sort(y[hp["year"] == yr].to_numpy(float)) for yr in years}
print({yr: len(v) for yr, v in ys.items()})

bws = []


def kde(x, kernel, h):
    return sp.kdensity(pd.DataFrame({"x": x}), "x", bandwidth=h, kernel=kernel, grid=x).density


# %% [markdown]
# ## 2.2 — Rule-of-thumb bandwidths, three kernels
#
# Stata: `kdensity y, kernel(epan2|biweight|gaussian) bwidth(h) at(y)`.

# %%
short = {"epanechnikov": "ep", "biweight": "bi", "gaussian": "gau"}
for kern, s in short.items():
    for yr in years:
        h = rot(ys[yr], ROT_C[kern])
        bws.append((yr, s, "rot", h))
        globals()[f"sec2_2_rot_{s}_{yr}"] = vec(kde(ys[yr], kern, h))
print(pd.DataFrame(bws, columns=["year", "kernel", "rule", "h"]).pivot(index="year", columns="kernel", values="h"))

# %% [markdown]
# ## 2.3 — Likelihood and least-squares cross-validation, plug-in
#
# Epanechnikov and Gaussian kernels at the LCV and LSCV bandwidths; Gaussian
# at the authors' direct plug-in bandwidth.

# %%
rows = []
for kern in ("epanechnikov", "gaussian"):
    s = short[kern]
    for yr in years:
        for rule, fn in (("lcv", lcv_bw), ("lscv", lscv_bw)):
            h = fn(ys[yr], kern)
            bws.append((yr, s, rule, h))
            rows.append((yr, s, rule, h))
            globals()[f"sec2_3_{rule}_{s}_{yr}"] = vec(kde(ys[yr], kern, h))
for yr in years:
    h = dpi_bw(ys[yr])
    bws.append((yr, "gau", "dpi", h))
    rows.append((yr, "gau", "dpi", h))
    globals()[f"sec2_3_dpi_gau_{yr}"] = vec(kde(ys[yr], "gaussian", h))
print(pd.DataFrame(rows, columns=["year", "kernel", "rule", "h"]).pivot(index="year", columns=["kernel", "rule"], values="h").round(5))

# %% [markdown]
# StatsPAI's own cross-validated bandwidths, `sp.kdensity(bw_method=...)`,
# next to the authors' local minimisers (not compared with Stata, which has
# no such selector).

# %%
mine = [(yr, short[kern], rule, h, sp.kdensity(pd.DataFrame({"x": ys[yr]}), "x", kernel=kern,
                                                 bw_method=rule, grid=ys[yr]).bandwidth)
        for yr, s, rule, h in [(r[0], r[1], r[2], r[3]) for r in rows if r[2] != "dpi"]
        for kern in [k for k, v in short.items() if v == s]]
print(pd.DataFrame(mine, columns=["year", "kernel", "rule", "authors (NumPy)", "sp.kdensity"]).round(6))

# %%
save_derived("ch02_bw", pd.DataFrame(bws, columns=["year", "kernel", "rule", "h"]))

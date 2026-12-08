# %% [markdown]
# # Chapter 4 — Testing in Density Estimation
#
# Henderson and Parmeter, *Applied Nonparametric Econometrics* (Cambridge,
# 2015), Chapter 4, re-run with StatsPAI. Stata reference:
# [`stata/ch04.do`](stata/ch04.do).
#
# The chapter's results are five kinds of bootstrap tests on densities. None
# of them exists in StatsPAI (or in Stata), so only the kernel densities
# drawn in the chapter's figures are re-computed here.
#
# | Book (R, authors' code) | StatsPAI | Stata |
# |---|---|---|
# | `kdensity(x)` (Gaussian kernel, bandwidth 1.06·sd·n^(−1/5)) | `sp.kdensity(..., kernel="gaussian", bandwidth=h, grid=x)` | `kdensity x, kernel(gaussian) bwidth(h) at(x)` |
# | `li.test` (equality of two densities, Li 1996) | no StatsPAI function | none built in |
# | `fan.test` (a parametric, Gaussian, density) | no StatsPAI function | none |
# | `ind.test` (independence) | no StatsPAI function | none |
# | `symmetry.test` (symmetry about the mean) | no StatsPAI function | none |
# | `bump.r` (Silverman's multimodality test) | no StatsPAI function | none |
#
# Data: `hp.data`, complete cases, per worker. The authors' script divides
# human capital by labour twice (`h <- h/l` before and after building
# `ykh`); this is kept, so `h` below is h/l².
#
# **How these numbers compare with the book's.** As in Chapter 2, the
# authors' densities are n/(n − 1) times the usual estimate computed here.
#
# **Not covered:** all tests of the chapter (no StatsPAI function; their
# p-values come from bootstraps with B = 999 in the authors' code).
#
# Original code for this chapter: [`chapter4.replicate.R`](original/chapter4.replicate.R),
# [`sourcecode/chapter4.code.R`](original/sourcecode/chapter4.code.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from anp_data import read
from hpfit import rot, vec

hp = read("hp.data").dropna()
y = (hp["y"] / hp["l"]).to_numpy(float)
k = (hp["k"] / hp["l"]).to_numpy(float)
h = (hp["h"] / hp["l"] / hp["l"]).to_numpy(float)
year, region = hp["year"].to_numpy(), hp["region"].to_numpy()


def kde_sorted(x):
    x = np.sort(np.asarray(x, float))
    bw = rot(x)
    return vec(sp.kdensity(pd.DataFrame({"x": x}), "x", bandwidth=bw, kernel="gaussian", grid=x).density), bw


# %% [markdown]
# ## Figures 4.x — densities behind the tests
#
# 1960 against 2005 and OECD against non-OECD (output per worker over its
# overall mean); output, capital and human capital per worker in 2005 over
# their 2005 means (the normality tests); 2005 output centred at its mean
# (the symmetry test).

# %%
sec4_6_y1960, b1 = kde_sorted(y[year == 1960] / y.mean())
sec4_6_y2005, b2 = kde_sorted(y[year == 2005] / y.mean())
sec4_6_oecd, b3 = kde_sorted(y[region == 1] / y.mean())
sec4_6_nonoecd, b4 = kde_sorted(y[region != 1] / y.mean())
y05, k05, h05 = y[year == 2005], k[year == 2005], h[year == 2005]
sec4_6_norm_y, b5 = kde_sorted(y05 / y05.mean())
sec4_6_norm_k, b6 = kde_sorted(k05 / k05.mean())
sec4_6_norm_h, b7 = kde_sorted(h05 / h05.mean())
sec4_6_sym_y, b8 = kde_sorted(y05 / y05.mean() - 1)
print(pd.Series([b1, b2, b3, b4, b5, b6, b7, b8],
                index=["1960", "2005", "OECD", "non-OECD", "y 2005", "k 2005", "h 2005", "y 2005 centred"],
                name="bandwidth").round(6))

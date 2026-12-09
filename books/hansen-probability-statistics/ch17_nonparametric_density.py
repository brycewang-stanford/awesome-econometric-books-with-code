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
# # Chapter 17 — Nonparametric density estimation (Figures 17.1, 17.3, 17.5, 17.6)
#
# Hansen, *Probability and Statistics for Economists*, Chapter 17: histogram
# and kernel density estimates of hourly wages for Asian women in the March
# 2009 CPS (`race == 4 & female == 1`, n = 1149), the rule-of-thumb
# bandwidths of Section 17.9, and the choice of kernel. The do-file
# [`stata/ch17.do`](stata/ch17.do) computes the same numbers in Stata.
#
# Figure 17.2 (the kernel functions) and Figure 17.4 (the smoothing bias of a
# known normal mixture) plot formulas and use no data; they are not ported.
#
# Original code for this chapter: the figure programs
# [`figure17_*.R`](original/) ([sources and licence](original/README.md)).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import statspai as sp
from hps_data import cps
from hpsfit import scalars, series

warnings.filterwarnings("ignore")

d = cps()
d = d[(d.race == 4) & (d.female == 1)]
w = d.wage.to_numpy()
n = len(w)
print(n)

# %% [markdown]
# ## Figure 17.1 — Histograms with bin widths 10 and 1
#
# ```r
# br1 <- seq(0,m+10,10); br2 <- seq(0,m+10,1)
# hist(w, breaks=br1, freq=FALSE)
# ```
# R's `hist` uses right-closed bins (a, b], the first one closed on both
# sides, and reports the density count / (n × width). StatsPAI 1.48.0 does the
# same with `sp.histogram(bins=edges, closed="right")`. The comparison covers
# the bins up to 60 (six of width 10, sixty of width 1); in Stata each is a
# `count if wage > a & wage <= b`.


# %%
def hist_density(width, top=60):
    # right-closed bins (a, b], the first one closed on both sides, as R's hist;
    # the edges must cover all the data, and the comparison keeps the bins up to `top`
    edges = np.arange(0, np.ceil(w.max() / width) * width + width, width, dtype=float)
    h = sp.histogram(d, "wage", bins=edges, closed="right")
    return h.density[: int(top / width)]


h10, h1 = hist_density(10), hist_density(1)
ex17_1_hist10 = series(h10, "f")
ex17_1_hist1 = series(h1, "f")
print(h10.round(5))

fig, axes = plt.subplots(1, 2, figsize=(9, 3))
for ax, width in zip(axes, (10, 1)):
    ax.bar(np.arange(0, 60, width) + width / 2, hist_density(width), width=width, edgecolor="k")
    ax.set_xlabel("wage")
plt.show()

# %% [markdown]
# ## Figure 17.5 — Choice of bandwidth
#
# ```r
# n15 <- length(w)^(1/5); s1 <- sd(w); iqr <- IQR(w); s <- min(s1, iqr/1.34)
# b1 <- 1.06*s1/n15; b2 <- 0.9*s/n15; b3 <- bw.SJ(w)
# den1 <- density(w, bw=b1) ...
# ```
# The standard deviation and the quartiles (R's type 7) come from
# `sp.sumstats`. The Sheather–Jones bandwidth comes from
# `sp.kdensity(bw_method="sheather-jones")`, which solves the equation
# exactly: 2.14223. R's `bw.SJ` bins the pairwise differences (`nb = 1000`)
# and stops `uniroot` at a coarse tolerance (`tol = 0.1 * lower`), so the
# book's bandwidth is 2.14297; with `nb = 2e6` and `tol = 1e-12`, R gives
# 2.142228. Stata has no Sheather–Jones selector: the do-file solves the
# same equation in Mata and uses its root for `kdensity`. The Gaussian
# kernel estimates (`sp.kdensity`) are compared at 0, 5, …, 60 against
# Stata's `kdensity, kernel(gaussian) bwidth() at()`.

# %%
st = sp.sumstats(d, vars=["wage"], output="numeric", stats=["sd", "p25", "p75"],
                 percentile_method="linear").loc["wage"]
n15 = n ** (1 / 5)
s1 = st["Std. Dev."]
iqr = st["P75"] - st["P25"]
s = min(s1, iqr / 1.34)
b1 = 1.06 * s1 / n15
b2 = 0.9 * s / n15
pts = np.arange(0, 61, 5.0)
sj = sp.kdensity(d, "wage", bw_method="sheather-jones", grid=pts)
b3 = sj.bandwidth  # R: bw.SJ(w)
ex17_5_bw = scalars(n15=n15, sd=s1, iqr=iqr, s=s, b_gauss=b1, b_rot=b2)
ex17_5_sj_bw = scalars(b_sj=b3)
print(ex17_5_bw.params, b3)

ex17_5_gauss = series(sp.kdensity(d, "wage", bandwidth=b1, grid=pts).density, "f")
ex17_5_rot = series(sp.kdensity(d, "wage", bandwidth=b2, grid=pts).density, "f")
ex17_5_sj = series(sj.density, "f")

g = np.linspace(0, 60, 400)
fig, ax = plt.subplots(figsize=(5, 3))
for b, lab in [(b1, "Gaussian rule"), (b2, "Rule of thumb"), (b3, "Sheather-Jones")]:
    ax.plot(g, sp.kdensity(d, "wage", bandwidth=b, grid=g).density, label=lab)
ax.legend()
plt.show()

# %% [markdown]
# ## Figures 17.3 and 17.6 — Kernel estimate and choice of kernel
#
# Figure 17.3 overlays the Gaussian estimate with the Sheather–Jones bandwidth
# (`ex17_5_sj`) on the width-10 histogram (`ex17_1_hist10`). Figure 17.6
# compares the rectangular, Gaussian and Epanechnikov kernels at the same
# bandwidth. R scales every kernel to unit variance: its rectangular kernel
# is uniform on (−√3, √3) and its Epanechnikov kernel lives on (−√5, √5),
# the latter as Stata's `epanechnikov`; Stata's `rectangle` is uniform on
# (−1, 1), so the do-file passes it the bandwidth b·√3. `sp.kdensity`'s
# `uniform` and `epanechnikov` kernels both live on (−1, 1): they get the
# bandwidths b·√3 and b·√5.

# %%
ex17_6_rect = series(sp.kdensity(d, "wage", bandwidth=np.sqrt(3) * b3, kernel="uniform", grid=pts).density, "f")
ex17_6_epan = series(sp.kdensity(d, "wage", bandwidth=np.sqrt(5) * b3, kernel="epanechnikov", grid=pts).density, "f")

fig, ax = plt.subplots(figsize=(5, 3))
for k, c in [("uniform", np.sqrt(3)), ("gaussian", 1), ("epanechnikov", np.sqrt(5))]:
    ax.plot(g, sp.kdensity(d, "wage", bandwidth=c * b3, kernel=k, grid=g).density, label=k)
ax.legend()
plt.show()

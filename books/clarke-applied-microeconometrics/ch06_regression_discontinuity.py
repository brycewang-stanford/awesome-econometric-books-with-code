# %% [markdown]
# # Chapter 6 — Regression discontinuity
#
# Damian Clarke, *Applied Microeconometrics* (MIT Press, 2026), Chapter 6,
# re-done with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch06.do`](stata/ch06.do).
#
# Non-parametric tools on a simulated sine curve (kernel densities,
# Nadaraya-Watson and local linear regression, and a Monte Carlo of their
# behaviour at a boundary); sharp RD on drunk-driving recidivism (Hansen
# 2015), by `rdrobust` and by hand; fuzzy RD on Maimonides' rule (Angrist
# and Lavy 1999); and density, covariate-balance and donut tests on school
# rankings (Holden 2016).
#
# Stata's `rnormal()` draws cannot be reproduced in NumPy, so the errors of
# the simulations are drawn here (seed 121316) and read by the do-file.
#
# Two conventions to keep in mind. Stata's `epanechnikov` kernel (the
# default of `kdensity` and `lpoly`) is the unit-variance kernel, with
# support ±√5; StatsPAI's `epanechnikov` has support ±1 (Stata's `epan2`).
# The two give the same smooth when StatsPAI's bandwidth is √5 times
# Stata's, which is how Stata's kernel is used below. And `lpoly` chooses
# its default bandwidth by a rule of thumb StatsPAI does not have:
# where the book leaves the bandwidth to `lpoly`, StatsPAI's own default is
# used and the difference is shown.
#
# Original code for this chapter: [`ch06.do`](original/ch06.do),
# [`ch06.py`](original/ch06.py) and [`ch06.R`](original/ch06.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import cl_data
import cl_sim
from clfit import Fit, scalars, vec, rd, dens, f32, stata_pctile

warnings.filterwarnings("ignore")
SQRT5 = np.sqrt(5.0)
STRIDE = 10          # curves are compared at every 10th of their 500 points

# %% [markdown]
# ## A simulated curve
#
# ```stata
# set seed 121316
# set obs 500
# gen x = -3 + (_n - 1) * (6 / 499)
# gen eps = rnormal(0, 0.1)
# gen y = sin(x) + eps
# ```

# %%
rng = np.random.default_rng(121316)
sim = pd.DataFrame({"x": f32(-3 + np.arange(500) * (6 / 499))})
draws = rng.normal(0, 0.1, size=(500, 1001))
sim["eps"] = f32(draws[:, 0])
sim["y"] = f32(np.sin(sim.x) + sim.eps)
cl_sim.save("ch06_eps", pd.DataFrame(draws, columns=["eps0"] + [f"e{i}" for i in range(1, 1001)]))

fig, ax = plt.subplots(figsize=(6, 4))
ax.scatter(sim.x, sim.y, s=4, color="black")
ax.set_title("y = sin(x) + e,  e ~ N(0, 0.1)")
plt.show()

# %% [markdown]
# ## Kernel densities
#
# The density of `y` with four kernels at the default bandwidth (Stata's
# rule, `bw_method="stata"`), then with the triangular kernel at four
# bandwidths. `kdensity, n(500)` evaluates at 500 points from the minimum
# of `y` minus the bandwidth to the maximum plus the bandwidth.
# ```stata
# kdensity y, kernel(rectangle) gen(d_unif d_y_unif) n(500)
# ...
# kdensity y, kernel(triangle) bwidth(0.1) gen(d_01 d_y_01) n(500)
# ```

# %%
h_stata = sp.kdensity(sim, x="y", bw_method="stata").bandwidth


def kgrid(h):
    return np.linspace(sim.y.min() - h, sim.y.max() + h, 500)


def kd(kernel, bandwidth=None):
    h = bandwidth or h_stata
    if kernel == "epan":                     # Stata's unit-variance Epanechnikov
        r = sp.kdensity(sim, x="y", kernel="epanechnikov", bandwidth=SQRT5 * h, grid=kgrid(h))
    else:
        r = sp.kdensity(sim, x="y", kernel=kernel, bandwidth=h, grid=kgrid(h))
    return f32(r.density)


grid = kgrid(h_stata)
ex6_1_grid = vec(f32(grid)[::STRIDE], "g")


dens_k = {k: kd(k) for k in ("uniform", "triangular", "gaussian", "epan")}
ex6_1_kernels = vec(np.column_stack([dens_k[k][::STRIDE] for k in dens_k]), "d")
ex6_1_bw = scalars(h=h_stata)
dens_bw = {b: kd("triangular", b) for b in (0.1, 0.2, 0.4, 0.8)}
ex6_1_bandwidths = vec(np.column_stack([dens_bw[b][::STRIDE] for b in dens_bw]), "d")

fig, axes = plt.subplots(1, 2, figsize=(10, 4))
for k, v in dens_k.items():
    axes[0].plot(grid, v, label=k)
axes[1].plot(grid, dens_k["triangular"], label="default")
for b, v in dens_bw.items():
    axes[1].plot(kgrid(b), v, label=str(b))
for ax in axes:
    ax.legend()
plt.show()

# %% [markdown]
# ## Nadaraya-Watson and local linear regression
#
# `lpoly`'s default degree is 0 (Nadaraya-Watson). With the bandwidth left
# to `lpoly` (the first four fits) the curves follow StatsPAI's default
# bandwidth; with the bandwidths the book sets (0.25 and 0.5) they are the
# same smooth.
# ```stata
# lpoly y x, kernel(triangle) gen(x_nw_t y_nw_t) nograph n(500)
# lpoly y x, kernel(triangle) bwidth(0.25) degree(1) gen(x_ll025 y_ll025) nograph n(500)
# ```

# %%
def lp(d, kernel, degree, bandwidth=None):
    g = np.linspace(d.x.min(), d.x.max(), 500)
    kw = {}
    if kernel == "epan":
        kernel = "epanechnikov"
        if bandwidth is not None:
            bandwidth = SQRT5 * bandwidth
    r = sp.lpoly(d, y="y", x="x", kernel=kernel, degree=degree, bandwidth=bandwidth, grid=g, ci=False)
    return r


fits = {(k, p): lp(sim, k, p) for p in (0, 1) for k in ("triangular", "epan")}
ex6_2_default = vec(np.column_stack([f32(f.fitted)[::STRIDE] for f in fits.values()]), "m")
ex6_2_default_bw = vec([f.bandwidth for f in fits.values()], "h")
fits_bw = {(b, p): lp(sim, "triangular", p, b) for p in (0, 1) for b in (0.25, 0.5)}
ex6_2_bandwidths = vec(np.column_stack([f32(f.fitted)[::STRIDE] for f in fits_bw.values()]), "m")
PARITY_NOTES = {
    "ex6_2_default_bw": "lpoly's default bandwidth is a rule of thumb (a pilot global polynomial fit, kernel-"
                        "specific constants) that StatsPAI does not have: sp.lpoly falls back to Silverman's "
                        "rule, so the bandwidths differ (Stata 0.227 triangle, 0.0925 Epanechnikov)",
    "ex6_2_default": "the four fits at lpoly's default bandwidth: different bandwidths (see ex6_2_default_bw); "
                     "at the bandwidths the book sets (ex6_2_bandwidths) the curves are Stata's",
    "ex6_3_sides": "the four one-sided fits at lpoly's default bandwidth (see ex6_2_default_bw); the "
                   "Monte Carlo bands at bandwidth 0.25 (ex6_3_bands) are Stata's",
}

fig, ax = plt.subplots(figsize=(6, 4))
ax.scatter(sim.x, sim.y, s=3, color="grey")
for (b, p), f in fits_bw.items():
    ax.plot(f.grid, f.fitted, label=f"{b} ({'NW' if p == 0 else 'LL'})")
ax.legend()
plt.show()

# %% [markdown]
# ## Behaviour at a boundary
#
# A jump of 1 at zero, the fits estimated on each side; then 1,000 new
# draws of the errors, the four fits (NW and local linear, Epanechnikov,
# bandwidth 0.25) on each, and the 2.5th and 97.5th percentiles of the
# fitted values at each grid point (`egen rowpctile`). The draws are
# shared with the do-file.

# %%
sim["y"] = f32(sim.y + (sim.x > 0))
left, right = sim[sim.x <= 0], sim[sim.x > 0]
side = {(s, p): lp(d, "triangular", p) for p in (0, 1) for s, d in (("l", left), ("r", right))}
ex6_3_sides = vec(np.column_stack([f32(f.fitted)[::STRIDE] for f in side.values()]), "m")

curves = {k: np.empty((500, 1000)) for k in ("nw_l", "nw_r", "ll_l", "ll_r")}
mc = pd.DataFrame({"x": sim.x})
for i in range(1000):
    mc["y"] = f32(np.sin(mc.x) + (mc.x > 0) + f32(draws[:, i + 1]))
    for p, nm in ((0, "nw"), (1, "ll")):
        for s, cond in (("l", mc.x <= 0), ("r", mc.x > 0)):
            curves[f"{nm}_{s}"][:, i] = f32(lp(mc[cond], "epan", p, 0.25).fitted)
bands = {}
for k, c in curves.items():
    bands[f"p2_5_{k}"] = np.array([stata_pctile(row, 2.5) for row in c])
    bands[f"p97_5_{k}"] = np.array([stata_pctile(row, 97.5) for row in c])
order = ["p2_5_nw_l", "p2_5_nw_r", "p97_5_nw_l", "p97_5_nw_r", "p2_5_ll_l", "p2_5_ll_r", "p97_5_ll_l", "p97_5_ll_r"]
ex6_3_bands = vec(np.column_stack([bands[k][::STRIDE] for k in order]), "q")

# %%
gl = np.linspace(left.x.min(), left.x.max(), 500)
gr = np.linspace(right.x.min(), right.x.max(), 500)
fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
for ax, nm, title in ((axes[0], "nw", "Nadaraya-Watson"), (axes[1], "ll", "Local linear")):
    for s, g in (("l", gl), ("r", gr)):
        ax.plot(g, bands[f"p2_5_{nm}_{s}"], "b--")
        ax.plot(g, bands[f"p97_5_{nm}_{s}"], "b--")
        ax.plot(g, np.sin(g) + (g > 0), "k")
    ax.set_xlim(-0.5, 0.5)
    ax.set_title(title)
plt.show()

# %% [markdown]
# ## Sharp RD: drunk driving and recidivism
#
# Hansen (2015): a blood alcohol content of 0.08 or more brings a DUI and
# harsher punishment.
# ```stata
# gen dui = (bac1 >= 0.08)
# replace bac1 = bac1 - 0.08
# rdrobust recidivism bac1, kernel(uniform)
# ```

# %%
ha = cl_data.read("Hansen_2015.dta")
ha["dui"] = (ha.bac1 >= 0.08).astype(float)     # the float bac1 against the double 0.08
ha["bac1"] = f32(ha.bac1 - 0.08)
r_unif = sp.rdrobust(ha, y="recidivism", x="bac1", kernel="uniform")
ex6_4_rd_uniform = rd(r_unif)
print(r_unif.summary())

# %% [markdown]
# The uniform-kernel estimate by hand: OLS of recidivism on the DUI
# indicator, the running variable and their interaction within the
# bandwidth. (The book first fits the line on the whole sample, for the
# figure.)

# %%
ha["bacXabove"] = ha.bac1 * ha.dui
ex6_4_ols_all = sp.regress("recidivism ~ dui + bac1 + bacXabove", data=ha)
hl, hr = r_unif.model_info["bandwidth_h"] if np.ndim(r_unif.model_info["bandwidth_h"]) else (r_unif.model_info["bandwidth_h"],) * 2
inside = ha[(ha.bac1 > -hl) & (ha.bac1 < hr)]
ex6_4_manual_uniform = sp.regress("recidivism ~ dui + bac1 + bacXabove", data=inside)
print(f"rdrobust {r_unif.model_info['conventional']['estimate']:.6f}; by hand {ex6_4_manual_uniform.params['dui']:.6f}")

# %% [markdown]
# With the default triangular kernel, and by hand as weighted least
# squares with triangular weights `h - |bac1|` (`[pw=K]`, so robust
# standard errors).

# %%
r_tri = sp.rdrobust(ha, y="recidivism", x="bac1")
ex6_4_rd_triangular = rd(r_tri)
h_t = r_tri.model_info["bandwidth_h"]
h_t = h_t[0] if np.ndim(h_t) else h_t
ha["K"] = f32(h_t - np.abs(ha.bac1))
ha.loc[ha.K < 0, "K"] = np.nan
ex6_4_manual_triangular = sp.regress("recidivism ~ dui + bac1 + bacXabove", data=ha.dropna(subset=["K"]),
                                     weights="K", robust="hc1")

# %% [markdown]
# A local quadratic (uniform kernel), and by hand.

# %%
ha["bac_sq"] = f32(ha.bac1 * ha.bac1)
ha["bac_sqXabove"] = f32(ha.bac_sq * ha.dui)
r_q = sp.rdrobust(ha, y="recidivism", x="bac1", p=2, kernel="uniform")
ex6_4_rd_quadratic = rd(r_q)
hq = r_q.model_info["bandwidth_h"]
hql, hqr = (hq[0], hq[1]) if np.ndim(hq) else (hq, hq)
ex6_4_manual_quadratic = sp.regress("recidivism ~ dui + bac1 + bacXabove + bac_sq + bac_sqXabove",
                                    data=ha[(ha.bac1 > -hql) & (ha.bac1 < hqr)])

# %% [markdown]
# ## Fuzzy RD: Maimonides' rule
#
# Angrist and Lavy (1999): class size jumps when enrolment passes 40.
# The first stage and the reduced form at the first stage's bandwidth,
# then the fuzzy RD at that bandwidth (the ratio of the two) and at its own
# optimal bandwidth.
# ```stata
# rdrobust classize c_size, c(40)
# rdrobust avgverb c_size, c(40) h(`bandwidth_fs')
# rdrobust avgverb c_size, c(40) fuzzy(classize) h(`bandwidth_fs')
# ```

# %%
al = cl_data.read("Angrist_Lavy_1999.dta")
r_fs = sp.rdrobust(al, y="classize", x="c_size", c=40)
ex6_5_first_stage = rd(r_fs)
h_fs = r_fs.model_info["bandwidth_h"]
h_fs = h_fs[0] if np.ndim(h_fs) else h_fs
r_rf = sp.rdrobust(al, y="avgverb", x="c_size", c=40, h=h_fs)
ex6_5_reduced_form = rd(r_rf)
r_fz = sp.rdrobust(al, y="avgverb", x="c_size", c=40, fuzzy="classize", h=h_fs)
ex6_5_fuzzy = rd(r_fz)
ex6_5_ratio = scalars(ratio=r_rf.model_info["conventional"]["estimate"] / r_fs.model_info["conventional"]["estimate"])
print(f"fuzzy {r_fz.model_info['conventional']['estimate']:.3f}; ratio {ex6_5_ratio.params['ratio']:.3f}")

r_fz2 = sp.rdrobust(al, y="avgverb", x="c_size", c=40, fuzzy="classize")
ex6_5_fuzzy_opt = rd(r_fz2)
h_fz = r_fz2.model_info["bandwidth_h"]
h_fz = h_fz[0] if np.ndim(h_fz) else h_fz
rf2 = sp.rdrobust(al, y="avgverb", x="c_size", c=40, h=h_fz).model_info["conventional"]["estimate"]
fs2 = sp.rdrobust(al, y="classize", x="c_size", c=40, h=h_fz).model_info["conventional"]["estimate"]
ex6_5_ratio_opt = scalars(rf=rf2, fs=fs2, ratio=rf2 / fs2)

# %% [markdown]
# ## Validity checks: school rankings
#
# Holden (2016): elementary schools ranked at or below the 643rd API rank
# received textbook funds. Outcomes are standardised reading and maths
# scores (`egen std`) and their row mean (`egen rowmean`, over the
# non-missing scores).

# %%
ho = cl_data.read("Holden_2016.dta")
ho = ho[ho.stype == "E"].reset_index(drop=True)
ho["norm"] = ho.api_rank - 643
for v, s in (("mathscore", "z_mathscore"), ("readingscore", "z_readscore")):
    ho[s] = f32((ho[v] - ho[v].mean()) / ho[v].std())
ho["average_score"] = f32(ho[["z_mathscore", "z_readscore"]].mean(axis=1))

# %% [markdown]
# The density test (rddensity) after 2004, and with binomial tests in
# windows of half-width 2.

# %%
post = ho[ho.year > 2004]
d1 = sp.rddensity(post, x="norm")
ex6_6_density = dens(d1)
print(d1.summary())
d2 = sp.rddensity(post, x="norm", bino_w=2)
print(d2.summary())

# %% [markdown]
# The RD on the outcome (`scalepar(-10)`: the sign of the effect flipped
# and scaled, since funds go to schools below the cut-off), then the
# balance of nine covariates before the programme, and the donut RD
# dropping schools within r = 0, ..., 6 ranks of the cut-off.

# %%
ex6_6_outcome = rd(sp.rdrobust(post, y="average_score", x="norm", scalepar=-10))
covars = ["average_score", "total", "pct_hi", "pct_wh", "pct_other", "fte_t", "fte_a", "fte_p", "classsize"]
pre = ho[ho.year < 2004]
rows = []
for v in covars:
    r = sp.rdrobust(pre, y=v, x="norm", scalepar=-1)
    globals()[f"ex6_7_balance_{v}"] = rd(r)
    rows.append({"variable": v, "mean": pre[v].mean(), "RD": r.model_info["conventional"]["estimate"],
                 "LB": r.model_info["robust"]["ci_lower"] if "ci_lower" in r.model_info["robust"] else np.nan,
                 "UB": r.model_info["robust"]["ci_upper"] if "ci_upper" in r.model_info["robust"] else np.nan})
ex6_7_means = vec([pre[v].mean() for v in covars], "mean")
print(pd.DataFrame(rows).round(3))

donut = []
for rad in range(7):
    r = sp.rdrobust(post[post.norm.abs() > rad], y="average_score", x="norm", scalepar=-1)
    globals()[f"ex6_8_donut_{rad}"] = rd(r)
    donut.append((rad, r.model_info["conventional"]["estimate"]))
print(pd.DataFrame(donut, columns=["radius", "RD"]).round(4))

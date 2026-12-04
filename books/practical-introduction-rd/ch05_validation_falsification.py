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
# # Foundations, Section 5 — Validation and Falsification of the RD Design
#
# Cattaneo, Idrobo and Titiunik, *A Practical Introduction to Regression
# Discontinuity Designs: Foundations* (2020), Section 5, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch05.do`](stata/ch05.do) runs the authors' Stata code;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. Data: Meyersson
# (2014).
#
# Original code for this chapter:
# [`CIT_2020_CUP_polecon.do`](original/CIT_2020_CUP/CIT_2020_CUP_polecon.do),
# [`CIT_2020_CUP_polecon.py`](original/CIT_2020_CUP/CIT_2020_CUP_polecon.py)
# and [`CIT_2020_CUP_polecon.R`](original/CIT_2020_CUP/CIT_2020_CUP_polecon.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from cit_data import read_data
from rdfit import dens, plot, rd

df = read_data("polecon")

# %% [markdown]
# ## Figure 16 — RD plots of predetermined covariates
#
# ```stata
# foreach y of varlist lpop1994 partycount vshr_islam1994 i89 merkezp merkezi {
#     rdplot `y' X
# }
# ```

# %%
fig16 = ["lpop1994", "partycount", "vshr_islam1994", "i89", "merkezp", "merkezi"]
for y in fig16:
    fig, ax = sp.rdplot(df, y=y, x="X", x_label="Score", y_label=y)
    globals()[f"sec5_16_fig_{y}"] = plot(fig)
    plt.show()

# %% [markdown]
# ## Snippet 29 and Table 4 — Continuity-based tests on covariates
#
# ```stata
# rdrobust lpop1994 X
# foreach y of global covariates {
#     rdrobust `y' X, all
# }
# foreach y of global covariates {
#     rdrobust `y' X, all bwselect(cerrd)
# }
# ```
# Table 4 reports, for each covariate, the MSE-optimal bandwidth, the
# conventional estimate and the robust p-value; the CER-optimal version is
# in the authors' code but not in the text.

# %%
ex5_29 = rd(sp.rdrobust(df, y="lpop1994", x="X"))

covariates = ["hischshr1520m", "i89", "vshr_islam1994", "partycount", "lpop1994",
              "merkezi", "merkezp", "subbuyuk", "buyuk"]
rows = []
for y in covariates:
    r = sp.rdrobust(df, y=y, x="X")
    globals()[f"sec5_4_tab_{y}"] = rd(r)
    mi = r.model_info
    rows.append({"covariate": y, "h": mi["bandwidth_h"], "estimate": mi["conventional"]["estimate"],
                 "robust p": mi["robust"]["pvalue"],
                 "N": mi["n_effective_left"] + mi["n_effective_right"]})
print(pd.DataFrame(rows).round(3).to_string(index=False))
for y in covariates:
    globals()[f"sec5_4_cer_{y}"] = rd(sp.rdrobust(df, y=y, x="X", bwselect="cerrd"))

# %% [markdown]
# ## Snippet 30 and Figure 17 — Local linear fits of covariates
#
# ```stata
# rdrobust lpop1994 X
# local bandwidth = e(h_l)
# rdplot lpop1994 X if abs(X) <= `bandwidth', h(`bandwidth') p(1) kernel(triangular)
#
# foreach y of varlist lpop1994 partycount vshr_islam1994 i89 {
#     rdrobust `y' X
#     local bandwidth = e(h_l)
#     rdplot `y' X if abs(X) <= `bandwidth', p(1) kernel(triangular)
# }
# ```
# Figure 17 does not pass `h()`: the polynomial is fitted, with the
# triangular kernel, over the whole of the restricted sample on each side.

# %%
h = sp.rdrobust(df, y="lpop1994", x="X").model_info["bandwidth_h"]
fig, ax = sp.rdplot(df[df.X.abs() <= h], y="lpop1994", x="X", h=h, p=1, kernel="triangular")
ex5_30 = plot(fig)
plt.close(fig)

for y in ["lpop1994", "partycount", "vshr_islam1994", "i89"]:
    h = sp.rdrobust(df, y=y, x="X").model_info["bandwidth_h"]
    fig, ax = sp.rdplot(df[df.X.abs() <= h], y=y, x="X", p=1, kernel="triangular",
                        x_label="Score", y_label=y)
    globals()[f"sec5_17_fig_{y}"] = plot(fig)
    plt.show()

# %% [markdown]
# ## Snippet 31 — Binomial test
#
# 53 of the 100 municipalities closest to the cutoff have an Islamic mayor:
# ```stata
# bitesti 100 53 1/2
# ```

# %%
b = sp.bitest(n=100, successes=53, p=0.5)
print(b.summary())
ex5_31 = b.pvalue

# %% [markdown]
# ## Snippet 32 (Figure 19) — Density test
#
# ```stata
# rddensity X
# rddensity X, plot plot_range(-`bandwidth_left' `bandwidth_right')
# ```

# %%
d = sp.rddensity(df, x="X")
print(d.summary())
ex5_32 = dens(d)
hl, hr = d.model_info["bandwidth_left"], d.model_info["bandwidth_right"]

fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
win = df[(df.X >= -hl) & (df.X <= hr)]
axes[0].hist(win.X[win.X < 0], bins=np.arange(-np.ceil(hl), 0.001, 1), color="blue", alpha=0.7)
axes[0].hist(win.X[win.X >= 0], bins=np.arange(0, np.ceil(hr) + 0.001, 1), color="red", alpha=0.7)
axes[0].set(xlabel="Score", ylabel="Number of Observations", title="Figure 19a: histogram")
sp.rdplotdensity(df, x="X", hist=False, ax=axes[1])
axes[1].set(title="Figure 19b: estimated density", xlim=(-hl, hr))
plt.show()

# %% [markdown]
# ## Snippet 33 and Table 5 (Figure 20) — Placebo cutoffs
#
# Each placebo cutoff uses only the observations on its side of the true
# cutoff:
# ```stata
# rdrobust Y X if X >= 0, c(1)
# forvalues x = -3(1)3 {
#     ... rdrobust Y X `condition', c(`x')
# }
# ```

# %%
ex5_33 = rd(sp.rdrobust(df[df.X >= 0], y="Y", x="X", c=1))
rows = []
for c in range(-3, 4):
    sub = df[df.X >= 0] if c > 0 else (df[df.X < 0] if c < 0 else df)
    r = sp.rdrobust(sub, y="Y", x="X", c=c)
    globals()[f"sec5_5_tab_c{'m' + str(-c) if c < 0 else c}"] = rd(r)
    mi = r.model_info
    rows.append({"cutoff": c, "estimate": mi["conventional"]["estimate"],
                 "ci_low": mi["robust"]["ci"][0], "ci_high": mi["robust"]["ci"][1],
                 "robust p": mi["robust"]["pvalue"]})
tab5 = pd.DataFrame(rows)
print(tab5.round(3).to_string(index=False))
fig, ax = plt.subplots(figsize=(7, 4.5))
ax.errorbar(tab5.cutoff, tab5.estimate,
            yerr=[tab5.estimate - tab5.ci_low, tab5.ci_high - tab5.estimate], fmt="o", capsize=4)
ax.axhline(0, ls="--", color="black")
ax.set(xlabel="Cutoff (x = 0 true cutoff)", ylabel="RD Treatment Effect")
plt.show()

# %% [markdown]
# ## Snippet 34 and Table 6 (Figure 21) — Donut holes
#
# ```stata
# rdrobust Y X if abs(X) >= 0.3
# forvalues k = 0(0.1)0.5 {
#     rdrobust Y X if abs(X) >= `k'
# }
# ```

# %%
ex5_34 = rd(sp.rdrobust(df[df.X.abs() >= 0.3], y="Y", x="X"))
for k in range(6):
    r = sp.rdrobust(df[df.X.abs() >= k / 10], y="Y", x="X")
    globals()[f"sec5_6_tab_d{k}"] = rd(r)
    print(f"donut {k / 10:.1f}: estimate {r.model_info['conventional']['estimate']:.3f}, "
          f"robust p {r.model_info['robust']['pvalue']:.3f}, N = {r.n_obs}")

# %% [markdown]
# ## Figure 22 — Sensitivity to the bandwidth
#
# The MSE-optimal (17.239) and CER-optimal (11.629) bandwidths and twice each:
# ```stata
# foreach k in 17.239 34.478 11.629 23.258 {
#     rdrobust Y X, h(`k')
# }
# ```

# %%
rows = []
for i, hh in enumerate([17.239, 34.478, 11.629, 23.258], start=1):
    r = sp.rdrobust(df, y="Y", x="X", h=hh)
    globals()[f"sec5_22_fig_h{i}"] = rd(r)
    mi = r.model_info
    rows.append({"h": hh, "estimate": mi["conventional"]["estimate"],
                 "ci_low": mi["robust"]["ci"][0], "ci_high": mi["robust"]["ci"][1]})
fig22 = pd.DataFrame(rows)
fig, ax = plt.subplots(figsize=(7, 4.5))
ax.errorbar(fig22.h, fig22.estimate,
            yerr=[fig22.estimate - fig22.ci_low, fig22.ci_high - fig22.estimate], fmt="o", capsize=4)
ax.axhline(0, ls="--", color="black")
ax.set(xlabel="Bandwidth", ylabel="RD Treatment Effect")
plt.show()

PARITY_NOTES = {
    "ex5_29": "bandwidth: rdrobust 11.1.1 (Stata) / 2.1.1 (Python) pad the first pilot bandwidth (the range of each side) by 1 + sqrt(eps), so the farthest observation keeps a positive kernel weight; StatsPAI does not, and equals rdrobust 2.0.0 (h = 13.320048 vs 13.320403); with the padding StatsPAI gives Stata's numbers exactly; tau_bc is 0.0004, so the 3e-5 bandwidth gap shows as 2%" ,
    "sec5_4_tab_lpop1994": "bandwidth: rdrobust 11.1.1 (Stata) / 2.1.1 (Python) pad the first pilot bandwidth (the range of each side) by 1 + sqrt(eps), so the farthest observation keeps a positive kernel weight; StatsPAI does not, and equals rdrobust 2.0.0 (h = 13.320048 vs 13.320403); with the padding StatsPAI gives Stata's numbers exactly; tau_bc is 0.0004, so the 3e-5 bandwidth gap shows as 2%",
    "ex5_30": "the rdrobust bandwidth of ex5_29",
}

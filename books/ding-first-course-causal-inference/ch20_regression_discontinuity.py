# %% [markdown]
# # Chapter 20 — Regression discontinuity
#
# Peng Ding, *A First Course in Causal Inference* (2024), Chapter 20, redone
# with StatsPAI. The book's R code is
# [`original/chapter20.R`](original/chapter20.R); the Stata reference run is
# [`stata/ch20.do`](stata/ch20.do).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

from dn_data import data, save_draws
from dnfit import scalars, vector

warnings.filterwarnings("ignore")

# %% [markdown]
# ## Figure 20.2: the minimum legal drinking age (Carpenter and Dobkin)
#
# Death rates by cause against age in months around 21 (a figure only).

# %%
mlda = data("mlda")
fig, ax = plt.subplots(figsize=(9, 4))
for i, c in enumerate(mlda.columns[1:]):
    ax.scatter(mlda["agecell"], mlda[c], s=12, alpha=.5, marker="os^v<>Dpx"[i], label=c)
ax.axvline(21, color="k", alpha=.7)
ax.legend(ncol=3, fontsize=7)
plt.show()

# %% [markdown]
# ## Figure 20.3: four simulated discontinuities
#
# 500 units with X ~ N(0, 1), treatment Z = 1(X ≥ 0); the local effect at
# the cutoff is the coefficient of Z in `y ~ z + x + z:x`. The draws are saved
# for the Stata run.
#
# Stata: `regress y z x zx`

# %%
rng = np.random.default_rng(20)
n = 500
x = rng.standard_normal(n)
e = rng.normal(0, .5, (6, n))
save_draws("ch20_sim", x, e)
z = (x >= 0).astype(float)
designs = {
    1: (x + e[0], x + e[0] + 5),
    2: (x + e[1], x + e[1] + 1),
    3: (2 * x + e[2], 5 + .5 * x + e[3]),
    4: (2 * x + e[4], 1 + .5 * x + e[5]),
}
fig, axes = plt.subplots(2, 2, figsize=(9, 6))
for (k, (y0, y1)), ax in zip(designs.items(), axes.ravel()):
    y = z * y1 + (1 - z) * y0
    d = pd.DataFrame({"y": y, "z": z, "x": x, "zx": z * x})
    globals()[f"sec20_1_sim{k}"] = fit = sp.regress("y ~ z + x + zx", data=d)
    print(k, fit.params["z"], fit.conf_int().loc["z"].to_numpy())
    ax.scatter(x, y0, s=2, c="grey")
    ax.scatter(x, y1, s=2, c="grey")
    ax.scatter(x, y, s=2, c="k")
    ax.axvline(0, ls="--")
plt.show()

# %% [markdown]
# ## 20.2.4 Lee's (2008) U.S. House elections
#
# The Democratic vote share in the next election (`y`) against the margin of
# victory in this one (`x`), cutoff 0. `sp.rdrobust` with the defaults of R's
# `rdrobust`: local linear, triangular kernel, the MSE-optimal bandwidth.
#
# Stata: `rdrobust y x`

# %%
house = data("house")
rd = sp.rdrobust(house, "y", "x")
print(rd.summary())
conv, rob = rd.detail.iloc[0], rd.detail.iloc[1]
sec20_2_rdrobust = scalars(est=conv["estimate"], est_bc=rob["estimate"], se=conv["se"],
                           se_robust=rob["se"], h=rd.model_info["bandwidth_h"],
                           b=rd.model_info["bandwidth_b"])
print(rd.detail)

# %% [markdown]
# Stata's `rdrobust` (version 11.1.1) selects a slightly different bandwidth
# on these data (h = 0.1353 against 0.1356 in R's `rdrobust` 4.0.0 and
# StatsPAI, which agree to 1e-10; the running variable has mass points). With
# the bandwidths fixed at R's values the point estimates agree, the
# nearest-neighbour standard errors still differ by 0.2%:
#
# Stata: `rdrobust y x, h(0.135626307) b(0.240172012)`

# %%
h_r, b_r = rd.model_info["bandwidth_h"], rd.model_info["bandwidth_b"]
rd_h = sp.rdrobust(house, "y", "x", h=h_r, b=b_r)
sec20_2_rdrobust_fixed_h = scalars(est=rd_h.detail.iloc[0]["estimate"], est_bc=rd_h.detail.iloc[1]["estimate"],
                                   se=rd_h.detail.iloc[0]["se"], se_robust=rd_h.detail.iloc[1]["se"])
print(h_r, b_r)
PARITY_NOTES = {
    "sec20_2_rdrobust": "rdrobust versions: Stata rdrobust 11.1.1 selects h = 0.13530, b = 0.23984; "
    "R rdrobust 4.0.0 (the book) and sp.rdrobust select h = 0.13563, b = 0.24017 and agree with "
    "each other to 1e-10 (estimate 0.063725, bias-corrected 0.059370, se 0.010958 / 0.012530).",
    "sec20_2_rdrobust_fixed_h": "same h and b: the two point estimates agree to 1e-12; the "
    "nearest-neighbour standard errors differ by 0.2% (Stata 0.010935 / 0.012508, R and "
    "sp.rdrobust 0.010958 / 0.012530): Stata rdrobust 11.1.1 forms the nn residuals over mass "
    "points differently from R rdrobust 4.0.0, which StatsPAI follows.",
}

# %%
fig, ax = plt.subplots(figsize=(9, 4))
ax.scatter(house["x"], house["y"], s=1, c="k")
ax.axvline(0, color="grey")
plt.show()

# %% [markdown]
# ### Local linear regression on |X| ≤ h, h = 0.05, 0.06, …, 1
#
# Stata: `regress y z x zx if abs(x) <= h`

# %%
house["z"] = (house["x"] >= 0).astype(float)
house["zx"] = house["z"] * house["x"]
hh = np.round(np.arange(0.05, 1 + 1e-9, 0.01), 2)
local = []
for h in hh:
    f = sp.regress("y ~ z + x + zx", data=house[house["x"].abs() <= h])
    local.append((f.params["z"], f.std_errors["z"]))
local = np.array(local)
sec20_2_local_est = vector("h", local[:, 0])
sec20_2_local_se = vector("h", local[:, 1])
fig, ax = plt.subplots(figsize=(9, 4))
ax.errorbar(hh, local[:, 0], yerr=1.96 * local[:, 1], fmt="o", ms=2, color="k", lw=.5)
ax.set(xlabel="h", ylabel="point and interval estimates", title="subset linear regression: |X| < h")
plt.show()

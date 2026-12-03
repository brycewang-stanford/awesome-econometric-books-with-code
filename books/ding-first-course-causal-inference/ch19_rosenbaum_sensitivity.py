# %% [markdown]
# # Chapter 19 — Rosenbaum-style p-values for matched observational studies
#
# Peng Ding, *A First Course in Causal Inference* (2024), Chapter 19, redone
# with StatsPAI. The book's R code is
# [`original/chapter19.R`](original/chapter19.R); the Stata reference run is
# [`stata/ch19.do`](stata/ch19.do).
#
# Matched pairs from the LaLonde observational data (as in Chapter 15), then
# Rosenbaum's sensitivity analysis: how large can the odds ratio Γ of
# treatment within a pair be before the test of no effect stops rejecting?
# The book uses `sensitivitymw::senmw(method = "t")`, whose statistic is the
# sum of the pair differences; `sp.rosenbaum_bounds(method="t")` is the same
# test and returns the upper-bound p-value for every Γ on a grid.

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import statspai as sp

from dn_data import data
from dnfit import scalars

warnings.filterwarnings("ignore")

cps = data("cps1re74")
cps["u74"] = (cps["re74"] == 0).astype(float)
cps["u75"] = (cps["re75"] == 0).astype(float)
x_cps = ["age", "educ", "black", "hispan", "married", "nodegree", "re74", "re75", "u74", "u75"]

# %% [markdown]
# ## 19.3 Matching estimates, without and with bias correction
#
# Stata: `teffects nnmatch (re78 x*) (treat), atet metric(ivariance)` (and `biasadj(x*)`)

# %%
fits = {}
for lab, adj in (("match", False), ("match_adj", True)):
    r = sp.match(cps, "re78", "treat", x_cps, method="nnmatch", estimand="ATT",
                 metric="ivariance", bias_adjust=adj)
    r_iid = sp.match(cps, "re78", "treat", x_cps, method="nnmatch", estimand="ATT",
                     metric="ivariance", bias_adjust=adj, vce="iid")
    globals()[f"sec19_3_{lab}"] = scalars(est=r.estimate, se=r.se, se_iid=r_iid.se)
    print(lab, r.estimate, r.se, r_iid.se)

# %% [markdown]
# The matched pairs (ties kept, inverse-variance distance), as in Chapter 15.

# %%
X = cps[x_cps].to_numpy(float)
w = 1 / X.var(axis=0, ddof=1)
y = cps["re78"].to_numpy()
controls = np.flatnonzero(cps["treat"] == 0)
pairs = []
for i in np.flatnonzero(cps["treat"] == 1):
    d = ((X[controls] - X[i]) ** 2 * w).sum(axis=1)
    pairs += [(i, j) for j in controls[d <= d.min() * (1 + 1e-12)]]
pairs = np.array(pairs)
ytreated, ycontrol = y[pairs[:, 0]], y[pairs[:, 1]]


def gamma_star(treated, control, grid):
    r = sp.rosenbaum_bounds(treated, control, method="t", gamma_grid=grid)
    p = np.asarray(r.pvalue_upper)
    return r, p, grid[np.argmax(p >= 0.05)]


grid = np.round(np.arange(1, 1.4 + 1e-9, 0.001), 3)
sens, pvals, gstar = gamma_star(ytreated, ycontrol, grid)
at = {g: pvals[np.isclose(grid, g)][0] for g in (1.0, 1.1, 1.3)}
sec19_3_sens = scalars(gammastar=gstar, p1=at[1.0], p1_1=at[1.1], p1_3=at[1.3])
print("Gamma* =", gstar, sens.gamma_critical)

fig, axes = plt.subplots(1, 2, figsize=(10, 3.5))
axes[0].hist(ytreated - ycontrol, bins=30, density=True)
axes[1].plot(grid, pvals, "k")
axes[1].axhline(0.05, ls="--")
axes[1].axvline(gstar, ls="--")
axes[1].set(xlabel=r"$\Gamma$", ylabel="p-value")
plt.show()

# %% [markdown]
# ### Monte Carlo null distributions under Γ = 1, 1.1, 1.3
#
# The statistic is the sum of the positive pair differences; under the
# worst case for Γ each pair is positive with probability Γ / (1 + Γ).
# 10,000 draws each: Monte Carlo p-values (🎲 against Stata's own draws).

# %%
rng = np.random.default_rng(19)
dif = ytreated - ycontrol
tobs = np.sum((dif >= 0) * np.abs(dif))
MC = 10 ** 4
fig, axes = plt.subplots(3, 1, figsize=(8, 7), sharex=True)
for ax, g in zip(axes, (1.0, 1.1, 1.3)):
    null = (rng.random((MC, len(dif))) < g / (1 + g)) @ np.abs(dif)
    p = np.mean(null >= tobs)
    globals()[f"sec19_3_frt_g{str(g).replace('.', '_')}"] = p
    ax.hist(null, bins=30)
    ax.axvline(tobs, color="k")
    ax.set_title(f"Γ = {g}: p = {p:.3f}", fontsize=9)
plt.show()
PARITY_MC = {k: MC for k in ("sec19_3_frt_g1_0", "sec19_3_frt_g1_1", "sec19_3_frt_g1_3")}

# %% [markdown]
# ## Two more examples: `erpcp` and `lead250`

# %%
erpcp = data("erpcp")
_, p_e, g_e = gamma_star(erpcp.treated.to_numpy(), erpcp.control.to_numpy(),
                         np.round(np.arange(1, 5 + 1e-9, 0.005), 3))
sec19_3_erpcp = scalars(gammastar=g_e, p1=p_e[0])
lead = data("lead250")
_, p_l, g_l = gamma_star(lead.treated.to_numpy(), lead.control.to_numpy(),
                         np.round(np.arange(1, 2.5 + 1e-9, 0.001), 3))
sec19_3_lead250 = scalars(gammastar=g_l, p1=p_l[0])
print(g_e, g_l)

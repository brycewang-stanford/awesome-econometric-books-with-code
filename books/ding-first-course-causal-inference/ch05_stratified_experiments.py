# %% [markdown]
# # Chapter 5 — Stratification and post-stratification in randomized experiments
#
# The book's R code is [`original/chapter05.R`](original/chapter05.R); the
# Stata reference run is [`stata/ch05.do`](stata/ch05.do).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm, rankdata

from dn_data import data, save_draws
from dnfit import scalars

warnings.filterwarnings("ignore")

# %% [markdown]
# ## 5.2.2 The Pennsylvania re-employment bonus experiment: FRT in a stratified experiment
#
# The outcome is the log of the unemployment duration, the strata are the
# quarters of entry. Two statistics: the stratified difference in means
# `τ̂_S = Σ π_k τ̂_k` and the stratified Wilcoxon `W_S = Σ W_k / π_k`. The
# treatment is permuted within quarters 1,000 times; the p-value is the
# share of permutations with a statistic at most the observed one. Stata
# draws its own permutations (`permute ..., strata(quarter) left`): 🎲.

# %%
penn = data("Penn46")
penn["y"] = np.log(penn["duration"])
z = penn["treatment"].to_numpy()
y = penn["y"].to_numpy()
block = penn["quarter"].to_numpy()
levels = np.unique(block)


def stat_sre(Z):
    """tau_S and W_S for every row of the assignment matrix Z."""
    tau, W = 0.0, 0.0
    for k in levels:
        m = block == k
        zk, yk = Z[:, m], y[m]
        pik = m.mean()
        n1 = zk.sum(1)
        tau = tau + pik * ((zk @ yk) / n1 - ((1 - zk) @ yk) / (m.sum() - n1))
        W = W + ((zk @ rankdata(yk)) - n1 * (n1 + 1) / 2) / pik
    return tau, W


obs = stat_sre(z[None, :])
# the stratified difference in means is also sp.difference_in_means(blocks=)
sre = sp.difference_in_means(penn, "y", "treatment", blocks="quarter")
sec5_2_stats = scalars(tau=obs[0][0], W=obs[1][0])
print(sre.estimate, obs)

rng = np.random.default_rng(5)
MC = 1000
Z = np.tile(z, (MC, 1)).astype(float)
for k in levels:
    idx = np.flatnonzero(block == k)
    for r in range(MC):
        Z[r, idx] = rng.permutation(z[idx])
T, W = stat_sre(Z)
sec5_2_frt_tau = float(np.mean(T <= obs[0][0]))
sec5_2_frt_W = float(np.mean(W <= obs[1][0]))
PARITY_MC = {"sec5_2_frt_tau": MC, "sec5_2_frt_W": MC}
print(sec5_2_frt_tau, sec5_2_frt_W)

fig, ax = plt.subplots(2, 1, figsize=(8, 5))
ax[0].hist(T, bins=20, color="grey"); ax[0].axvline(obs[0][0], color="k")
ax[1].hist(W, bins=20, color="grey"); ax[1].axvline(obs[1][0], color="k")
plt.show()

# %% [markdown]
# ## 5.3.2 Neyman's estimator in stratified experiments: a simulation
#
# Five large strata (80 units, 50 treated) and fifty small ones (8 units,
# 5 treated): the variance of `τ̂_S` over 10,000 randomizations and the
# average of its variance estimator. NumPy draws once (seed 5); the
# do-file reads the same draws.


# %%
def neyman_sre_rows(Z, y1, y0, x):
    tau, var = 0.0, 0.0
    N = len(x)
    for k in np.unique(x):
        m = x == k
        zk = Z[:, m]
        n1 = zk.sum(1); n0 = m.sum() - n1
        yk = zk * y1[m] + (1 - zk) * y0[m]
        m1 = (zk * yk).sum(1) / n1; m0 = ((1 - zk) * yk).sum(1) / n0
        v1 = ((zk * (yk - m1[:, None]) ** 2).sum(1)) / (n1 - 1)
        v0 = (((1 - zk) * (yk - m0[:, None]) ** 2).sum(1)) / (n0 - 1)
        pik = m.sum() / N
        tau = tau + pik * (m1 - m0)
        var = var + pik ** 2 * (v1 / n1 + v0 / n0)
    return tau, var


sims = {}
for lab, K, nk, nk1, rate in [("large", 5, 80, 50, lambda x: x), ("small", 50, 8, 5, lambda x: np.log(x + 1))]:
    x = np.repeat(np.arange(1, K + 1), nk)
    y0 = rng.exponential(1 / rate(x))
    y1 = y0 + 1
    zb = np.r_[np.ones(nk1), np.zeros(nk - nk1)]
    Z = np.array([np.concatenate([rng.permutation(zb) for _ in range(K)]) for _ in range(10_000)])
    save_draws(f"ch05_{lab}", y0, Z)
    t, v = neyman_sre_rows(Z, y1, y0, x)
    sims[lab] = dict(mean=t.mean(), var=t.var(ddof=1), est_var=v.mean())
sec5_3_large = scalars(**sims["large"])
sec5_3_small = scalars(**sims["small"])
print(pd.DataFrame(sims).round(5))

# %% [markdown]
# ## 5.3.2 Neyman's analysis of the Pennsylvania data
#
# Stata: `regress y i.quarter##i.treatment` margins? The stratified estimate
# and its standard error are computed stratum by stratum in the do-file.

# %%
sec5_3_penn = scalars(est=sre.estimate, se=sre.se)
print(sre.estimate, sre.se)

# %% [markdown]
# ## 5.4.1 Post-stratification of a binary outcome (numbers from the book's table)

# %%
n11, n10, n21, n20 = 98 + 8, 115 + 5, 76 + 22, 69 + 16
y11, y10, y21, y20 = 98 / n11, 115 / n10, 76 / n21, 69 / n20
ace1, ace2 = y11 - y10, y21 - y20
var1 = y11 * (1 - y11) / n11 + y10 * (1 - y10) / n10
var2 = y21 * (1 - y21) / n21 + y20 * (1 - y20) / n20
n1s, n2s = n11 + n10, n21 + n20
ns = n1s + n2s
ace = n1s / ns * ace1 + n2s / ns * ace2
var = (n1s / ns) ** 2 * var1 + (n2s / ns) ** 2 * var2
y1c, y0c = 174 / 204, 184 / 205
ace_c = y1c - y0c
var_c = y1c * (1 - y1c) / 204 + y0c * (1 - y0c) / 205
sec5_4_post = scalars(est1=ace1, est2=ace2, est=ace, est_crude=ace_c, se1=np.sqrt(var1),
                      se2=np.sqrt(var2), se=np.sqrt(var), se_crude=np.sqrt(var_c))
print(sec5_4_post.params.round(3))

# %% [markdown]
# ## 5.4.2 Chong et al. (2016): physician versus control
#
# Stratified by class level, then post-stratified by class level × anaemia.
#
# Stata: the stratum-by-stratum Neyman estimator (program `neyman_sre` in the do-file)

# %%
chong = data("chong")
phys = chong[chong["treatment"] != "Soccer Player"].copy()
phys["z"] = (phys["treatment"] == "Physician").astype(int)
phys["sps"] = phys["class_level"].astype(str) + "." + phys["anemic_base_re"].astype(str)
tauS = sp.difference_in_means(phys, "gradesq34", "z", blocks="class_level")
tauSPS = sp.difference_in_means(phys, "gradesq34", "z", blocks="sps")
rows = {}
for lab, r in (("strat", tauS), ("post", tauSPS)):
    t = r.estimate / r.se
    rows[lab] = dict(est=r.estimate, se=r.se, t=t, p=2 * norm.sf(abs(t)))
sec5_4_chong_strat = scalars(**rows["strat"])
sec5_4_chong_post = scalars(**rows["post"])
print(pd.DataFrame(rows).T.round(3))

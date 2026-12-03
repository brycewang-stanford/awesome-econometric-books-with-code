# %% [markdown]
# # Chapter 3 — Completely randomized experiments and the Fisher randomization test
#
# The book's R code is [`original/chapter03.R`](original/chapter03.R); the
# Stata reference run is [`stata/ch03.do`](stata/ch03.do). The data are the
# 445 men of LaLonde's NSW experiment (`Matching::lalonde`).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import rankdata

from dn_data import data
from dnfit import scalars

warnings.filterwarnings("ignore")

lalonde = data("lalonde")
z = lalonde["treat"].to_numpy()
y = lalonde["re78"].to_numpy()

# %% [markdown]
# ## 3.4 Test statistics
#
# The difference in means divided by its pooled (`var.equal = TRUE`) and
# unpooled standard errors, Wilcoxon's rank sum `W` of the treated
# (minus its minimum, as R reports it) and the Kolmogorov–Smirnov `D`.
#
# Stata: `ttest re78, by(treat) reverse` · `ttest ..., unequal reverse` ·
# `ranksum re78, by(treat)` · `ksmirnov re78, by(treat)`

# %%
t_eq = sp.ttest(lalonde, "re78", by="treat", reverse=True)
t_uneq = sp.ttest(lalonde, "re78", by="treat", unequal=True, reverse=True)
rs = sp.ranksum(lalonde, "re78", "treat")
ks = sp.ksmirnov(lalonde, "re78", "treat")
n1 = int(z.sum())
W = rs.table.loc[1, "rank_sum"] - n1 * (n1 + 1) / 2
sec3_4_stats = scalars(t_eq=t_eq.statistic, t_uneq=t_uneq.statistic, W=W, D=ks.statistic)
print(sec3_4_stats.params)

# %% [markdown]
# ## 3.4 The Monte Carlo Fisher randomization test
#
# 10,000 random permutations of the treatment. The one-sided p-value is the
# share of permutations with a statistic at least as large as the observed
# one. Stata draws its own permutations (`permute treat ..., reps(10000)
# right`), so the p-values agree up to Monte Carlo error (🎲).

# %%
rng = np.random.default_rng(3)
MC = 10_000
Z = np.array([rng.permutation(z) for _ in range(MC)])
n0 = len(z) - n1
m1 = (Z * y).sum(1) / n1
m0 = ((1 - Z) * y).sum(1) / n0
v1 = ((Z * (y - m1[:, None]) ** 2).sum(1)) / (n1 - 1)
v0 = (((1 - Z) * (y - m0[:, None]) ** 2).sum(1)) / (n0 - 1)
sp2 = ((n1 - 1) * v1 + (n0 - 1) * v0) / (n1 + n0 - 2)
T_eq = (m1 - m0) / np.sqrt(sp2 * (1 / n1 + 1 / n0))
T_uneq = (m1 - m0) / np.sqrt(v1 / n1 + v0 / n0)
r = rankdata(y)
T_W = (Z * r).sum(1) - n1 * (n1 + 1) / 2
order = np.argsort(y, kind="stable")
ys = y[order]
last = np.r_[ys[1:] != ys[:-1], True]           # end of each block of ties
F1 = np.cumsum(Z[:, order], 1)[:, last] / n1
F0 = np.cumsum(1 - Z[:, order], 1)[:, last] / n0
T_D = np.abs(F1 - F0).max(1)

obs = sec3_4_stats.params
sec3_4_frt_t_eq = float(np.mean(T_eq >= obs["t_eq"]))
sec3_4_frt_t_uneq = float(np.mean(T_uneq >= obs["t_uneq"]))
sec3_4_frt_W = float(np.mean(T_W >= obs["W"]))
sec3_4_frt_D = float(np.mean(T_D >= obs["D"] - 1e-12))
print(np.round([sec3_4_frt_t_eq, sec3_4_frt_t_uneq, sec3_4_frt_W, sec3_4_frt_D], 3))
PARITY_MC = {k: MC for k in ["sec3_4_frt_t_eq", "sec3_4_frt_t_uneq", "sec3_4_frt_W", "sec3_4_frt_D"]}

# %%
fig, ax = plt.subplots(2, 2, figsize=(8, 6))
for a, T, o, lab in zip(ax.ravel(), [T_eq, T_uneq, T_W, T_D], obs, ["t (equal var)", "t (unequal var)", "W", "D"]):
    a.hist(T, bins=40, color="grey", density=True)
    a.axvline(o, color="k")
    a.set_xlabel(lab)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## 3.4 Asymptotic p-values
#
# Two-sided p-values from the large-sample distributions. R's
# `wilcox.test` applies a continuity correction and Stata's `ranksum` does
# not, and R's `ks.test` with ties uses the asymptotic Kolmogorov
# distribution while Stata's `ksmirnov` corrects it for small samples, so the
# last two numbers are compared with Stata, not with the book's.

# %%
sec3_4_asym = scalars(t_eq=t_eq.pvalue, t_uneq=t_uneq.pvalue, W=rs.pvalue, D=ks.pvalue)
print(sec3_4_asym.params.round(3))

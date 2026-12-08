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
# # Section 19.2 and the help pages — U-statistics in two large studies (homocysteine, periodontal disease)
#
# Rosenbaum, *Design of Observational Studies* (2nd ed., 2020). The DOS2
# help pages for `hcyst` and `periodontal` reproduce analyses from
# Rosenbaum (2011, 2013, 2017) with the statistics of Section 19.2
# (U-statistics) and the amplification of Section 3.6; we put them together
# here. Analysed with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI);
# Stata reference: [`stata/ch19.do`](stata/ch19.do).
#
# | Book (R, DOS2 / sensitivitymult) | StatsPAI | Stata 18 reference |
# |---|---|---|
# | `tapply(x, z, mean)` | `df.groupby("z").mean()` | `summarize ... if z == ...` |
# | `senWilcox(y, gamma)` | `sp.rosenbaum_bounds(y, 0, gamma_grid=...)` | `rbounds` (SSC) |
# | `senU(y, gamma, m, m1, m2)` | `sp.weighted_rank(y, gamma, phi=(m, m1, m2))` | closed form in Mata ([`psenu.ado`](stata/psenu.ado)) |
# | `amplify(gamma, lambda)` | `sp.amplify(gamma, lambda)` | closed form (ΓΛ − 1)/(Λ − Γ) |
#
# Both studies have more than 50 pairs (548 and 441), so R's `senU` uses
# its large-sample scores, the ones `sp.weighted_rank` uses: StatsPAI
# reproduces the book's numbers here (compare the previous script, where
# the small studies use exact scores).
#
# **Not covered.** `crosscut` and `crosscutplot` (the cross-cut test of
# Rosenbaum 2017 used as a second evidence factor), the Huber M-tests of
# `sensitivitymult::senm` (pairs against triples, inner trimming:
# R 0.22262, 0.037064, 0.013664 at Γ = 1.75 for hcyst; 0.0012333 and
# 0.0065207 for periodontal), `senmCI`, and `frontseat`'s `senmv`
# (Rosenbaum 2015) — none has a StatsPAI counterpart (see the problem
# report). The boxplots are not drawn.
#
# Original code for this chapter: [`hcyst.Rd`](original/man/hcyst.Rd),
# [`periodontal.Rd`](original/man/periodontal.Rd),
# [`senU.R`](original/R/senU.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from dos_data import read
from dosfit import scalars, rbounds_table, pair_diff


def senu(dif, phi, gammas):
    """sp.weighted_rank on pairs (treated, control) = (d, 0): senU(exact=FALSE)."""
    y = np.column_stack([dif, np.zeros(len(dif))])
    res = sp.weighted_rank(y, gamma=list(gammas), phi=phi)
    print(res.detail)
    return scalars(**{f"g{k + 1}": p for k, p in enumerate(res.detail["pvalue"])})


hcyst = read("hcyst")
hcyst["ind"] = np.tile([1, 2, 3], 548)
pairs = hcyst[hcyst["ind"] != 3].copy()
pairs["lhcy"] = np.log(pairs["homocysteine"])
y = pair_diff(pairs, "lhcy")

# %% [markdown]
# ## Homocysteine and smoking — covariate means by group (548 smokers, 1,096 controls)
# R: `tapply(age, z, mean)` = 45.290 (smokers), 45.453 (controls)

# %%
cov = ["female", "age", "black", "education", "povertyr", "bmi", "p"]
means = hcyst.groupby("z")[cov].mean()
print(means.T)
ex19_2_hcyst_means = scalars(**{f"{v}_{z}": means.loc[z, v] for z in (1, 0) for v in cov})

# %% [markdown]
# ## Pairs (smoker and first control): Wilcoxon's bound at Γ = 1, 1.53
# R: `senWilcox(y, gamma=1.53)` = 0.054096 (2.95e-9 at Γ = 1); Stata: `rbounds y, gamma(1 1.53)`

# %%
r, ex19_2_hcyst_senwilcox = rbounds_table(y, [1, 1.53])
print(r.detail)

# %% [markdown]
# ## U-statistics (5, 4, 5) at Γ = 1.53 and (8, 7, 8) at Γ = 1.53, 1.7
# R: 0.020883; 0.0078741, 0.043554

# %%
ex19_2_hcyst_u545 = senu(y, (5, 4, 5), [1.53])
ex19_2_hcyst_u878 = senu(y, (8, 7, 8), [1.53, 1.7])

# %% [markdown]
# ## Amplification of Γ = 1.53, 1.7 and 1.75
# R: `amplify(1.53, c(2, 3))` = 4.383, 2.442; `amplify(1.7, c(2, 3))` = 8, 3.154;
# `amplify(1.75, c(2, 3, 10))` = 10, 3.4, 2

# %%
a153 = sp.amplify(1.53, [2, 3])
a17 = sp.amplify(1.7, [2, 3])
a175 = sp.amplify(1.75, [2, 3, 10])
print(a153, a17, a175)
ex19_2_hcyst_amplify = scalars(g153_2=a153[0], g153_3=a153[1], g17_2=a17[0], g17_3=a17[1],
                             g175_2=a175[0], g175_3=a175[1], g175_10=a175[2])

# %% [markdown]
# ## Smoking and periodontal disease (441 pairs; Rosenbaum 2017, Section 2.3)
# R: `senWilcox(y, gamma=2.76)` = 0.049259 (Stata `rbounds`: 0.049280, see the comment below); `senU` (5, 4, 5) at Γ = 2.77 = 0.0019887,
# (8, 6, 8) at Γ = 2.77, 3.5 = 0.00066433, 0.030382

# %%
perio = read("periodontal")
yp = pair_diff(perio, "pcteither")
r, ex19_2_perio_senwilcox = rbounds_table(yp, [1, 2.76])
print(r.detail)
ex19_2_perio_senwilcox_p = scalars(g1=r.detail["p_upper"].iloc[0], g2=r.detail["p_upper"].iloc[1])
# Stata's rbounds ranks |d| stored as float when it computes the statistic, so
# two pairs of distinct differences (equal to 7 digits) tie there and its sig+
# at Γ = 2.76 is 0.049280 instead of 0.049259 (R, StatsPAI). The bound is
# therefore compared with a double-precision computation (`psenw.ado`); the
# rbounds row keeps the estimates and the interval.
ex19_2_perio_senwilcox.params = ex19_2_perio_senwilcox.params.drop("sigp_2")
ex19_2_perio_senwilcox.std_errors = ex19_2_perio_senwilcox.std_errors.drop("sigp_2")
ex19_2_perio_u545 = senu(yp, (5, 4, 5), [2.77])
ex19_2_perio_u868 = senu(yp, (8, 6, 8), [2.77, 3.5])

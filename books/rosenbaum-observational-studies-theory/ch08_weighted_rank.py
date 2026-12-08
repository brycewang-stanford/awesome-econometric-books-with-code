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
# # Chapter 8 — Weighted rank statistics and their sensitivity to bias
#
# Rosenbaum, *An Introduction to the Theory of Observational Studies*
# (2025), Table 8.1 and the examples of the author's R package
# weightedRank 0.7.2 (`wgtRank`, `wgtRanktt`, `wgtRankCI`, `wgtRankC`) and
# of iTOS 1.0.3 (`amplify`, `noether`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch08.do`](stata/ch08.do), a Mata port of the R
# functions in [`stata/itos_setup.do`](stata/itos_setup.do) (Stata has no
# command for these sensitivity analyses).
#
# Data: `aHDL`, 406 matched blocks of 4 (a daily drinker, then a rarely,
# a never and a past binge drinker), HDL cholesterol; `aHDLe`, 722 blocks of 4.
#
# | R | StatsPAI | Stata (Mata) |
# |---|---|---|
# | `wgtRank(y, gamma, phi="wilc"/"quade"/"u868"/"u878")` | `sp.weighted_rank(y, gamma=, phi="wilcoxon"/"quade"/"u868"/"u878")` | `itos_wgtrank(y, phi, gamma)` |
# | `wgtRank(y, phifunc=brown)` | `phi=<callable>` | `phi "brown"` |
# | `wgtRanktt(y, phi1, phi2, gamma)` | `phi=[phi1, phi2]` (`detail["pvalue_joint"]`, `diagnostics["correlation"]`) | `itos_wgtranktt` |
# | `wgtRankCI(y, phi, gamma)` | `estimates=True` | — |
# | `wgtRankC(y, phi, gamma)` | `conditional=True` | `itos_wgtrankc` |
# | `amplify(gamma, lambda)` | `sp.amplify` | `(gamma*lambda-1)/(lambda-gamma)` |
# | `noether(y, f, gamma)` | `sp.noether_test(y, f=, gamma=)` | `itos_noether` |
#
# **Scale.** StatsPAI reports the statistic, its null expectation and its
# variance as sums over the I blocks; the R functions report means (divided
# by I, the variance by I²). The p-values and deviates are the same.
# The do-file writes StatsPAI's scale.
#
# **Conditional test (`wgtRankC`).** StatsPAI and `wgtRankC` agree when no
# block has a tie at its maximum or minimum. With ties at the extremes
# `wgtRankC` scores the extreme individuals by their average ranks and
# StatsPAI by 1 (maximum) or 0 (minimum), as the author's general function
# `gwgtRankC` does (examples `ex8_5_*`; see `PARITY_NOTES` and the
# StatsPAI problems file).
#
# **Random numbers.** `noether`'s example draws `rnorm(1000) + 0.5` with
# R's generator; here the draws come from NumPy (`itos_data.noether_draws`)
# and Stata reads the same draws.
#
# **Not compared.** The conditional test with two treated individuals per
# block (`gwgtRankC` on `Peri24and15`): StatsPAI agrees with R, but the
# Mata port covers one treated individual per block. `wgtRankCI`: no Stata
# reference (StatsPAI agrees with R).
#
# **Not covered.** The `PeriND` example (only tables of within-block
# ranges, and a rebuild from `aamatch::PeriMatched`); boxplots.
#
# Original code: [`aHDL.Rd`](original/iTOS/man/aHDL.Rd) (Table 8.1),
# [`wgtRank.Rd`](original/weightedRank/man/wgtRank.Rd),
# [`wgtRanktt.Rd`](original/weightedRank/man/wgtRanktt.Rd),
# [`wgtRankCI.Rd`](original/weightedRank/man/wgtRankCI.Rd),
# [`wgtRankC.Rd`](original/weightedRank/man/wgtRankC.Rd),
# [`amplify.Rd`](original/iTOS/man/amplify.Rd),
# [`noether.Rd`](original/iTOS/man/noether.Rd),
# [`gwgtRankC.Rd`](original/weightedRank/man/gwgtRankC.Rd).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import itos_data
from itfit import blocks, scalars, wr_fit, wr_terms

aHDL = itos_data.read("aHDL")
y = blocks(aHDL["hdl"], 4)  # 406 x 4, the daily drinker first
y.shape


# %% [markdown]
# ## Table 8.1: four weightings of the blocks at Γ = 5

# %%
ex8_1_wilc = wr_fit(sp.weighted_rank(y, gamma=5, phi="wilcoxon"))
ex8_1_quade = wr_fit(sp.weighted_rank(y, gamma=5, phi="quade"))
ex8_1_u868 = wr_fit(sp.weighted_rank(y, gamma=5, phi="u868"))
ex8_1_u878 = wr_fit(sp.weighted_rank(y, gamma=5, phi="u878"))
pd.DataFrame({k: v.params for k, v in
              [("wilc", ex8_1_wilc), ("quade", ex8_1_quade),
               ("u868", ex8_1_u868), ("u878", ex8_1_u878)]})

# %% [markdown]
# The same four statistics in a randomized experiment (Γ = 1).

# %%
g1 = {}
for ph, name in [("wilcoxon", "wilc"), ("quade", "quade"), ("u868", "u868"), ("u878", "u878")]:
    g1.update(wr_terms(sp.weighted_rank(y, gamma=1, phi=ph), name + "_"))
ex8_1_g1 = scalars(**g1)
ex8_1_g1

# %% [markdown]
# ## Other values of Γ, a user-defined weighting, amplification

# %%
cases = [("wilcoxon", 3.5, "wilc35"), ("quade", 3.5, "quade35"), ("quade", 4.5, "quade45"),
         ("quade", 4.6, "quade46"), ("u868", 5.4, "u868_54"), ("u878", 6, "u878_6")]
gm = {}
for ph, g, name in cases:
    r = sp.weighted_rank(y, gamma=g, phi=ph)
    gm[name + "_pval"], gm[name + "_dev"] = r.pvalue, r.deviate
ex8_2_gammas = scalars(**gm)
ex8_2_gammas


# %%
def brown(p):
    """Brown's weights: 0, 1/2, 1 for the lower, middle and upper third of
    the ranked block ranges. Cast to float: two NumPy boolean arrays add as
    logical OR, not as 0/1."""
    p = np.asarray(p)
    return ((p >= .333).astype(float) + (p >= .667)) / 2


ex8_2_brown = wr_fit(sp.weighted_rank(y, gamma=4.7, phi=brown))
ex8_2_brown

# %%
amp = {f"a{str(g).replace('.', '')}_8": sp.amplify(g, 8) for g in (3.5, 4.6, 5.4, 6)}
amp.update({f"a4_{lam}": v for lam, v in zip(range(5, 20), sp.amplify(4, np.arange(5, 20)))})
ex8_2_amplify = scalars(**amp)
ex8_2_amplify

# %% [markdown]
# ## Testing twice: two weightings with one joint p-value (`wgtRanktt`)

# %%
def tt(phis, g):
    r = sp.weighted_rank(y, gamma=g, phi=phis)
    return scalars(pjoint=r.pvalue, cor12=r.diagnostics["correlation"][0][1],
                   dev1=r.detail["deviate"].iloc[0], dev2=r.detail["deviate"].iloc[1])


ex8_3_tt1 = tt(["wilcoxon", "quade"], 4.4)
ex8_3_tt2 = tt(["u868", "u878"], 5.9)
ex8_3_tt3 = tt(["u878", brown], 5.8)
pd.DataFrame({"wilc+quade 4.4": ex8_3_tt1.params, "u868+u878 5.9": ex8_3_tt2.params,
              "u878+brown 5.8": ex8_3_tt3.params})

# %% [markdown]
# ## Confidence intervals (`wgtRankCI`)
#
# Not compared (no Stata reference). R gives, for the Wilcoxon weighting,
# the estimate 13 and the one-sided interval [11, ∞) at Γ = 1, and the
# interval [−1, ∞) with the estimate range [1, 24] at Γ = 3.7; for u878 at
# Γ = 3.7, [3.5, ∞) and [6, 21].

# %%
for ph, g in [("wilcoxon", 1), ("wilcoxon", 3.7), ("u878", 3.7)]:
    r = sp.weighted_rank(y, gamma=g, phi=ph, estimates=True)
    print(ph, g, "estimate", np.round(r.estimate, 4), "interval", np.round(r.conf_int, 4))

# %% [markdown]
# ## The conditional test (`wgtRankC`) on `aHDLe`
#
# The example reorders the columns, `y[, c(1, 3, 2, 4)]`.

# %%
ye = blocks(itos_data.read("aHDLe")["hdl"], 4)[:, [0, 2, 1, 3]]


def cond(yy, ph, g):
    r = sp.weighted_rank(yy, gamma=g, phi=ph, conditional=True)
    d = r.diagnostics
    return scalars(pval=r.pvalue, dev=r.deviate, used=d["n_decisive"],
                   tied=d["n_blocks_tied_extremes"])


ex8_5_c665 = cond(ye, "u878", 6.65)
ex8_5_c624 = cond(ye, "u868", 6.24)
ex8_5_c528 = cond(ye, "quade", 5.28)
ex8_5_c49 = cond(ye, "wilcoxon", 4.9)
pd.DataFrame({"u878 6.65": ex8_5_c665.params, "u868 6.24": ex8_5_c624.params,
              "quade 5.28": ex8_5_c528.params, "wilc 4.9": ex8_5_c49.params})

# %% [markdown]
# The blocks with exactly one individual at the maximum and one at the
# minimum (no ties at the extremes): StatsPAI and R agree there.

# %%
mx, mn = ye.max(1), ye.min(1)
nt = (ye == mx[:, None]).sum(1) + (ye == mn[:, None]).sum(1)
ynt = ye[(nt == 2) & (mx > mn)]
r1 = sp.weighted_rank(ynt, gamma=6.65, phi="u878", conditional=True)
r2 = sp.weighted_rank(ynt, gamma=6.65, phi="wilcoxon", conditional=True)
ex8_5_notie = scalars(u878_pval=r1.pvalue, u878_dev=r1.deviate,
                      wilc_pval=r2.pvalue, wilc_dev=r2.deviate)
print(len(ynt), "blocks")
ex8_5_notie

# %% [markdown]
# ## Noether's test on the pairs with the largest |differences|

# %%
yn = itos_data.noether_draws()
n0 = sp.noether_test(yn, f=0, gamma=3)
n23 = sp.noether_test(yn, f=2 / 3, gamma=3)
ex8_6_noether = scalars(f0_used=n0.diagnostics["n_pairs_used"], f0_pos=n0.diagnostics["n_positive"],
                        f0_pval=n0.pvalue, f23_used=n23.diagnostics["n_pairs_used"],
                        f23_pos=n23.diagnostics["n_positive"], f23_pval=n23.pvalue)
ex8_6_noether

# %% [markdown]
# ## Pairs of pairs: periodontal disease and smoking (`Peri24and15`)
#
# The example of `gwgtRankC`: 606 blocks of two matched pairs (columns 1
# and 3 treated). `sp.weighted_rank` takes the treated individuals as a
# 0/1 array (`treated=z`). With two treated individuals per block the
# conditional test has no Stata reference (the Mata port covers one treated
# individual per block): StatsPAI's p-values are printed and agree with R's
# to 1e-12 (notes). `wgtRank` on the same matrix (only column 1 treated, as
# the help page writes it) and `gwgtRankC` on the 1,212 pairs are compared.

# %%
peri = itos_data.read("Peri24and15")
perD = blocks(peri.loc[peri["pair"] == 1, "pd"], 4)
z = np.zeros(perD.shape, dtype=int)
z[:, [0, 2]] = 1
for g, ph in [(11, (20, 19, 20)), (7, (8, 7, 8)), (4.5, (2, 2, 2))]:
    print("gwgtRankC gamma", g, "phi", ph, "p =",
          sp.weighted_rank(perD, treated=z, gamma=g, phi=ph, conditional=True).pvalue)
ex8_7_peri_w = scalars(**{f"g{g}_pval": sp.weighted_rank(perD, gamma=g, phi="u878").pvalue for g in (7, 5, 3)})
uperD = np.vstack([perD[:, :2], perD[:, 2:]])
r = sp.weighted_rank(uperD, gamma=7, phi=(20, 19, 20), conditional=True)
ex8_7_peri_u = scalars(pval=r.pvalue, dev=r.deviate)
ex8_7_peri_w

# %%
PARITY_NOTES = {
    "ex8_1_wilc": "R wgtRank (means over 406 blocks): p 0.942885657, deviate -1.579468284, "
                  "statistic 3.163793103 = 1284.5/406; identical.",
    "ex8_1_u878": "R: p 0.005047442, deviate 2.572562080; identical.",
    "ex8_5_c665": "R wgtRankC: p 0.049985886, deviate 1.644990, 450 blocks used, 43 with tied "
                  "extremes; StatsPAI 0.0511 / 57, which is what R's gwgtRankC(ye, 1, gamma=6.65, "
                  "m=8, m1=7, m2=8) gives (p 0.0511478289). wgtRankC scores tied extremes by "
                  "average ranks, gwgtRankC and StatsPAI by 1/0; without ties they agree (ex8_5_notie).",
    "ex8_5_c624": "R wgtRankC: p 0.048626964, deviate 1.658315; the same difference as ex8_5_c665 "
                  "(43 blocks with tied extremes, scored by average ranks in wgtRankC, by 1/0 in "
                  "gwgtRankC and StatsPAI).",
    "ex8_5_c528": "R wgtRankC: p 0.049351377, deviate 1.651175; the same difference as ex8_5_c665 "
                  "(43 blocks with tied extremes, scored by average ranks in wgtRankC, by 1/0 in "
                  "gwgtRankC and StatsPAI).",
    "ex8_5_c49": "R: p 0.499007600, deviate 0.002487580.",
    "ex8_5_notie": "Blocks without ties at the extremes: R gives u878 p 0.05477028 and "
                   "Wilcoxon p 0.9021018, as StatsPAI and the Mata port.",
    "ex8_7_peri_u": "R gwgtRankC on the 1,212 pairs: p 0.195912854. With two treated per block "
                    "(not compared) R gives 0.039766086 (Gamma 11), 0.044008909 (7), 0.041938361 (4.5); "
                    "StatsPAI the same to 1e-12.",
    "ex8_6_noether": "Draws from NumPy, read by Stata. With R's draws (set.seed(1)) R gives "
                     "f=2/3: 334 pairs, 274 positive, p 0.0013552.",
}

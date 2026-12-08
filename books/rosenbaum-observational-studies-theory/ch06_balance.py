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
# # Chapter 6 — Is the matched sample balanced?
#
# Rosenbaum, *An Introduction to the Theory of Observational Studies*
# (2025): the balance of the matched sample `bingeM` (the examples of
# `bingeM` and `evalBal` in the author's R package iTOS 1.0.3), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# `bingeM` holds 206 matched blocks: a binge drinker (B), a never binge
# drinker (N) and a past binge drinker (P).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `tapply(x, AlcGroup, median / mean)` | pandas `groupby` | `summarize, detail` by group |
# | `evalBal(z, x, reps)$actual` | `sp.balance_vs_randomization(df, "z", covs).table["actual"]` | `ranksum` (with R's continuity correction from `r(sum_obs)`, `r(sum_exp)`, `r(Var_a)`); 2×2 χ² with Yates' correction in Mata |
# | `evalBal(...)$simBetter` | `.table["share_better"]` | — (random) |
# | `sensitivitymv::truncatedP(p, trunc)` | `sp.truncated_product(p, trunc)` | `itos_truncp` |
#
# `evalBal` uses Wilcoxon's rank-sum test for a covariate with more than
# two values and the χ² test for a 2×2 table (with Yates' correction,
# R's default) otherwise; `tProduct` is the product of the p-values at or
# below `trunc` (1 if there are none). StatsPAI does the same
# (`test="auto"`).
#
# **Simulated randomized experiments.** `evalBal` draws 100 random
# treatment assignments with R's generator (`set.seed(5)`); StatsPAI draws
# its own. The shares of simulated experiments better balanced than the
# matched sample are printed, not compared (R's counts are in the notes).
#
# **Chapter number.** The help pages do not say where in the book the
# balance check appears; this script keeps the number of the porting plan.
#
# Original code: [`bingeM.Rd`](original/iTOS/man/bingeM.Rd),
# [`evalBal.Rd`](original/iTOS/man/evalBal.Rd),
# [`evalBal.R`](original/iTOS/R/evalBal.R).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import itos_data
from itfit import scalars

bingeM = itos_data.read("bingeM")
bingeM["AlcGroup"].value_counts().sort_index()

# %% [markdown]
# ## Medians and means by group

# %%
g = bingeM.groupby("AlcGroup", observed=True)
desc = {}
for v in ["age", "bmi"]:
    desc.update({f"med_{v}_{k}": x for k, x in g[v].median().items()})
for v in ["education", "female", "smokenow", "vigor", "smokeQuit"]:
    desc.update({f"mean_{v}_{k}": x for k, x in g[v].mean().items()})
ex6_1_desc = scalars(**desc)
ex6_1_desc

# %% [markdown]
# ## Balance tests: B against P, and B against both control groups

# %%
covs = ["age", "female", "education", "bmi", "waisthip", "vigor", "smokenow", "bpRX", "smokeQuit"]
bBP = sp.balance_vs_randomization(bingeM[bingeM["AlcGroup"] != "N"], "z", covs,
                                  n_sim=100, random_state=5)
bAll = sp.balance_vs_randomization(bingeM, "z", covs, n_sim=100, trunc=1, random_state=5)
print(bBP.tests_used)
pd.DataFrame({"B vs P": bBP.table["actual"], "B vs P, share better": bBP.table["share_better"],
              "B vs N+P": bAll.table["actual"], "B vs N+P, share better": bAll.table["share_better"]})


# %%
def actual(b):
    t = b.table["actual"]
    return scalars(**{c: t[c] for c in covs}, minP=t["min_p"], tProduct=t["truncated_product"])


ex6_2_bp = actual(bBP)
ex6_2_all = actual(bAll)

# %% [markdown]
# The truncated-product *test* (Zaykin et al. 2002) of the nine p-values.

# %%
pBP, pAll = [bBP.table["actual"][covs].to_numpy(), bAll.table["actual"][covs].to_numpy()]
ex6_3_tprod = scalars(bp_02=sp.truncated_product(pBP, trunc=.2), bp_1=sp.truncated_product(pBP, trunc=1),
                      all_1=sp.truncated_product(pAll, trunc=1))
ex6_3_tprod

# %%
PARITY_NOTES = {
    "ex6_2_bp": "R evalBal: age 0.367409, education 0.948191, bmi 0.832558, waisthip 0.759167, "
                "vigor 0.554159, smokenow 0.833256, smokeQuit 0.632035, female and bpRX 1; "
                "tProduct 1. R's simulated counts better balanced (of 100): minP 4, tProduct 0.",
    "ex6_2_all": "R evalBal(trunc=1): tProduct 0.110929; simulated better: minP 0, tProduct 0.",
}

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
# # Chapter 12 — An unaffected outcome, and tightening matched blocks
#
# Rosenbaum, *An Introduction to the Theory of Observational Studies*
# (2025), Chapter 12 (the mercury example of the help page of `aHDL` in the
# author's R package iTOS 1.0.3) and the first example of `tighten` in his
# package tightenBlock 0.1.8 (Rosenbaum 2024), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch12.do`](stata/ch12.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `table(is.na(mmercury), grp)` | `pd.crosstab` | `count if` |
# | `tapply(y, grpL, function(y) huber(y)$mu)` | `sp.huber_location(y)` | `MASS::huber` in Mata |
# | `tighten(dat, z, block, x, f, ncontrols=2)` | `sp.tighten_blocks(dat, "z", "block", covariates=, fine_balance=, ratio=2)` | — |
#
# **Tightening.** Each block of `aHDLt` has one daily drinker and three
# controls; `tighten` keeps two controls per block, pairing on a
# Mahalanobis distance of age and education and asking for fine balance
# on `ibmi` and on BMI cut at 22.5, 27.5 and 32.5. StatsPAI's
# `tighten_blocks` does the same; the result is not compared with Stata
# (no command). Its counts are set against R's in the notes.
#
# **Not covered.** The informed sensitivity analysis of the mercury
# outcome (package informedSen, not in `original/`); the other `tighten`
# examples (differential comparisons with `subset=`); boxplots.
#
# Original code: [`aHDL.Rd`](original/iTOS/man/aHDL.Rd),
# [`aHDLt.Rd`](original/tightenBlock/man/aHDLt.Rd),
# [`tighten.Rd`](original/tightenBlock/man/tighten.Rd).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import itos_data
from itfit import scalars

aHDL = itos_data.read("aHDL")

# %% [markdown]
# ## Mercury, measured for about half of the matched sets

# %%
tb = pd.crosstab(aHDL["mmercury"].isna(), aHDL["grp"].astype(str))
print(tb)
ex12_1_mercury = scalars(**{f"{'miss' if na else 'obs'}_{g}": tb.loc[na, g]
                            for na in tb.index for g in tb.columns})

# %% [markdown]
# ## Huber M-estimates of location (`aHDLt`)
# The help page of `aHDLt` prints `MASS::huber(y)$mu` of HDL cholesterol and
# BMI in each group above its boxplots; `sp.huber_location` (StatsPAI
# 1.48.0) is the same estimate, with the scale fixed at the MAD. Stata has
# no command for it: the do-file runs R's iteration in Mata.

# %%
aHDLt = itos_data.read("aHDLt")
hub = {}
for v in ("hdl", "bmi"):
    for g, y in aHDLt.groupby(aHDLt["grpL"].astype(str))[v]:
        h = sp.huber_location(y.to_numpy(float))
        hub[f"{v}_{g}_mu"], hub[f"{v}_{g}_s"] = h.mu, h.s
ex12_2_huber = scalars(**hub)
pd.DataFrame({v: [hub[f"{v}_{g}_mu"] for g in "DNRB"] for v in ("hdl", "bmi")}, index=list("DNRB")).round(1)

# %% [markdown]
# ## Tightening 1–3 blocks to 1–2 blocks to balance BMI

# %%
aHDLt["bmicat"] = (aHDLt["bmi"] > 22.5).astype(int) + (aHDLt["bmi"] > 27.5) + (aHDLt["bmi"] > 32.5)
t = sp.tighten_blocks(aHDLt, "z", "block", covariates=["age", "education"],
                      fine_balance=["ibmi", "bmicat"], ratio=2)
kept = t.matched
print(kept["z"].value_counts().sort_index())
print(kept.groupby("block").size().value_counts())
print(kept.groupby("z")["bmi"].mean())
pd.crosstab(kept["z"], kept["ibmi"])

# %%
PARITY_NOTES = {
    "ex12_1_mercury": "R: table(is.na(aHDL$mmercury), aHDL$grp).",
}
# tighten in R (not compared): 406 treated and 812 controls in 406 blocks of 3;
# controls by ibmi 281 339 131 61 (StatsPAI 281 339 130 62); by BMI category
# the same as StatsPAI's; 740 of the 812 controls kept are the same. R hands
# the costs to its solver as integers (see Chapter 5), so the two optima
# need not coincide.

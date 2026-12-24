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
# # Chapter 3 — Advanced error component models
#
# Croissant and Millo, *Panel Data Econometrics with R*, Chapter 3, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch03.do`](stata/ch03.do). Code from `?Tileries`.
#
# | R (`plm`) | StatsPAI | Stata |
# |---|---|---|
# | `plm(...)` (within) | `sp.panel(method="fe")` | `xtreg, fe` |
# | `lm(... + factor(id))` | `sp.regress("... + C(id)")` | `regress ... i.id` |
# | `plm(model="random")` on an unbalanced panel | `sp.panel(method="re")` | `xtreg, re` |
# | `plm(effect="twoways")` | `sp.feols("y ~ x \| id + week")` | `xtreg ... i.week, fe` |
#
# Not compared: the two-way random-effects models (`random.method =
# "walhus"`, `"amemiya"`, `"swar"` with `effect = "twoways"`), which
# `sp.panel(method="re", effect="twoways", random_method=...)` fits but for
# which Stata has no estimator to check them against; and Example 3-2,
# a three-equation random-effects system with cross-equation restrictions
# (`plm(list(...), restrict.matrix = R)`), which has no counterpart in either.
#
# Original code for this chapter: [`Ch3.R`](original/Codes/Ch3.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cm_data import read_data
from cmfit import subset

til = read_data("Tileries")
for v in ("output", "labor", "machine"):
    til["l" + v] = np.log(til[v])
print(til.groupby("id").size().describe())   # unbalanced: 25 firms, 12 to 22 weeks

# %% [markdown]
# ## Example 3-1 — Within, LSDV and the demeaned regression
#
# The three give the same slopes. `lm` on the demeaned data has the wrong
# degrees of freedom (no allowance for the 25 means), so its standard errors
# differ from the within ones.

# %%
FM = "loutput ~ llabor + lmachine"
ex3_1_within = sp.panel(til, FM, entity="id", time="week", method="fe")
ex3_1_lsdv = subset(sp.regress("loutput ~ C(id) + llabor + lmachine", data=til), ["llabor", "lmachine"])
dm = til.copy()
for v in ("loutput", "llabor", "lmachine"):
    dm[v] = til[v] - til.groupby("id")[v].transform("mean")
ex3_1_lm_within = sp.regress("loutput ~ llabor + lmachine - 1", data=dm)
print(pd.DataFrame({"within": ex3_1_within.params, "lsdv": ex3_1_lsdv.params,
                    "lm": ex3_1_lm_within.params}))

# %% [markdown]
# Random effects on the unbalanced panel (`summary(tile.r)`).

# %%
ex3_1_random = sp.panel(til, FM, entity="id", time="week", method="re")
print(ex3_1_random.summary())

# %% [markdown]
# The two-way within model, the LSDV model with firm and week dummies, and
# `lm` on the data demeaned as y − ȳᵢ − ȳₜ + ȳ. In an unbalanced panel that
# transformation is not the two-way within projection, so the last slopes
# differ from the other two — the point the book makes.

# %%
ex3_1_within2 = sp.feols("loutput ~ llabor + lmachine | id + week", data=til)
ex3_1_lsdv2 = subset(sp.regress("loutput ~ C(id) + C(week) + llabor + lmachine", data=til),
                     ["llabor", "lmachine"])
dm2 = til.copy()
for v in ("loutput", "llabor", "lmachine"):
    dm2[v] = (til[v] - til.groupby("id")[v].transform("mean")
              - til.groupby("week")[v].transform("mean") + til[v].mean())
ex3_1_lm_within2 = sp.regress("loutput ~ llabor + lmachine - 1", data=dm2)
print(pd.DataFrame({"within": ex3_1_within2.params, "lsdv": ex3_1_lsdv2.params,
                    "lm": ex3_1_lm_within2.params}))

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
# # Chapter 2 — Causal inference in randomized experiments
#
# Rosenbaum, *Design of Observational Studies* (2nd ed., 2020), Chapter 2:
# the National Supported Work (NSW) experiment, 185 matched pairs, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch02.do`](stata/ch02.do).
#
# | Book (R, DOS2 help page `NSW`) | StatsPAI | Stata 18 reference |
# |---|---|---|
# | `NSW[is.element(NSW$id, fivepairs), ]` (Table 2.2) | pandas | `list if inlist(id, ...)` |
# | `wilcox.test(dif)`, signed-rank statistic | `sp.signrank(df, "dif")` | `signrank dif = 0` |
# | `wilcox.test(dif, conf.int=TRUE)` (footnote 7) | `sp.rosenbaum_bounds(dif, 0, gamma_grid=[1], estimates=True)` | `rbounds dif, gamma(1)` |
#
# **Zeros.** 14 of the 185 pairs have a difference of exactly zero (neither
# man earned anything in 1978). R's `wilcox.test` drops them and ranks the
# other 171 (V = 9025, p = 0.00993 with continuity correction, Hodges–Lehmann
# estimate 1639.56, interval 391.36 to 2893.63). Stata's `signrank` and
# `rbounds` keep them, rank them with the others and give them no weight
# (Pratt's treatment), so the statistic and the estimate differ from the R
# output. Both are shown: `zero_method="pratt"` (the StatsPAI default) is
# checked against `rbounds` on all 185 pairs, `zero_method="wilcox"` against
# `rbounds` on the 171 nonzero pairs. R's printed estimate is found by root
# finding on the continuity-corrected deviate; `rbounds` and StatsPAI take
# the middle of the Walsh averages where the statistic crosses its
# expectation, so they agree with each other and differ slightly from R
# (1639.56).
#
# **Not covered.** Nothing else in this chapter has code.
#
# Original code for this chapter: [`NSW.Rd`](original/man/NSW.Rd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from dos_data import read
from dosfit import scalars, pair_diff, rbounds_table

nsw = read("NSW")
print(nsw.head())

# %% [markdown]
# ## Table 2.2 — five of the 185 pairs
# Stata: `list id z re78 if inlist(id, 15, 37, 46, 151, 181)`

# %%
five = nsw[nsw["id"].isin([15, 37, 46, 151, 181])]
print(five[["id", "z", "age", "edu", "re74", "re75", "re78"]].to_string())
ex2_2_tab = scalars(**{f"re78_{int(r.id)}_{int(r.z)}": r.re78 for r in five.itertuples()})

# %% [markdown]
# ## Footnote 7 — Wilcoxon signed-rank test of the 185 pair differences
# Stata: `signrank dif = 0` (z without continuity correction; zeros kept)

# %%
dif = pair_diff(nsw, "re78")
pairs = pd.DataFrame({"dif": dif})
sr = sp.signrank(pairs, "dif")
print(sr)
ex2_7_signrank = sr.statistic
ex2_7_sumpos = float(np.sum(pd.Series(np.abs(dif)).rank().to_numpy()[dif > 0]))

# %% [markdown]
# ## Footnote 7 — Hodges–Lehmann estimate and 95% interval
# Stata: `rbounds dif, gamma(1)` (all pairs, Pratt) and on the nonzero pairs
# (R's `wilcox.test` drops zeros)

# %%
r, ex2_7_hl = rbounds_table(dif, [1])
print(ex2_7_hl)
r, ex2_7_hl_nz = rbounds_table(dif[dif != 0], [1])
print(ex2_7_hl_nz)

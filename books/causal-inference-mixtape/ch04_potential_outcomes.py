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
# # Chapter 4 — Potential Outcomes Causal Model
#
# Scott Cunningham, *Causal Inference: The Mixtape* (2021), Chapter 4, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch04.do`](stata/ch04.do) runs the book's Stata code;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.

# %%
import itertools

import numpy as np
import pandas as pd
import statspai as sp
from mixtape_data import read_data

# %% [markdown]
# ## 4.1 — Fisher's lady tasting tea
#
# Eight cups, four with the milk poured first. If she cannot tell, each of the
# $\binom{8}{4} = 70$ ways of picking four cups is equally likely, so guessing
# all four correctly has probability $1/70$.
#
# Stata (`tea.do`): `combin cup, k(4)` enumerates the 70 choices.

# %%
choices = list(itertools.combinations(range(1, 9), 4))
ex4_1_tea_p = sum(c == (1, 2, 3, 4) for c in choices) / len(choices)
print(f"{len(choices)} possible choices; P(all four correct) = {ex4_1_tea_p:.4f}")

# %% [markdown]
# ## 4.2 — Exact randomization inference
#
# Eight people, four treated. Under the sharp null of no effect for anyone,
# every one of the 70 assignments is equally likely; the exact p-value is the
# share of assignments whose difference in means is at least the observed one.
#
# Stata (`ri.do`): `combin id, k(4)`, then the difference in means for each
# assignment.
#
# `sp.fisher_exact` enumerates all 70 assignments when that is fewer than
# `n_perm`.

# %%
ri = read_data("ri.dta")
ri_test = sp.fisher_exact(ri, y="y", treatment="d", statistic="ate", seed=1)
ex4_2_ate = ri_test.statistic
ex4_2_ri_p_one = ri_test.p_one_sided
ex4_2_ri_p_two = ri_test.p_value
print(f"observed ATE = {ex4_2_ate:.2f} over {ri_test.n_perm} assignments")
print(f"exact p-value: one-sided {ex4_2_ri_p_one:.4f}, two-sided |ATE| {ex4_2_ri_p_two:.4f}")

# %% [markdown]
# The book's do-file ranks the 70 statistics with `gsort -ate` and reports
# rank/70 (0.6 in the book's comment; 26/70 = 0.371 in a Stata 18 run). Six
# assignments tie with the observed value, so that rank depends on how
# `gsort` happens to order ties. Counting the assignments with a statistic at
# least as large, the unambiguous definition used above, gives 30/70 in both
# Stata and StatsPAI.
#
# ## 4.3 — Thornton (2008): cash incentives and learning HIV results
#
# Stata (`thornton_ri.do`): the simple difference in outcomes, then 1000 random
# re-assignments of `any` (2222 treated) to locate it in the null
# distribution.

# %%
hiv = read_data("thornton_hiv.dta")
ex4_3_sdo = hiv.loc[hiv["any"] == 1, "got"].mean() - hiv.loc[hiv["any"] == 0, "got"].mean()
print(f"SDO: incentive raises the share learning their result by {ex4_3_sdo:.3f}")

# %% [markdown]
# The permutations draw from a random number generator, so their p-value is
# reproducible within one program only (illustration, no parity).

# %%
thornton_ri = sp.fisher_exact(hiv.dropna(subset=["got", "any"]), y="got", treatment="any",
                              statistic="ate", n_perm=1000, seed=20080101)
print(f"RI p-value over 1000 permutations: {thornton_ri.p_value:.3f}")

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
#
# Original code for this chapter:
# [`independence.do`](original/Do/independence.do),
# [`ks.do`](original/Do/ks.do), [`ri.do`](original/Do/ri.do),
# [`tea.do`](original/Do/tea.do) and
# [`thornton_ri.do`](original/Do/thornton_ri.do)
# ([sources and licence](original/README.md)). The R and Python versions have
# the same names in [`R/`](original/R/) and [`python/`](original/python/).

# %%
import itertools

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from mixtape_data import read_data

# %% [markdown]
# ## Independence: random assignment and the simple difference in means (illustration, no parity)
#
# Ten patients with known potential outcomes; the ATE is 0.6. Assign five to
# treatment at random and compute the simple difference in mean outcomes
# (SDO). Under random assignment the SDO is unbiased: averaged over many
# draws it equals the ATE.
#
# Stata (`independence.do`): `simulate mean, reps(10000): gap`, where `gap`
# draws `drawnorm random`, sorts on it and treats the first five. Stata's and
# NumPy's random numbers differ, so the 10,000 draws differ; with only
# $\binom{10}{5} = 252$ possible assignments the expectation can also be
# computed exactly.

# %%
y1 = np.array([7, 5, 5, 7, 4, 10, 1, 5, 3, 9])
y0 = np.array([1, 6, 1, 8, 2, 1, 10, 6, 7, 8])
ate = (y1 - y0).mean()

rng = np.random.default_rng(1)
sdo_draws = np.empty(10_000)
for r in range(sdo_draws.size):
    d = np.zeros(10, dtype=bool)
    d[rng.permutation(10)[:5]] = True
    sdo_draws[r] = y1[d].mean() - y0[~d].mean()

exact = np.mean([y1[list(c)].mean() - np.delete(y0, c).mean()
                 for c in itertools.combinations(range(10), 5)])
print(f"ATE = {ate:.2f}; mean SDO over 10,000 draws = {sdo_draws.mean():.4f}; "
      f"exact mean over all 252 assignments = {exact:.4f}")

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
# ### Another test statistic: Kolmogorov–Smirnov (`ks.do`)
#
# A difference in means misses treatment effects that change the spread but
# not the mean. The KS statistic is the largest gap between the two empirical
# distribution functions. The book's example: 20 control and 20 treated
# outcomes with very different variances.
#
# Stata: the book's `ks.do` draws the two kernel densities; the test is
# `ksmirnov y, by(d)`.

# %%
ks = pd.DataFrame({
    "d": [0] * 20 + [1] * 20,
    "y": [0.22, -0.87, -2.39, -1.79, 0.37, -1.54, 1.28, -0.31, -0.74, 1.72,
          0.38, -0.17, -0.62, -1.10, 0.30, 0.15, 2.30, 0.19, -0.50, -0.09,
          -5.13, -2.19, -2.43, -3.83, 0.50, -3.25, 4.32, 1.63, 5.18, -0.43,
          7.11, 4.87, -3.10, -5.81, 3.76, 6.31, 2.58, 0.07, 5.76, 3.50],
})
ks_test = sp.ksmirnov(ks, y="y", by="d")
print(ks_test)
ex4_2_ks_d, ex4_2_ks_p = ks_test.statistic, ks_test.pvalue
print(f"difference in means: {ks.groupby('d').y.mean().diff().iloc[-1]:.3f}")

for g, label in [(1, "Treatment"), (0, "Control")]:
    pd.Series(ks.loc[ks.d == g, "y"]).plot.kde(label=label, ls="-" if g else "--")
plt.title("Kolmogorov-Smirnov test")
plt.legend()
plt.show()

# %% [markdown]
# D = 0.45: the two distribution functions are 45 points apart at their
# widest, and equal distributions are rejected at the 5% level (asymptotic
# p ≈ 0.035, as in Stata).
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

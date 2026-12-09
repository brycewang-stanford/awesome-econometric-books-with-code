# %% [markdown]
# # Chapter 10 — Pairwise randomized experiments: the Electric Company
#
# Imbens and Rubin (2015), chapter 10. In the Electric Company experiment
# (Ball and Bogatz), classes were paired within a school and one class of
# each pair was assigned at random to watch the reading program. Kentaro
# Matsuura's file holds one grade: 8 pairs `G`, the pre-test `X` and the
# post-test `Y`. Stata reference run: [`stata/ch10.do`](stata/ch10.do).
#
# | Book's method | StatsPAI | Stata |
# |---|---|---|
# | Average of the within-pair differences and its variance (pair differences, `J − 1` df) | `sp.difference_in_means(blocks="G")` | `ttest` on the pair differences |
# | Exact Fisher p-value over the 2⁸ = 256 within-pair assignments | `sp.ri_test(strata="G")` (enumerates them) | Mata loop over the 256 sign vectors |
# | Fisher interval: the null effects τ₀ whose exact p-value exceeds 0.05 (sharp null `Y(1) − Y(0) = τ₀`) | `sp.ri_test(strata="G", null_effect=τ₀)` over a grid | the same Mata loop on `Y − τ₀·W` |
# | Regression on the treatment, the pre-test and pair indicators | `sp.regress("Y ~ C(G) + W + X")` | `regress Y i.G W X` |
#
# **Not covered.** Matsuura's model-based analysis
# ([`chap10-model.stan`](original/Imbens_and_Rubin_2015/chap10/model/chap10-model.stan),
# `tau_fs` 8.47 (1.68)) — StatsPAI has no Bayesian imputation model.
#
# Original code for this chapter:
# [`chap10/`](original/Imbens_and_Rubin_2015/chap10/)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import statspai as sp

from ir_data import read
from irfit import est, scalars

warnings.filterwarnings("ignore")

ec = read("CTW_Imbens_Rubin_Chap10").astype(float)
print(ec.pivot(index="G", columns="W", values=["X", "Y"]))

# %% [markdown]
# ## The paired estimator and its variance

# %%
pair = sp.difference_in_means(ec, "Y", "W", blocks="G")
ex10_1_pair = est(pair)
print(pair.summary())

# %% [markdown]
# ## Exact Fisher p-values
#
# All 256 assignments that keep one treated class per pair; the statistic
# is the average pair difference, then the coefficient on `W` in the
# regression on the pre-test and pair indicators.

# %%
fep = sp.ri_test(ec, "Y", "W", strata="G", n_perms=1000)
ex10_2_fep = fep["p_value"]
fep_x = sp.ri_test(ec, "Y", "W", stat="ols", covariates=["X"], strata="G", n_perms=1000)
ex10_3_fep_x = fep_x["p_value"]
ex10_3_stat = fep_x["observed"]
print(fep["exact"], fep["n_perms"], ex10_2_fep, fep_x["exact"], ex10_3_stat, ex10_3_fep_x)

# %% [markdown]
# ## A Fisher interval by test inversion
#
# Under the sharp null that every class gains τ₀, the untreated outcomes are
# `Y − τ₀·W` and each of the 256 assignments implies a value of the
# statistic. The interval collects the τ₀ that the exact test (average pair
# difference, two-sided) does not reject at 5%; here on a grid of step 0.1
# from −10 to 40, with the p-values at τ₀ = 5, 10 and 15.

# %%
grid = np.round(np.arange(-10, 40.0001, 0.1), 10)
p_null = np.array([sp.ri_test(ec, "Y", "W", strata="G", n_perms=1000, null_effect=t)["p_value"]
                   for t in grid])
kept = grid[p_null > 0.05]
ex10_5_fisher_ci = scalars(lower=kept.min(), upper=kept.max(),
                           **{f"p_{t:g}": p_null[np.isclose(grid, t)][0] for t in (5, 10, 15)})
print(ex10_5_fisher_ci.params)

# %% [markdown]
# ## Regression adjustment for the pre-test

# %%
ex10_4_reg = sp.regress("Y ~ C(G) + W + X", ec)
print(ex10_4_reg.summary())

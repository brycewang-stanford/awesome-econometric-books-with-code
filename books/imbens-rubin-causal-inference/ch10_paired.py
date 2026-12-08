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

import statspai as sp

from ir_data import read
from irfit import est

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
# ## Regression adjustment for the pre-test

# %%
ex10_4_reg = sp.regress("Y ~ C(G) + W + X", ec)
print(ex10_4_reg.summary())

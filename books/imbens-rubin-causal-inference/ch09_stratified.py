# %% [markdown]
# # Chapter 9 — Stratified randomized experiments: Project STAR
#
# Imbens and Rubin (2015), chapter 9. Tennessee's Project STAR assigned
# kindergarten classes at random to be small or regular within schools; the
# data are 68 classes in 16 schools (`W` = small class, `Y` = the class
# average of the outcome), as Kentaro Matsuura typed them in from the book.
# Stata reference run: [`stata/ch09.do`](stata/ch09.do).
#
# | Book's method | StatsPAI | Stata |
# |---|---|---|
# | Neyman estimator for stratified experiments: within-school differences weighted by school size, variance `Σ (N_j/N)² (s1²/n1 + s0²/n0)` | `sp.difference_in_means(blocks="schoolID")` | by hand (loop over schools) |
# | Fisher exact p-value, assignment re-randomized within schools | `sp.ri_test(strata="schoolID")` | `permute ..., strata(schoolID)` |
# | Regression with school indicators | `sp.regress("Y ~ C(schoolID) + W", robust="hc1")` | `regress Y i.schoolID W, vce(robust)` |
#
# **Monte Carlo.** Within-school re-randomization allows about 2·10¹³
# assignments (`C(4,2)` in 13 schools, `C(5,3)` in two, `C(6,4)` in one),
# too many to enumerate: both sides draw 5,000 (🎲).
#
# **Not covered.** The book's model-based analysis (Matsuura's Stan model
# [`chap09-model.stan`](original/Imbens_and_Rubin_2015/chap09/model/chap09-model.stan):
# `tau_fs` 0.224 (0.069)) — StatsPAI has no Bayesian imputation model.
#
# Original code for this chapter:
# [`chap09/`](original/Imbens_and_Rubin_2015/chap09/)
# ([sources and licence](original/README.md)).

# %%
import warnings

import statspai as sp

from ir_data import read
from irfit import est

warnings.filterwarnings("ignore")
R = 5000

star = read("STAR_Imbens_Rubin_Chap9").astype(float)
print(star.groupby("schoolID")["W"].agg(["size", "sum"]).T)

# %% [markdown]
# ## Neyman's estimator for the stratified experiment

# %%
strat = sp.difference_in_means(star, "Y", "W", blocks="schoolID")
ex9_1_neyman = est(strat)
print(strat.summary())

# %% [markdown]
# ## Fisher exact p-values with assignment within schools
#
# Two statistics: the overall difference in means, and the coefficient on
# `W` in the regression with school indicators.

# %%
fep = sp.ri_test(star, "Y", "W", strata="schoolID", n_perms=R, seed=9)
ex9_2_fep = fep["p_value"]
fep_ols = sp.ri_test(star, "Y", "W", stat="ols", strata="schoolID", n_perms=R, seed=10)
ex9_3_fep_ols = fep_ols["p_value"]
ex9_3_stat = fep_ols["observed"]
PARITY_MC = {"ex9_2_fep": R, "ex9_3_fep_ols": R}
print(fep["observed"], ex9_2_fep, ex9_3_stat, ex9_3_fep_ols)

# %% [markdown]
# ## Regression with school indicators
#
# School indicators first, as in the Stata command (terms are paired by
# position).

# %%
ex9_4_reg_fe = sp.regress("Y ~ C(schoolID) + W", star, robust="hc1")
print(ex9_4_reg_fe.summary())

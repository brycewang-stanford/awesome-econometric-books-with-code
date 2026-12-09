# %% [markdown]
# # Chapters 5–7 — Fisher exact p-values, Neyman's repeated sampling, regression
#
# Imbens and Rubin, *Causal Inference for Statistics, Social, and Biomedical
# Sciences* (2015), chapters 5 (Fisher's exact p-values for completely
# randomized experiments), 6 (Neyman's repeated sampling approach) and 7
# (regression methods). Stata reference run: [`stata/ch05.do`](stata/ch05.do).
#
# The authors publish no data or code. The one open completely randomized
# experiment the book analyses is the National Supported Work (NSW)
# job-training program in Dehejia and Wahba's subset (185 trainees, 260
# controls), which the book takes up again in the case study of chapter 11.
# Earnings are in thousands of dollars, as in the book; `u74`, `u75` mark
# zero earnings in 1974 and 1975. The example ids below are this port's,
# chapter by chapter; they are not the book's table numbers, and the
# printed numbers of the book are not reproduced here (the book's own
# extract of the NSW data is not published).
#
# | Book's method | StatsPAI | Stata |
# |---|---|---|
# | Fisher exact p-value, Monte Carlo over assignments | `sp.ri_test(stat="diff_means" / "rank_sum" / "ks")` | `permute` with the same statistic |
# | Neyman estimator and variance `s1²/n1 + s0²/n0` | `sp.difference_in_means` | `ttest, by() unequal` |
# | Regression with robust (EHW) standard errors | `sp.regress(robust="hc1")` | `regress, vce(robust)` |
# | Regression with treatment × centred covariates (Lin) | `sp.lm_lin` (HC2) | `regress` with centred interactions, `vce(hc2)` |
#
# **Monte Carlo.** With 445 units the 10¹²⁹ assignments cannot be
# enumerated: both sides draw 5,000 random assignments with their own
# random numbers, so the p-values agree within Monte Carlo error (🎲).
#
# **Not covered.** The book's other data sets in these chapters (the honey
# and cough study, the teacher-incentive experiment) are not published;
# the Fisher interval by inverting tests over a grid of constant effects is
# left out here (5,000 random permutations per grid point on each side);
# chapter 10 computes it exactly with `sp.ri_test(null_effect=)`; plots.
#
# Original code for this chapter: none (the book's code is not published;
# see [sources](original/README.md)).

# %%
import warnings

import numpy as np
import statspai as sp

from irfit import COVS, est, nsw_experiment

warnings.filterwarnings("ignore")
R = 5000

nsw = nsw_experiment()
print(nsw.groupby("treat")[["re78"] + COVS].mean().T.round(3))

# %% [markdown]
# ## Chapter 5 — Fisher exact p-value, difference in means
#
# Sharp null of no effect for any unit; statistic the difference in average
# 1978 earnings; two-sided p-value (share of assignments with |T| at least
# the observed |T|). Stata: `permute treat T=(r(mu_2)-r(mu_1)), reps(5000): ttest re78, by(treat)`.

# %%
fep_dm = sp.ri_test(nsw, "re78", "treat", stat="diff_means", n_perms=R, seed=20150)
ex5_1_fep = fep_dm["p_value"]
ex5_1_stat = fep_dm["observed"]
print(fep_dm.summary())

# %% [markdown]
# ## Chapter 5 — Fisher exact p-value, rank statistic
#
# The statistic is the rank sum of the treated (mid-ranks for ties, which
# matter here: 92 controls and 45 trainees earned nothing in 1978) minus its
# null mean `n1 (N + 1) / 2`.

# %%
fep_rk = sp.ri_test(nsw, "re78", "treat", stat="rank_sum", n_perms=R, seed=20151)
ex5_2_fep_rank = fep_rk["p_value"]
ex5_2_stat = fep_rk["observed"]
print(ex5_2_stat, ex5_2_fep_rank)

# %% [markdown]
# ## Chapter 5 — Fisher exact p-value, Kolmogorov–Smirnov statistic
#
# The largest gap between the two empirical distribution functions.

# %%
fep_ks = sp.ri_test(nsw, "re78", "treat", stat="ks", n_perms=R, seed=20152)
ex5_3_fep_ks = fep_ks["p_value"]
ex5_3_stat = fep_ks["observed"]
print(ex5_3_stat, ex5_3_fep_ks)

PARITY_MC = {"ex5_1_fep": R, "ex5_2_fep_rank": R, "ex5_3_fep_ks": R}

# %% [markdown]
# ## Chapter 6 — Neyman's estimator and its variance
#
# The difference in means and the conservative variance `s1²/n1 + s0²/n0`.
# Stata: `ttest re78, by(treat) unequal` (its `r(se)` is the same standard
# error).

# %%
ney = sp.difference_in_means(nsw, "re78", "treat")
ex6_1_neyman = est(ney)
print(ney.summary())

# %% [markdown]
# ## Chapter 6 — Neyman's estimator within subpopulations
#
# The same for the men with zero and with positive earnings in 1975.

# %%
ex6_2_neyman_u75 = est(sp.difference_in_means(nsw[nsw["u75"] == 1], "re78", "treat"))
ex6_3_neyman_e75 = est(sp.difference_in_means(nsw[nsw["u75"] == 0], "re78", "treat"))
print(ex6_2_neyman_u75, ex6_3_neyman_e75)

# %% [markdown]
# ## Chapter 7 — Regression with a treatment indicator
#
# Least squares of earnings on the treatment indicator, with
# heteroskedasticity-robust standard errors (HC1, Stata's `vce(robust)`).

# %%
ex7_1_reg = sp.regress("re78 ~ treat", nsw, robust="hc1")
print(ex7_1_reg.summary())

# %% [markdown]
# ## Chapter 7 — Regression with the covariates

# %%
ex7_2_reg_cov = sp.regress("re78 ~ treat + " + " + ".join(COVS), nsw, robust="hc1")
print(ex7_2_reg_cov.summary())

# %% [markdown]
# ## Chapter 7 — Regression with treatment × covariate interactions
#
# Covariates centred at their sample means and interacted with the
# treatment; the coefficient on the treatment estimates the average effect
# (Lin 2013). `sp.lm_lin` uses HC2 standard errors; Stata
# `regress re78 treat cX* treat#c.(cX*), vce(hc2)`.

# %%
lin = sp.lm_lin(nsw, "re78", "treat", COVS)
ex7_3_lin = est(lin)
print(lin.summary())

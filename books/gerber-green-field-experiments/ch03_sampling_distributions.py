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
# # Chapter 3 — Sampling distributions, statistical inference and hypothesis testing
#
# Gerber and Green, *Field Experiments* (2012), Chapter 3: randomization
# inference (Box 3.7), complete against blocked randomization (Figure 3.1) and
# the clustered design of Arceneaux (2005), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `lm(Y ~ Z)` | `sp.regress("Y ~ Z", d)` | `regress Y Z` |
# | `t.test(Y ~ Z, var.equal = FALSE / TRUE)` | `sp.ttest(d, "Y", by="Z", unequal=True)` / `sp.ttest(d, "Y", by="Z")` | `ttest Y, by(Z) unequal` / `ttest Y, by(Z)` |
# | loop of `sample(Z)` (100,000 draws) | `sp.ri_test(d, "Y", "Z", n_perms=200_000)`: the 184,756 assignments are enumerated | `mata` over every assignment |
# | `genperms(Z, clustvar=)`, `gendist`, `dispdist` | `sp.ri_test(..., cluster="unit")` | `mata` over 100,000 cluster draws |
# | `summary(lm(Z ~ covs))$fstatistic` | `sp.regress(...).diagnostics["F-statistic"]` | `regress` `e(F)` |
# | `estate(Y, Z, prob, HT=TRUE)` | no StatsPAI function: NumPy | `total` |
#
# **Book's numbers.** The R code draws 100,000 permutations with R's
# generator (`set.seed(1234567)`), which Python cannot reproduce. Here the
# Box 3.7 p-value is exact (every one of the C(20, 10) = 184,756 assignments
# is enumerated, on both sides). For the clustered experiment (C(28, 14) =
# 40,116,600 assignments) StatsPAI and Stata each draw 100,000 cluster
# assignments with their own generator: their p-values agree within Monte
# Carlo error (🎲), not digit by digit.
#
# **Not covered.** The histograms. The confidence interval of Part (b) is
# printed but not compared: it is a pair of quantiles of a Monte Carlo
# distribution. In Part (c) the authors' code compares the
# Horvitz–Thompson estimate with the distribution built from
# `genouts(Y, Z, ate = ate)` (a constant effect equal to the
# difference in means, left over from Part (b)); the p-values here use the
# sharp null of no effect, which is what the comments of the code describe.
#
# Original code for this chapter:
# [`GerberGreenBook_Chapter3_RIandTTest_Box_3_7.R`](original/GerberGreenBook_Chapter3_RIandTTest_Box_3_7.R),
# [`GerberGreenBook_Chapter3_Figure_1.R`](original/GerberGreenBook_Chapter3_Figure_1.R),
# [`Arceneaux_AAAPSSsubset_2005_CodeforCh3.R`](original/Arceneaux_AAAPSSsubset_2005_CodeforCh3.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from ffe_data import read
from ggfit import (blocked_assignments, cluster_draws, complete_assignments, scalars,
                   ttest_fit, write_draws, write_matrix)

PARITY_MC = {}
PARITY_NOTES = {}

# %% [markdown]
# ## Box 3.7 — randomization inference and t tests (donations)
#
# ```r
# tau <- cov(Y,Z)/var(Z)                    # the difference in means
# for (i in 1:numiter) { Zri <- sample(Z); tauRI[i] <- cov(Y,Zri)/denom }
# pvalue <- round(sum(tauRI >= tau)/numiter,3)
# t.test(Y~Z,var.equal=FALSE,alternative="less"); t.test(Y~Z,var.equal=TRUE,alternative="less")
# summary(lm(Y ~ Z))
# ```

# %%
don = read("GerberGreenBook_Chapter3_Donations.csv")
ex3_7_ols = sp.regress("Y ~ Z", don)
print(ex3_7_ols.summary())

# %% [markdown]
# `sp.ri_test` enumerates every assignment when there are no more than
# `n_perms` of them. The book's one-sided p-value is the share of estimates
# at least as large as the observed one (`p_one_sided`).

# %%
ri37 = sp.ri_test(don, "Y", "Z", n_perms=200_000, seed=1234567)
print(ri37.summary())
ex3_7_ri = scalars(observed=ri37["observed"], n_perms=ri37["n_perms"],
                   p_greater=ri37["p_one_sided"], p_two=ri37["p_value"],
                   sd=np.std(ri37["perm_distribution"], ddof=1))
print(ex3_7_ri)
write_draws("ch03_donations_perms.csv", complete_assignments(20, 10))

# %% [markdown]
# R's `t.test(Y ~ Z, alternative = "less")` tests mean(Z = 0) − mean(Z = 1)
# < 0, as Stata's `ttest Y, by(Z)` (`Ha: diff < 0`). `var.equal = FALSE` is
# Welch's test with Satterthwaite's degrees of freedom: Stata's `unequal`.

# %%
ex3_7_ttest_welch = ttest_fit(sp.ttest(don, "Y", by="Z", unequal=True))
ex3_7_ttest_pooled = ttest_fit(sp.ttest(don, "Y", by="Z"))
print(ex3_7_ttest_welch, ex3_7_ttest_pooled, sep="\n\n")

# %% [markdown]
# ## Figure 3.1 — complete against blocked random assignment
#
# Fourteen units, four treated. Under complete randomization all
# C(14, 4) = 1,001 assignments; under blocked randomization two treated in
# the block of eight and two in the block of six, C(8, 2)·C(6, 2) = 420
# assignments, with the block-weighted difference in means of the R code.

# %%
Y0f = np.array([0, 1, 2, 4, 4, 6, 6, 9, 14, 15, 16, 16, 17, 18], float)
Y1f = np.array([0, 0, 1, 2, 0, 0, 2, 3, 12, 9, 8, 15, 5, 17], float)
Zf = np.array([1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1])
block = np.array([1] * 8 + [2] * 6)

comp = complete_assignments(14, 4)
compmeans = np.array([Y1f[z == 1].mean() - Y0f[z == 0].mean() for z in comp.T])
blk = blocked_assignments(block, Zf)
w1 = np.where(block == 1, 8 / 2, 6 / 2)            # weights of the treated
w0 = np.where(block == 1, 8 / 6, 6 / 4)            # weights of the controls
blockmeans = np.array([np.average(Y1f[z == 1], weights=w1[z == 1])
                       - np.average(Y0f[z == 0], weights=w0[z == 0]) for z in blk.T])
write_matrix("ch03_fig1_complete.csv", comp)
write_matrix("ch03_fig1_blocked.csv", blk)
ex3_1_complete = scalars(n=len(compmeans), mean=compmeans.mean(), sd=compmeans.std(ddof=1),
                         n_pos=(compmeans > 0).sum(), share_pos=(compmeans > 0).mean())
ex3_1_blocked = scalars(n=len(blockmeans), mean=blockmeans.mean(), sd=blockmeans.std(ddof=1),
                        n_pos=(blockmeans > 0).sum(), share_pos=(blockmeans > 0).mean())
print(ex3_1_complete, ex3_1_blocked, sep="\n\n")

# %% [markdown]
# Both designs are unbiased for the true ATE, mean(Y1 − Y0) = −27/7, and blocking on the
# prognostic block shrinks the standard deviation of the estimates.
#
# ## Clustered random assignment — Arceneaux (2005), Kansas City
#
# 9,712 voters in 28 precincts, 14 precincts treated. R's
# `kansas$treatmen` reads the column `treatment` by partial matching.
#
# ### Part (a): a randomization check
#
# ```r
# Fstat <- summary(lm(Z~covs))$fstatistic[1]
# for (i in 1:numiter) Fstatstore[i] <- summary(lm(perms[,i]~covs))$fstatistic[1]
# mean(Fstatstore >= Fstat)
# ```

# %%
kc = read("Arceneaux_AAAPSSsubset_2005")
covs = list(kc.columns[1:21])                 # v_p2003 ... v_s1996, as kansas[,2:21]
bal = sp.regress("treatment ~ " + " + ".join(covs), kc)
ex3_6_arc_balance_f = bal.diagnostics["F-statistic"]
print("F =", ex3_6_arc_balance_f)

# %% [markdown]
# The randomization distribution of that F statistic: a callable statistic
# of the permuted treatment (the outcome is not used). With the covariates
# centred, the regression sum of squares is the squared length of the
# treatment projected on their column space.

# %%
X = kc[covs].to_numpy(float)
X = X - X.mean(axis=0)
Q, _ = np.linalg.qr(X)
n, k = X.shape


def f_stat(_, d):
    dc = d - d.mean()
    ess = np.sum((Q.T @ dc) ** 2)
    return (ess / k) / ((dc @ dc - ess) / (n - k - 1))


print("check:", f_stat(None, kc.treatment.to_numpy(float)))
# y= is not used by f_stat; sp.ri_test fails when y and treat name the same column
ri_bal = sp.ri_test(kc, "vote03", "treatment", stat=f_stat, cluster="unit",
                    n_perms=100_000, seed=1234567)
ex3_6_arc_balance_ri = ri_bal["p_one_sided"]
PARITY_MC["ex3_6_arc_balance_ri"] = 100_000
print("RI p =", ex3_6_arc_balance_ri)

# %% [markdown]
# ### Part (b): the difference in means and its randomization distribution
#
# ```r
# ate <- estate(Y,Z,prob=probs)              # equal cluster probabilities: difference in means
# Ys <- genouts(Y,Z,ate=0); distout <- gendist(Ys,perms,prob=probs)
# sum(distout <= ate); sum(abs(distout) >= abs(ate))
# ```

# %%
ex3_6_arc_ols = sp.regress("vote03 ~ treatment", kc)
ex3_6_arc_cluster = sp.regress("vote03 ~ treatment", kc, cluster="unit")
print(ex3_6_arc_ols.summary())
print(ex3_6_arc_cluster.summary())

# %%
ri_arc = sp.ri_test(kc, "vote03", "treatment", cluster="unit", n_perms=100_000, seed=1234567)
ate = ri_arc["observed"]
dist = np.asarray(ri_arc["perm_distribution"])
tol = 1e-12 * max(1.0, abs(ate))
ex3_6_arc_ri_less = float(np.mean(dist <= ate + tol))   # one-tailed: sum(distout <= ate)
ex3_6_arc_ri_two = ri_arc["p_value"]                    # two-tailed: abs(distout) >= abs(ate)
PARITY_MC.update(ex3_6_arc_ri_less=100_000, ex3_6_arc_ri_two=100_000)
print(ri_arc.summary())
print("one-tailed p =", ex3_6_arc_ri_less, " two-tailed p =", ex3_6_arc_ri_two)

# %% [markdown]
# The interval of `dispdist(genouts(Y, Z, ate = ate))`: under a constant
# effect equal to the estimate, the estimates are `ate` plus the null
# distribution of the adjusted outcome `Y − ate·Z` (printed, not compared).

# %%
ri_ci = sp.ri_test(kc.assign(yadj=kc.vote03 - ate * kc.treatment), "yadj", "treatment",
                   cluster="unit", n_perms=20_000, seed=7)
print("2.5% and 97.5% quantiles:", ate + np.quantile(ri_ci["perm_distribution"], [0.025, 0.975]))

# %% [markdown]
# ### Part (c): the Horvitz–Thompson difference in totals
#
# StatsPAI has no Horvitz–Thompson estimator: it is computed with NumPy,
# with each voter's assignment probability 14/28, and its randomization
# distribution comes from `sp.ri_test` with the same callable.

# %%
N = len(kc)
p = 14 / 28


def ht(y, d):
    return (np.sum(y * d) / p - np.sum(y * (1 - d)) / (1 - p)) / N


ex3_6_arc_ht = ht(kc.vote03.to_numpy(float), kc.treatment.to_numpy(float))
ri_ht = sp.ri_test(kc, "vote03", "treatment", stat=ht, cluster="unit", n_perms=100_000, seed=1234567)
ex3_6_arc_ht_ri = ri_ht["p_value"]
PARITY_MC["ex3_6_arc_ht_ri"] = 100_000
print("HT estimate =", ex3_6_arc_ht, " two-tailed RI p =", ex3_6_arc_ht_ri)

# %% [markdown]
# The difference in totals is unbiased but much noisier than the difference
# in means: the precincts differ in size, and a draw that puts the large ones
# in the treatment group inflates the treated total.
#
# Stata draws its own 100,000 cluster assignments (from the file below, drawn
# with NumPy's generator and a different seed from StatsPAI's).

# %%
clusters = np.sort(kc.unit.unique())
write_draws("ch03_arc_draws.csv", cluster_draws(len(clusters), 14, 100_000, seed=20120))

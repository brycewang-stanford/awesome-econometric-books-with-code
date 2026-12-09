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
# # Chapter 13 — Multiple testing (lab 13.6)
#
# ISLP, lab of Chapter 13, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch13.do`](stata/ch13.do).
#
# The t-tests are `sp.ttest`, the Bonferroni, Holm and Benjamini–Hochberg
# adjustments `sp.adjust_pvalues`, Tukey's comparisons
# `sp.oneway(compare="tukey")` (StatsPAI 1.48.0).
#
# Original code for this chapter:
# [`Ch13-multiple-lab.ipynb`](original/Ch13-multiple-lab.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from isl_data import data, save_csv
from islfit import scalars, vector


def onesample_p(frame):
    return np.array([sp.ttest(frame, c, mu=0).pvalue for c in frame.columns])


def decisions(p, true_mean):
    """The lab's crosstab of reject/do not reject (at 0.05) against H0 true/false."""
    rej, null = p < 0.05, true_mean == 0
    return {"reject_H0true": np.sum(rej & null), "reject_H0false": np.sum(rej & ~null),
            "keep_H0true": np.sum(~rej & null), "keep_H0false": np.sum(~rej & ~null)}


# %% [markdown]
# ## 13.6.1 Review of hypothesis tests
#
# 100 one-sample t-tests on 10 draws each (`default_rng(12)`), the first 50
# with mean 0.5, then with mean 1. The draws are saved for Stata (`ttest`).

# %%
rng = np.random.default_rng(12)
X = rng.standard_normal((10, 100))
true_mean = np.array([0.5] * 50 + [0] * 50)
X += true_mean[None, :]
X1 = pd.DataFrame(X, columns=[f"x{j + 1}" for j in range(100)])
p1 = onesample_p(X1)
sec13_6_1_first = sp.ttest(X1, "x1", mu=0).pvalue
sec13_6_1_table05 = scalars(**decisions(p1, true_mean))
true_mean = np.array([1] * 50 + [0] * 50)
X = rng.standard_normal((10, 100))
X += true_mean[None, :]
X2 = pd.DataFrame(X, columns=X1.columns)
sec13_6_1_table1 = scalars(**decisions(onesample_p(X2), true_mean))
save_csv("ttests_mean05", X1)
save_csv("ttests_mean1", X2)
print(sec13_6_1_first, sec13_6_1_table05.params, sec13_6_1_table1.params, sep="\n")

# %% [markdown]
# ## 13.6.2 The family-wise error rate
#
# The first five managers of `Fund`: one-sample t-tests of zero mean
# excess return, then Bonferroni- and Holm-adjusted p-values. Stata:
# `ttest`, then the adjustments in Mata.

# %%
Fund = data("Fund")
fund_mini = Fund.iloc[:, :5]
fund_mini_pvals = onesample_p(fund_mini)
sec13_6_2_pvalues = vector("manager", fund_mini_pvals)
sec13_6_2_bonferroni = vector("manager", sp.adjust_pvalues(fund_mini_pvals, method="bonferroni"))
sec13_6_2_holm = vector("manager", sp.adjust_pvalues(fund_mini_pvals, method="holm"))
print(np.c_[fund_mini_pvals, sec13_6_2_bonferroni.params, sec13_6_2_holm.params])

# %% [markdown]
# Paired t-test of managers 1 and 2 (`ttest_rel`). Stata: `ttest Manager1 == Manager2`.

# %%
paired = sp.ttest(fund_mini, "Manager1", other="Manager2", paired=True)
print(paired.statistic, paired.pvalue)
sec13_6_2_paired = scalars(t=paired.statistic, p=paired.pvalue)

# %% [markdown]
# Tukey's honestly significant differences for all ten pairs of the five
# managers (the lab's `pairwise_tukeyhsd`): mean differences (manager b less
# manager a) and adjusted p-values, `sp.oneway(compare="tukey")`. Stata:
# `pwmean returns, over(manager) mcompare(tukey) effects`.

# %%
long = pd.DataFrame({"returns": np.hstack([fund_mini.iloc[:, i] for i in range(5)]),
                     "manager": np.hstack([[i + 1] * 50 for i in range(5)])})
tukey = sp.oneway(long, "returns", by="manager", compare="tukey")
diffs, padj = tukey.estimates["differences"], tukey.estimates["pvalues"]
pairs = [(a, b) for a in range(1, 6) for b in range(a + 1, 6)]
sec13_6_2_tukey_diff = scalars(**{f"{a}vs{b}": diffs.loc[b, a] for a, b in pairs})
sec13_6_2_tukey_p = scalars(**{f"{a}vs{b}": padj.loc[b, a] for a, b in pairs})
print(pd.DataFrame({"diff": sec13_6_2_tukey_diff.params, "p_adj": sec13_6_2_tukey_p.params}))

# %% [markdown]
# ## 13.6.3 The false discovery rate
#
# All 2,000 managers: Benjamini–Hochberg q-values (the first ten), how many
# are at most 0.1, and how many p-values pass the Bonferroni cut 0.1/2000.

# %%
fund_pvalues = onesample_p(Fund)
fund_qvalues = sp.adjust_pvalues(fund_pvalues, method="bh")
sec13_6_3_qvalues = scalars(**{f"q{j + 1}": v for j, v in enumerate(fund_qvalues[:10])},
                            n_q_le_0_1=(fund_qvalues <= 0.1).sum(),
                            n_bonf=(fund_pvalues <= 0.1 / 2000).sum())
print(sec13_6_3_qvalues.params)

# %% [markdown]
# ## 13.6.4 A re-sampling approach
#
# `Khan`: gene 11 in the classes 2 and 4, two-sample t-test with equal
# variances. Stata: `ttest G0011, by(Y)`.

# %%
Khan = data("Khan")
D = pd.concat([Khan["xtrain"], Khan["xtest"]])
D["Y"] = pd.concat([Khan["ytrain"], Khan["ytest"]])
D24 = D[D.Y.isin([2, 4])].reset_index(drop=True)
gene_11 = "G0011"
khan_t = sp.ttest(D24, gene_11, by="Y")
observedT = khan_t.statistic
print(observedT, khan_t.pvalue)
sec13_6_4_ttest = scalars(t=khan_t.statistic, p=khan_t.pvalue)
save_csv("khan_g0011", D24[[gene_11, "Y"]])

# %% [markdown]
# The permutation test with B = 10,000 reshuffles (the lab's loop, the same
# generator as above). The lab prints `(np.abs(Tnull) < np.abs(observedT)).mean()`
# (0.9602), the complement of the permutation p-value; the p-value is
# `(np.abs(Tnull) >= np.abs(observedT)).mean()`. Stata: `permute` with its
# own draws, so the two are Monte Carlo estimates of the same p-value (🎲).

# %%
B = 10000
D2, D4 = D[D.Y == 2], D[D.Y == 4]
D_ = np.hstack([D2[gene_11], D4[gene_11]])
n_ = D2[gene_11].shape[0]
D_null = D_.copy()


def tstat(a, b):
    """Two-sample t statistic with pooled variance (ttest_ind, equal_var=True)."""
    na, nb = a.shape[-1], b.shape[-1]
    sp2 = ((na - 1) * a.var(-1, ddof=1) + (nb - 1) * b.var(-1, ddof=1)) / (na + nb - 2)
    return (a.mean(-1) - b.mean(-1)) / np.sqrt(sp2 * (1 / na + 1 / nb))


Tnull = np.empty(B)
for b in range(B):
    rng.shuffle(D_null)
    Tnull[b] = tstat(D_null[:n_], D_null[n_:])
print((np.abs(Tnull) < np.abs(observedT)).mean())
sec13_6_4_permutation_p = (np.abs(Tnull) >= np.abs(observedT)).mean()

# %% [markdown]
# The lab's plug-in false discovery rate for 100 randomly chosen genes, each
# with 10,000 reshuffles, is run but not compared (Stata has no counterpart,
# and the draws would have to be shared gene by gene).

# %%
m = 100
idx = rng.choice(Khan["xtest"].columns, m, replace=False)
T_vals = np.empty(m)
Tnull_vals = np.empty((m, B))
for j in range(m):
    col = idx[j]
    T_vals[j] = tstat(D2[col].to_numpy(), D4[col].to_numpy())
    D_null = np.hstack([D2[col], D4[col]])
    perms = np.empty((B, len(D_null)))
    for b in range(B):
        rng.shuffle(D_null)
        perms[b] = D_null
    Tnull_vals[j] = tstat(perms[:, :n_], perms[:, n_:])
cutoffs = np.sort(np.abs(T_vals))
FDRs = np.array([(np.abs(Tnull_vals) >= c).sum() / B / (np.abs(T_vals) >= c).sum() for c in cutoffs])
print(sorted(idx[np.abs(T_vals) >= cutoffs[FDRs < 0.1].min()]))
print(sorted(idx[np.abs(T_vals) >= cutoffs[FDRs < 0.2].min()]))

PARITY_MC = {"sec13_6_4_permutation_p": B}

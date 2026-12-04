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
# # Chapter 2 — Statistics
#
# Arthur Turrell, *Coding for Economists*,
# [Statistics](https://aeturrell.github.io/coding-for-economists/econmt-statistics.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch02.do`](stata/ch02.do).
#
# The book runs its tests with **pingouin**; here each one is a StatsPAI
# function (pingouin is not needed). The random samples are the book's
# (NumPy's generator seeded at 78557, drawn in the book's order by
# `tc_data.py`); the named data sets are pingouin's example files.
#
# | Example | Book (pingouin) | StatsPAI | Stata |
# |---|---|---|---|
# | `sec2_1_*` | `np.quantile`, `stats.moment`, `np.cov` | NumPy | `_pctile`, `summarize`, `correlate, covariance` |
# | `sec2_2`–`sec2_4` | `pg.ttest(x, mu)` | `sp.ttest(mu=)` | `ttest x == mu` |
# | `sec2_4_ols` | `smf.ols("x ~ 1")` | `sp.regress` | `regress x` |
# | `sec2_5_paired` | `pg.ttest(pre, post, paired=True)` | `sp.ttest(other=, paired=True)` | `ttest pre == post` |
# | `sec2_6_pearson` | `pg.corr` | `sp.pwcorr` | `pwcorr, sig` |
# | `sec2_7_welch` | `pg.ttest(x, y, correction=...)` | `sp.ttest(unequal=True)` | `ttest x == y, unpaired unequal` |
# | `sec2_8_anova` | `pg.anova` | `sp.oneway` | `oneway` |
# | `sec2_9_pairwise`, `sec2_9_padjust` | `pg.pairwise_ttests(padjust="fdr_bh")` | `sp.ttest` + `sp.adjust_pvalues` | `ttest` + Bonferroni / Holm / BH in Mata |
# | `sec2_10_ancova` | `pg.ancova` | `sp.regress` + `sp.test` | `regress` + `testparm` |
# | `sec2_11_power` | `pg.power_ttest` | `sp.power_ttest` | `power twomeans` |
# | `sec2_12_wilcoxon` | `pg.wilcoxon` | `sp.signrank` | `signrank` |
# | `sec2_13_mwu` | `pg.mwu` | `sp.ranksum` | `ranksum` |
# | `sec2_14_spearman` | `pg.corr(method="spearman")` | `sp.spearman` | `spearman` |
# | `sec2_15_kruskal` | `pg.kruskal` | `sp.kwallis` | `kwallis` |
# | `sec2_16_chi2` | `pg.chi2_independence` | `sp.tab` | `tabulate, chi2` |
# | `sec2_17_shapiro` | `pg.normality` | `sp.swilk` | `swilk` |
# | `sec2_18_normal` | `pg.normality(method="normaltest")` | `sp.sktest` | `sktest` |
#
# Original code for this chapter:
# [`econmt-statistics.ipynb`](original/econmt-statistics.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp

import tc_data
from tcfit import model, scalars, series, test

draws = tc_data.load("stat_draws")


def block(name):
    return draws.loc[draws["block"] == name]


# %% [markdown]
# ## Summary statistics
#
# The 25th percentile of $0, 1, \dots, 99$ with NumPy's linear
# interpolation, the fourth central moment of each row of
# $a_{ij} = i + j$ ($3 \times 6$), and the covariance matrix of the two
# rows of `[[0, 1, 2], [2, 1, 0]]`.

# %%
sec2_1_quantile = np.quantile(range(100), 0.25)
data = np.fromfunction(lambda i, j: i + j, (3, 6), dtype=int)
sec2_1_moment = series(stats.moment(data, moment=4, axis=1), "row")
sec2_1_cov = series(np.cov(np.array([[0, 1, 2], [2, 1, 0]])), "c")
sec2_1_quantile, sec2_1_moment.params.to_numpy(), sec2_1_cov.params.to_numpy()

# %% [markdown]
# ## t tests
#
# A one-sample t test that the mean of eight values is 8; then the same
# with 30 more values drawn uniformly on $[5.5, 8.5]$. StatsPAI reports the
# sample mean with its confidence interval, as Stata's `ttest` does
# (pingouin's table shows the interval of the mean too).

# %%
x = pd.DataFrame({"x": [8.5, 5.4, 6.8, 9.6, 4.2, 7.2, 8.8, 8.1]})
res = sp.ttest(x, "x", mu=8)
sec2_2_ttest = test(res)
res

# %%
x_prime = pd.DataFrame({"x": np.r_[x["x"], block("extra")["x"]]})
sec2_3_ttest_more = test(sp.ttest(x_prime, "x", mu=8))
sec2_3_ttest_more.params

# %% [markdown]
# The t test that the mean is zero is the regression of $x$ on a constant.

# %%
sec2_4_ttest0 = test(sp.ttest(x, "x", mu=0))
sec2_4_ols = sp.regress("x ~ 1", x)
sec2_4_ttest0.params["stat"], sec2_4_ols.params["Intercept"] / sec2_4_ols.std_errors["Intercept"]

# %% [markdown]
# A paired t test, before and after.

# %%
pp = pd.DataFrame({"pre": [5.5, 2.4, 6.8, 9.6, 4.2, 5.9],
                   "post": [6.4, 3.4, 6.4, 11.0, 4.8, 6.2]})
sec2_5_paired = test(sp.ttest(pp, "pre", other="post", paired=True))
sec2_5_paired.params

# %% [markdown]
# ## Correlation
#
# Thirty draws from a bivariate normal with correlation 0.5, and their
# Pearson correlation with its p-value (`sp.pwcorr` keeps the p-values in
# `attrs`).

# %%
pear = block("pearson")
r = sp.pwcorr(pear, vars=["x", "y"], output="dataframe")
sec2_6_pearson = scalars(r=r.loc["x", "y"], p=r.attrs["pvalues"].loc["x", "y"])
sec2_6_pearson.params

# %% [markdown]
# ## Welch's t test
#
# Twenty draws from $N(7, 1)$ against fifteen from $N(6.5, 1)$. The book
# asks pingouin for `correction="true"`, meaning Welch's test; current
# pingouin rejects that string (only `True`, `False` and `"auto"`; `"auto"`
# would also choose Welch here since the sizes differ). Welch's test with
# the Satterthwaite degrees of freedom is `sp.ttest(..., unequal=True)` and
# Stata's `ttest, unequal`.

# %%
wx, wy = block("welch_x")["x"].to_numpy(), block("welch_y")["x"].to_numpy()
two = pd.DataFrame({"v": np.r_[wx, wy], "g": np.r_[np.ones(20), np.full(15, 2)]})
res = sp.ttest(two, "v", by="g", unequal=True)
sec2_7_welch = test(res)
res

# %% [markdown]
# ## One-way ANOVA
#
# Scores by group (control and meditation) in pingouin's `mixed_anova` data.

# %%
mixed = tc_data.load("mixed_anova")
res = sp.oneway(mixed, "Scores", "Group")
sec2_8_anova = scalars(F=res.statistic, p=res.pvalue)
res

# %% [markdown]
# ## Multiple pairwise t tests
#
# Paired t tests between the three times (subjects measured three times),
# pairs in pingouin's order (levels sorted: August, January, June), with
# the Benjamini–Hochberg false-discovery-rate adjustment the book asks for
# (`padjust="fdr_bh"`): `sp.adjust_pvalues(p, method="bh")`, R's
# `p.adjust`. The Bonferroni and Holm adjustments of the same three
# p-values are shown too (`sec2_9_padjust`).

# %%
wide = mixed.pivot(index="Subject", columns="Time", values="Scores")
pairs = [("August", "January"), ("August", "June"), ("January", "June")]
tt = [sp.ttest(wide, a, other=b, paired=True) for a, b in pairs]
p_unc = np.array([t.pvalue for t in tt])
p_bh = sp.adjust_pvalues(p_unc, method="bh")
sec2_9_pairwise = series(np.column_stack([[t.statistic for t in tt], p_unc, p_bh]), "v")
sec2_9_padjust = series(np.column_stack([sp.adjust_pvalues(p_unc, method="bonferroni"),
                                         sp.adjust_pvalues(p_unc, method="holm"), p_bh]), "v")
pd.DataFrame({"A": [a for a, _ in pairs], "B": [b for _, b in pairs],
              "T": [t.statistic for t in tt], "p-unc": p_unc, "p-corr (BH)": p_bh})

# %% [markdown]
# ## ANCOVA
#
# Scores by teaching method (four levels) controlling for income. With one
# covariate and no interaction, pingouin's type II sums of squares give
# the F test that the three method contrasts are zero and the F test of
# income, both from the regression `Scores ~ C(Method) + Income`.
# (`sp.ancova` is the two-group treatment-effect ANCOVA and refuses four
# levels.)

# %%
anc = tc_data.load("ancova")
res = sp.regress("Scores ~ C(Method) + Income", anc)
fm = sp.test(res, ["C(Method)[T.B] = 0", "C(Method)[T.C] = 0", "C(Method)[T.D] = 0"])
fi = sp.test(res, "Income = 0")
sec2_10_ancova = scalars(F_method=fm["statistic"], p_method=fm["pvalue"],
                         F_income=fi["statistic"], p_income=fi["pvalue"])
sec2_10_ancova.params

# %% [markdown]
# ## Power
#
# The power of a one-sided two-sample t test (alternative: the new drug's
# mean is lower) for an effect size of $d = -0.25$ and $n = 1, 51, \dots,
# 451$ per group. `sp.power_ttest` takes the total sample size. With one
# observation per group the test has no degrees of freedom (pingouin
# returns NaN), so the comparison starts at 51.

# %%
n_per_group = np.arange(51, 500, 50)
pw = [sp.power_ttest(n=2 * n, delta=-0.25, alpha=0.05, alternative="less").power
      for n in n_per_group]
sec2_11_power = series(pw, "n")
pd.Series(pw, index=n_per_group, name="power").round(3)

# %% [markdown]
# ## Non-parametric tests
#
# The Wilcoxon signed-rank test of two paired samples. `sp.signrank` is
# Stata's version: the normal approximation with Stata's treatment of zero
# differences and ties. pingouin calls SciPy's (zeros dropped, and
# here an exact or corrected p-value), so its p-value differs from this
# one.

# %%
wil = pd.DataFrame({"x": [20, 22, 19, 20, 22, 18, 24, 20, 19, 24, 26, 13],
                    "y": [38, 37, 33, 29, 14, 12, 20, 22, 17, 25, 26, 16]})
res = sp.signrank(wil, "x", other="y")
sec2_12_wilcoxon = scalars(z=res.statistic, p=res.pvalue)
res

# %% [markdown]
# The Mann–Whitney U (Wilcoxon rank-sum) test of 20 uniform draws on
# $[0, 1]$ against 20 on $[0.2, 1.2]$. The book asks whether $x$ tends to
# be greater than $y$: the one-sided p-value is the upper tail of the
# rank-sum $z$ of $x$ (no continuity correction here; SciPy's, which the
# book uses, has one).

# %%
mw = block("mwu")
two = pd.DataFrame({"v": np.r_[mw["x"], mw["y"]], "g": np.r_[np.ones(20), np.full(20, 2)]})
res = sp.ranksum(two, "v", "g")
sec2_13_mwu = scalars(z=res.statistic, p=res.pvalue, p_greater=stats.norm.sf(res.statistic))
res

# %% [markdown]
# Spearman's rank correlation of a new bivariate normal sample. Its
# p-value uses the t distribution with $n - 2$ degrees of freedom, as SciPy
# and Stata up to version 17; Stata 18's `spearman` fits a beta distribution
# to the first four moments instead, so the p-values differ (see the notes).

# %%
res = sp.spearman(block("spearman"), "x", "y")
sec2_14_spearman = scalars(spearman=res.statistic, p=res.pvalue)
res

# %% [markdown]
# The Kruskal–Wallis test of pain threshold by hair colour (with the tie
# correction, as pingouin and Stata).

# %%
anova = tc_data.load("anova")
res = sp.kwallis(anova, "Pain threshold", "Hair color")
sec2_15_kruskal = scalars(chi2=res.statistic, p=res.pvalue)
res

# %% [markdown]
# ## Chi-squared test of independence
#
# Sex against heart disease in pingouin's `chi2_independence` data. The
# Pearson statistic is Stata's `tabulate, chi2`; pingouin's first row
# applies Yates' continuity correction to this 2×2 table, so it is
# smaller.

# %%
heart = tc_data.load("chi2_independence")
heart.columns = [c.lstrip("﻿") for c in heart.columns]
tab = sp.tab(heart, "sex", "target", output="dataframe")
chi = tab.attrs["test"]
sec2_16_chi2 = scalars(chi2=chi["chi2"], p=chi["pvalue"], chi2_lr=chi["chi2_lr"])
tab

# %% [markdown]
# ## Normality
#
# The Shapiro–Wilk test of 20 standard normal draws (Royston's algorithm
# for $W$; the p-value is Stata's normal approximation, so it differs a
# little from SciPy's).

# %%
res = sp.swilk(block("normal").rename(columns={"x": "v"}), ["v"])
sec2_17_shapiro = scalars(W=res.loc["v", "W"], z=res.loc["v", "z"], p=res.loc["v", "pvalue"])
res

# %% [markdown]
# The book's `normaltest` is D'Agostino and Pearson's omnibus $K^2$
# (SciPy). StatsPAI offers Stata's `sktest`: the same skewness and
# kurtosis tests combined with Royston's adjustment, so the statistic is
# not SciPy's.

# %%
res = sp.sktest(anc, ["Scores", "Income", "BMI"])
sec2_18_normal = series(res[["p_skew", "p_kurt", "chi2", "p_chi2"]].to_numpy(), "v")
res

# %% [markdown]
# ## Parity notes

# %%
PARITY_NOTES = {
    "sec2_14_spearman": (
        "rho identical; the p-value is not: sp.spearman uses the t distribution "
        "(Stata 17 and earlier, and SciPy), Stata 18's spearman a four-moment beta "
        "approximation (0.00220 vs 0.00255; Stata 18 keeps the old one as r(p_tdist))"
    ),
}

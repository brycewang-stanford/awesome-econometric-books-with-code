# %% [markdown]
# # Chapters 13–21 — Propensity score, overlap, trimming, subclassification, matching
#
# Imbens and Rubin (2015), Parts III and IV: the design and analysis of
# observational studies under unconfoundedness. The book's running example
# is Lalonde's: the NSW trainees compared with a non-experimental group from
# the Current Population Survey (CPS) or the Panel Study of Income Dynamics
# (PSID). Here the 185 NSW trainees of Dehejia and Wahba's subset are
# combined with Dehejia's CPS (15,992) and PSID (2,490) comparison files;
# earnings in thousands of dollars. Stata reference run:
# [`stata/ch13.do`](stata/ch13.do).
#
# | Book's method | StatsPAI | Stata |
# |---|---|---|
# | Ch. 13: propensity score with the book's stepwise selection of linear terms (likelihood-ratio statistic > `C_lin` = 1) and second-order terms (> `C_qua` = 2.71) | `sp.ps_select(c_lin=1, c_qua=2.71)` | loop of `logit` |
# | Ch. 14: normalized differences `(x̄1 − x̄0) / sqrt((s1² + s0²)/2)` and log ratios of standard deviations | `sp.bal_tab(binary="std_sample", s_d_denom="pooled")` | `summarize` by group |
# | Ch. 16: optimal trimming (Crump, Hotz, Imbens and Mitnik) | `sp.trimming(method="crump", ps=...)` | the same rule in Mata |
# | Ch. 17: subclassification on the propensity score by the book's splitting rule, then the blocking estimator | `sp.ps_blocks`, then `sp.difference_in_means(blocks=)` | the splitting rule as a loop, then `summarize` by block |
# | Ch. 18: bias-adjusted nearest-neighbour matching with replacement (Abadie–Imbens) | `sp.match(method="nnmatch", bias_adjust=True)` | `teffects nnmatch ..., biasadj()` |
# | Ch. 19: weighting and doubly robust estimators | `sp.ipw(se_method="sandwich")`, `sp.aipw(cross_fit=False, se_method="sandwich")` | `teffects ipw`, `teffects aipw` |
# | Ch. 21: pseudo-outcome test of unconfoundedness (the "effect" on 1975 earnings) | `sp.match(method="nnmatch")` on `re75` | `teffects nnmatch` on `re75` |
#
# **Choices made here** (the book's own Lalonde extract and table numbers
# are not available, so these are this port's): the basic covariates always
# in the propensity score are the four earnings variables (`re74`, `re75`,
# `u74`, `u75`); the candidate linear terms are the other six; the candidate
# second-order terms are the squares of the continuous covariates and the
# products of two selected covariates that are not identically zero. The
# subclassification rule: split a block at the median of the linearized
# score while the t-statistic of the treated–control difference in the
# linearized score exceeds 1.96 and both halves keep at least 3 treated and
# 3 controls and `K + 2` units.
#
# **Not covered.** The barbiturate (Reinisch et al.) and lottery (Imbens,
# Rubin and Sacerdote) data of these chapters are not published; the
# sensitivity analyses of chapter 22 (Rosenbaum–Rubin), which need the
# book's specification of the unobserved covariate; the matched-sample design
# of chapter 15 (matching without replacement to pick a control group),
# whose order-dependent greedy algorithm has no Stata built-in; plots.
#
# Original code for these chapters: none (the book's code is not published;
# see [sources](original/README.md)).

# %%
import warnings

import numpy as np
import statspai as sp

from irfit import COVS, est, lalonde, scalars

warnings.filterwarnings("ignore")

cps = lalonde("cps")
psid = lalonde("psid")
print(cps.groupby("treat")[COVS + ["re78"]].mean().T.round(3))

# %% [markdown]
# ## Chapter 13 — Selecting the propensity score specification
#
# Start from the basic covariates; add, one at a time, the linear term with
# the largest likelihood-ratio statistic while it exceeds 1; then the same
# for second-order terms of the selected covariates with threshold 2.71.

# %%
BASIC = ["re74", "re75", "u74", "u75"]
CANDIDATES = ["age", "education", "black", "hispanic", "married", "nodegree"]

sel = sp.ps_select(cps, "treat", basic=BASIC, candidates=CANDIDATES, c_lin=1.0, c_qua=2.71)
quad = sel.terms
ex13_1_ps = sel.model
print(sel.path)
print("linear:", sel.linear_terms)
print("second order:", sel.quadratic_terms)
print(ex13_1_ps.summary())

cps["ps"] = sel.pscore
cps["lps"] = sel.lin_pscore

# %% [markdown]
# ## Chapter 14 — Assessing overlap
#
# Normalized differences (pooled standard deviation of the two groups) and
# the log ratio of the standard deviations, for the continuous covariates
# and the linearized propensity score, then for the binary covariates.
# `binary="std_sample"` standardizes a binary covariate by the sample
# variances, as the book does (`binary="std"` would use the population
# variances `p(1−p)`).

# %%
CONT = ["age", "education", "re74", "re75", "lps"]
BIN = ["black", "hispanic", "married", "nodegree", "u74", "u75"]
bt = sp.bal_tab(cps, "treat", CONT + BIN, binary="std_sample", s_d_denom="pooled").table
ex14_1_normdiff = scalars(**{f"nd_{v}": bt.loc[v, "diff_un"] for v in CONT})
ex14_2_logsd = scalars(**{f"lsd_{v}": 0.5 * np.log(bt.loc[v, "vr_un"]) for v in CONT})
ex14_3_normdiff_bin = scalars(**{f"nd_{v}": bt.loc[v, "diff_un"] for v in BIN})
print(bt)

# %% [markdown]
# ## Chapter 16 — Trimming to improve overlap
#
# The optimal rule of Crump, Hotz, Imbens and Mitnik (2009) on the selected
# propensity score: keep the units with `α ≤ e(x) ≤ 1 − α`.

# %%
trim = sp.trimming(cps, "treat", sel.linear_terms, method="crump", ps=cps["ps"])
ex16_1_trim = scalars(n=len(trim), n_treated=trim["treat"].sum(),
                      n_control=(1 - trim["treat"]).sum(),
                      ps_min=trim["ps"].min(), ps_max=trim["ps"].max())
print(ex16_1_trim)

# %% [markdown]
# ## Chapter 17 — Subclassification on the propensity score
#
# Blocks on the trimmed sample by the splitting rule above (`sp.ps_blocks`:
# split at the median of the linearized score while |t| > 1.96 and each half
# keeps 3 treated, 3 controls and `K + 2` units, K = 14 terms of the score),
# then the blocking estimator with Neyman's variance. Stata runs the same
# splitting rule on its own score.

# %%
trim = trim.reset_index(drop=True)
blk = sp.ps_blocks(trim, "treat", "ps", t_max=1.96, n_min_treated=3, n_min_control=3,
                   n_min=len(quad) + 2)
trim["block"] = blk.blocks.to_numpy()
print(blk.table)
sub = sp.difference_in_means(trim, "re78", "treat", blocks="block")
ex17_1_subclass = est(sub)
ex17_2_nblocks = float(blk.n_blocks)
ex17_3_block_sizes = scalars(**{f"{k}_{j}": blk.table.loc[j, f"n_{k}"]
                                for j in blk.table.index for k in ("treated", "control")})
print(sub.summary())

# %% [markdown]
# ## Chapter 18 — Matching estimators
#
# Nearest-neighbour matching with replacement on the ten covariates
# (Mahalanobis metric), with the Abadie–Imbens bias adjustment on the same
# covariates and their robust variance (two same-arm neighbours). Effect on
# the trained (ATT) with one and four matches, and the average effect (ATE),
# for the CPS comparison group; then the ATT with the PSID group.

# %%
def nn(d, y, covs, estimand="ATT", m=1):
    return sp.match(d, y=y, treat="treat", covariates=covs, method="nnmatch",
                    estimand=estimand, n_matches=m, bias_adjust=True)


ex18_1_att_m1 = est(nn(cps, "re78", COVS))
ex18_2_att_m4 = est(nn(cps, "re78", COVS, m=4))
ex18_3_ate_m1 = est(nn(cps, "re78", COVS, estimand="ATE"))
ex18_4_att_psid = est(nn(psid, "re78", COVS))
print(ex18_1_att_m1, ex18_2_att_m4, ex18_3_ate_m1, ex18_4_att_psid, sep="\n")

# %% [markdown]
# ## Chapter 19 — Weighting and doubly robust estimation on the trimmed sample
#
# A logit propensity score on the ten covariates; inverse-probability
# weighting for the ATT with the sandwich standard error that accounts for
# the estimated score, and augmented IPW for the ATE (linear outcome
# models), without cross-fitting and with the stacked M-estimation
# sandwich (`se_method="sandwich"`), as `teffects` does. `sp.aipw`'s
# default, the efficient-influence-function variance, ignores the
# estimation of the two models and gives a 2.6% different standard error
# here.

# %%
ipw = sp.ipw(trim, "re78", "treat", COVS, estimand="ATT", se_method="sandwich", cross_fit=False)
ex19_1_ipw_att = est(ipw)
aipw = sp.aipw(trim, "re78", "treat", COVS, cross_fit=False, trim=0.0, se_method="sandwich")
ex19_2_aipw_ate = est(aipw)
print(ex19_1_ipw_att, ex19_2_aipw_ate, sep="\n")

# %% [markdown]
# ## Chapter 21 — Assessing unconfoundedness with a pseudo-outcome
#
# 1975 earnings cannot have been affected by the training; treat them as
# the outcome, drop them (and their zero indicator) from the covariates, and
# estimate the "effect". An estimate far from zero casts doubt on
# unconfoundedness given the remaining covariates.

# %%
covs_pseudo = [c for c in COVS if c not in ("re75", "u75")]
ex21_1_pseudo_cps = est(nn(cps, "re75", covs_pseudo))
ex21_2_pseudo_psid = est(nn(psid, "re75", covs_pseudo))
print(ex21_1_pseudo_cps, ex21_2_pseudo_psid, sep="\n")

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
# | Ch. 13: propensity score with the book's stepwise selection of linear terms (likelihood-ratio statistic > `C_lin` = 1) and second-order terms (> `C_qua` = 2.71) | loop of `sp.logit` | loop of `logit` |
# | Ch. 14: normalized differences `(x̄1 − x̄0) / sqrt((s1² + s0²)/2)` and log ratios of standard deviations | `sp.bal_tab(binary="std", s_d_denom="pooled")` | `summarize` by group |
# | Ch. 16: optimal trimming (Crump, Hotz, Imbens and Mitnik) | `sp.trimming(method="crump", ps=...)` | the same rule in Mata |
# | Ch. 17: subclassification on the propensity score | blocks by the book's splitting rule (NumPy), then `sp.difference_in_means(blocks=)` | by hand on the same blocks |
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
import os
import warnings
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
import statspai as sp

from ir_data import CACHE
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
CONTINUOUS = {"age", "education", "re74", "re75"}
C_LIN, C_QUA = 1.0, 2.71


def ll(d, terms):
    return sp.logit("treat ~ " + " + ".join(terms), data=d).diagnostics["Log-Likelihood"]


def select(d, current, candidates, threshold):
    current = list(current)
    base = ll(d, current)
    while candidates:
        lr = {c: 2 * (ll(d, current + [c]) - base) for c in candidates}
        best = max(lr, key=lr.get)
        if lr[best] <= threshold:
            break
        current.append(best)
        candidates = [c for c in candidates if c != best]
        base = ll(d, current)
    return current


def second_order(d, linear):
    terms = []
    for a in linear:
        if a in CONTINUOUS:
            d[f"{a}_sq"] = d[a] ** 2
            terms.append(f"{a}_sq")
    for a, b in combinations(linear, 2):
        name = f"{a}_x_{b}"
        d[name] = d[a] * d[b]
        if d[name].std() > 0:
            terms.append(name)
    return terms


linear = select(cps, BASIC, CANDIDATES, C_LIN)
quad = select(cps, linear, second_order(cps, linear), C_QUA)
ex13_1_ps = sp.logit("treat ~ " + " + ".join(quad), data=cps)
print("linear:", linear)
print("second order:", quad[len(linear):])
print(ex13_1_ps.summary())

cps["ps"] = ex13_1_ps.predict(cps)
cps["lps"] = np.log(cps["ps"] / (1 - cps["ps"]))

# %% [markdown]
# ## Chapter 14 — Assessing overlap
#
# Normalized differences (pooled standard deviation of the two groups) and
# the log ratio of the standard deviations, for the continuous covariates
# and the linearized propensity score, then for the binary covariates.
# `sp.bal_tab` standardizes a binary covariate by `sqrt((p1(1−p1) +
# p0(1−p0))/2)`, the population variance, where the book (and the Stata
# reference) uses the sample variances.

# %%
CONT = ["age", "education", "re74", "re75", "lps"]
BIN = ["black", "hispanic", "married", "nodegree", "u74", "u75"]
bt = sp.bal_tab(cps, "treat", CONT + BIN, binary="std", s_d_denom="pooled").table
ex14_1_normdiff = scalars(**{f"nd_{v}": bt.loc[v, "diff_un"] for v in CONT})
ex14_2_logsd = scalars(**{f"lsd_{v}": 0.5 * np.log(bt.loc[v, "vr_un"]) for v in CONT})
ex14_3_normdiff_bin = scalars(**{f"nd_{v}": bt.loc[v, "diff_un"] for v in BIN})
print(bt)

PARITY_NOTES = {
    "ex14_3_normdiff_bin": "convention: sp.bal_tab standardizes a binary covariate by the "
    "population variance p(1-p) of each group, the book and Stata reference by the sample "
    "variance; with 185 treated units the two differ by about 0.2%",
}

# %% [markdown]
# ## Chapter 16 — Trimming to improve overlap
#
# The optimal rule of Crump, Hotz, Imbens and Mitnik (2009) on the selected
# propensity score: keep the units with `α ≤ e(x) ≤ 1 − α`.

# %%
trim = sp.trimming(cps, "treat", quad, method="crump", ps=cps["ps"])
ex16_1_trim = scalars(n=len(trim), n_treated=trim["treat"].sum(),
                      n_control=(1 - trim["treat"]).sum(),
                      ps_min=trim["ps"].min(), ps_max=trim["ps"].max())
print(ex16_1_trim)

# %% [markdown]
# ## Chapter 17 — Subclassification on the propensity score
#
# Blocks on the trimmed sample by the splitting rule above (NumPy: StatsPAI
# has no implementation of this rule; `sp.pscore` blocks by Becker and
# Ichino's rule), then the blocking estimator with Neyman's variance. The
# blocks are written to the data cache for the Stata run.

# %%
def ir_blocks(lps, w, k, t_max=1.96, n_min=3):
    """Imbens-Rubin subclassification: block labels 0, 1, ... in score order."""
    todo, done = [np.arange(len(lps))], []
    while todo:
        idx = todo.pop()
        a, b = lps[idx][w[idx] == 1], lps[idx][w[idx] == 0]
        t = (a.mean() - b.mean()) / np.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b))
        med = np.median(lps[idx])
        lo, hi = idx[lps[idx] < med], idx[lps[idx] >= med]
        ok = all((w[h] == 1).sum() >= n_min and (w[h] == 0).sum() >= n_min and len(h) >= k + 2
                 for h in (lo, hi))
        if abs(t) > t_max and ok:
            todo += [lo, hi]
        else:
            done.append(idx)
    done.sort(key=lambda h: lps[h].min())
    out = np.empty(len(lps), dtype=int)
    for j, h in enumerate(done):
        out[h] = j
    return out


trim = trim.reset_index(drop=True)
trim["block"] = ir_blocks(trim["lps"].to_numpy(), trim["treat"].to_numpy(), len(quad))
print(trim.groupby("block")["treat"].agg(["size", "sum"]).T)
blocks_out = Path(os.environ.get("IR_CACHE", CACHE)) / "derived"
blocks_out.mkdir(parents=True, exist_ok=True)
trim[["treat", "re78", "lps", "block"]].to_csv(blocks_out / "ch17_blocks.csv", index=False,
                                                float_format="%.17g")
sub = sp.difference_in_means(trim, "re78", "treat", blocks="block")
ex17_1_subclass = est(sub)
ex17_2_nblocks = float(trim["block"].nunique())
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

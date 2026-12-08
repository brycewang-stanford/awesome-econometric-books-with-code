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
# # Chapter 13 — Propensity score matching
#
# Khandker, Koolwal and Samad, *Handbook on Impact Evaluation* (World Bank,
# 2010), Chapter 13 (Part 2, exercises), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The 1998/99
# round (`hh_98`). The effect on the treated of male (`dmmfd`) and female
# (`dfmfd`) microcredit participation on log per-capita expenditure
# (`lexptot`), estimated with Becker and Ichino's propensity-score commands:
# a probit score with the sampling weights (`pscore ... [pw=weight]`), then
# nearest-neighbour (`attnd`), stratification (`atts`), radius (`attr`) and
# kernel (`attk`) matching on that score, and Abadie et al.'s covariate
# matching (`nnmatch`). The Stata reference run is
# [`stata/ch13.do`](stata/ch13.do).
#
# | Stata (`psm.do`) | StatsPAI |
# |---|---|
# | `pscore dmmfd <controls> [pw=weight], pscore(ps98) ... comsup` (the score) | `sp.probit(..., weights="weight", robust="robust")`, `.predict(d)` |
# | `pscore dmmfd <controls>, ... blockid(blockf1) comsup level(0.001)` (the blocks) | `sp.pscore(d, "dmmfd", controls, ps_model="probit", common_support=True, level=0.001)` (no weights) |
# | `attnd lexptot dmmfd, pscore(ps98) comsup` | `sp.psmatch2(d, treat=..., outcome=..., pscore="ps98", common_support="treated", ties=True)` |
# | `atts lexptot dmmfd, pscore(p) blockid(b) comsup` | `sp.match(d, y=..., treat=..., covariates=["pscore"], method="stratify", strata="block")` |
# | `attr lexptot dmmfd, pscore(ps98) radius(0.001) comsup` | `sp.psmatch2(..., method="radius", caliper=0.001, radius_weights="pairs", common_support="treated")` |
# | `attk lexptot dmmfd, pscore(ps98) comsup` | `sp.psmatch2(..., method="kernel", kernel="normal", bwidth=0.06, common_support="treated")` |
# | `attk ..., bootstrap reps(50)` | the same on 50 resamples shared with Stata, standard deviation of the 50 estimates |
# | `nnmatch lexptot dmmfd <controls>, tc(att) m(1)` | `sp.match(..., method="nnmatch", estimand="ATT", n_matches=1, metric="ivariance", vce="iid")` |
#
# **What is compared, and what is not.** (1) The weights enter `pscore`
# only through its probit. `attnd`, `attr` and `attk` get the score through
# `pscore(ps98)`, so their `[pweight=weight]` does nothing; their common
# support is the range of the treated scores. StatsPAI reproduces them
# with a weighted `sp.probit` score, which is the book's. (2) `sp.pscore`
# has no weights, so the blocks of the book's weighted `pscore`, and the
# stratification estimate `atts` built on them, cannot be reproduced. The
# blocks (`_blocks`) and `atts` are compared on the unweighted score, which
# the Stata reference also computes. (3) `nnmatch ... [pw=weight]` weights
# the matching, and StatsPAI's covariate matching takes no weights. It is
# compared without the weights. (4) The book draws `attk`'s bootstrap
# without a seed. Here the 50 resamples are drawn once with NumPy (seed 436),
# Stata runs `attk` on the same resamples, and the standard errors are
# compared exactly. (5) `attnd` chooses between the nearest control above
# and the nearest control below with the control scores stored as Stata
# `float`s (its `gen pscoreb = ...` has no `double`). When the two
# distances differ by less than that rounding (about 1e-8), `attnd` can
# take the control that is farther in double precision, and
# `sp.psmatch2` takes the nearer one. The estimates then differ slightly
# (⚠️, see `PARITY_NOTES`). (6) The book's second male specification, without
# `lnland` and `egg`, is the one used for matching. For women the first one
# is used.
#
# **Data.** The World Bank's terms page must be accepted before the download
# (see [`README.md`](README.md)); without the data this script stops at the
# next cell with a message and computes nothing.
#
# Original code for this chapter: [`psm.do`](original/psm.do)
# ([sources](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from hie_data import read
from hiefit import CONTROLS, Fit, boot_counts, need, order, prep, scalars

need("hh_98")
warnings.filterwarnings("ignore")

d = prep(read("hh_98"))
# psm.do's second male specification drops lnland and egg
SPEC2 = [c for c in CONTROLS if c not in ("lnland", "egg")]
BOOT = boot_counts(len(d), 50, 436, "ch13_attk")
PARITY_NOTES = {f"ex13_3_{s}": "attnd compares the forward and backward distances with float-stored "
                "control scores; a near tie (within ~1e-8) can flip the match" for s in "mf"}


def score(treat, covariates):
    """The book's score: ``pscore``'s probit with ``[pw=weight]``."""
    fit = sp.probit(f"{treat} ~ " + " + ".join(covariates), d, weights="weight", robust="robust")
    return fit, np.asarray(fit.predict(d), float)


def support(data, treat):
    """``comsup``: the range of the treated scores and the number of units inside it."""
    t = data.loc[data[treat] == 1, "ps98"]
    inside = data["ps98"].between(t.min(), t.max())
    return scalars(lo=t.min(), hi=t.max(), N=inside.sum())


def blocks(res):
    """pscore's table of blocks: the treated and control counts of each block."""
    out = {"n_blocks": res.n_blocks}
    for _, r in res.blocks.iterrows():
        out[f"n0_{int(r.block)}"] = r.n_control
        out[f"n1_{int(r.block)}"] = r.n_treated
    return scalars(**out)


def att(res):
    return scalars(att=res.att, se=res.se)


def attk(data, treat):
    return sp.psmatch2(data, treat=treat, outcome="lexptot", pscore="ps98", method="kernel",
                       kernel="normal", bwidth=0.06, common_support="treated")


def attk_boot(treat):
    """Standard deviation of attk over the 50 shared resamples (comsup within each)."""
    est = []
    for c in BOOT:
        rs = d.iloc[np.repeat(np.arange(len(d)), c)].reset_index(drop=True)
        est.append(attk(rs, treat).att)
    return float(np.std(est, ddof=1))


def run(s, treat, covariates):
    """Examples 13.k_<s>: score, support, blocks and the four matching estimators."""
    k = 2 if (s == "m") else 1   # the male score used for matching is the second one
    fit, d["ps98"] = score(treat, covariates)
    g = globals()
    g[f"ex13_{k}_{s}"] = order(fit, covariates)
    g[f"ex13_{k}_{s}_cs"] = support(d, treat)
    ps = sp.pscore(d, treat, covariates, ps_model="probit", common_support=True, level=0.001)
    print(ps.blocks)
    g[f"ex13_{k}_{s}_blocks"] = blocks(ps)
    nn = sp.psmatch2(d, treat=treat, outcome="lexptot", pscore="ps98", common_support="treated",
                     ties=True)
    g[f"ex13_3_{s}"] = att(nn)
    st = sp.match(ps.assign(d), y="lexptot", treat=treat, covariates=["pscore"],
                  method="stratify", strata="block")
    g[f"ex13_4_{s}"] = Fit(st.params, st.std_errors)
    ra = sp.psmatch2(d, treat=treat, outcome="lexptot", pscore="ps98", method="radius",
                     caliper=0.001, radius_weights="pairs", common_support="treated")
    g[f"ex13_5_{s}"] = att(ra)
    g[f"ex13_6_{s}"] = scalars(att=attk(d, treat).att)
    g[f"ex13_6_{s}_bs"] = attk_boot(treat)
    for key in (f"ex13_3_{s}", f"ex13_5_{s}", f"ex13_6_{s}"):
        print(key, g[key].params.round(4).to_dict())
    print(f"ex13_4_{s}", float(st.params.iloc[0]), f"ex13_6_{s}_bs", g[f"ex13_6_{s}_bs"])


# %% [markdown]
# ## Example 13.1 — The score of male participation, first specification
# Stata: `pscore dmmfd sexhead agehead educhead lnland vaccess pcirr rice wheat milk oil egg [pw=weight], pscore(ps98) blockid(blockf1) comsup level(0.001)`

# %%
fit1, d["ps98"] = score("dmmfd", CONTROLS)
ex13_1_m = order(fit1, CONTROLS)
ex13_1_m_cs = support(d, "dmmfd")
ps1 = sp.pscore(d, "dmmfd", CONTROLS, ps_model="probit", common_support=True, level=0.001)
print(ps1.blocks)
ex13_1_m_blocks = blocks(ps1)
ex13_1_m.params.round(4)

# %% [markdown]
# ## Examples 13.2–13.6 (male) — The score without `lnland` and `egg`, and the matching estimates
# Stata: `pscore dmmfd sexhead agehead educhead vaccess pcirr rice wheat milk oil [pw=weight], ...`;
# `attnd lexptot dmmfd [pweight=weight], pscore(ps98) comsup`; `atts lexptot dmmfd, pscore(ps98) blockid(blockf1) comsup`;
# `attr lexptot dmmfd, pscore(ps98) radius(0.001) comsup`; `attk lexptot dmmfd, pscore(ps98) comsup bootstrap reps(50)`

# %%
run("m", "dmmfd", SPEC2)

# %% [markdown]
# ## Examples 13.1–13.6 (female) — The score and the matching estimates
# Stata: the same commands with `dfmfd` and the full set of controls.

# %%
run("f", "dfmfd", CONTROLS)

# %% [markdown]
# ## Example 13.7 — Matching on the covariates (`nnmatch`)
# Stata: `nnmatch lexptot dmmfd sexhead agehead educhead lnland vaccess pcirr rice wheat milk oil egg [pw=weight], tc(att) m(1)`
#
# One match per participant on the inverse-variance distance of the eleven
# controls, every tie kept; the variance assumes a constant conditional
# variance (`nnmatch`'s default). Compared without the weights (gap 4).

# %%
for s, treat in (("m", "dmmfd"), ("f", "dfmfd")):
    nm = sp.match(d, y="lexptot", treat=treat, covariates=CONTROLS, method="nnmatch",
                  estimand="ATT", n_matches=1, metric="ivariance", vce="iid")
    globals()[f"ex13_7_{s}"] = Fit(pd.Series({"SATT": nm.estimate}), pd.Series({"SATT": nm.se}))
    print(s, nm.estimate, nm.se)

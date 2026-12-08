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
# # Chapter 16 — Regression discontinuity
#
# Khandker, Koolwal and Samad, *Handbook on Impact Evaluation* (World Bank,
# 2010), Chapter 16 (Part 2, exercises), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The 1998/99
# round (`hh_98`). Microcredit programmes in Bangladesh admit households with
# less than 50 decimals of land. The running variable is `lnland = ln(1 +
# hhland/100)`. On each side of the cut-off, the exercise smooths the outcome
# (and, in the fuzzy design, participation) by a local linear regression with
# a triangle kernel and bandwidth 3, evaluated at every household's
# `lnland`. It then compares the mean fits just below and just above 50
# decimals. The standard errors come from 100 bootstrap resamples. The Stata
# reference run is [`stata/ch16.do`](stata/ch16.do).
#
# | Stata (`rd.do`; Stata 18 in the reference) | StatsPAI |
# |---|---|
# | `locpoly y lnland if hhland<50, gen(f) at(lnland) nogr tri w(3) d(1)` → `lpoly ..., at(lnland) kernel(triangle) bwidth(3) degree(1) generate(f) nograph` | `sp.lpoly(left, y, "lnland", bandwidth=3, degree=1, kernel="triangular", grid=d.lnland)` |
# | `sum f if hhland>=45 & hhland<50, meanonly` | pandas mean over the same rows |
# | `bootstrap "rd_sharp lexptot" impact=r(diff_outcome), reps(100)` → `bootstrap r(diff_outcome), reps(100): rd_sharp lexptot` | the same function on 100 resamples shared with Stata |
#
# **Notes.** (1) The sharp design first drops the households whose
# participation contradicts the eligibility rule (line 15 of `rd.do`: an
# eligible household without a male *or* without a female participant, an
# ineligible one with either). The fuzzy design keeps everybody. (2) The
# smooth of each side is evaluated at the `lnland` of every household,
# including those across the cut-off. The sharp estimate averages the left
# fit over [45, 50) and the right fit over [50, 55). The fuzzy one averages
# both fits over [45, 55] and divides the jump in the outcome by the jump in
# participation. (3) The book seeds Stata's bootstrap (12345, 12345, 123).
# Here the resamples are drawn with NumPy from the same seeds and written to
# the data cache, and Stata runs on exactly these resamples, so the
# bootstrap standard errors and the t statistics are compared exactly. They
# are not the book's draws. (4) The reference run uses the built-in `lpoly`,
# not the user-written `locpoly` of 2003 that `rd.do` calls. Both fit a
# local polynomial with a triangle kernel and half-width 3; whether the old
# command gives the same digits has not been checked.
#
# **Data.** The World Bank's terms page must be accepted before the download
# (see [`README.md`](README.md)); without the data this script stops at the
# next cell with a message and computes nothing.
#
# Original code for this chapter: [`rd.do`](original/rd.do)
# ([sources](original/README.md)).

# %%
import warnings

import numpy as np
import statspai as sp
from hie_data import read
from hiefit import boot_counts, need, prep, scalars

need("hh_98")
warnings.filterwarnings("ignore")

full = prep(read("hh_98"))
REPS = 100


def smooth(data, y, side, at):
    """``lpoly y lnland if <side>, at(lnland) kernel(triangle) bwidth(3) degree(1)``:
    the fit of one side of the cut-off at the lnland of the rows ``at`` of ``data``
    (Stata evaluates it at every row; only these rows enter the means)."""
    if not at.any():   # no household there: Stata's mean is missing
        return np.array([np.nan])
    sub = data[side(data)]
    res = sp.lpoly(sub, y, "lnland", bandwidth=3, degree=1, kernel="triangular",
                   grid=data.loc[at, "lnland"].to_numpy(), ci=False)
    return np.asarray(res.fitted, float)


def left(x):
    return x.hhland < 50


def right(x):
    return x.hhland >= 50


def rd_sharp(data, y="lexptot"):
    h = data.hhland
    return (smooth(data, y, left, (h >= 45) & (h < 50)).mean()
            - smooth(data, y, right, (h >= 50) & (h < 55)).mean())


def rd_fuzzy(data, treat, y="lexptot"):
    band = data.hhland.between(45, 55)
    jump = {v: smooth(data, v, left, band).mean() - smooth(data, v, right, band).mean() for v in (treat, y)}
    return jump[y] / jump[treat]


def boot(data, stat, seed, name):
    """Bootstrap standard error over the resamples shared with Stata. A resample
    without a household in one of the averaging bands gives a missing estimate;
    like Stata's ``bootstrap``, the standard error uses the others."""
    counts = boot_counts(len(data), REPS, seed, name)
    rows = np.arange(len(data))
    est = [stat(data.iloc[np.repeat(rows, c)].reset_index(drop=True)) for c in counts]
    return float(np.nanstd(est, ddof=1))


# %% [markdown]
# ## Example 16.1 — Sharp discontinuity
# Stata: `drop if (hhland<50 & (dmmfd==0|dfmfd==0)) | (hhland>=50 & (dmmfd==1|dfmfd==1))`; `rd_sharp lexptot`;
# `set seed 12345`; `bootstrap r(diff_outcome), reps(100): rd_sharp lexptot`; t = `_b/_se`

# %%
contra = ((full.hhland < 50) & ((full.dmmfd == 0) | (full.dfmfd == 0))) | \
         ((full.hhland >= 50) & ((full.dmmfd == 1) | (full.dfmfd == 1)))
sharp = full[~contra].reset_index(drop=True)
impact = rd_sharp(sharp)
se = boot(sharp, rd_sharp, 12345, "ch16_sharp")
ex16_1 = scalars(impact=impact, N=len(sharp))
ex16_1_se = scalars(se=se, t=impact / se)
print(ex16_1.params.to_dict(), ex16_1_se.params.to_dict())

# %% [markdown]
# ## Example 16.2 — Fuzzy discontinuity, male and female participation
# Stata: `rd_fuzzy dmmfd lexptot`; `set seed 12345`; `bootstrap r(impact), reps(100): rd_fuzzy dmmfd lexptot`;
# the same with `dfmfd` and seed 123

# %%
for s, treat, seed in (("m", "dmmfd", 12345), ("f", "dfmfd", 123)):
    impact = rd_fuzzy(full, treat)
    se = boot(full, lambda x, t=treat: rd_fuzzy(x, t), seed, f"ch16_fuzzy_{s}")
    globals()[f"ex16_2_{s}"] = scalars(impact=impact)
    globals()[f"ex16_2_{s}_se"] = scalars(se=se, t=impact / se)
    print(s, impact, se)

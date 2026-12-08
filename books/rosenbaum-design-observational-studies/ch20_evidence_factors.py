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
# # Chapter 20 — Evidence factors (tannery workers; antineoplastic drugs)
#
# Rosenbaum, *Design of Observational Studies* (2nd ed., 2020), Chapter 20:
# two nearly independent comparisons in one study, each with its own
# sensitivity analysis, combined by Fisher's method. With
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch20.do`](stata/ch20.do).
#
# | Book (R) | StatsPAI | Stata 18 reference |
# |---|---|---|
# | ranks within blocks, `t(apply(y, 1, rank))` | `df.rank(axis=1)` | Mata |
# | `sensitivitymult::separable1v(rkc, gamma)` | `sp.rosenbaum_stratified(long, y, z, strata, score="stratum_rank", bound="separable")` | the separable bound in Mata (choose, block by block, the bias that maximises the expectation; ties by the variance) |
# | `sensitivitymv::truncatedP(p, trunc=1)` (Fisher) | `sp.truncated_product(p, trunc=1)` | `chi2tail(4, -2 ln(p1 p2))` |
# | `senstrat::hodgeslehmann(y, z, st)` | median alignment by stratum, then ranks (NumPy) | `egen median(), by()` and `egen rank()` |
# | `senstrat::senstrat(y, z, st, gamma)` | `sp.rosenbaum_stratified(..., score="raw", bound="taylor")` | at Γ = 1 the exact permutation moments in Mata |
#
# **Tannery workers** (30 blocks: a tannery worker E1, a finishing worker
# E2, a control C). Factor 1 compares C with (E1, E2); factor 2 compares E2
# with E1. The scores are the ranks of −y within the block, so a large sum
# means the controls (factor 1) or the finishing workers (factor 2) have
# less DNA damage.
#
# **Antineoplastic drugs** (59 workers in three age strata): factor 1
# compares exposed workers with controls, factor 2 gloves-only with
# gloves-and-hood among the exposed, both on the aligned ranks of
# `senstrat::hodgeslehmann` (the stratum median removed, then ranked over
# all 59). The Taylor bounds at Γ = 20 and Γ = 2.75 are printed but have no
# Stata counterpart, so only Γ = 1 is compared. StatsPAI's bounds are
# 0.017733 and 0.045436; R `senstrat` gives 0.0177326 and 0.0454355 (it
# computes the moments with BiasedUrn at precision 1e-7, StatsPAI exactly).
# StatsPAI's own `score="aligned_rank"` removes the stratum *mean*, not
# the median, so the ranks are built here (see the problem report).
#
# Example ids: `ex20_1_*` is the tannery study and `ex20_2_*` the
# antineoplastic one (our numbering, not the book's sections).
#
# **Not covered.** The M-statistic version at the end of `tannery.Rd`
# (`sensitivitymult::senm` with `trim=1`, Rosenbaum 2011, Section 6) — no
# StatsPAI counterpart; the boxplots.
#
# Original code for this chapter: [`tannery.Rd`](original/man/tannery.Rd),
# [`antineoplastic.Rd`](original/man/antineoplastic.Rd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from dos_data import read
from dosfit import scalars

tannery = read("tannery")
cols = ["e1mtm", "e2mtm", "cmtm"]


def stratified(long, gammas, score="stratum_rank", bound="separable"):
    r = sp.rosenbaum_stratified(long, "y", "z", "block", gamma=list(gammas), score=score, bound=bound)
    print(r.detail[["Gamma", "pvalue", "deviate", "statistic", "expectation", "variance"]])
    return r.detail


def fit_terms(det):
    out = {}
    for k, row in det.reset_index(drop=True).iterrows():
        out[f"p_{k + 1}"] = row["pvalue"]
        out[f"dev_{k + 1}"] = row["deviate"]
        out[f"exp_{k + 1}"] = row["expectation"]
        out[f"var_{k + 1}"] = row["variance"]
    out["t"] = det["statistic"].iloc[0]
    return scalars(**out)


# %% [markdown]
# ## Stratified rank sums
# R: 35 for C in (E1, E2, C), deviate (35 − 60)/√20 = −5.59; 37 for E2 in (E1, E2)

# %%
rk3 = tannery[cols].rank(axis=1)
rk2 = tannery[["e1mtm", "e2mtm"]].rank(axis=1)
ex20_1_tannery_ranksum = scalars(c=rk3["cmtm"].sum(), dev=(rk3["cmtm"].sum() - 60) / np.sqrt(20),
                               e2=rk2["e2mtm"].sum())
print(ex20_1_tannery_ranksum)

# %% [markdown]
# ## Factor 1: C against (E1, E2), separable bound at Γ = 1, 6, 7
# R `separable1v`: 1.134237e-08, 0.050548, 0.085452

# %%
n = len(tannery)
f1 = pd.DataFrame({"block": np.tile(tannery["block"], 3),
                   "y": -np.concatenate([tannery["cmtm"], tannery["e2mtm"], tannery["e1mtm"]]),
                   "z": np.repeat([1, 0, 0], n)})
d1 = stratified(f1, [1, 6, 7])
ex20_1_tannery_f1 = fit_terms(d1)

# %% [markdown]
# ## Factor 2: E2 against E1, at Γ = 1, 1.7, 2
# R: 0.0017435, 0.060055, 0.12264

# %%
f2 = pd.DataFrame({"block": np.tile(tannery["block"], 2),
                   "y": -np.concatenate([tannery["e2mtm"], tannery["e1mtm"]]),
                   "z": np.repeat([1, 0], n)})
d2 = stratified(f2, [1, 1.7, 2])
ex20_1_tannery_f2 = fit_terms(d2)

# %% [markdown]
# ## Combining the two factors by Fisher's method
# R `truncatedP(c(1.134237e-08, 0.001743502), trunc=1)` = 5.0717e-10; and at (Γ₁, Γ₂) = (7, 2)

# %%
ex20_1_tannery_fisher = scalars(
    g1=sp.truncated_product([d1["pvalue"].iloc[0], d2["pvalue"].iloc[0]], trunc=1),
    g72=sp.truncated_product([d1["pvalue"].iloc[2], d2["pvalue"].iloc[2]], trunc=1))
print(ex20_1_tannery_fisher)

# %% [markdown]
# ## Antineoplastic drugs: aligned ranks, then the two factors
# R `senstrat` at Γ = 1: factor 1 p = 1.0766e-08 (T = 1452, E = 1134.245, V = 3220.559);
# factor 2 p = 0.0019819 (T = 864.5, E = 741.765, V = 1814.873)

# %%
anti = read("antineoplastic")
anti["block"] = anti["str"].cat.codes
centred = anti["tailmoment"] - anti.groupby("block")["tailmoment"].transform("median")
anti["y"] = centred.rank()
print(anti["y"].head(6).tolist())

a1 = anti.assign(z=anti["z1"])[["block", "y", "z"]]
a2 = anti[anti["f2"]].assign(z=lambda d: d["z2"])[["block", "y", "z"]]
ex20_2_antineo_f1 = fit_terms(stratified(a1, [1], score="raw", bound="taylor"))
ex20_2_antineo_f2 = fit_terms(stratified(a2, [1], score="raw", bound="taylor"))

# %% [markdown]
# The bounds of the help page, at Γ = 20 (factor 1) and Γ = 2.75 (factor 2); not compared

# %%
stratified(a1, [20], score="raw", bound="taylor")
stratified(a2, [2.75], score="raw", bound="taylor")

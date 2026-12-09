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
# # Chapter 11 — Selection bias and sensitivity analysis
#
# Guo and Fraser, *Propensity Score Analysis* (2nd ed., 2015), Section 11.5:
# Rosenbaum's sensitivity bounds for matched pairs, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch11.do`](stata/ch11.do).
#
# | Book (Stata) | StatsPAI | Stata 18 reference |
# |---|---|---|
# | `rbounds d, gamma(…)` (Gangl, SSC) on paired differences | `sp.rosenbaum_bounds(treated=d, control=0, method="wilcoxon", gamma_grid=…, estimates=True)` | `rbounds` |
# | `signrank y1 = y0` | `sp.signrank(df, "y1", other="y0")` | `signrank` |
#
# For each Γ `rbounds` reports the bounds on the significance level
# (`sig+`, `sig-`), on the Hodges–Lehmann estimate (`t-hat+`, `t-hat-`) and
# on the confidence interval (`CI+`, `CI-`). StatsPAI's `p_upper` is
# `sig+`, `p_lower` is `sig-`, `hl_lower`/`hl_upper` are `t-hat+`/`t-hat-`
# and `ci_lower`/`ci_upper` are `CI+`/`CI-`.
#
# **p-values below 1e-12.** `rbounds` computes some bounds as 1 − Φ(z):
# below about 1e-15 the subtraction loses every digit (it prints 6.7e-16
# where the exact value is 6.9e-16, and 0 beyond). Such values are not
# compared; StatsPAI computes the tails directly.
#
# **Direction.** `rbounds` reports both one-sided directions. In 11.5.2 the
# effect is negative, so its `sig-` is the bound for the test of a negative
# effect: `sp.rosenbaum_bounds(..., alternative="less")`.
#
# **Not covered.** The Monte Carlo study of Section 11.2 (14 data
# generating settings, 10,000 replications each, comparing OLS, greedy
# matching, the treatment-effects model, matching estimators, weighting and
# subclassification). Its data come from Stata's `corr2data` and its greedy
# matching from `psmatch2, noreplacement descending caliper(.086)` after a
# random sort. StatsPAI has both (`sp.corr2data`, `sp.psmatch2(descending=True)`),
# but the results are Monte Carlo summaries of Stata's own random numbers,
# which NumPy cannot redraw; sharing the draws would mean 140,000 samples
# run through six estimators on both sides, which is not done here.
#
# Original code for this chapter:
# [`11-2`](original/stata/PSA-Chapter11-text-Section-11-2.docx),
# [`11-5`](original/stata/PSA-Chapter11-text-Section-11-5.docx); R version
# [`14_Section11.5.1_11.5.2.Rmd`](original/r/14_Section11.5.1_11.5.2.Rmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from psa_data import read
from gffit import scalars

def bounds(diff, gammas, alternative="greater"):
    """rbounds' table: sig+/sig- (p-value bounds), t-hat+/t-hat- (Hodges-Lehmann), CI+/CI-.

    rbounds reports both one-sided directions; for a negative effect its sig- is the
    p-value bound of the test for a negative effect (``alternative="less"``).
    """
    r = sp.rosenbaum_bounds(treated=np.asarray(diff, dtype=float), control=np.zeros(len(diff)),
                            method="wilcoxon", alternative=alternative, gamma_grid=gammas, estimates=True)
    t = r.detail.reset_index(drop=True)
    sig_p, sig_m = ("p_upper", "p_lower") if alternative == "greater" else ("p_lower", "p_upper")
    out = {}
    for k, row in t.iterrows():
        out.update({f"thp_{k + 1}": row.hl_lower, f"thm_{k + 1}": row.hl_upper,
                    f"cip_{k + 1}": row.ci_lower, f"cim_{k + 1}": row.ci_upper})
        for name, col in (("sigp", sig_p), ("sigm", sig_m)):
            if row[col] > 1e-12:
                out[f"{name}_{k + 1}"] = row[col]
    print(t.to_string())
    return scalars(**out)

# %% [markdown]
# ## 11.5.1 — Lead in the blood of children of lead-factory workers (33 pairs)
#
# ```stata
# use rbtest
# rbounds dlead, gamma(1 (1) 4 4.25 5 6)
# ```

# %%
rb = read("ch11/rbtest")
sec11_5_1_rb = bounds(rb.dlead, [1, 2, 3, 4, 4.25, 5, 6])

# %% [markdown]
# ## 11.5.2 — Pair-matched difference scores of academic achievement
#
# The pairs `pm` of the pair matching of Section 5.8.2: the treated child's
# `lwss97` minus its matched control's.
#
# ```stata
# merge pm using k1          // treated (y1) and controls (y0) by pair
# gen y=y1-y0
# drop if y==.
# rbounds y, gamma(1 1.3 1.42 1.43 1.44 1.45 1.5 2)
# signrank y1=y0
# ```

# %%
c = read("ch11/chpt5_2")
pairs = (c[c.kuse == 1][["pm", "lwss97"]].rename(columns={"lwss97": "y1"})
         .merge(c[c.kuse == 0][["pm", "lwss97"]].rename(columns={"lwss97": "y0"}), on="pm"))
pairs["y"] = pairs.y1 - pairs.y0
pairs = pairs.dropna(subset=["y"])
sec11_5_2_rb = bounds(pairs.y, [1, 1.3, 1.42, 1.43, 1.44, 1.45, 1.5, 2], alternative="less")
sr = sp.signrank(pairs, "y1", other="y0")
sec11_5_2_signrank = scalars(z=sr.statistic, n=len(pairs))
print(sr)

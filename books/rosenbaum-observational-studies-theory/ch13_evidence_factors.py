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
# # Chapter 13 — Two control groups and evidence factors
#
# Rosenbaum, *An Introduction to the Theory of Observational Studies*
# (2025), Tables 13.2 and 13.3 and the examples of `ef2C`, `dwgtRank` and
# `aBP` in the author's R package weightedRank 0.7.2, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch13.do`](stata/ch13.do), a Mata port of the R
# functions in [`stata/itos_setup.do`](stata/itos_setup.do), and Stata's
# `signrank`.
#
# Data: `bingeM`, 206 matched blocks of 3 (a binge drinker B, a never
# binge drinker N, a past binge drinker P), the combined blood-pressure
# outcome `bpCombined`; `aBP`, 207 blocks of 3, diastolic and systolic
# blood pressure.
#
# | R | StatsPAI | Stata (Mata) |
# |---|---|---|
# | `wgtRank(y, gamma)` (default `phi="u868"`) | `sp.weighted_rank(y, gamma=)` | `itos_wgtrank` |
# | `ef2C(y, gamma, upsilon, trunc, m, m1, m2, range, scores)` | `sp.evidence_factors(y, gamma=, upsilon=, trunc=, phi=((m, m1, m2), (m, m1, m2)), scores=, block_scale="range"/"gap")` | `itos_ef2c` |
# | `dwgtRank(y, gamma, m, m1, m2, alternative, scores, range)` | `sp.weighted_rank(y, gamma=, phi=(m, m1, m2), alternative=, scores=, block_scale=)` | `itos_dwgtrank` |
# | `sensitivitymv::truncatedP(p, trunc)` | `sp.truncated_product(p, trunc)` | `itos_truncp` |
# | `wilcox.test(d)` | `sp.signrank(df, "d")` | `signrank d = 0` |
#
# The first factor compares B with N (`y[, 1:2]`, bias Γ); the second
# compares P with the other two (`y[, 3:1]`, `alternative="less"`, bias Υ).
# Statistics, expectations and variances are sums over blocks (R reports
# means; see Chapter 8).
#
# **Wilcoxon signed-rank test.** R's `wilcox.test` uses a continuity
# correction; StatsPAI's `sp.signrank` follows Stata's `signrank` (no
# correction), and is compared with it. The Hodges–Lehmann estimates and
# intervals of the `aBP` help page (R's `conf.int=TRUE`) come from
# `sp.rosenbaum_bounds(..., gamma_grid=[1], estimates=True)`; Stata has no
# such command, so they are printed next to R's values, not compared.
#
# Original code: [`bingeM.Rd`](original/iTOS/man/bingeM.Rd),
# [`ef2C.Rd`](original/weightedRank/man/ef2C.Rd),
# [`dwgtRank.Rd`](original/weightedRank/man/dwgtRank.Rd),
# [`aBP.Rd`](original/weightedRank/man/aBP.Rd).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import itos_data
from itfit import blocks, scalars, wr_fit

bingeM = itos_data.read("bingeM")
yb = blocks(bingeM["bpCombined"], 3)  # B, N, P
yb.shape

# %% [markdown]
# ## B against N at Γ = 2, and the amplification of Γ = 2

# %%
ex13_1_wr = wr_fit(sp.weighted_rank(yb, gamma=2))
ex13_1_amplify = scalars(a2_3=sp.amplify(2, 3))
ex13_1_wr


# %% [markdown]
# ## Tables 13.2 and 13.3: two evidence factors

# %%
def ef_fit(e):
    d = e.detail.set_index("factor")
    out = {"p": e.pvalue, "p1": e.pvalue_treated_vs_control1, "p2": e.pvalue_control2_vs_others}
    for k, f in [("f1", "treated_vs_control1"), ("f2", "control2_vs_others")]:
        out.update({f"{k}_pval": d.loc[f, "pvalue"], f"{k}_dev": d.loc[f, "deviate"],
                    f"{k}_stat": d.loc[f, "statistic"], f"{k}_ex": d.loc[f, "expectation"],
                    f"{k}_var": d.loc[f, "variance"]})
    return scalars(**out)


ex13_2_ef = ef_fit(sp.evidence_factors(yb, gamma=2, upsilon=2, phi=((8, 6, 8), (8, 6, 8)),
                                       scores=(1, 2, 3), block_scale="range"))
ex13_3_ef = ef_fit(sp.evidence_factors(yb, gamma=2, upsilon=2.3, phi=((8, 6, 8), (8, 8, 8)),
                                       scores=(1, 2, 5), block_scale="gap"))
pd.DataFrame({"Table 13.2": ex13_2_ef.params, "Table 13.3": ex13_3_ef.params})

# %% [markdown]
# ## The `aBP` blocks: a combined outcome
#
# Diastolic and systolic pressure, each divided by the median absolute
# within-block difference, are added.

# %%
aBP = itos_data.read("aBP")
yD, yS = blocks(aBP["bpDiastolic"], 3), blocks(aBP["bpSystolic"], 3)


def pairdiffs(m):
    return np.concatenate([m[:, 0] - m[:, 1], m[:, 0] - m[:, 2], m[:, 1] - m[:, 2]])


ya = yD / np.median(np.abs(pairdiffs(yD))) + yS / np.median(np.abs(pairdiffs(yS)))

# ef2C with its defaults: m = (8, 8), m1 = (7, 8), m2 = (8, 8), gap, scores (1, 2, 5)
efc = [(2.3, 1.45, .2), (2.6, 1.7, .2), (2.6, 1.7, 1), (2.6, 1.7, .1), (2.5, 1.6, .2), (2.5, 1.6, .1)]
ex13_4_ef1, ex13_4_ef2, ex13_4_ef3, ex13_4_ef4, ex13_4_ef5, ex13_4_ef6 = [
    ef_fit(sp.evidence_factors(ya, gamma=g, upsilon=u, trunc=t)) for g, u, t in efc]
pd.DataFrame({f"{g}/{u}/{t}": f.params[["p", "p1", "p2"]] for (g, u, t), f in
              zip(efc, [ex13_4_ef1, ex13_4_ef2, ex13_4_ef3, ex13_4_ef4, ex13_4_ef5, ex13_4_ef6])})

# %% [markdown]
# The single factors, `dwgtRank`.

# %%
ex13_4_dw1 = wr_fit(sp.weighted_rank(ya[:, ::-1], gamma=1.45, phi=(8, 8, 8), alternative="less",
                                     scores=(1, 2, 5), block_scale="gap"))
ex13_4_dw2 = wr_fit(sp.weighted_rank(ya[:, ::-1], gamma=1.45, phi=(1, 1, 1), alternative="less",
                                     scores=(1, 2, 3), block_scale="range"))
ex13_4_dw3 = wr_fit(sp.weighted_rank(ya[:, :2], gamma=2.3, phi=(8, 7, 8)))
pd.DataFrame({"dw1": ex13_4_dw1.params, "dw2": ex13_4_dw2.params, "dw3": ex13_4_dw3.params})

# %% [markdown]
# Combining the two factors' p-values by the truncated product (Table 13.2).

# %%
p12 = [ex13_2_ef.params["p1"], ex13_2_ef.params["p2"]]
ex13_4_tprod = scalars(t02=sp.truncated_product(p12, trunc=.2), t1=sp.truncated_product(p12, trunc=1),
                       t01=sp.truncated_product(p12, trunc=.1))
ex13_4_tprod

# %% [markdown]
# ## Wilcoxon signed-rank tests of the pairwise differences

# %%
wx = {}
for nm, m in [("D", yD), ("S", yS), ("C", ya)]:
    for a, b in [(0, 1), (0, 2), (1, 2)]:
        r = sp.signrank(pd.DataFrame({"d": m[:, a] - m[:, b]}), "d")
        wx[f"{nm}{a + 1}{b + 1}_z"], wx[f"{nm}{a + 1}{b + 1}_p"] = r.statistic, r.pvalue
ex13_5_wx = scalars(**wx)
ex13_5_wx

# %%
hl = {}
for nm, m in [("D", yD), ("S", yS), ("C", ya)]:
    for a, b in [(0, 1), (0, 2), (1, 2)]:
        det = sp.rosenbaum_bounds(m[:, a], m[:, b], gamma_grid=[1], estimates=True).detail.iloc[0]
        hl[f"{nm} {a + 1}-{b + 1}"] = det[["hl_lower", "hl_upper", "ci_lower", "ci_upper"]]
# R wilcox.test(conf.int=TRUE), estimate and 95% interval:
#   D 1-2: 6.1667 [4.0000, 8.3333]; S 1-2: 9.3333 [6.1667, 12.3334]; C 1-2: 1.2216 [0.8211, 1.6108]
#   D 1-3: 5.3333 [3.1667, 7.5000]; S 1-3: 7.0000 [4.0000, 10.1666]; C 1-3: 0.9546 [0.5696, 1.3537]
#   D 2-3: -0.6666 [-2.6667, 1.6666]; S 2-3: -1.6666 [-4.3334, 1.1667]; C 2-3: -0.1747 [-0.5413, 0.1988]
# StatsPAI's estimate is the median of the Walsh averages. With ties or zero
# differences R's wilcox.test solves the normal-approximation equation with
# uniroot instead, so diastolic 1-3 and 2-3 differ (5.21 against 5.33).
pd.DataFrame(hl).T

# %%
PARITY_NOTES = {
    "ex13_1_wr": "R wgtRank(y, gamma=2): p 0.045551463, deviate 1.689608257 (statistic 0.901378894 = 185.68/206).",
    "ex13_2_ef": "R ef2C (Table 13.2): p1 0.147003674, p2 0.140487600, combined 0.067347999.",
    "ex13_3_ef": "R ef2C (Table 13.3): p1 0.147003674, p2 0.089436938, combined 0.048812196.",
    "ex13_4_ef1": "R: p1 0.045975880, p2 0.048056115, combined 0.012143312.",
    "ex13_5_wx": "Stata signrank's normal approximation without continuity correction; R's "
                 "wilcox.test with the correction gives e.g. p 4.66e-08 for diastolic B-N.",
}

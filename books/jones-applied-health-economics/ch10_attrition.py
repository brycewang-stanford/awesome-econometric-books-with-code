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
# # Chapter 10 — Non-response and attrition bias
#
# Jones, Rice, Bago d'Uva and Balia, *Applied Health Economics* (2nd ed., 2012),
# Chapter 10, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The BHPS panel of Chapter 9 loses people from wave to wave. The chapter
# describes the attrition, tests whether the dynamic health-limitation model
# is affected by it with Verbeek and Nijman's variable-addition tests (adding
# the number of waves a person is observed, an indicator for the balanced
# panel, or whether the person responds next wave), and corrects the pooled
# dynamic probit with inverse-probability weights from wave-by-wave probits of
# response on first-wave characteristics. The Stata reference run is
# [`stata/ch10.do`](stata/ch10.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `probit y $xvarw Ti, robust cluster(pid)` + `test Ti = 0` | `sp.probit(f, d, cluster="pid")` + `sp.test(r, "Ti = 0")` |
# | `probit insampm $z1 if wavenum == j` | `sp.probit("insampm ~ …", d[d.wavenum == j])` |
# | `probit y $xvarw [pweight=ipw], robust cluster(pid)` | `sp.probit(f, d, weights="ipw", weights_as="sampling", cluster="pid")` |
# | `margins, dydx(*)` | `sp.margins` (averaged with the weights) |
# | `xtprobit y $xvars Ti, intp(24)` + `test Ti = 0` | `sp.panel_probit(d, y="y", x=…, id="pid", time="wavenum", n_quadrature=24)` + `sp.test` |
#
# Original code for this chapter: [`AHE_2ed_Ch_10.do`](original/AHE_2ed_Ch_10.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm
from ahefit import scalars
from ahe_panel import XV10, XVARD, XVARW, Z1, ape, factor_formula, panel

XV = XV10                       # Chapter 10: lninc last
WOOL_RE = ("StatsPAI problem: sp.panel_probit does not fit the random-effects version of Wooldridge's "
           "dynamic probit (24 points): Newton stops after 200 iterations without converging (with Ti: log "
           "likelihood -13810.59), the standard errors of hprobt_1 and hprobt1 are NaN and sp.test returns NaN; "
           "Stata's xtprobit converges")
PARITY_NOTES = {
    "sec10_2_ti_re_w": WOOL_RE + " (chi2 2.5904)",
    "sec10_2_all_re_w": WOOL_RE + " (chi2 5.3190)",
    "sec10_2_next_re_w": WOOL_RE + " (chi2 18.9203)",
}
d = panel(XV)

# %% [markdown]
# ## Section 10.2 — Attrition in the BHPS
# The book's `table` program, wave by wave: the sample of the previous wave (N1) and of this
# wave (N4), survivors as a share of wave 1, drop-outs, rejoiners, and the attrition rates.
# Like the book's code, "the previous observation" is the previous row of the data sorted by
# person and wave.

# %%
miss = d["insampm"].where(d["insampm"] == 1)      # gen miss = insampm; replace miss = . if insampm == 0
prev_ok = miss.shift(1).notna()                    # miss[_n-1] ~= .
N0 = miss[d["wavenum"] == 1].count()
att = {}
for j in range(2, 9):
    N1 = miss[d["wavenum"] == j - 1].count()
    N2 = miss[(d["wavenum"] == j) & prev_ok].count()
    N3 = miss[(d["wavenum"] == j) & ~prev_ok].count()
    N4 = miss[d["wavenum"] == j].count()
    att.update({f"N1_{j}": N1, f"N4_{j}": N4, f"surv_{j}": N4 / N0, f"dropout_{j}": N1 - N2,
                f"rejoiner_{j}": N3, f"rattr_{j}": (N1 - N2) / N1, f"nattr_{j}": (N1 - N4) / N1})
sec10_1_attrition = scalars(**att)
pd.DataFrame({k: [att[f"{k}_{j}"] for j in range(2, 9)] for k in
              ["N1", "N4", "surv", "dropout", "rejoiner", "rattr", "nattr"]}, index=range(2, 9)).round(3)

# %% [markdown]
# ## Section 10.3 — Testing for attrition bias
# Verbeek–Nijman variable-addition tests in the pooled probit (cluster-robust Wald test) and in
# the random-effects probit (24 quadrature points), for the static model and for Wooldridge's
# dynamic model. As in the book's code, the first pooled test uses the dynamic regressors
# `$xvard` (not `$xvars`); the random-effects one uses `$xvars`.


# %%
def vn_pooled(xs, z):
    r = sp.probit("y ~ " + " + ".join(xs + [z]), d, cluster="pid")
    return float(sp.test(r, f"{z} = 0")["statistic"])  # the Wald chi2


def vn_re(xs, z):
    r = sp.panel_probit(d, y="y", x=xs + [z], id="pid", time="wavenum", n_quadrature=24)
    return float(sp.test(r, f"{z} = 0")["statistic"])


sec10_2_ti_pooled = vn_pooled(XVARD, "Ti")
sec10_2_ti_re = vn_re(XV, "Ti")
sec10_2_all_pooled = vn_pooled(XV, "allwavesm")
sec10_2_all_re = vn_re(XV, "allwavesm")
sec10_2_next_pooled = vn_pooled(XV, "nextwavem")
sec10_2_next_re = vn_re(XV, "nextwavem")
sec10_2_ti_pooled_w = vn_pooled(XVARW, "Ti")
sec10_2_ti_re_w = vn_re(XVARW, "Ti")
sec10_2_all_pooled_w = vn_pooled(XVARW, "allwavesm")
sec10_2_all_re_w = vn_re(XVARW, "allwavesm")
sec10_2_next_pooled_w = vn_pooled(XVARW, "nextwavem")
sec10_2_next_re_w = vn_re(XVARW, "nextwavem")
pd.Series({k: v for k, v in globals().items() if k.startswith("sec10_2_")}).round(3)

# %% [markdown]
# ## Section 10.4 — Inverse probability weights
# For each wave from 2 to 8, a probit of being in the sample on the first wave's
# characteristics; the weight is one over the predicted probability (one in wave 1).

# %%
d["ipw"] = 1.0
for j in range(2, 9):
    r = sp.probit("insampm ~ " + " + ".join(Z1), d[d["wavenum"] == j])
    globals()[f"sec10_3_resp{j}"] = r
    b = pd.Series(r.params, dtype=float)
    xb = b["Intercept"] + d[Z1].to_numpy(float) @ b.reindex(Z1).fillna(0.0).to_numpy()
    d.loc[d["wavenum"] == j, "ipw"] = (1 / norm.cdf(xb))[d["wavenum"].to_numpy() == j]
w = d["ipw"].dropna()
sec10_3_ipw = scalars(mean=w.mean(), sd=w.std(), N=len(w), min=w.min(), max=w.max())
print(sec10_3_ipw.params)

# %%
wprobit = lambda f, data: sp.probit(f, data, weights="ipw", weights_as="sampling", cluster="pid")
sec10_3_ipw_probit = wprobit("y ~ " + " + ".join(XVARW), d)
sec10_3_ipw_ape = ape(wprobit(factor_formula("y", XVARW), d), d)
xvarw_na = [v for v in XVARW if v != "armed"]   # the book drops armed for the balanced panel
bal = d[d["allwavesm"] == 1]
sec10_3_ipw_bal = wprobit("y ~ " + " + ".join(xvarw_na), bal)
sec10_3_ipw_bal_ape = ape(wprobit(factor_formula("y", xvarw_na), bal), bal)
sec10_3_ipw_probit

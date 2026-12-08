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
# # Chapter 2 — The dynamics of self-assessed health in the BHPS
#
# Jones, Rice, Bago d'Uva and Balia, *Applied Health Economics* (2nd ed., 2012),
# Chapter 2, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Eight waves (1991–1998) of the British Household Panel Survey; `hlstat` is
# self-assessed health on a five-point scale (1 = very poor … 5 = excellent).
# The chapter is descriptive: it builds the balanced and unbalanced estimation
# samples of Contoyannis, Jones and Rice (2004) from an ordered probit, then
# tabulates transitions in health (their Table II), the regressors in the
# samples (Table III) and the regressors of men who always report the same
# health or change once (Table IV). The Stata reference run is
# [`stata/ch02.do`](stata/ch02.do).
#
# | Book (Stata) | StatsPAI / pandas |
# |---|---|
# | `oprobit hlstat $xvarsm, cluster(pid)` | `sp.oprobit(f, d, cluster="pid")` |
# | `e(sample)`, `by pid: egen Ti = sum(...)` | pandas |
# | `xttrans hlstat if male==1, i(pid) t(wavenum)` | `pd.crosstab` of consecutive waves |
# | `summarize $xvars if ...` | `summ` in [`ahefit.py`](ahefit.py) |
#
# **Not covered.** The bar charts and empirical distribution functions
# (Figures 2.1–2.7) and `describe` / `codebook`.
#
# Original code for this chapter: [`AHE_2ed_Ch_2.do`](original/AHE_2ed_Ch_2.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from ahefit import Fit, only, scalars, summ
from ahe_data import read

d = read("ch2").sort_values(["pid", "wavenum"]).reset_index(drop=True)
xvars = ("widowed nvrmar divsep deghdeg hndalev ocse hhsize nch04 nch511 nch1218 age age2 age3 age4 "
         "yr9293 yr9394 yr9495 yr9596 yr9697 yr9798").split()
xvarsm = xvars + "lninc mlninc mwid mnvrmar mdivsep mhhsize mnch04 mnch511 mnch1218".split()

# %% [markdown]
# ## Section 2.1 — The ordered probit that defines the estimation samples
# Stata: `oprobit hlstat $xvarsm, cluster(pid)`; `gen insampm = e(sample)`; `Ti`, `nextwavem`, `allwavesm`

# %%
oprobit = sp.oprobit("hlstat ~ " + " + ".join(xvarsm), d, cluster="pid")
sec2_1_oprobit = only(oprobit, xvarsm)  # the slopes; the cut points follow
cuts = [c for c in oprobit.params.index if c not in xvarsm]
cb, cs = oprobit.params[cuts], oprobit.std_errors[cuts]
sec2_1_oprobit_cuts = scalars(cut1=cb.iloc[0], cut2=cb.iloc[1], cut3=cb.iloc[2], cut4=cb.iloc[3],
                              cut1_se=cs.iloc[0], cut4_se=cs.iloc[3])
print(oprobit.summary())

d["insampm"] = d[["hlstat"] + xvarsm].notna().all(axis=1).astype(int)
d["Ti"] = d.groupby("pid")["insampm"].transform("sum").where(d["insampm"] == 1)
d["nextwavem"] = d.groupby("pid")["insampm"].shift(-1)
d["allwavesm"] = (d["Ti"] == 8).astype(int)
sec2_1_samples = summ(d, ["Ti", "nextwavem", "allwavesm"])
print(d["insampm"].sum(), "observations in the unbalanced sample,", d["allwavesm"].sum(), "in the balanced one")

# %% [markdown]
# ## Section 2.3 — Transitions in self-assessed health (CJR Table II)
# Stata: `xttrans hlstat if male==1, i(pid) t(wavenum) freq` (and women): row percentages of
# health in wave t+1 given health in wave t.

# %%
prev = d.groupby("pid")["hlstat"].shift(1)
consecutive = d.groupby("pid")["wavenum"].diff() == 1
d["hstatlag"] = prev.where(consecutive)


def transitions(male):
    s = d[(d["male"] == male) & d["hstatlag"].notna() & d["hlstat"].notna()]
    tab = pd.crosstab(s["hstatlag"], s["hlstat"], normalize="index") * 100
    return scalars(**{f"p{int(a)}{int(b)}": tab.loc[a, b] for a in tab.index for b in tab.columns})


sec2_3_trans_m1 = transitions(1)
sec2_3_trans_m0 = transitions(0)
print(pd.crosstab(d.loc[d.male == 1, "hstatlag"], d.loc[d.male == 1, "hlstat"], normalize="index").round(4) * 100)

# %% [markdown]
# ## Section 2.3 — Means of the regressors (CJR Table III)
# Stata: `summ $xvars`; `... if insampm==1`; `... if allwavesm==1`

# %%
sec2_3_all = summ(d, xvars)
sec2_3_unbal = summ(d[d["insampm"] == 1], xvars)
sec2_3_bal = summ(d[d["allwavesm"] == 1], xvars)
print(pd.DataFrame({"all": sec2_3_all.params.filter(like="mean_"),
                    "unbalanced": sec2_3_unbal.params.filter(like="mean_"),
                    "balanced": sec2_3_bal.params.filter(like="mean_")}).round(3))

# %% [markdown]
# ## Section 2.3 — Men with stable health and with one transition (CJR Table IV)
# The book codes the eight waves as the digits of `tot = sum(indicator * 10^(wave-1))`:
# `tot == 11111111` is "in this state in every wave", `tot` = 1, 11, …, 1111111 is "in this
# state in the first k waves only".

# %%
d["count1"] = 10.0 ** (d["wavenum"] - 1)
singles = {1, 11, 111, 1111, 11111, 111111, 1111111}


def table4(indicator):
    tot = (indicator.astype(float) * d["count1"]).groupby(d["pid"]).transform("sum")
    men = d["male"] == 1
    return summ(d[(tot == 11111111) & men], xvars), summ(d[tot.isin(singles) & men], xvars)


sec2_3_always_good, sec2_3_single_good = table4((d["sahex"] == 1) | (d["sahgood"] == 1))
sec2_3_always_poor, sec2_3_single_poor = table4((d["sahpoor"] == 1) | (d["sahvpoor"] == 1))
print(int(sec2_3_always_good.params["N_age"]), "person-waves of men always in excellent or good health")

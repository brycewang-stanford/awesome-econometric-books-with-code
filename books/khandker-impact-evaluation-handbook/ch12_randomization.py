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
# # Chapter 12 — Randomized impact evaluation
#
# Khandker, Koolwal and Samad, *Handbook on Impact Evaluation* (World Bank,
# 2010), Chapter 12 (Part 2, exercises), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The 1998/99
# round of the Bangladesh microcredit survey (`hh_98`). The outcome is the log
# of per-capita household expenditure, `lexptot = ln(1 + exptot)`. A village
# is a programme village for men (women) when at least one of its households
# has a male (female) microcredit participant (`progvillm`, `progvillf`). The
# exercise compares households in programme and non-programme villages
# (placement), participants and non-participants (participation), and
# non-participants across villages (spillovers), first by t tests, then by
# regressions with and without the household and village controls, the latter
# with the survey's sampling weights. The Stata reference run is
# [`stata/ch12.do`](stata/ch12.do).
#
# | Stata (`random.do`) | StatsPAI |
# |---|---|
# | `egen progvillm = max(dmmfd), by(vill)` | pandas `groupby("vill").transform("max")` |
# | `ttest lexptot, by(progvillm)` | `sp.ttest(d, "lexptot", by="progvillm")` |
# | `reg lexptot progvillm` | `sp.regress("lexptot ~ progvillm", d)` |
# | `reg lexptot progvillm <controls> [pw=weight]` | `sp.regress(..., weights="weight", robust="hc1")` |
# | `reg ... if progvillm==1 [pw=weight]` | the same on `d[d.progvillm == 1]` |
#
# A regression with `[pw=weight]` is a weighted least-squares fit with
# robust (HC1) standard errors in Stata; StatsPAI needs both `weights=` and
# `robust="hc1"`. Each example comes in two versions: `_m` for male, `_f` for
# female participation.
#
# **Data.** The World Bank's terms page must be accepted before the download
# (see [`README.md`](README.md)); without the data this script stops at the
# next cell with a message and computes nothing.
#
# Original code for this chapter: [`random.do`](original/random.do)
# ([sources](original/README.md)).

# %%
import warnings

import statspai as sp
from hie_data import read
from hiefit import CONTROLS, need, prep, ttest_fit

need("hh_98")
warnings.filterwarnings("ignore", category=UserWarning)

d = prep(read("hh_98"))
# programme placement: a village with at least one participant
d["progvillm"] = d.groupby("vill")["dmmfd"].transform("max")
d["progvillf"] = d.groupby("vill")["dfmfd"].transform("max")
X = " + ".join(CONTROLS)
SEX = {"m": ("dmmfd", "progvillm"), "f": ("dfmfd", "progvillf")}


def pw(formula, data):
    """``regress ... [pw=weight]``: weighted least squares, HC1 standard errors."""
    return sp.regress(formula, data, weights="weight", robust="hc1")


# %% [markdown]
# ## Example 12.1 — Programme placement: t test
# Stata: `ttest lexptot, by(progvillm)`; `ttest lexptot, by(progvillf)`

# %%
for s, (part, prog) in SEX.items():
    globals()[f"ex12_1_{s}"] = ttest_fit(sp.ttest(d, "lexptot", by=prog))
    print(s, globals()[f"ex12_1_{s}"].params.round(4).to_dict())

# %% [markdown]
# ## Example 12.2 — Programme placement: regression
# Stata: `reg lexptot progvillm`; `reg lexptot progvillf`

# %%
for s, (part, prog) in SEX.items():
    globals()[f"ex12_2_{s}"] = sp.regress(f"lexptot ~ {prog}", d)
ex12_2_m.summary()

# %% [markdown]
# ## Example 12.3 — Programme placement with the controls, sampling weights
# Stata: `reg lexptot progvillm sexhead agehead educhead lnland vaccess pcirr rice wheat milk oil egg [pw=weight]`

# %%
for s, (part, prog) in SEX.items():
    globals()[f"ex12_3_{s}"] = pw(f"lexptot ~ {prog} + {X}", d)
ex12_3_m.summary()

# %% [markdown]
# ## Example 12.4 — Programme participation: t test
# Stata: `ttest lexptot, by(dmmfd)`; `ttest lexptot, by(dfmfd)`

# %%
for s, (part, prog) in SEX.items():
    globals()[f"ex12_4_{s}"] = ttest_fit(sp.ttest(d, "lexptot", by=part))
    print(s, globals()[f"ex12_4_{s}"].params.round(4).to_dict())

# %% [markdown]
# ## Example 12.5 — Programme participation: regression
# Stata: `reg lexptot dmmfd`; `reg lexptot dfmfd`

# %%
for s, (part, prog) in SEX.items():
    globals()[f"ex12_5_{s}"] = sp.regress(f"lexptot ~ {part}", d)
ex12_5_f.summary()

# %% [markdown]
# ## Example 12.6 — Participation with the controls, sampling weights
# Stata: `reg lexptot dmmfd <controls> [pw=weight]`

# %%
for s, (part, prog) in SEX.items():
    globals()[f"ex12_6_{s}"] = pw(f"lexptot ~ {part} + {X}", d)
ex12_6_f.summary()

# %% [markdown]
# ## Example 12.7 — Participation and placement together
# Stata: `reg lexptot dmmfd progvillm <controls> [pw=weight]`

# %%
for s, (part, prog) in SEX.items():
    globals()[f"ex12_7_{s}"] = pw(f"lexptot ~ {part} + {prog} + {X}", d)
ex12_7_m.summary()

# %% [markdown]
# ## Examples 12.8–12.9 — Participation within programme villages
# Stata: `reg lexptot dmmfd if progvillm==1 [pw=weight]`; the same with the controls

# %%
for s, (part, prog) in SEX.items():
    inside = d[d[prog] == 1]
    globals()[f"ex12_8_{s}"] = pw(f"lexptot ~ {part}", inside)
    globals()[f"ex12_9_{s}"] = pw(f"lexptot ~ {part} + {X}", inside)
ex12_9_f.summary()

# %% [markdown]
# ## Examples 12.10–12.11 — Spillovers: placement among non-participants
# Stata: `reg lexptot progvillm if dmmfd==0 [pw=weight]`; the same with the controls

# %%
for s, (part, prog) in SEX.items():
    outside = d[d[part] == 0]
    globals()[f"ex12_10_{s}"] = pw(f"lexptot ~ {prog}", outside)
    globals()[f"ex12_11_{s}"] = pw(f"lexptot ~ {prog} + {X}", outside)
ex12_11_m.summary()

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
# # Chapter 14 — Double difference
#
# Khandker, Koolwal and Samad, *Handbook on Impact Evaluation* (World Bank,
# 2010), Chapter 14 (Part 2, exercises), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The panel of the
# 826 households observed in 1991/92 (`year` 0) and 1998/99 (`year` 1),
# `hh_9198`, and the 1991/92 cross-section `hh_91`. The double difference of
# log per-capita expenditure between households that had a male (female)
# participant by 1998 and the others: as a t test of the change, as a
# regression with the interaction `dmmfd98 × year`, with household fixed
# effects, as a first-differenced regression with the initial conditions, and
# on the households in the common support of a propensity score. A
# cross-sectional variant compares the land-poor targets of programme and
# non-programme thanas in 1991. The Stata reference run is
# [`stata/ch14.do`](stata/ch14.do).
#
# | Stata (`dd.do`) | StatsPAI |
# |---|---|
# | `egen dmmfd98 = max(dmmfd1), by(nh)` | pandas `groupby("nh").transform("max")` |
# | `ttest lexptot9891 if year==1, by(dmmfd)` | `sp.ttest(w, "lexptot9891", by="dmmfd")` |
# | `reg lexptot year dmmfd98 dmmfdyr [pw=weight]` | `sp.regress(..., weights="weight", robust="hc1")` |
# | `xtreg lexptot year dmmfd98 dmmfdyr, fe i(nh)` | `sp.panel(p, "lexptot ~ year + dmmfd98 + dmmfdyr", entity="nh", time="t", method="fe")` |
# | `by nh: gen dlexptot = lexptot[2]-lexptot[1]` | pandas `groupby("nh").transform(...)` |
# | `pscore dmmfd98 <controls> [pw=weight], ... comsup` (common support) | weighted `sp.probit`, the range of the treated scores |
#
# **Notes.** (1) `dmmfd98` does not vary within a household, so the
# fixed-effects fits drop it (Stata reports it as omitted); `progvill` does
# not vary within a village either. In the first-differenced regression
# `ddmmfd98` is identically zero for the same reason and is omitted on
# both sides. (2) The book's fixed-effects fits are unweighted (`xtreg` has no
# `[pw]` in the do-file); so are these. (3) The PSM double difference keeps
# the households whose 1991 score lies in the common support of the
# weighted `pscore`, which depends only on the score, so the weighted
# `sp.probit` reproduces it (StatsPAI's `sp.pscore`, which builds the blocks,
# takes no weights). (4) `dd.do` still uses the old `merge nh using`; the
# reference run uses `merge 1:m nh using`.
#
# **Data.** The World Bank's terms page must be accepted before the download
# (see [`README.md`](README.md)); without the data this script stops at the
# next cell with a message and computes nothing.
#
# Original code for this chapter: [`dd.do`](original/dd.do)
# ([sources](original/README.md)).

# %%
import warnings

import numpy as np
import statspai as sp
from hie_data import read
from hiefit import CONTROLS, f32, need, order, prep, scalars, ttest_fit

need("hh_9198", "hh_91")
warnings.filterwarnings("ignore")

X = " + ".join(CONTROLS)
SEX = {"m": "dmmfd", "f": "dfmfd"}


def pw(formula, data):
    """``regress ... [pw=weight]``: weighted least squares, HC1 standard errors."""
    return sp.regress(formula, data, weights="weight", robust="hc1")


def panel_frame():
    """hh_9198 with ``dmmfd98`` / ``dfmfd98`` (participant by 1998) and their
    interactions with ``year``, as lines 23-31 of dd.do build them."""
    p = prep(read("hh_9198"))
    for s, part in SEX.items():
        p[f"{part}98"] = ((p[part] == 1) & (p.year == 1)).astype(float).groupby(p.nh).transform("max")
        p[f"{part}yr"] = p[f"{part}98"] * p.year
    p["t"] = p.year
    return p


p = panel_frame()

# %% [markdown]
# ## Example 14.1 — The change in expenditure, by participation in 1998
# Stata: `gen exptot0 = exptot if year==0`; `egen exptot91 = max(exptot0), by(nh)`; `keep if year==1`;
# `gen lexptot9891 = ln(1+exptot) - ln(1+exptot91)` (in two `float` steps); `ttest lexptot9891, by(dmmfd)`

# %%
raw = read("hh_9198").astype(float)
exptot91 = raw.loc[raw.year == 0].set_index("nh")["exptot"]
w = raw.loc[raw.year == 1].copy()
w["lexptot91"] = f32(np.log(1 + w["nh"].map(exptot91)).to_numpy())
w["lexptot98"] = f32(np.log(1 + w["exptot"]).to_numpy())
w["lexptot9891"] = f32((w["lexptot98"] - w["lexptot91"]).to_numpy())
for s, part in SEX.items():
    globals()[f"ex14_1_{s}"] = ttest_fit(sp.ttest(w, "lexptot9891", by=part))
    print(s, globals()[f"ex14_1_{s}"].params.round(4).to_dict())

# %% [markdown]
# ## Examples 14.2–14.3 — The double-difference regression
# Stata: `reg lexptot year dmmfd98 dmmfdyr`; the same with the controls and `[pw=weight]`

# %%
for s, part in SEX.items():
    dd = f"lexptot ~ year + {part}98 + {part}yr"
    globals()[f"ex14_2_{s}"] = sp.regress(dd, p)
    globals()[f"ex14_3_{s}"] = pw(f"{dd} + {X}", p)
ex14_3_m.summary()

# %% [markdown]
# ## Examples 14.4–14.5 — Household fixed effects
# Stata: `xtreg lexptot year dmmfd98 dmmfdyr, fe i(nh)`; the same with the controls

# %%
for s, part in SEX.items():
    dd = f"lexptot ~ year + {part}98 + {part}yr"
    globals()[f"ex14_4_{s}"] = sp.panel(p, dd, entity="nh", time="t", method="fe")
    globals()[f"ex14_5_{s}"] = sp.panel(p, f"{dd} + {X}", entity="nh", time="t", method="fe")
print(ex14_5_f.params.round(4))

# %% [markdown]
# ## Examples 14.6–14.10 — Double difference in the 1991 cross-section
# Stata: `gen target = hhland<50`; `gen progvill = thanaid<25`; `gen progtarget = progvill*target`;
# `sum target if progvill==1`; `reg lexptot progvill target progtarget` (without and with the controls, `[pw=weight]`);
# `xtreg lexptot progvill target progtarget, fe i(vill)`; the same with `sexhead agehead educhead lnland`
#
# Programme thanas are those numbered below 25; the land-poor (under 50
# decimals) are the target group, so `progtarget` is the treated group.

# %%
c = prep(read("hh_91"))
c["target"] = (c.hhland < 50).astype(float)
c["progvill"] = (c.thanaid < 25).astype(float)
c["progtarget"] = c.progvill * c.target
c["t"] = c.groupby("vill").cumcount()

tg = c.loc[c.progvill == 1, "target"]
ex14_6 = scalars(mean=tg.mean(), N=len(tg))
ex14_7 = sp.regress("lexptot ~ progvill + target + progtarget", c)
ex14_8 = pw(f"lexptot ~ progvill + target + progtarget + {X}", c)
ex14_9 = sp.panel(c, "lexptot ~ progvill + target + progtarget", entity="vill", time="t", method="fe")
ex14_10 = sp.panel(c, "lexptot ~ progvill + target + progtarget + sexhead + agehead + educhead + lnland",
                   entity="vill", time="t", method="fe")
print(ex14_6.params.to_dict())
ex14_8.summary()

# %% [markdown]
# ## Example 14.11 — First differences with the initial conditions
# Stata: `sort nh year`; `by nh: gen dlexptot = lexptot[2]-lexptot[1]` (and the same for the treatment
# variables and every control); `reg dlexptot ddmmfd98 ddmmfdyr dsexhead ... degg sexhead ... egg if year==0 [pw=weight]`
#
# The difference is stored on both rows of a household; the regression keeps
# the 1991 rows, so the 1991 values of the controls are the initial
# conditions.

# %%
q = p.sort_values(["nh", "year"], kind="stable").copy()
g = q.groupby("nh")
diffs = ["lexptot"] + [f"{v}{k}" for v in SEX.values() for k in ("98", "yr")] + CONTROLS
for v in diffs:
    q[f"d{v}"] = f32((g[v].transform("last") - g[v].transform("first")).to_numpy())
base = q[q.year == 0]
print("d<part>98 is zero everywhere:", bool((q[["ddmmfd98", "ddfmfd98"]] == 0).all().all()))
for s, part in SEX.items():
    # d<part>98 is identically zero (Stata omits it): left out of the formula
    rhs = [f"d{part}yr"] + [f"d{v}" for v in CONTROLS] + CONTROLS
    globals()[f"ex14_11_{s}"] = pw("dlexptot ~ " + " + ".join(rhs), base)
ex14_11_m.summary()

# %% [markdown]
# ## Example 14.12 — Double difference on the common support of a propensity score
# Stata: `keep if year==0`; `pscore dmmfd98 <controls> [pw=weight], pscore(ps98) blockid(blockf1) comsup level(0.001)`;
# `keep if blockf1!=.`; `merge 1:m nh using hh_9198`; `xtreg lexptot year dmmfd98 dmmfdyr <controls>, fe i(nh)`
#
# `blockf1` is missing exactly outside the common support, the range of the
# treated households' scores.

# %%
for s, part in SEX.items():
    b = p[p.year == 0]
    fit = sp.probit(f"{part}98 ~ {X}", b, weights="weight", robust="robust")
    ps = np.asarray(fit.predict(b), float)
    lo, hi = ps[b[f"{part}98"] == 1].min(), ps[b[f"{part}98"] == 1].max()
    keep = b.loc[(ps >= lo) & (ps <= hi), "nh"]
    sub = p[p.nh.isin(keep)]
    globals()[f"ex14_12_{s}_ps"] = order(fit, CONTROLS)
    globals()[f"ex14_12_{s}"] = sp.panel(sub, f"lexptot ~ year + {part}98 + {part}yr + {X}",
                                         entity="nh", time="t", method="fe")
    print(s, "households kept:", len(keep), globals()[f"ex14_12_{s}"].params.round(4).head(3).to_dict())

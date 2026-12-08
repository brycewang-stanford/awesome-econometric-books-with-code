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
# # Chapter 8 — A natural experiment: the end of the Social Security student benefit
#
# Murnane and Willett, *Methods Matter* (2011), Chapter 8, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Dynarski's
# NLSY data: until 1981, children of deceased Social Security beneficiaries
# received a student benefit while in college. Comparing college attendance
# (`coll`) of students whose father had died (`fatherdec`) before and after
# the benefit was abolished (`offer`), against students whose father was
# alive, is a difference in differences. All estimates use the NLSY's sample
# weights and household clusters. The Stata reference run is
# [`stata/ch08.do`](stata/ch08.do).
#
# | Stata (UCLA page) | StatsPAI |
# |---|---|
# | `svyset [pw=wt88], psu(hhid)` | `sp.svydesign(d, weights="wt88", cluster="hhid")` |
# | `svy: mean coll` | `sp.survey.svymean("coll", des)` |
# | `svy: mean coll, over(fatherdec offer)` | `sp.survey.svymean("coll", des, subpop=...)` per cell |
# | `svy if fatherdec==1: regress coll offer` | `sp.svyglm("coll ~ offer", sp.svydesign(d[d.fatherdec == 1], ...))` |
# | `svy: regress coll offer fatherdec offerxfatherdec` | `sp.svyglm("coll ~ offer + fatherdec + offerxfatherdec", des)` |
# | `lincom offer + offerxfatherdec` | `sp.lincom(result, "offer + offerxfatherdec")` |
#
# `over()` estimates each cell as a subpopulation of the full design (3,123
# PSUs, 3,122 design degrees of freedom); `svy if` instead drops the other
# rows before the design is built (172 PSUs for the 191 students whose father
# died). The page's data have no `offerxfatherdec`; it is `offer*fatherdec`.
# Every number agrees with the page.
#
# **Not covered.** `tabulate fatherdec yearsr` (counts only), the
# `lfit` graph, and `svy: regress coll offer##fatherdec` with its `lincom`,
# which print the same numbers as Example 8.4 under factor-variable names.
#
# Original code for this chapter: [`ch08.txt`](original/stata/ch08.txt)
# ([SAS version](original/sas/ch08.txt); [sources and licence](original/README.md)).

# %%
import pandas as pd
import statspai as sp
from mwfit import Fit, lc
from mwm_data import read
from statspai.exceptions import MethodIncompatibility

d = read("ch8_dynarski")
d["offerxfatherdec"] = (d["offer"] * d["fatherdec"]).astype("float32").astype(float)
d["offer_nf"] = (d["offer"] * (1 - d["fatherdec"])).astype("float32").astype(float)


def design(data):
    return sp.svydesign(data, weights="wt88", cluster="hhid")


des = design(d)

PARITY_NOTES = {
    "ex8_4_lincom": "StatsPAI problem: sp.lincom refuses a survey regression (SurveyResult stores no "
                    "covariance matrix; MethodIncompatibility); fixed on StatsPAI main, which gives "
                    ".2082378 (.0932458) as Stata. ex8_4_reparam gets the same number in 1.47.0",
}

# %% [markdown]
# ## Example 8.1 — Share of students who attended college
# Stata: `svyset [pw=wt88], psu(hhid)`; `svy: mean coll`

# %%
ex8_1 = sp.survey.svymean("coll", des)
print(ex8_1.summary())

# %% [markdown]
# ## Example 8.2 — College attendance in the four cells of the natural experiment
# Stata: `svy: mean coll, over(fatherdec offer)`

# %%
cells = {}
for f in (0, 1):
    for o in (0, 1):
        m = sp.survey.svymean("coll", des, subpop=(d["fatherdec"] == f) & (d["offer"] == o))
        cells[f"father{f}_offer{o}"] = (m.params.iloc[0], m.std_errors.iloc[0])
ex8_2 = Fit(pd.Series({k: v[0] for k, v in cells.items()}), pd.Series({k: v[1] for k, v in cells.items()}))
print(pd.DataFrame(cells, index=["mean", "se"]).T)

# %% [markdown]
# ## Example 8.3 — The effect of the offer, by whether the father died
# Stata: `svy if fatherdec==1: regress coll offer`; `svy if fatherdec==0: regress coll offer`

# %%
ex8_3_f1 = sp.svyglm("coll ~ offer", design(d[d["fatherdec"] == 1]))
ex8_3_f0 = sp.svyglm("coll ~ offer", design(d[d["fatherdec"] == 0]))
print(ex8_3_f1.summary())
print(ex8_3_f0.summary())

# %% [markdown]
# ## Example 8.4 — Difference in differences
# Stata: `svy: regress coll offer fatherdec offerxfatherdec`; `lincom offer + offerxfatherdec`
#
# The interaction (0.182, s.e. 0.096) is the difference-in-differences
# estimate; `offer + offerxfatherdec` is the effect of the offer for students
# whose father died, now within the full design.

# %%
ex8_4 = sp.svyglm("coll ~ offer + fatherdec + offerxfatherdec", des)
print(ex8_4.summary())
try:
    r = sp.lincom(ex8_4, "offer + offerxfatherdec")
    print(r)
    ex8_4_lincom = lc(r)
except MethodIncompatibility as err:  # StatsPAI 1.47.0: no covariance matrix on SurveyResult
    print("sp.lincom failed:", err)
    ex8_4_lincom = float("nan")

# %% [markdown]
# The same combination as one coefficient: with `offer_nf = offer*(1-fatherdec)`
# in place of `offer`, the coefficient of `offerxfatherdec` is
# `offer + offerxfatherdec` of the model above (same fit, same design).
# Stata: `svy: regress coll offer_nf fatherdec offerxfatherdec`

# %%
ex8_4_reparam = sp.svyglm("coll ~ offer_nf + fatherdec + offerxfatherdec", des)
print(ex8_4_reparam.params["offerxfatherdec"], ex8_4_reparam.std_errors["offerxfatherdec"])

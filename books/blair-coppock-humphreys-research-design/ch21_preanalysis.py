# %% [markdown]
# # Chapter 21 — Planning (the Bonilla and Tillery 2020 preanalysis plan)
#
# Blair, Coppock and Humphreys, *Research Design in the Social Sciences*
# (2023), Chapter 21 uses Bonilla and Tillery's (2020) survey experiment on
# support for Black Lives Matter as its preanalysis-plan example. The rdss
# package ships the replication data with the analysis
# `lm_robust(blm_support ~ Z)` (help page `bonilla_tillery`). Stata
# reference: [`stata/ch21.do`](stata/ch21.do).
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `lm_robust(blm_support ~ Z)` (HC2; Z a four-level factor) | `sp.regress("blm_support ~ C(Z)", vce="hc2")` | `regress blm_support i.Z, vce(hc2)` |
#
# The reference level is the general appeal, as in R (the factor's first
# level).
#
# Original code for this chapter: [`bonilla_tillery.Rd`](original/rdss/man/bonilla_tillery.Rd)
# ([sources and licence](original/README.md)).

# %%
import warnings

import statspai as sp

import rdss_sim as rs
from rdss_data import read

warnings.simplefilter("ignore")

# %%
bt = read("bonilla_tillery")
print(bt.Z.cat.categories.tolist())
bt["Zc"] = bt.Z.cat.codes
rs.CACHE.joinpath("csv").mkdir(parents=True, exist_ok=True)
bt[["blm_support", "Zc"]].to_csv(rs.CACHE / "csv" / "bonilla_tillery.csv", index=False, float_format="%.17g")
ex21_1 = sp.regress("blm_support ~ C(Zc)", data=bt, vce="hc2")
print(ex21_1.summary())

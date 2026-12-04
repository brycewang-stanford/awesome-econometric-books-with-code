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
# # Chapter 6 — Business-cycle facts (Table 6.1)
#
# Paccagnini, *Macroeconometrics*, Chapter 6, Section 1 of the author's
# `chapter6_dsge_companion.py`: HP-filtered ($\lambda = 1600$) cycles of
# six U.S. series from FRED-QD 2026-01 and their volatility and
# correlation with GDP. Stata reference: [`stata/ch06.do`](stata/ch06.do).
#
# | Book | StatsPAI | Stata |
# |---|---|---|
# | `hp_filter(log(y), 1600)` (a dense solve) | `sp.tsfilter(x, method="hp", smooth=1600)` | `tsfilter hp ..., smooth(1600)` |
# | `.std()`, `.corr()`, `.autocorr(k)` | pandas | `summarize`, `correlate` |
#
# **Not ported: the rest of the chapter.** Section 2 solves a textbook
# New Keynesian model by Blanchard–Kahn for Figure 6.1, and Section 3 draws
# the priors and posteriors of the Smets–Wouters model from the numbers of
# Table 6.4; neither is an estimation that StatsPAI or Stata performs
# (Stata's `dsge` estimates linear DSGEs by ML, not the Bayesian
# Smets–Wouters model of the chapter).
#
# **Sample.** The book reads the spreadsheet from row 6 (1959Q3) but labels
# that row 1960Q1, so its "1960Q1–2019Q4" sample is in fact 1959Q3–2019Q2
# (240 quarters); the same rows are used here.
#
# Original code for this chapter: [`Chapter6/`](original/Chapter6/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from pa_data import qd
from pafit import scalars

d = qd()
d = d[(d.row >= 5) & (d.row <= 244)].reset_index(drop=True)
series = {"gdp": d.GDPC1, "cons": d.PCNDx + d.PCESVx, "inv": d.GPDIC1, "hours": d.HOANBS,
          "prod": d.OPHNFB, "wage": d.COMPRNFB}
cyc = pd.DataFrame({k: 100 * sp.tsfilter(np.log(v.to_numpy()), method="hp", smooth=1600).cycle
                    for k, v in series.items()})
print(len(cyc), "quarters")
tab = pd.DataFrame({"sd": cyc.std(), "rel": cyc.std() / cyc.gdp.std(), "corr_gdp": cyc.corrwith(cyc.gdp)})
print(tab.round(2))
ex6_1_table = scalars(**{f"{c}_{k}": tab.loc[k, c] for k in series for c in tab.columns if not (k == "gdp" and c != "sd")})
ex6_1_gdp_ac = scalars(ac1=cyc.gdp.autocorr(1), ac4=cyc.gdp.autocorr(4))
print(ex6_1_gdp_ac)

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
# # Chapter 9 — Models with natural logarithms
#
# Cameron, *Analysis of Economics Data* (2022), Chapter 9, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI): the four
# combinations of levels and logs for earnings and education, and the
# exponential growth of the S&P 500 index with the retransformation of the
# log prediction. The Stata reference run is [`stata/ch09.do`](stata/ch09.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `regress lnearn education` | `sp.regress("lnearn ~ education", data=d)` |
# | `predict p`; `exp(p)*exp(e(rmse)^2/2)` | `m.predict(d)`; `np.exp(p + s²/2)` |
#
# The numbers are the book's (Table 9.2: level-level slope 5,021, log-level
# 0.1314, log-log 1.4775, level-log 54,433).
#
# **Not covered.** The tables of approximations ln(1 + x) ≈ x and the rule
# of 72 (arithmetic, no estimate) and the figures.
#
# Original code for this chapter: [`aed_ch09.do`](original/stata/aed_ch09.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from aed_data import read
from aedfit import fitstats, summ

# %% [markdown]
# ## 9.3 Earnings and education in levels and logs (Table 9.2)

# %%
earn = read("earnings")
earn["lnearn"] = np.log(earn["earnings"])
earn["lneduc"] = np.log(earn["education"].astype(float))  # int8 would give float16
sec9_3_summ = summ(earn, ["earnings", "lnearn", "education", "lneduc"])
sec9_3_linlin = sp.regress("earnings ~ education", data=earn)
sec9_3_linlin_rob = sp.regress("earnings ~ education", data=earn, robust="hc1")
sec9_3_loglin = sp.regress("lnearn ~ education", data=earn)
sec9_3_loglog = sp.regress("lnearn ~ lneduc", data=earn)
sec9_3_linlog = sp.regress("earnings ~ lneduc", data=earn)
for k in ("linlin", "loglin", "loglog", "linlog"):
    globals()[f"sec9_3_{k}_fit"] = fitstats(globals()[f"sec9_3_{k}"])
print(sp.regtable(sec9_3_linlin, sec9_3_loglin, sec9_3_loglog, sec9_3_linlog))

# %% [markdown]
# ## 9.5 Exponential growth: the S&P 500 index, 1927–2019 (Figure 9.3)
#
# The prediction of the level from the log model is multiplied by
# exp(s²/2), s the root mean squared error.

# %%
sp500 = read("sp500index")
sec9_5_summ = summ(sp500, ["year", "sp500", "lnsp500"])
sec9_5_growth = sp.regress("lnsp500 ~ year", data=sp500)
s = np.sqrt(sec9_5_growth.data_info["rss"] / sec9_5_growth.df_resid)
sp500["plnsp500"] = np.asarray(sec9_5_growth.predict(sp500), float)
sp500["psp500"] = np.exp(sp500["plnsp500"]) * np.exp(s ** 2 / 2)
sec9_5_pred = summ(sp500, ["plnsp500", "psp500"])
print(sp500[["year", "sp500", "psp500"]].tail())

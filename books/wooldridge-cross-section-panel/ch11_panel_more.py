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
# # Chapter 11 — More Topics in Linear Unobserved Effects Models
#
# Wooldridge, *Econometric Analysis of Cross Section and Panel Data*, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The Stata
# code is the UCLA OARC example code, which follows the page and example
# numbers of the first edition; the do-file [`stata/ch11.do`](stata/ch11.do)
# runs it and [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Original code for this chapter: [`ch11.txt`](original/ch11.txt)
# ([sources and licence](original/README.md)).


# %%
import numpy as np
import pandas as pd
import statspai as sp
from wcs_data import read_data


# %% [markdown]
# ## Example 11.3 — First-difference IV with a lagged dependent variable
#
# Crime rates in North Carolina counties: the change in last year's crime
# rate is instrumented with the crime rate two and three years back.
# ```stata
# ivreg d.lcrmrte (d.l.lcrmrte = l2.lcrmrte l3.lcrmrte) if year == 87 | year == 88
# ```

# %%
c = read_data("cornwell").sort_values(["county", "year"]).copy()
lag = lambda k: sp.lag(c, "lcrmrte", k, id="county", time="year")
c["dy"] = c.lcrmrte - lag(1)
c["dly"] = lag(1) - lag(2)
c["l2y"], c["l3y"] = lag(2), lag(3)
s = c[c.year.isin([87, 88])]
ex11_3_iv = sp.iv("dy ~ (dly ~ l2y + l3y)", data=s, small=True)
print(ex11_3_iv.summary())
ex11_3_first = sp.regress("dly ~ l2y + l3y", data=s)
ex11_3_firstF = sp.test(ex11_3_first, "l2y l3y")["statistic"]

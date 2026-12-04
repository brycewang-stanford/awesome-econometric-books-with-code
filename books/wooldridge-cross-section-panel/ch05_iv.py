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
# # Chapter 5 — Instrumental Variables for Single-Equation Models
#
# Wooldridge, *Econometric Analysis of Cross Section and Panel Data*, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The Stata
# code is the UCLA OARC example code, which follows the page and example
# numbers of the first edition; the do-file [`stata/ch05.do`](stata/ch05.do)
# runs it and [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Original code for this chapter: [`ch05.txt`](original/ch05.txt)
# ([sources and licence](original/README.md)).


# %%
import numpy as np
import pandas as pd
import statspai as sp
from wcs_data import read_data


mroz = read_data("mroz")

# %% [markdown]
# ## Example 5.3 — Return to education for working women
#
# ```stata
# reg educ exper expersq motheduc fatheduc huseduc if lwage ~= .
# ivreg lwage exper expersq (educ = fatheduc huseduc motheduc)
# ```
# `ivreg` is `ivregress 2sls, small`: `sp.iv(..., small=True)`. StatsPAI lists
# the instrumented variable after the exogenous ones; the do-file reposts
# Stata's `e(b)` in that order.

# %%
w = mroz[mroz.lwage.notna()]
ex5_3_first = sp.regress("educ ~ exper + expersq + motheduc + fatheduc + huseduc", data=w)
ex5_3_firstF = sp.test(ex5_3_first, "motheduc fatheduc huseduc")["statistic"]
ex5_3_iv = sp.iv("lwage ~ exper + expersq + (educ ~ fatheduc + huseduc + motheduc)", data=mroz, small=True)
ex5_3_ols = sp.regress("lwage ~ exper + expersq + educ", data=mroz)
print(ex5_3_iv.summary())

# %% [markdown]
# ## Example 5.4 — Testing the exclusion of two instruments

# %%
ex5_4_iv = sp.iv("lwage ~ exper + expersq + kidslt6 + kidsge6 + "
                 "(educ ~ fatheduc + huseduc + motheduc)", data=mroz, small=True)
ex5_4_f = sp.test(ex5_4_iv, "kidslt6 kidsge6")["statistic"]
print(f"F test of kidslt6, kidsge6: {ex5_4_f:.4f}")

# %% [markdown]
# ## Example 5.5 — KWW as an instrument for IQ

# %%
nls = read_data("nls80")
ex5_5 = sp.iv("lwage ~ exper + tenure + married + south + urban + black + educ + (iq ~ kww)",
              data=nls, small=True)
print(ex5_5.summary())

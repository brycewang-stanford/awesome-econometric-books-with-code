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
# # Chapter 6 — Additional Single-Equation Topics
#
# Wooldridge, *Econometric Analysis of Cross Section and Panel Data*, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The Stata
# code is the UCLA OARC example code, which follows the page and example
# numbers of the first edition; the do-file [`stata/ch06.do`](stata/ch06.do)
# runs it and [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Original code for this chapter: [`ch06.txt`](original/ch06.txt)
# ([sources and licence](original/README.md)).


# %%
import numpy as np
import pandas as pd
import statspai as sp
from wcs_data import read_data


from scipy.stats import chi2

mroz = read_data("mroz")

# %% [markdown]
# ## Example 6.1 — Testing for endogeneity of education by control function
#
# ```stata
# reg educ exper expersq motheduc fatheduc huseduc if lwage ~= .
# predict resids, res
# reg lwage exper expersq educ resids
# ```

# %%
w = mroz[mroz.lwage.notna()].copy()
w["resids"] = np.asarray(sp.regress("educ ~ exper + expersq + motheduc + fatheduc + huseduc",
                                    data=w).residuals())
ex6_1 = sp.regress("lwage ~ exper + expersq + educ + resids", data=w)
print(ex6_1.summary())

# %% [markdown]
# ## Example 6.2 — Education and black × education, both endogenous

# %%
card = read_data("card")
card["black_educ"] = card.black * card.educ
card["black_nearc4"] = card.black * card.nearc4
xc = ["exper", "expersq", "smsa", "smsa66", "south"] + [f"reg66{i}" for i in range(1, 9)]
XC = " + ".join(xc)
ex6_2_ols = sp.regress(f"lwage ~ educ + black_educ + black + {XC}", data=card)
z = "exper + expersq + black + smsa + smsa66 + south + " + " + ".join(f"reg66{i}" for i in range(1, 9))
card["er"] = np.asarray(sp.regress(f"educ ~ {z} + nearc4 + black_nearc4", data=card).residuals())
card["br"] = np.asarray(sp.regress(f"black_educ ~ {z} + nearc4 + black_nearc4", data=card).residuals())
ex6_2_cf = sp.regress(f"lwage ~ educ + black_educ + black + {XC} + er + br", data=card)
ex6_2_f = sp.test(ex6_2_cf, "er br")["statistic"]
ex6_2_iv = sp.iv(f"lwage ~ black + {XC} + (educ + black_educ ~ nearc4 + black_nearc4)", data=card, small=True)
print(f"endogeneity F = {ex6_2_f:.4f}")
print(ex6_2_iv.summary())

# %% [markdown]
# ## Example 6.3 — Overidentification tests
#
# ```stata
# ivreg2 lwage exper expersq (educ = motheduc fatheduc huseduc)
# ivreg2 lwage exper expersq (educ = motheduc fatheduc huseduc), robust
# ```
# `ivreg2` uses large-sample statistics: `small=False`.

# %%
fiv = "lwage ~ exper + expersq + (educ ~ motheduc + fatheduc + huseduc)"
ex6_3_iv = sp.iv(fiv, data=mroz, small=False)
ex6_3_sargan = sp.estat(ex6_3_iv, "overid", print_results=False)["statistic"]
ex6_3_robust = sp.iv(fiv, data=mroz, small=False, robust="hc1")
ex6_3_hansen = ex6_3_robust.diagnostics["Hansen J statistic"]
print(f"Sargan = {ex6_3_sargan:.4f}, Hansen J (robust) = {ex6_3_hansen:.4f}")

# %% [markdown]
# ## Example 6.4 — RESET as an LM test

# %%
nls = read_data("nls80")
m = sp.regress("lwage ~ exper + tenure + married + south + urban + black + educ", data=nls)
nls["resid"] = np.asarray(m.residuals())
yhat = np.asarray(m.predict(nls))
nls["y2"], nls["y3"] = yhat ** 2, yhat ** 3
a = sp.regress("resid ~ exper + tenure + married + south + urban + black + educ + y2 + y3", data=nls)
ex6_4_lm = float(a.nobs * a.r2)
ex6_4_p = float(chi2.sf(ex6_4_lm, 2))
print(f"RESET LM = {ex6_4_lm:.4f}, p = {ex6_4_p:.4f}")

# %% [markdown]
# ## Example 6.5 — Workers' compensation and duration on benefits

# %%
inj = read_data("injury")
inj["afchnge_highearn"] = inj.afchnge * inj.highearn
ex6_5 = sp.regress("ldurat ~ afchnge + highearn + afchnge_highearn", data=inj[inj.ky == 1])
print(ex6_5.summary())

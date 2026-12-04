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
# # Chapter 7 — Estimating Systems of Equations by OLS and GLS
#
# Wooldridge, *Econometric Analysis of Cross Section and Panel Data*, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The Stata
# code is the UCLA OARC example code, which follows the page and example
# numbers of the first edition; the do-file [`stata/ch07.do`](stata/ch07.do)
# runs it and [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Original code for this chapter: [`ch07.txt`](original/ch07.txt)
# ([sources and licence](original/README.md)).


# %%
import numpy as np
import pandas as pd
import statspai as sp
from wcs_data import read_data


from wcsfit import Fit

# %% [markdown]
# ## Example 7.3 — Wages and fringe benefits as a SUR system
#
# ```stata
# sureg (hrearn $xs) (hrbens $xs)
# ```

# %%
fr = read_data("fringe")
xs = ["educ", "exper", "expersq", "tenure", "tenuresq", "union", "south", "nrtheast", "nrthcen",
      "married", "white", "male"]
sur = sp.sureg({"hrearn": ("hrearn", xs), "hrbens": ("hrbens", xs)}, fr)
print(sur.summary())
b, se = np.asarray(sur.params_all), np.asarray(sur.se_all)
k = len(xs) + 1


def eq(j):
    """Coefficients of equation j; StatsPAI lists each equation's constant first."""
    block = slice(j * k, (j + 1) * k)
    bb, ss = b[block], se[block]
    names = xs + ["_cons"]
    return Fit(pd.Series(np.r_[bb[1:], bb[0]], index=names), pd.Series(np.r_[ss[1:], ss[0]], index=names),
               nobs=int(sur.n_obs))


ex7_3_earn, ex7_3_bens = eq(0), eq(1)

# %% [markdown]
# ## Example 7.7 — Pooled OLS and GLS on the job training panel
#
# ```stata
# reg lscrap d89 d88 grant grant_1
# xtgls lscrap d89 d88 grant grant_1, i(fcode)      // homoskedastic, no correlation
# ```

# %%
j = read_data("jtrain1")
ex7_7_pols = sp.regress("lscrap ~ d89 + d88 + grant + grant_1", data=j)
xj = ["d89", "d88", "grant", "grant_1"]
ex7_7_gls = sp.panel_fgls(j.dropna(subset=["lscrap"] + xj), "lscrap", xj, id="fcode", time="year",
                          panels="homoskedastic")
print(ex7_7_gls.summary())

# %% [markdown]
# ## Examples 7.8–7.9 — Term GPA: pooled OLS, GLS and a serial-correlation test

# %%
gpa = read_data("gpa")
xg = ["spring", "cumgpa", "crsgpa", "frstsem", "season", "sat", "verbmath", "hsperc", "hssize",
      "black", "female"]
fg = "trmgpa ~ " + " + ".join(xg)
ex7_8_pols = sp.regress(fg, data=gpa)
ex7_8_gls = sp.panel_fgls(gpa.dropna(subset=["trmgpa"] + xg), "trmgpa", xg, id="id", time="term",
                          panels="homoskedastic")
g = gpa.sort_values(["id", "term"]).copy()
g["res"] = g.trmgpa - (ex7_8_pols.params["Intercept"] + sum(ex7_8_pols.params[v] * g[v] for v in xg))
g["res1"] = g.groupby("id").res.shift(1)
ex7_9 = sp.regress("trmgpa ~ cumgpa + crsgpa + season + sat + verbmath + hsperc + hssize + black + female + res1",
                   data=g)
print(ex7_9.summary())

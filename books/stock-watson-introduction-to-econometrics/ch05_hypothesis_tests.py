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
# # Chapter 5 — Hypothesis Tests and Confidence Intervals with One Regressor
#
# Stock and Watson, *Introduction to Econometrics* (4th ed.), equations 5.8
# and 5.18 and the box on the economic value of a year of education, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# ```stata
# regress testscr str, r
# regress testscr d, r            // d = (str < 20)
# regress ahe yrseduc, robust
# predict u5, residual
# ```
#
# Original code for this chapter:
# [`ch5_4e_economic_value_box.do`](original/ch05/ch5_4e_economic_value_box.do)
# and [`SW_4E_ch5.do`](original/ch05/SW_4E_ch5.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from sw_data import read_data
from swfit import scalars, summ

ca = read_data("caschool")
sec5_1_ols = sp.regress("testscr ~ str", data=ca, robust="hc1")
sec5_1_homoskedastic = sp.regress("testscr ~ str", data=ca)
ca["d"] = (ca["str"] < 20).astype(float)
sec5_2_dummy = sp.regress("testscr ~ d", data=ca, robust="hc1")
print(sec5_1_ols.summary())
print(sec5_2_dummy.summary())
print("95% interval for the slope:", sec5_1_ols.conf_int().loc["str"].round(3).tolist())

# %% [markdown]
# ## Box: The Economic Value of a Year of Education
#
# The residual spread grows with years of education: heteroskedasticity.

# %%
cps = read_data("ch5_cps_box")
sec5_3_summ = summ(cps, ["ahe", "yrseduc"])
sec5_3_ols = sp.regress("ahe ~ yrseduc", data=cps, robust="hc1")
print(sec5_3_ols.summary())
u = cps.ahe - (sec5_3_ols.params["Intercept"] + sec5_3_ols.params["yrseduc"] * cps.yrseduc)
sec5_3_fit = scalars(r2=sec5_3_ols.r2, ser=np.sqrt((u ** 2).sum() / (len(cps) - 2)))
# predict creates a float variable
u5 = u.astype("float32").astype(float)
for e in (10, 12, 16):
    g = u5[cps.yrseduc == e]
    globals()[f"sec5_3_resid{e}"] = scalars(mean=g.mean(), sd=g.std(ddof=1), N=len(g))
    print(f"years of education {e}: residual standard deviation {g.std(ddof=1):.2f}")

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
# # Chapter 10 — Basic regression analysis with time series data
#
# Heiss and Brunner, *Using R for Introductory Econometrics* (2nd ed.),
# Chapter 10, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch10.do`](stata/ch10.do).
#
# The book builds time series with `ts()` or `zoo` and writes lags as
# `L(pe)` and `L(pe, 2)` in `dynlm`; here they are pandas `shift` columns
# (Stata: `tsset year` and `L.`). `Example-quantmod.R` downloads Ford's share
# prices from Yahoo Finance with `quantmod`; adjusted prices change whenever
# Yahoo revises them, so there is no fixed reference to compare with, and the
# script is not repeated here. `Example-zoo.R` only turns `intdef` into a
# `zoo` series and plots it.
#
# Original code for this chapter:
# [`URfIE-downloads/10/`](original/URfIE-downloads/10/)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from hr_data import data
from hrfit import lc

# %% [markdown]
# ## 10.1 Static time series models
#
# ### `Example-10-2.R` — effects of inflation and deficits on interest rates
#
# `inf` and `def` are Python keywords, hence `Q("...")` in the formula.
#
# Stata: `regress i3 inf def`.

# %%
intdef = data("intdef")
ex10_2 = sp.regress('i3 ~ Q("inf") + Q("def")', data=intdef)
print(ex10_2.summary())

# %% [markdown]
# ## 10.2 Time series data types
#
# ### `Example-Barium.R` — a monthly time series

# %%
barium = data("barium")
barium.index = pd.date_range(start="1978-02", periods=len(barium), freq="ME")
plt.plot("chnimp", data=barium, color="black", linestyle="-")
plt.ylabel("chnimp")
plt.xlabel("time")
plt.show()

# %% [markdown]
# ## 10.3 Other time series models
#
# ### `Example-10-4.R`, `Example-10-4-contd.R` — effects of personal exemption on fertility rates
#
# A finite distributed lag of `pe`; the joint test of the three `pe`
# coefficients and the long-run propensity (their sum), with its test.
#
# Stata: `tsset year`, `regress gfr pe L.pe L2.pe ww2 pill`, `test pe L.pe L2.pe`,
# `lincom pe + L.pe + L2.pe`.

# %%
fertil3 = data("fertil3")
fertil3.index = pd.date_range(start="1913", periods=len(fertil3), freq="YE").year
fertil3["pe_lag1"] = fertil3["pe"].shift(1)
fertil3["pe_lag2"] = fertil3["pe"].shift(2)
ex10_4 = sp.regress("gfr ~ pe + pe_lag1 + pe_lag2 + ww2 + pill", data=fertil3)
print(ex10_4.summary())

ex10_4_f_pe = sp.test(ex10_4, ["pe = 0", "pe_lag1 = 0", "pe_lag2 = 0"])
ex10_4_f_pe_pval = ex10_4_f_pe["pvalue"]
lrp = sp.lincom(ex10_4, "pe + pe_lag1 + pe_lag2")
ex10_4_lrp = lc(lrp)  # estimate and standard error
ex10_4_b_pe_tot = lrp["estimate"]
ex10_4_f_lrp = sp.test(ex10_4, "pe + pe_lag1 + pe_lag2 = 0")
ex10_4_f_lrp_pval = ex10_4_f_lrp["pvalue"]
print(f"F(pe lags) = {ex10_4_f_pe['statistic']:.4f} (p = {ex10_4_f_pe_pval:.4f})")
print(f"LRP = {ex10_4_b_pe_tot:.4f}, F = {ex10_4_f_lrp['statistic']:.4f} (p = {ex10_4_f_lrp_pval:.4f})")

# %% [markdown]
# ## 10.4 Trends
#
# ### `Example-10-7.R` — housing investment and prices
#
# Stata: `regress linvpc lprice`, `regress linvpc lprice t`.

# %%
hseinv = data("hseinv")
ex10_7_wot = sp.regress("np.log(invpc) ~ np.log(price)", data=hseinv)
ex10_7_wt = sp.regress("np.log(invpc) ~ np.log(price) + t", data=hseinv)
print(sp.regtable(ex10_7_wot, ex10_7_wt, model_labels=["without trend", "with trend"]))

# %% [markdown]
# ## 10.5 Seasonality
#
# ### `Example-10-11.R` — effects of antidumping filings
#
# Stata: `regress lchnimp lchempi lgas lrtwex befile6 affile6 afdec6 feb-dec`.

# %%
ex10_11 = sp.regress("np.log(chnimp) ~ np.log(chempi) + np.log(gas) + np.log(rtwex) + befile6 + "
                     "affile6 + afdec6 + feb + mar + apr + may + jun + jul + aug + sep + oct + "
                     "nov + dec", data=barium)
print(pd.DataFrame({"b": ex10_11.params, "se": ex10_11.std_errors}).round(4))

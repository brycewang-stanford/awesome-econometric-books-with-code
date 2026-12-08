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
# # Chapter 13 — Pooling cross-sections across time: simple panel data methods
#
# Heiss and Brunner, *Using Julia for Introductory Econometrics*,
# Chapter 13, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch13.do`](stata/ch13.do).
#
# The book differences the panel by hand (`groupby` and `diff` in
# DataFrames.jl) and runs OLS on the differences. StatsPAI does the same in
# one call, `sp.panel(data, formula, entity=..., time=..., method="fd")`: it
# differences every variable within an entity between consecutive periods
# and fits the differenced equation without a constant (a regressor that
# differences to ones, like `year`, plays the role of the book's constant).
#
# Original code for this chapter: [`13/`](original/JlSource/13/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from hj_data import data

# %% [markdown]
# ## 13.1 Pooled cross-sections
#
# ### `Example-13-2.jl` — changes in the return to education and the gender wage gap
#
# Stata: `regress lwage i.y85##c.(educ female) exper expersq100 union`.

# %%
cps78_85 = data("cps78_85")
ex13_2 = sp.regress("lwage ~ y85*(educ+female) + exper + I((exper**2)/100) + union", data=cps78_85)
print(pd.DataFrame({"b": ex13_2.params, "se": ex13_2.std_errors}).round(4))

# %% [markdown]
# ## 13.2 Difference-in-differences
#
# ### `Example-13-3-1.jl` — effect of a garbage incinerator's location on housing prices
#
# The price difference between houses near and far from the incinerator in
# 1978 and in 1981, and the difference-in-differences from one pooled
# regression with the interaction.
#
# Stata: `regress rprice nearinc if year == 1978`, `... if year == 1981`,
# `regress rprice i.year##i.nearinc`.

# %%
kielmc = data("kielmc")
ex13_3_78 = sp.regress("rprice ~ nearinc", data=kielmc[kielmc["year"] == 1978])
ex13_3_81 = sp.regress("rprice ~ nearinc", data=kielmc[kielmc["year"] == 1981])
ex13_3_joint = sp.regress("rprice ~ nearinc * C(year)", data=kielmc)
print(sp.regtable(ex13_3_78, ex13_3_81, ex13_3_joint, model_labels=["1978", "1981", "joint"]))
print("DiD by hand:", ex13_3_81.params["nearinc"] - ex13_3_78.params["nearinc"])

# %% [markdown]
# ### `Example-13-3-2.jl` — the DiD in logs, without and with controls
#
# Stata: `regress lrprice i.year##i.nearinc`, then with `age agesq lintst lland larea rooms baths`.

# %%
ex13_3_did = sp.regress("np.log(rprice) ~ nearinc * C(year)", data=kielmc)
ex13_3_didC = sp.regress("np.log(rprice) ~ nearinc * C(year) + age + I(age**2) + np.log(intst) + "
                         "np.log(land) + np.log(area) + rooms + baths", data=kielmc)
print(sp.regtable(ex13_3_did, ex13_3_didC, model_labels=["DiD", "DiD with controls"]))

# %% [markdown]
# ## 13.4 First differenced estimator
#
# ### `Example-FD.jl` — crime rates and unemployment, two years
#
# First differences by hand, as in the book (pandas `groupby().diff()`),
# and with `sp.panel(method="fd")`. In the second, the dummy `t` for 1987 differences
# to a column of ones and plays the role of the constant.
#
# Stata: `xtset id year`, `regress D.crmrte D.unem`.

# %%
crime2 = data("crime2")
crime2["t"] = (crime2["year"] == 87).astype(int)
crime2["id"] = np.repeat(np.arange(1, 47), 2)
crime2 = crime2.sort_values(["id", "year"])
crime2["crmrte_diff1"] = crime2.groupby("id")["crmrte"].diff()
crime2["unem_diff1"] = crime2.groupby("id")["unem"].diff()
print(crime2[["id", "t", "crimes", "unem", "crmrte_diff1", "unem_diff1"]].head(6))
sec13_1_fd_manual = sp.regress("crmrte_diff1 ~ unem_diff1", data=crime2)
sec13_1_fd = sp.panel(crime2, "crmrte ~ t + unem", entity="id", time="year", method="fd")
print(sp.regtable(sec13_1_fd_manual, sec13_1_fd, model_labels=["by hand", "sp.panel fd"]))

# %% [markdown]
# ### `Example-13-9.jl` — county crime rates in North Carolina
#
# The book differences eleven variables by county and regresses with a
# constant; here `year` differences to ones and is that constant; the year
# dummies `d83`–`d87` stay in.
#
# Stata: `xtset county year`,
# `regress D.(lcrmrte year d83 d84 d85 d86 d87 lprbarr lprbconv lprbpris lavgsen lpolpc), noconstant`.

# %%
crime4 = data("crime4")
f13_9 = ("np.log(crmrte) ~ year + d83 + d84 + d85 + d86 + d87 + lprbarr + lprbconv + lprbpris + "
         "lavgsen + lpolpc")
ex13_9 = sp.panel(crime4, f13_9, entity="county", time="year", method="fd")
print(ex13_9.summary())

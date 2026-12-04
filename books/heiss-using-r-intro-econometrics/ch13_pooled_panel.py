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
# Heiss and Brunner, *Using R for Introductory Econometrics* (2nd ed.),
# Chapter 13, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch13.do`](stata/ch13.do).
#
# The book's panel estimators come from `plm`. `plm(..., model="fd")` is
# `sp.panel(data, formula, entity=..., time=..., method="fd", constant=True)`:
# it differences every variable within an entity between consecutive periods
# and fits the differenced equation with a constant, as `plm` does (without
# `constant=True` the differenced equation has none).
#
# Original code for this chapter:
# [`URfIE-downloads/13/`](original/URfIE-downloads/13/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from hr_data import data

# %% [markdown]
# ## 13.1 Pooled cross-sections
#
# ### `Example-13-2.R` — changes in the return to education and the gender wage gap
#
# Stata: `regress lwage i.y85##c.(educ female) exper expersq100 union`.

# %%
cps78_85 = data("cps78_85")
ex13_2 = sp.regress("lwage ~ y85*(educ+female) + exper + I((exper**2)/100) + union", data=cps78_85)
print(pd.DataFrame({"b": ex13_2.params, "se": ex13_2.std_errors}).round(4))

# %% [markdown]
# ## 13.2 Difference-in-differences
#
# ### `Example-13-3-1.R` — effect of a garbage incinerator's location on housing prices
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
# ### `Example-13-3-2.R` — the DiD in logs, without and with controls
#
# Stata: `regress lrprice i.year##i.nearinc`, then with `age agesq lintst lland larea rooms baths`.

# %%
ex13_3_did = sp.regress("np.log(rprice) ~ nearinc * C(year)", data=kielmc)
ex13_3_didC = sp.regress("np.log(rprice) ~ nearinc * C(year) + age + I(age**2) + np.log(intst) + "
                         "np.log(land) + np.log(area) + rooms + baths", data=kielmc)
print(sp.regtable(ex13_3_did, ex13_3_didC, model_labels=["DiD", "DiD with controls"]))

# %% [markdown]
# ## 13.3 Organizing panel data
#
# ### `PDataFrame.R`, `Example-PLM-Calcs.R` — panel data in `plm` and pandas
#
# `pdata.frame` declares the cross-section and time dimensions; `lag`,
# `diff`, `Between` and `Within` then work within units. In pandas these are
# `groupby(...).shift`, `.diff` and `.transform("mean")`.
#
# Stata: `xtset county year`, `L.`, `D.`, `egen ... = mean(...), by(county)`.

# %%
crime4 = data("crime4").sort_values(["county", "year"])
g = crime4.groupby("county")["crmrte"]
crime4["cr_l"] = g.shift(1)
crime4["cr_d"] = g.diff()
crime4["cr_B"] = g.transform("mean")
crime4["cr_W"] = crime4["crmrte"] - crime4["cr_B"]
print(crime4[["county", "year", "crmrte", "cr_l", "cr_d", "cr_B", "cr_W"]].head(16))

# %% [markdown]
# ## 13.4 First differenced estimator
#
# ### `Example-FD.R` — crime rates and unemployment, two years
#
# First differences by hand (pandas `groupby().diff()`), then
# `plm(crmrte ~ unem, model="fd")`: `sp.panel(method="fd", constant=True)`.
#
# Stata: `xtset id year`, `regress D.crmrte D.unem`.

# %%
crime2 = data("crime2")
crime2["id"] = np.repeat(np.arange(1, 47), 2)
crime2 = crime2.sort_values(["id", "year"])
crime2["dcrmrte"] = crime2.groupby("id")["crmrte"].diff()
crime2["dunem"] = crime2.groupby("id")["unem"].diff()
print(crime2[["id", "year", "crmrte", "dcrmrte", "unem", "dunem"]].head(6))
sec13_1_fd_manual = sp.regress("dcrmrte ~ dunem", data=crime2)
sec13_1_fd = sp.panel(crime2, "crmrte ~ unem", entity="id", time="year", method="fd", constant=True)
print(sp.regtable(sec13_1_fd_manual, sec13_1_fd, model_labels=["by hand", "sp.panel fd"]))

# %% [markdown]
# ### `Example-13-9.R` — county crime rates in North Carolina
#
# First differences with a constant (the common trend) and the year
# dummies `d83`–`d87`.
#
# Stata: `xtset county year`,
# `regress D.(lcrmrte d83 d84 d85 d86 d87 lprbarr lprbconv lprbpris lavgsen lpolpc)`.

# %%
f13_9 = ("np.log(crmrte) ~ d83 + d84 + d85 + d86 + d87 + lprbarr + lprbconv + lprbpris + lavgsen + "
         "lpolpc")
ex13_9 = sp.panel(crime4, f13_9, entity="county", time="year", method="fd", constant=True)
print(ex13_9.summary())

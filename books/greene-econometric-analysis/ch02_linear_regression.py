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
# # Chapter 2 — The linear regression model
#
# Greene, *Econometric Analysis* (8th ed., 2018), Chapter 2, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch02.do`](stata/ch02.do). The sections follow
# Negash's R replication; the ids number the examples of this port.
#
# | R | StatsPAI |
# |---|---|
# | `lm(C ~ X, data = subset(df, W == 1))` | `sp.regress("C ~ X", data=df[df.W == 1])` |
# | `lm(log(y) ~ x + I(x^2))` | `sp.regress("np.log(y) ~ x + I(x**2)", data=df)` |
#
# **Not covered.** Figures 2.1 and 2.2 are plots; Figure 2.2's simulated
# quadratic data are only plotted.
#
# Original code for this chapter:
# [`chapter02.R`](original/negash-r/chapter02.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from gr_data import read

# %% [markdown]
# ## 2.1 — Keynes's consumption function, 1940–1950 (Table F2.1)
#
# All years, the war years (`W == 1`) and the peace years. Stata:
# `regress C X`, `regress C X if W == 1`, `regress C X if W == 0`.

# %%
f21 = read("F2.1")
sec2_1 = sp.regress("C ~ X", data=f21)
sec2_1_war = sp.regress("C ~ X", data=f21[f21["W"] == 1])
sec2_1_peace = sp.regress("C ~ X", data=f21[f21["W"] == 0])
for r in (sec2_1, sec2_1_war, sec2_1_peace):
    print(r.params.round(4).to_dict())

# %% [markdown]
# ## 2.2 — Earnings and education (Mroz, Table F5.1)
#
# The log of annual earnings (hours × hourly wage) of the 428 women who
# work, on education, then age, then age squared. Stata:
# `generate lnearn = ln(WHRS*WW)`, `regress lnearn WE if LFP == 1` and so on.

# %%
mroz = read("F5.1")
work = mroz[mroz["LFP"] == 1].copy()
work["lnearn"] = np.log(work["WHRS"] * work["WW"])
sec2_2_one = sp.regress("lnearn ~ WE", data=work)
sec2_2_two = sp.regress("lnearn ~ WE + WA", data=work)
sec2_2_three = sp.regress("lnearn ~ WE + WA + I(WA**2)", data=work)
print(sp.esttab(sec2_2_one, sec2_2_two, sec2_2_three))

# %% [markdown]
# ## 2.3 — The U.S. gasoline market, 1953–2004 (Table F2.2)
#
# ln(G/(Pop × Pg)), per capita gasoline consumption, on the logs of
# income and of the prices of gasoline, new cars and used cars. Stata:
# `regress lnG lninc lnpg lnpnc lnpuc`.

# %%
gas = read("F2.2")
gas["lnG"] = np.log(gas["GASEXP"] / (gas["POP"] * gas["GASP"]))
for v, c in [("lninc", "INCOME"), ("lnpg", "GASP"), ("lnpnc", "PNC"), ("lnpuc", "PUC")]:
    gas[v] = np.log(gas[c])
sec2_3 = sp.regress("lnG ~ lninc + lnpg + lnpnc + lnpuc", data=gas)
print(sec2_3.summary())

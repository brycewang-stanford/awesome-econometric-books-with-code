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
# # Chapter 11 — Simultaneous Equations Models
#
# Colonescu, *Principles of Econometrics with R*, Chapter 11, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch11.do`](stata/ch11.do).
#
# `systemfit(list(D, S), inst=~..., method="2SLS")` estimates each
# equation by 2SLS with all the exogenous variables of the system as
# instruments and the residual variance divided by `T - K`: that is
# `sp.iv(..., small=True)` equation by equation (Stata `ivregress 2sls,
# small`).
#
# Original code for this chapter:
# [`ch11_simultaneous-equations-models.R`](original/ch11_simultaneous-equations-models.R)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
from rp_data import read_data
from rpfit import exog_first

# %% [markdown]
# ## The truffles market
#
# Demand `q ~ p + ps + di` and supply `q ~ p + pf`, with instruments `ps`,
# `di`, `pf`; then the reduced forms. The book's code regresses `q` in
# both reduced forms (`P.red <- lm(q ~ ...)`, a typo); the price reduced
# form `p ~ ps + di + pf` is the one meant.

# %%
tr = read_data("truffles")
demand = sp.iv("q ~ ps + di + (p ~ pf)", data=tr, small=True)
supply = sp.iv("q ~ pf + (p ~ ps + di)", data=tr, small=True)
sec11_1_demand, sec11_1_supply = exog_first(demand, ["p"]), exog_first(supply, ["p"])
sec11_1_qred = sp.regress("q ~ ps + di + pf", data=tr)
sec11_1_pred = sp.regress("p ~ ps + di + pf", data=tr)
print(sp.regtable(demand, supply, sec11_1_qred, sec11_1_pred))

# %% [markdown]
# ## The Fulton fish market
#
# The reduced forms of log quantity and log price on the weekday
# indicators and `stormy`, and the 2SLS system: demand `lquan ~ lprice +
# mon + tue + wed + thu`, supply `lquan ~ lprice + stormy`.

# %%
fish = read_data("fultonfish")
sec11_2_qred = sp.regress("lquan ~ mon + tue + wed + thu + stormy", data=fish)
sec11_2_pred = sp.regress("lprice ~ mon + tue + wed + thu + stormy", data=fish)
demand2 = sp.iv("lquan ~ mon + tue + wed + thu + (lprice ~ stormy)", data=fish, small=True)
supply2 = sp.iv("lquan ~ stormy + (lprice ~ mon + tue + wed + thu)", data=fish, small=True)
sec11_2_demand, sec11_2_supply = exog_first(demand2, ["lprice"]), exog_first(supply2, ["lprice"])
print(sp.regtable(demand2, supply2))

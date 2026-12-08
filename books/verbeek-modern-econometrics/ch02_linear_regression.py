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
# # Chapter 2 — An introduction to linear regression
#
# Verbeek, *A Guide to Modern Econometrics*, Chapter 2, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch02.do`](stata/ch02.do).
#
# **Data.** The open 2nd-edition files: `wages1` (3,294 US workers, 1987)
# and `capm2` (monthly excess returns on three industry portfolios and the
# market, January 1960 – December 2002). The 5th edition's tables use
# `capm5` (to December 2014) and `madoff` (Table 2.6), which are not openly
# available, so the CAPM numbers below are those of the 2nd edition's
# sample, not the 5th edition's.
#
# | R (Negash) | StatsPAI | Stata |
# |---|---|---|
# | `lm(wage ~ male)` | `sp.regress("wage ~ male", data=d)` | `regress wage male` |
# | `linearHypothesis(m, c("school = 0", "exper = 0"))` | `sp.test(m, ["school = 0", "exper = 0"])` | `test school exper` |
# | `lm(y ~ 0 + x)` | `sp.regress("y ~ 0 + x", ...)` | `regress y x, noconstant` |
#
# **Not covered.** Figures 2.1–2.3 (simulated data, plots only); Table 2.6
# (Madoff's fund returns, no open data).
#
# Original code for this chapter:
# [`negash-r/chapter02.R`](original/negash-r/chapter02.R),
# [`negash-stata/chapter02.txt`](original/negash-stata/chapter02.txt)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
from vb_data import read

# %% [markdown]
# ## Table 2.1 — OLS results wage equation
#
# Stata: `regress wage male`

# %%
wages = read("wages1")
ex2_1 = sp.regress("wage ~ male", data=wages)
print(ex2_1.summary())

# %% [markdown]
# ## Table 2.2 — OLS results wage equation, with schooling and experience
#
# Stata: `regress wage male school exper` and `test school exper`

# %%
ex2_2 = sp.regress("wage ~ male + school + exper", data=wages)
print(ex2_2.summary())
ex2_2_f = sp.test(ex2_2, ["school = 0", "exper = 0"])
ex2_2_f

# %% [markdown]
# ## Table 2.3 — CAPM regressions without intercept
#
# Excess returns on the food, durables and construction portfolios on the
# excess market return. Stata: `regress rfood rmrf, noconstant`

# %%
capm = read("capm2")
ex2_3_food = sp.regress("rfood ~ 0 + rmrf", data=capm)
ex2_3_dur = sp.regress("rdur ~ 0 + rmrf", data=capm)
ex2_3_con = sp.regress("rcon ~ 0 + rmrf", data=capm)
for m in (ex2_3_food, ex2_3_dur, ex2_3_con):
    print(m.params.round(4).to_dict(), round(m.std_errors.iloc[0], 4))

# %% [markdown]
# ## Table 2.4 — CAPM regressions with intercept
#
# Stata: `regress rfood rmrf`

# %%
ex2_4_food = sp.regress("rfood ~ rmrf", data=capm)
ex2_4_dur = sp.regress("rdur ~ rmrf", data=capm)
ex2_4_con = sp.regress("rcon ~ rmrf", data=capm)
print(ex2_4_food.summary())

# %% [markdown]
# ## Table 2.5 — CAPM regressions with intercept and January dummy
#
# Stata: `regress rfood rmrf jandum`

# %%
ex2_5_food = sp.regress("rfood ~ rmrf + jandum", data=capm)
ex2_5_dur = sp.regress("rdur ~ rmrf + jandum", data=capm)
ex2_5_con = sp.regress("rcon ~ rmrf + jandum", data=capm)
print(ex2_5_dur.summary())

# %% [markdown]
# ## Table 2.7 — Alternative specifications with dummy variables
#
# Stata: `regress wage male`, `regress wage female`,
# `regress wage male female, noconstant`

# %%
wages["female"] = 1 - wages["male"]
ex2_7_male = sp.regress("wage ~ male", data=wages)
ex2_7_female = sp.regress("wage ~ female", data=wages)
ex2_7_both = sp.regress("wage ~ 0 + male + female", data=wages)
print(ex2_7_both.summary())

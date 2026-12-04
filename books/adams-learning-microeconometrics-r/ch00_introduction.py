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
# # Introduction — the intern and the minimum wage
#
# Adams, *Learning Microeconometrics with R*
# ([book code](https://github.com/christopherpadams/learningmicrometrics)),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch00.do`](stata/ch00.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `lm(Unemployment.Rate ~ Minimum.Wage, data = x)` | `sp.regress("unemp ~ minwage", data=x)` | `regress unemp minwage` |
# | `summary(lm1)[4]` | `fit.summary()` / `fit.params`, `fit.std_errors` | the coefficient table |
#
# Original code for this chapter:
# [`LMMwR.R`, lines 1–46](original/LMMwR.R#L1-L46)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import statspai as sp
from adm_data import read
from admfit import scalars

# %% [markdown]
# ## First day
#
# R: `read.csv("minimum wage.csv")` gives the state minimum wages (0 where a
# state has none) and unemployment rates; `lm(x$Unemployment.Rate ~
# x$Minimum.Wage)`. The intern's prediction: the effect of a \$15 minimum
# wage, `(15 - 7.25)*b`, relative to the mean unemployment rate.

# %%
x = read("minimum_wage.csv").rename(columns={"Minimum Wage": "minwage", "Unemployment Rate": "unemp"})
print(x.describe())
sec0_1_lm = sp.regress("unemp ~ minwage", data=x)
print(sec0_1_lm.summary())

a1 = (15 - 7.25) * sec0_1_lm.params["minwage"]
sec0_1_effect = scalars(a1=a1, rel=a1 / x.unemp.mean())
print(sec0_1_effect.params)

# %% [markdown]
# ## Second day
#
# R: `plot(x$Minimum.Wage, x$Unemployment.Rate)`.

# %%
plt.scatter(x.minwage, x.unemp, s=12)
plt.xlabel("Minimum Wage")
plt.ylabel("Unemployment Rate")
plt.show()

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
# # Chapter 3 — Interpreting and comparing regression models
#
# Verbeek, *A Guide to Modern Econometrics*, Chapter 3, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# **Data.** `housing` (546 houses sold in Windsor, Canada, 1987) and
# `bwages` (1,472 Belgian workers, 1994); both are the same files in the
# 2nd and the 5th edition.
#
# | R (Negash) | StatsPAI | Stata |
# |---|---|---|
# | `lm(log(price) ~ log(lotsize) + ...)` | `sp.regress("lnprice ~ lnlotsize + ...", data=d)` | `regress lnprice lnlotsize ...` |
# | `linearHypothesis(m, c("driveway = 0", ...))` | `sp.test(m, [...])` | `test driveway recroom ...` |
# | `lm(lnwage ~ male + factor(educ) + lnexper)` | `sp.regress("lnwage ~ male + C(educ) + lnexper", ...)` | `regress lnwage male i.educ lnexper` |
# | `anova(m4, m5)` | F from the two residual sums of squares | the same from `e(rss)`, `e(df_r)` |
# | `aggregate(. ~ male, ..., mean/sd)` | `sp.sumstats(d, by="male", stats=["mean", "sd"])` | `tabstat wage educ exper, by(male) stat(mean sd)` |
#
# **Not covered.** Tables 3.4 and 3.5 (forecasting S&P 500 excess returns
# with `predictsp5`, a 5th-edition data set with no open copy); Figures 3.1
# and 3.2 (residual plots).
#
# Original code for this chapter:
# [`negash-r/chapter03.R`](original/negash-r/chapter03.R),
# [`negash-stata/chapter03.txt`](original/negash-stata/chapter03.txt)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import scipy.stats as st
import statspai as sp
from vb_data import read
from vbfit import scalars


def nested_f(restricted, unrestricted):
    """The F test of a restricted model against a larger one (R's ``anova``)."""
    rss_r = float(np.sum(np.asarray(restricted.residuals()) ** 2))
    rss_u = float(np.sum(np.asarray(unrestricted.residuals()) ** 2))
    q = restricted.df_resid - unrestricted.df_resid
    f = ((rss_r - rss_u) / q) / (rss_u / unrestricted.df_resid)
    return scalars(F=f, p=st.f.sf(f, q, unrestricted.df_resid))


# %% [markdown]
# ## Table 3.1 — OLS results hedonic price function
#
# Stata: `regress lnprice lnlotsize bedrooms bathrms airco`

# %%
house = read("housing")
house["lnprice"] = np.log(house["price"])
house["lnlotsize"] = np.log(house["lotsize"])
ex3_1 = sp.regress("lnprice ~ lnlotsize + bedrooms + bathrms + airco", data=house)
print(ex3_1.summary())

# %% [markdown]
# ## Table 3.2 — Hedonic price function, extended model, and the F test
#
# Stata: `regress lnprice lnlotsize ... stories` and
# `test driveway recroom fullbase gashw garagepl prefarea stories`

# %%
extra = ["driveway", "recroom", "fullbase", "gashw", "garagepl", "prefarea", "stories"]
ex3_2 = sp.regress("lnprice ~ lnlotsize + bedrooms + bathrms + airco + " + " + ".join(extra), data=house)
print(ex3_2.summary())
ex3_2_f = sp.test(ex3_2, [f"{v} = 0" for v in extra])
ex3_2_f

# %% [markdown]
# ## Table 3.3 — Hedonic price function, linear model
#
# Stata: `regress price lotsize bedrooms bathrms airco ... stories`

# %%
ex3_3 = sp.regress("price ~ lotsize + bedrooms + bathrms + airco + " + " + ".join(extra), data=house)
print(ex3_3.summary())

# %% [markdown]
# ## Table 3.6 — Summary statistics, 1,472 individuals
#
# Stata: `tabstat wage educ exper, by(male) stat(mean sd)`

# %%
bw = read("bwages")
s = sp.sumstats(bw, vars=["wage", "educ", "exper"], by="male", stats=["mean", "sd"], output="numeric")
print(s)
cols = list(dict.fromkeys(c[0] for c in s.columns))  # group labels: male = 0, male = 1
ex3_6 = scalars(**{f"{stat}_{v}_{g}": s.loc[v, (cols[g], col)]
                   for g in (0, 1) for v in ["wage", "educ", "exper"]
                   for stat, col in (("mean", "Mean"), ("sd", "Std. Dev."))})

# %% [markdown]
# ## Table 3.7 — Specification 1
#
# Stata: `regress wage male educ exper`

# %%
ex3_7 = sp.regress("wage ~ male + educ + exper", data=bw)
print(ex3_7.summary())

# %% [markdown]
# ## Table 3.8 — Specification 2
#
# Stata: `regress wage male educ exper expersq`

# %%
bw["expersq"] = bw["exper"] ** 2
ex3_8 = sp.regress("wage ~ male + educ + exper + expersq", data=bw)
print(ex3_8.summary())

# %% [markdown]
# ## Table 3.9 — Specification 3 and the F test
#
# Stata: `regress lnwage male lneduc lnexper lnexpersq`, `test lnexper lnexpersq`

# %%
bw["lnexpersq"] = bw["lnexper"] ** 2
ex3_9 = sp.regress("lnwage ~ male + lneduc + lnexper + lnexpersq", data=bw)
print(ex3_9.summary())
ex3_9_f = sp.test(ex3_9, ["lnexper = 0", "lnexpersq = 0"])
ex3_9_f

# %% [markdown]
# ## Table 3.10 — Specification 4
#
# Stata: `regress lnwage male lneduc lnexper`

# %%
ex3_10 = sp.regress("lnwage ~ male + lneduc + lnexper", data=bw)
print(ex3_10.summary())

# %% [markdown]
# ## Table 3.11 — Specification 5 (education dummies) and the F test
#
# Stata: `regress lnwage i.educ male lnexper` (StatsPAI lists the education
# dummies first, so the Stata command does too); the F test of specification 4
# against 5 from the residual sums of squares (R: `anova(OLS4, OLS5)`).

# %%
ex3_11 = sp.regress("lnwage ~ male + C(educ) + lnexper", data=bw)
print(ex3_11.summary())
ex3_11_f = nested_f(ex3_10, ex3_11)
ex3_11_f

# %% [markdown]
# ## Table 3.12 — Specification 6 (interactions with gender) and the F test
#
# R: `lm(lnwage ~ male*factor(educ) + lnexper + lnexper*male)`. StatsPAI
# lists the education dummies before `male`; the Stata command lists the
# terms in the same order: `regress lnwage i.educ male c.male#i(2/5).educ
# lnexper c.lnexper#c.male`. The F test is specification 5 against 6.

# %%
ex3_12 = sp.regress("lnwage ~ male*C(educ) + lnexper + lnexper:male", data=bw)
print(ex3_12.summary())
ex3_12_f = nested_f(ex3_11, ex3_12)
ex3_12_f

# %% [markdown]
# ## Table 3.13 — Specification 7 (experience slope by education)
#
# Stata: `regress lnwage i.educ male lnexper c.lnexper#i(2/5).educ`

# %%
ex3_13 = sp.regress("lnwage ~ male + lnexper*C(educ)", data=bw)
print(ex3_13.summary())

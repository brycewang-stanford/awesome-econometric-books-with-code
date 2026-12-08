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
# # Chapter 11 — Statistical inference for multiple regression
#
# Cameron, *Analysis of Economics Data* (2022), Chapter 11, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI): a test on one
# coefficient, joint F tests of subsets of regressors, the overall F test,
# and the F test from restricted and unrestricted residual sums of squares.
# The Stata reference run is [`stata/ch11.do`](stata/ch11.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `test size = 50` | `sp.test(m, "size = 50")` |
# | `test bedrooms bathroom lotsize age monthsold` | `sp.test(m, ["bedrooms = 0", ...])` |
# | `e(rss)`, `e(df_r)` | `m.data_info["rss"]`, `m.df_resid` |
#
# The numbers are the book's (t = 0.33 for H₀: β_size = 50; F(5, 22) = 0.42
# with p = 0.832 for the five other regressors).
#
# **Not covered.** The F density plots and the table of F critical values
# (`invFtail`, distribution functions with no estimate).
#
# Original code for this chapter: [`aed_ch11.do`](original/stata/aed_ch11.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from scipy import stats
from aed_data import read
from aedfit import scalars, test_dict

X = ["size", "bedrooms", "bathrooms", "lotsize", "age", "monthsold"]
house = read("house")

# %% [markdown]
# ## 11.1–11.4 The full regression and a test on one coefficient

# %%
m = sp.regress("price ~ " + " + ".join(X), data=house)
sec11_1_full = m
r = sp.test(m, "size = 50")
sec11_4_size50 = test_dict(r)
t = (m.params["size"] - 50) / m.std_errors["size"]
sec11_4_t = scalars(t=t, sqrtF=np.sqrt(r["statistic"]), p=2 * stats.t.sf(abs(t), m.df_resid))

# %% [markdown]
# ## 11.5 Joint tests: the five regressors other than size, and bedrooms alone

# %%
r = sp.test(m, [f"{x} = 0" for x in X[1:]])
print(r)
sec11_5_joint = test_dict(r)
r = sp.test(m, "bedrooms = 0")
sec11_5_bedrooms = test_dict(r)

# %% [markdown]
# ## 11.6 The overall F test and the subset F test from residual sums of squares

# %%
k = len(m.params)
mss = m.data_info["tss"] - m.data_info["rss"]
Foverall = (mss / (k - 1)) / (m.data_info["rss"] / m.df_resid)
sec11_6_overall = scalars(F=Foverall, p=stats.f.sf(Foverall, k - 1, m.df_resid),
                          F_reported=m.diagnostics["F-statistic"])
mr = sp.regress("price ~ size", data=house)
q = k - len(mr.params)
Fsub = ((mr.data_info["rss"] - m.data_info["rss"]) / q) / (m.data_info["rss"] / m.df_resid)
sec11_6_subset = scalars(F=Fsub, p=stats.f.sf(Fsub, q, m.df_resid), q=q, df_r=m.df_resid)

# %% [markdown]
# ## 11.7 Computer output (Table 11.3)

# %%
sec11_7_reg = sp.regress("price ~ size + bedrooms", data=house)
print(sec11_7_reg.summary())

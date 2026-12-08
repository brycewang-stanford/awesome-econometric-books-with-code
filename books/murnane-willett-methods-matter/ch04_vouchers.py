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
# # Chapter 4 — A randomized experiment: the New York Scholarship Program
#
# Murnane and Willett, *Methods Matter* (2011), Chapter 4, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Students of
# low-income families in New York City entered a lottery for a private-school
# voucher; the chapter compares the third-grade achievement of the winners
# (`voucher = 1`) and the losers. The Stata reference run is
# [`stata/ch04.do`](stata/ch04.do).
#
# | Stata (UCLA page) | StatsPAI |
# |---|---|
# | `summarize` | pandas (`mwfit.summ`) |
# | `ttest post_ach, by(voucher)` | `sp.ttest(d, "post_ach", by="voucher")` |
# | `regress post_ach voucher pre_ach` | `sp.regress("post_ach ~ voucher + pre_ach", d)` |
#
# Every number below agrees with the output printed on UCLA's page.
#
# **Not covered.** Nothing on the page.
#
# Original code for this chapter: [`ch04.txt`](original/stata/ch04.txt)
# ([SAS version](original/sas/ch04.txt); [sources and licence](original/README.md)).

# %%
import statspai as sp
from mwfit import summ, ttest_fit
from mwm_data import read

d = read("ch4_nyvoucher")

# %% [markdown]
# ## Example 4.1 — Summary statistics
# Stata: `summarize voucher pre_ach post_ach`

# %%
ex4_1_sum = summ(d, ["voucher", "pre_ach", "post_ach"])
print(d[["voucher", "pre_ach", "post_ach"]].describe().T)

# %% [markdown]
# ## Example 4.2 — Two-group t test of the post-test score
# Stata: `ttest post_ach, by(voucher)`

# %%
t = sp.ttest(d, "post_ach", by="voucher")
print(t)
ex4_2_ttest = ttest_fit(t)

# %% [markdown]
# ## Example 4.3 — The same comparison by OLS
# Stata: `regress post_ach voucher`

# %%
ex4_3 = sp.regress("post_ach ~ voucher", data=d)
print(ex4_3.summary())

# %% [markdown]
# ## Example 4.4 — Adding the pre-test score as a covariate
# Stata: `regress post_ach voucher pre_ach`

# %%
ex4_4 = sp.regress("post_ach ~ voucher + pre_ach", data=d)
print(ex4_4.summary())

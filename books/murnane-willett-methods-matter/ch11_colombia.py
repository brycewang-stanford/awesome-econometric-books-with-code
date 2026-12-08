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
# # Chapter 11 — A lottery with imperfect compliance: Colombia's PACES vouchers
#
# Murnane and Willett, *Methods Matter* (2011), Chapter 11, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Colombia's PACES
# program allocated secondary-school vouchers by lottery; not every winner used
# one and some losers got financial aid anyway. Winning the lottery
# (`won_lottry`) is the instrument for using financial aid (`use_fin_aid`) in
# a two-stage least-squares estimate of its effect on finishing eighth grade.
# The Stata reference run is [`stata/ch11.do`](stata/ch11.do).
#
# | Stata (UCLA page) | StatsPAI |
# |---|---|
# | `summarize`, `by won_lottry: summarize` | pandas (`mwfit.summ`) |
# | `regress y won_lottry` | `sp.regress("y ~ won_lottry", d)` |
# | `ivreg finish8th base_age male (use_fin_aid = won_lottry), first` | `sp.ivreg("finish8th ~ (use_fin_aid ~ won_lottry) + base_age + male", d)`; first stage `sp.regress` |
#
# The page's `ivreg` is Stata 10's command; in Stata 18 it is
# `ivregress 2sls ..., small` (t statistics, residual variance divided by
# N − K), which is also `sp.ivreg`'s default. Every number agrees with the
# page.
#
# **Not covered.** Nothing on the page.
#
# Original code for this chapter: [`ch11.txt`](original/stata/ch11.txt)
# ([SAS version](original/sas/ch11.txt); [sources and licence](original/README.md)).

# %%
import statspai as sp
from mwfit import summ
from mwm_data import read

d = read("ch11_colombia_voucher")

# %% [markdown]
# ## Example 11.1 — Summary statistics, overall and by lottery outcome
# Stata: `summarize finish8th use_fin_aid won_lottry base_age male`;
# `by won_lottry: summarize ...`

# %%
v = ["finish8th", "use_fin_aid", "won_lottry", "base_age", "male"]
ex11_1_sum = summ(d, v)
v0 = [x for x in v if x != "won_lottry"]
ex11_1_sum0 = summ(d[d.won_lottry == 0], v0)
ex11_1_sum1 = summ(d[d.won_lottry == 1], v0)
print(d.groupby("won_lottry")[v0].agg(["mean", "std"]).T)

# %% [markdown]
# ## Example 11.2 — Intent to treat and balance: each variable on the lottery outcome
# Stata: `regress finish8th won_lottry`, and the same for `use_fin_aid`,
# `base_age`, `male`

# %%
ex11_2_finish8th = sp.regress("finish8th ~ won_lottry", data=d)
ex11_2_use_fin_aid = sp.regress("use_fin_aid ~ won_lottry", data=d)
ex11_2_base_age = sp.regress("base_age ~ won_lottry", data=d)
ex11_2_male = sp.regress("male ~ won_lottry", data=d)
for m in (ex11_2_finish8th, ex11_2_use_fin_aid, ex11_2_base_age, ex11_2_male):
    print(m.params.round(6).to_dict())

# %% [markdown]
# ## Example 11.3 — OLS of finishing eighth grade on using financial aid
# Stata: `regress finish8th use_fin_aid base_age male`

# %%
ex11_3 = sp.regress("finish8th ~ use_fin_aid + base_age + male", data=d)
print(ex11_3.summary())

# %% [markdown]
# ## Example 11.4 — Two-stage least squares with the lottery as instrument
# Stata: `ivregress 2sls finish8th base_age male (use_fin_aid = won_lottry), small first`

# %%
ex11_4_first = sp.regress("use_fin_aid ~ base_age + male + won_lottry", data=d)
ex11_4 = sp.ivreg("finish8th ~ (use_fin_aid ~ won_lottry) + base_age + male", data=d)
print(ex11_4.summary())

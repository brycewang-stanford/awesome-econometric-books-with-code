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
# # Chapter 8 — Causal inference with G-computation
#
# Vincent Arel-Bundock, *Model to Meaning* (CRC Press, 2026;
# [online](https://marginaleffects.com/chapters/gcomputation.html)), Chapter 8,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch08.do`](stata/ch08.do) computes the same numbers with
# Stata 18's `margins`; [`parity/PARITY.md`](parity/PARITY.md) compares the
# two.
#
# | Book (R `marginaleffects`) | StatsPAI | Stata reference |
# |---|---|---|
# | `lm(earnings_post_avg ~ win_big * (tickets + ... + earnings_pre_3))` | `sp.regress(...)` | `regress earnings_post_avg i.win_big##c.(tickets ... earnings_pre_3)` |
# | `predictions(mod, newdata = transform(dat, win_big = 0))` | `sp.predictions(mod, newdata=dat.assign(win_big=0))` | `margins, at(win_big = 0)` |
# | `avg_predictions(mod, variables = "win_big", by = "win_big")` | `sp.avg_predictions(mod, variables="win_big", by="win_big")` | `margins win_big` |
# | `avg_comparisons(mod, variables = "win_big")` (ATE) | `sp.avg_comparisons(mod, "win_big")` | `margins, dydx(win_big)` |
# | `newdata = subset(win_big == 1)` (ATT), `== 0` (ATU) | `newdata=` the treated or untreated rows | `margins if win_big == 1, dydx(win_big)` |
# | `avg_comparisons(mod, variables = "win_big", by = "work")` (CATE) | `by="work"` | `margins, dydx(win_big) over(work)` |
#
# **How the numbers compare with the book's.** The book's data (Imbens,
# Rubin and Sacerdote's lottery sample, the big winners and the non-winners)
# and model; the estimates and standard errors are the book's.
#
# Original code for this chapter: [`gcomputation.R`](original/r/gcomputation.R)
# and [`gcomputation.py`](original/python/gcomputation.py)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd
import statspai as sp
from m2m_data import read
from m2mfit import nums, tab

# %% [markdown]
# ## 8.1.3 — Model
#
# Earnings after the lottery on winning a big prize, interacted with every
# pre-treatment covariate.

# %%
dat = read("lottery")
dat = dat[(dat["win_big"] == 1) | (dat["win"] == 0)].reset_index(drop=True)
print(dat.head(2))
covs = ("tickets + man + work + age + education + college + year + earnings_pre_1"
        " + earnings_pre_2 + earnings_pre_3")
mod = sp.regress(f"earnings_post_avg ~ win_big * ({covs})", data=dat)
sec8_1_3_lm = mod
print(mod.summary())

# %% [markdown]
# ## 8.1.4 — Impute
#
# Every unit's earnings predicted twice: without and with a big win. The
# sixth unit, and the averages.

# %%
p0 = sp.predictions(mod, newdata=dat.assign(win_big=0))
p1 = sp.predictions(mod, newdata=dat.assign(win_big=1))
print(dat.loc[5, "win_big"], p0.loc[5, "estimate"], p1.loc[5, "estimate"])
sec8_1_4_unit6 = tab(pd.concat([p0.iloc[[5]], p1.iloc[[5]]]))
sec8_1_4_means = nums(p0=p0["estimate"].mean(), p1=p1["estimate"].mean())
ap = sp.avg_predictions(mod, variables="win_big", by="win_big")
sec8_1_4_avg = tab(ap)
print(ap)

# %% [markdown]
# ## 8.1.5 — Compare: ATE, ATT, ATU

# %%
sec8_1_5_ate = tab(sp.avg_comparisons(mod, "win_big", newdata=dat))
sec8_1_5_att = tab(sp.avg_comparisons(mod, "win_big", newdata=dat[dat["win_big"] == 1]))
sec8_1_5_atu = tab(sp.avg_comparisons(mod, "win_big", newdata=dat[dat["win_big"] == 0]))
for name, d in [("ATE", dat), ("ATT", dat[dat["win_big"] == 1]), ("ATU", dat[dat["win_big"] == 0])]:
    print(name, sp.avg_comparisons(mod, "win_big", newdata=d)[["estimate", "std_error"]].to_dict("records"))

# %% [markdown]
# ## 8.2 — Conditional treatment effects (CATE)
#
# The average effect of a big win among those who worked before the lottery
# and those who did not.

# %%
cate = sp.avg_comparisons(mod, "win_big", by="work")
sec8_2_cate = tab(cate)
print(cate)

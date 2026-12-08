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
# # Chapter 1 — Finite-sample properties of OLS: returns to scale in electricity supply
#
# Hayashi, *Econometrics* (2000), Section 1.7 and the empirical exercise of
# Chapter 1, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Nerlove's (1963) cross-section of 145 US electric utilities in 1955.
# Stata reference: [`stata/ch01.do`](stata/ch01.do).
#
# | R (hayashir vignette) / Stata | StatsPAI |
# |---|---|
# | `lm(y ~ x)` / `regress y x` | `sp.regress("y ~ x", data=df)` |
# | `linearHypothesis(m, "a + b + c = 1")` / `test a + b + c = 1` | `sp.test(m, "a + b + c = 1")` |
# | `skim(df)` / `summarize` | `sp.sumstats(df, vars=[...])` |
# | `anova(m)` (SSR) / `e(rss)` | sum of squared `m.residuals` |
#
# The hayashir vignette covers Section 1.7 (unrestricted and restricted cost
# functions, the homogeneity test, the $R^2$ detour, the test of constant
# returns). Parts (e)–(h) of the empirical exercise go further: five
# output groups of 29 firms, the Chow test, a model in which only the
# intercept and the output elasticity vary across groups, and Nerlove's
# model with $(\log Q)^2$. The residual plot is shown and not compared.
#
# Original code for this chapter:
# [`chapter-01.Rmd`](original/vignettes/chapter-01.Rmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from hy_data import read
from hyfit import scalars, ssr, summ

d = read("nerlove")
d["ltc"] = np.log(d["total_cost"])
d["lq"] = np.log(d["output"])
d["lpl"] = np.log(d["price_labor"])
d["lpk"] = np.log(d["price_capital"])
d["lpf"] = np.log(d["price_fuel"])
d["ltc_pf"] = np.log(d["total_cost"] / d["price_fuel"])
d["lpl_pf"] = np.log(d["price_labor"] / d["price_fuel"])
d["lpk_pf"] = np.log(d["price_capital"] / d["price_fuel"])
d["ltc_q"] = np.log(d["total_cost"] / d["output"])
d["lqsq"] = d["lq"] ** 2

# %% [markdown]
# ## Section 1.7 — the data
# Stata: `summarize total_cost output price_labor price_fuel price_capital`

# %%
sec1_7_summ = summ(d, ["total_cost", "output", "price_labor", "price_fuel", "price_capital"])
sec1_7_summ

# %% [markdown]
# ## Section 1.7 — the unrestricted cost function (1.7.4)
# Stata: `regress ltc lq lpl lpk lpf`

# %%
sec1_7_u = sp.regress("ltc ~ lq + lpl + lpk + lpf", data=d)
print(sec1_7_u.summary())

# Returns to scale, 1 / (coefficient of log Q)
sec1_7_rts = 1 / sec1_7_u.params["lq"]
# t test of a zero capital-price coefficient, as an F (= t^2). Stata: test lpk = 0
sec1_7_tpk = sp.test(sec1_7_u, "lpk = 0")
sec1_7_rts, sec1_7_tpk["statistic"]

# %% [markdown]
# ## Section 1.7 — the restricted cost function (1.7.6) and the homogeneity test
# Stata: `regress ltc_pf lq lpl_pf lpk_pf`; the $F$ statistic from the two
# sums of squared residuals; `test lpl + lpk + lpf = 1` after the
# unrestricted regression gives the same number.

# %%
sec1_7_r = sp.regress("ltc_pf ~ lq + lpl_pf + lpk_pf", data=d)
print(sec1_7_r.summary())

ssr_u, ssr_r = ssr(sec1_7_u), ssr(sec1_7_r)
df_u, df_r = sec1_7_u.df_resid, sec1_7_r.df_resid
sec1_7_fssr = ((ssr_r - ssr_u) / (df_r - df_u)) / (ssr_u / df_u)
sec1_7_homog = sp.test(sec1_7_u, "lpl + lpk + lpf = 1")
sec1_7_fssr, sec1_7_homog["statistic"]

# %% [markdown]
# ## Detour: a cautionary note on $R^2$
# The same model with $\log(TC/Q)$ on the left: identical slopes but log Q,
# a different $R^2$. Stata: `regress ltc_q lq lpl lpk lpf`

# %%
sec1_7_scale = sp.regress("ltc_q ~ lq + lpl + lpk + lpf", data=d)
sec1_7_r2 = scalars(r2_tc=sec1_7_u.r2, r2_tc_q=sec1_7_scale.r2)
sec1_7_r2

# %% [markdown]
# ## Testing constant returns to scale
# Stata: `test lq = 1` after the restricted regression

# %%
sec1_7_crs = sp.test(sec1_7_r, "lq = 1")
sec1_7_crs

# %% [markdown]
# ## Exercise (e) — five groups of 29 firms
# The firms are listed in the order of Nerlove's table (by output, with
# three small inversions); the groups are consecutive blocks of 29.
# Stata: `regress ltc_pf lq lpl_pf lpk_pf if g == k`

# %%
d["g"] = np.arange(len(d)) // 29 + 1
groups = {k: d[d["g"] == k] for k in range(1, 6)}
ex1_1e_g1 = sp.regress("ltc_pf ~ lq + lpl_pf + lpk_pf", data=groups[1])
ex1_1e_g2 = sp.regress("ltc_pf ~ lq + lpl_pf + lpk_pf", data=groups[2])
ex1_1e_g3 = sp.regress("ltc_pf ~ lq + lpl_pf + lpk_pf", data=groups[3])
ex1_1e_g4 = sp.regress("ltc_pf ~ lq + lpl_pf + lpk_pf", data=groups[4])
ex1_1e_g5 = sp.regress("ltc_pf ~ lq + lpl_pf + lpk_pf", data=groups[5])
fits = [ex1_1e_g1, ex1_1e_g2, ex1_1e_g3, ex1_1e_g4, ex1_1e_g5]
ex1_1e_rts = scalars(**{f"rts{k}": 1 / f.params["lq"] for k, f in enumerate(fits, 1)})
ex1_1e_rts

# %% [markdown]
# ## Exercise (f) — Chow test: the same coefficients in all five groups?
# $F = \frac{(SSR_R - SSR_U)/16}{SSR_U/(145 - 20)}$ with $SSR_U$ the sum
# over the five group regressions.

# %%
ssr_groups = sum(ssr(f) for f in fits)
ex1_1f_chow = ((ssr(sec1_7_r) - ssr_groups) / 16) / (ssr_groups / (len(d) - 20))
ex1_1f_chow

# %% [markdown]
# ## Exercise (g) — only the intercept and the output elasticity vary by group
# Stata: `regress ltc_pf d1-d5 lq1-lq5 lpl_pf lpk_pf, noconstant`; then the
# test that the five output coefficients are equal and the Chow-type test
# of this model against the five separate regressions.

# %%
for k in range(1, 6):
    d[f"d{k}"] = (d["g"] == k).astype(float)
    d[f"lq{k}"] = d[f"d{k}"] * d["lq"]
ex1_1g = sp.regress("ltc_pf ~ d1 + d2 + d3 + d4 + d5 + lq1 + lq2 + lq3 + lq4 + lq5"
                   " + lpl_pf + lpk_pf - 1", data=d)
print(ex1_1g.summary())
ex1_1g_equal = sp.test(ex1_1g, ["lq1 = lq2", "lq2 = lq3", "lq3 = lq4", "lq4 = lq5"])
ex1_1g_vs_groups = ((ssr(ex1_1g) - ssr_groups) / 8) / (ssr_groups / (len(d) - 20))
ex1_1g_equal["statistic"], ex1_1g_vs_groups

# %% [markdown]
# ## Exercise (h) — Nerlove's model with $(\log Q)^2$
# Returns to scale fall with output: $1/(\beta_2 + 2\beta_3 \log Q)$,
# evaluated at the mean of log Q in each group.
# Stata: `regress ltc_pf lq lqsq lpl_pf lpk_pf`

# %%
ex1_1h = sp.regress("ltc_pf ~ lq + lqsq + lpl_pf + lpk_pf", data=d)
print(ex1_1h.summary())
b = ex1_1h.params
ex1_1h_rts = scalars(**{f"rts{k}": 1 / (b["lq"] + 2 * b["lqsq"] * groups[k]["lq"].mean())
                       for k in range(1, 6)})
ex1_1h_rts

# %% [markdown]
# ## The residual plot
# Residuals of the restricted model (1.7.6) against log output: the
# U shape that motivates parts (e)–(h).

# %%
import matplotlib.pyplot as plt

fig, ax = plt.subplots(figsize=(5, 4))
ax.scatter(d["lq"], sec1_7_r.residuals(), s=10)
ax.axhline(0, color="grey", lw=0.8)
ax.set_xlabel("log output")
ax.set_ylabel("residual")
plt.show()

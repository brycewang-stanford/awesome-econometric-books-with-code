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
# # Chapter 3 — Least squares regression
#
# Greene, *Econometric Analysis* (8th ed., 2018), Chapter 3, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do). The sections follow
# Negash's R replication; the ids number the examples of this port.
#
# | R | StatsPAI |
# |---|---|
# | `lm(RealInv ~ Trend + RealGNP)` | `sp.regress("RealInv ~ Trend + RealGNP", data=df)` |
# | `cor(df1)` | `sp.pwcorr(df, output="dataframe", stars=False)` |
# | partial correlations from `solve(cor(df1))` | from the t ratios of `sp.regress`: t / √(t² + df) |
# | `summary.aov(lm(...))`, `anova(m0, m1)` | `r.r2`, the sums of squares, `r.diagnostics["F-statistic"]` |
#
# **Not covered.** The `kable` display of the data.
#
# Original code for this chapter:
# [`chapter03.R`](original/negash-r/chapter03.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from gr_data import read
from grfit import scalars

# %% [markdown]
# ## 3.1 — Investment equation (Table F3.1)
#
# Real investment on a time trend and real GNP, on the trend alone, and on
# trend, GNP, the interest rate and inflation. Stata:
# `regress RealInv Trend RealGNP` and so on.

# %%
inv = read("F3.1")
sec3_1 = sp.regress("RealInv ~ Trend + RealGNP", data=inv)
sec3_1_trend = sp.regress("RealInv ~ Trend", data=inv)
sec3_1_full = sp.regress("RealInv ~ Trend + RealGNP + Interest + Infl", data=inv)
print(sec3_1_full.summary())

# %% [markdown]
# ## 3.2 — Simple and partial correlations with investment
#
# The partial correlation of y and x_k given the other regressors is
# t_k / √(t_k² + n − K), with t_k from the full regression. Stata:
# `correlate`, `pcorr RealInv Trend RealGNP Interest Infl`.

# %%
xs = ["Trend", "RealGNP", "Interest", "Infl"]
cor = sp.pwcorr(inv[["RealInv", *xs]], output="dataframe", stars=False)
sec3_2_simple = scalars(**{x: cor.loc["RealInv", x] for x in xs})
t = sec3_1_full.tvalues
sec3_2_partial = scalars(**{x: t[x] / np.sqrt(t[x] ** 2 + sec3_1_full.df_resid) for x in xs})
print(sec3_2_simple, sec3_2_partial, sep="\n\n")

# %% [markdown]
# ## 3.3 — Fit of the consumption function (Table F2.1)
#
# R², regression and residual sums of squares of C on X; then the peace
# years alone and C on X and the war dummy W. Stata: `regress C X`,
# `e(r2)`, `e(mss)`, `e(rss)`.

# %%
f21 = read("F2.1")
ols1 = sp.regress("C ~ X", data=f21)
rss = float((ols1.residuals() ** 2).sum())
tss = float(((f21["C"] - f21["C"].mean()) ** 2).sum())
sec3_3_anova = scalars(r2=ols1.r2, mss=tss - rss, rss=rss)
sec3_3_peace = sp.regress("C ~ X", data=f21[f21["W"] == 0])
sec3_3_war = sp.regress("C ~ X + W", data=f21)
print(sec3_3_anova)
print(sp.esttab(ols1, sec3_3_peace, sec3_3_war))

# %% [markdown]
# ## 3.4 — Analysis of variance of the investment equation
#
# R², the residual sum of squares and the F statistic of the regression
# against the constant alone. Stata: `e(r2)`, `e(rss)`, `e(F)`.

# %%
sec3_4 = scalars(r2=sec3_1_full.r2, rss=float((sec3_1_full.residuals() ** 2).sum()),
                 F=sec3_1_full.diagnostics["F-statistic"])
print(sec3_4)

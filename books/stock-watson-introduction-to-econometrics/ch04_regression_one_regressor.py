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
# # Chapter 4 — Linear Regression with One Regressor
#
# Stock and Watson, *Introduction to Econometrics* (4th ed.): test scores and
# class size in 420 California school districts (Table 4.1, equation 4.11),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# ```stata
# summarize str testscr
# pctile pct_tsc = testscr, nq(20)
# correlate str testscr
# regress testscr str, r
# ```
#
# Original code for this chapter: [`SW_4E_ch4.do`](original/ch04/SW_4E_ch4.do)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import statspai as sp
from sw_data import read_data
from swfit import scalars, stata_pctile, summ

ca = read_data("caschool")
sec4_1_summ = summ(ca, ["str", "testscr"])
qs = np.arange(5, 100, 5)
# sp.sumstats has p5, p10, p25, ... but not every multiple of five; sp.sample_quantile(type=2)
# (StatsPAI 1.48.0) forms n p in floating point, as R does: 420 x .55 = 231.00000000000003 is not
# an integer, so its 55th percentile is one order statistic where Stata takes the mean of two
pt = [stata_pctile(ca.testscr, int(q)) for q in qs]
ps = [stata_pctile(ca["str"], int(q)) for q in qs]
for i in range(19):
    globals()[f"sec4_1_pct{i + 1}"] = scalars(testscr=pt[i], str=ps[i])
sec4_1_corr = scalars(corr=ca[["str", "testscr"]].corr().iloc[0, 1])

sec4_2_ols = sp.regress("testscr ~ str", data=ca, robust="hc1")
print(sec4_2_ols.summary())
resid = np.asarray(sec4_2_ols.residuals())
sec4_2_fit = scalars(r2=sec4_2_ols.r2, ser=np.sqrt((resid ** 2).sum() / (len(ca) - 2)))

fig, ax = plt.subplots(figsize=(7, 4.5))
ax.scatter(ca["str"], ca.testscr, s=8)
grid = np.linspace(14, 26, 50)
ax.plot(grid, sec4_2_ols.params["Intercept"] + sec4_2_ols.params["str"] * grid, color="firebrick")
ax.set(xlabel="student-teacher ratio", ylabel="test score", title="Figure 4.3: the estimated regression line")
plt.show()

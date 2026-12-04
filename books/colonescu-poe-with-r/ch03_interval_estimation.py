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
# # Chapter 3 — Interval Estimation and Hypothesis Testing
#
# Colonescu, *Principles of Econometrics with R*, Chapter 3, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# `confint(mod)` is `mod.conf_int()` (t-based, as R and Stata). A test of
# `b2 = c` or of a linear combination such as `b1 + 20*b2` is
# `sp.lincom(mod, "income - c")`: it returns the estimate, its standard
# error, the t statistic, the degrees of freedom and the two-sided p-value
# (Stata `lincom`). One-sided p-values are `pt()` / `1 - pt()` of the same
# t statistic, as in the book.
#
# Original code for this chapter:
# [`ch03_intervalest.R`](original/ch03_intervalest.R)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd
import statspai as sp
from scipy import stats
from rp_data import read_data
from rpfit import lc, scalars

food = read_data("food")
mod1 = sp.regress("food_exp ~ income", data=food)
df = mod1.df_resid

# %% [markdown]
# ## 3.3 Confidence intervals in the *food* model
#
# ```r
# ci <- confint(mod1)
# ```

# %%
ci = mod1.conf_int()
sec3_3_ci = scalars(lowb_b1=ci.iloc[0, 0], upb_b1=ci.iloc[0, 1], lowb_b2=ci.iloc[1, 0], upb_b2=ci.iloc[1, 1])
print(ci)

# %% [markdown]
# ## 3.4 Confidence intervals in repeated samples
#
# The ten samples of Table 2.2 (`y1` … `y10` on the same `x`): the 95%
# intervals for `b1` and `b2` of each.

# %%
t22 = read_data("table2_2")
rows = {}
for i in range(1, 11):
    c = sp.regress(f"y{i} ~ x", data=t22).conf_int()
    rows.update({f"lowb1_{i}": c.iloc[0, 0], f"upb1_{i}": c.iloc[0, 1],
                 f"lowb2_{i}": c.iloc[1, 0], f"upb2_{i}": c.iloc[1, 1]})
sec3_4 = scalars(**rows)
print(pd.Series(rows).values.reshape(10, 4))

# %% [markdown]
# ## 3.5–3.6 Hypothesis tests and p-values
#
# Two-tail test of `b2 = 0`, right-tail test of `b2 = 5.5` (`p = 1 - pt(t,
# df)`), left-tail test of `b2 = 15` (`p = pt(t, df)`).

# %%
t0 = sp.lincom(mod1, "income")
t55 = sp.lincom(mod1, "income - 5.5")
t15 = sp.lincom(mod1, "income - 15")
sec3_5 = scalars(t_0=t0["statistic"], p_0=t0["pvalue"], tcr2=stats.t.ppf(0.975, df),
                 t_55=t55["statistic"], p_55=1 - stats.t.cdf(t55["statistic"], df), tcr_right=stats.t.ppf(0.95, df),
                 t_15=t15["statistic"], p_15=stats.t.cdf(t15["statistic"], df), tcr_left=stats.t.ppf(0.05, df))
print(sec3_5.params)

# %% [markdown]
# ## 3.7 Linear combinations of parameters
#
# The expected food expenditure at an income of 2,000 dollars, `L = b1 +
# 20*b2`, its standard error and 95% interval, and the test of `L = 250`.

# %%
sec3_7 = lc(sp.lincom(mod1, "Intercept + 20*income"))
L250 = sp.lincom(mod1, "Intercept + 20*income - 250")
lo, hi = sp.lincom(mod1, "Intercept + 20*income")["ci"]
sec3_7_test = scalars(lowbL=lo, upbL=hi, t=L250["statistic"], p_value=L250["pvalue"])
print(sec3_7.params, sec3_7_test.params)

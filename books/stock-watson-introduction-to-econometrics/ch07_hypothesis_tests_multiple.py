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
# # Chapter 7 — Hypothesis Tests and Confidence Intervals in Multiple Regression
#
# Stock and Watson, *Introduction to Econometrics* (4th ed.): equations 7.5,
# 7.6 and 7.15, the joint test of class size and spending, and Table 7.1, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# ```stata
# regress testscr str expn_stu el_pct, r
# vce
# test str expn_stu
# ```
#
# Original code for this chapter:
# [`ch7_caschools.do`](original/ch07/ch7_caschools.do)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd
import statspai as sp
from sw_data import read_data
from swfit import scalars

ca = read_data("caschool")
sec7_1_ols = sp.regress("testscr ~ str + el_pct", data=ca, robust="hc1")
# expn_stu is a float in the .dta, so replace keeps float precision
ca["expn_stu"] = (ca.expn_stu / 1000).astype("float32").astype(float)
sec7_2_ols = sp.regress("testscr ~ str + expn_stu + el_pct", data=ca, robust="hc1")
print(sec7_2_ols.summary())
V = sec7_2_ols.vcov()
sec7_2_vce = scalars(v_str=V.loc["str", "str"], c_str_expn=V.loc["expn_stu", "str"],
                     v_expn=V.loc["expn_stu", "expn_stu"], c_str_el=V.loc["el_pct", "str"],
                     v_el=V.loc["el_pct", "el_pct"])
t = sp.test(sec7_2_ols, "str expn_stu")
sec7_2_ftest = scalars(F=t["statistic"], p=t["pvalue"])
print(f"F test that neither str nor spending matters: {t['statistic']:.3f} (p = {t['pvalue']:.4f})")
sec7_3_ols = sp.regress("testscr ~ el_pct", data=ca, robust="hc1")

# %%
names = ["testscr", "str", "expn_stu", "el_pct", "meal_pct", "calw_pct"]
C = ca[names].corr()
print(C.round(3))
for i in range(1, 6):
    for j in range(i):
        globals()[f"sec7_4_corr_{names[i]}_{names[j]}"] = scalars(corr=C.iloc[i, j])

# %% [markdown]
# ## Table 7.1

# %%
specs = ["str", "str + el_pct", "str + el_pct + meal_pct", "str + el_pct + calw_pct",
         "str + el_pct + meal_pct + calw_pct"]
table = {}
for k, rhs in enumerate(specs, start=1):
    m = sp.regress(f"testscr ~ {rhs}", data=ca, robust="hc1")
    e = m.residuals()
    globals()[f"sec7_5_col{k}"] = m
    globals()[f"sec7_5_col{k}_fit"] = scalars(r2a=m.r2_adj, ser=((e ** 2).sum() / (m.nobs - len(m.params))) ** 0.5)
    table[f"({k})"] = m.params
print(pd.DataFrame(table).round(3))

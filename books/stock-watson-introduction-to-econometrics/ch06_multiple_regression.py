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
# # Chapter 6 — Linear Regression with Multiple Regressors
#
# Stock and Watson, *Introduction to Econometrics* (4th ed.): Table 6.1,
# equations 6.11–6.12 and the CPS earnings exercises, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# Original code for this chapter:
# [`ch6_7_ex_1_4.do`](original/ch06/ch6_7_ex_1_4.do) and
# [`ch6_caschools.do`](original/ch06/ch6_caschools.do)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd
import statspai as sp
from sw_data import read_data
from swfit import scalars, summ

ca = read_data("caschool")

# %% [markdown]
# ## Table 6.1 — Class size within groups of districts by percent of English learners
#
# ```stata
# ttest ts_lostr = ts_histr if elq1==1, unpaired unequal
# ```

# %%
ca["large"] = (ca["str"] >= 20).astype(float)          # group 0: str < 20
groups = [("all", ca.index >= 0), ("EL < 1.9%", ca.el_pct < 1.9),
          ("1.9-8.8%", (ca.el_pct >= 1.9) & (ca.el_pct < 8.8)),
          ("8.8-23%", (ca.el_pct >= 8.8) & (ca.el_pct < 23.0)), ("EL >= 23%", ca.el_pct >= 23.0)]
rows = {}
for k, (label, mask) in enumerate(groups):
    d = ca[mask]
    t = sp.ttest(d, y="testscr", by="large", unequal=True)
    small, large = t.groups.iloc[0], t.groups.iloc[1]
    globals()[f"sec6_1_t{k}"] = scalars(m_lo=small["mean"], m_hi=large["mean"], n_lo=small["n"],
                                        n_hi=large["n"], se=t.se, t=t.statistic, df=t.df)
    rows[label] = {"STR<20": small["mean"], "STR>=20": large["mean"], "difference": t.estimate,
                   "t": t.statistic}
print(pd.DataFrame(rows).T.round(2))

# %% [markdown]
# ## Equations 6.11 and 6.12 — Adding the percent of English learners

# %%
sec6_2_ols = sp.regress("testscr ~ str", data=ca, robust="hc1")
sec6_3_ols = sp.regress("testscr ~ str + el_pct", data=ca, robust="hc1")
print(sec6_3_ols.summary())


def ser(res):
    e = res.residuals()
    return float(((e ** 2).sum() / (res.nobs - len(res.params))) ** 0.5)


sec6_3_fit = scalars(r2=sec6_3_ols.r2, r2a=sec6_3_ols.r2_adj, ser=ser(sec6_3_ols))

# %% [markdown]
# ## Exercises — Earnings in the 2015 CPS

# %%
cps = read_data("cps15_ex_ch6_ch7")
cps["Northeast"] = (cps.gereg == 1).astype(float)
cps["Midwest"] = (cps.gereg == 2).astype(float)
cps["South"] = (cps.gereg == 3).astype(float)
sec6_4_summ = summ(cps, ["ahe", "bachelor", "female", "age", "Northeast", "Midwest", "South"])
sec6_4_c1 = sp.regress("ahe ~ bachelor + female", data=cps, robust="hc1")
sec6_4_c2 = sp.regress("ahe ~ bachelor + female + age", data=cps, robust="hc1")
sec6_4_c3 = sp.regress("ahe ~ bachelor + female + age + Northeast + Midwest + South", data=cps, robust="hc1")
sec6_4_c1_r2a = scalars(r2a=sec6_4_c1.r2_adj)
sec6_4_c2_r2a = scalars(r2a=sec6_4_c2.r2_adj)
sec6_4_c3_r2a = scalars(r2a=sec6_4_c3.r2_adj)
t = sp.test(sec6_4_c3, "Northeast Midwest South")
sec6_4_c3_test = scalars(F=t["statistic"], p=t["pvalue"])
print(sec6_4_c3.summary())

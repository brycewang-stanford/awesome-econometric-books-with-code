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
# # Chapter 3 — Review of Statistics
#
# Stock and Watson, *Introduction to Econometrics* (4th ed.), Table 3.1 (the
# gender gap in hourly earnings), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# ```stata
# ttest ahe15 if year == 2015, by(female) unequal unpaired
# ```
#
# Original code for this chapter:
# [`ch3_4e_gender_gap_box.do`](original/ch03/ch3_4e_gender_gap_box.do)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd
import statspai as sp
from sw_data import read_data
from swfit import scalars

cps = read_data("cps_ch3")
cps["female"] = (cps.a_sex == 2).astype(float)
rows = {}
for y in (1996, 2008, 2015):
    d = cps[cps.year == y]
    t = sp.ttest(d, y="ahe15", by="female", unequal=True)
    men, women = t.groups.iloc[0], t.groups.iloc[1]          # female = 0, 1
    globals()[f"sec3_1_y{y}"] = scalars(
        m_male=men["mean"], m_female=women["mean"], sd_male=men["sd"], sd_female=women["sd"],
        n_male=men["n"], n_female=women["n"], se=t.se, t=t.statistic, df=t.df, p=t.pvalue)
    rows[y] = {"men": men["mean"], "women": women["mean"], "gap": t.estimate, "se": t.se,
               "95% low": t.ci[0], "95% high": t.ci[1]}
print(pd.DataFrame(rows).T.round(3))

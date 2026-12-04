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
# # Chapter 11 — Economic Questions and Data
#
# Doğan and Taşpınar, *Introduction to Econometrics with Python*
# ([online book](https://osmdogan.github.io/Python_Book/Chapter1-EconomicQuestion.html)),
# the companion to Chapter 1 of Stock and Watson, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch11.do`](stata/ch11.do).
#
# The chapter shows three kinds of data: a cross section (the California
# school districts), a time series (US GDP growth and the term spread) and a
# panel (cigarette sales in the US states). The book prints the tables; here
# each table is also summarised with `sp.sumstats`, the counterpart of Stata's
# `summarize, detail`, so that the data read by Python can be checked against
# the data read by Stata.
#
# Original code for this chapter:
# [`Chapter1-EconomicQuestion.qmd`](original/Chapter1-EconomicQuestion.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import pandas as pd
import statspai as sp
from dg_data import read
from dgfit import scalars, summ

# %% [markdown]
# ## Cross-sectional data — Table 11.1

# %%
CAschool = read("caschool.csv")
names = ["Observation Number", "testscr", "str", "expn_stu", "el_pct"]
data = CAschool[names].copy()
data.columns = ["Observation Number", "District Average Test Score", "Student-Teacher Ratio",
                "Expenditure per Pupil", "Percentage of Students Learning English"]
print(data.round(2).head(10).to_string(index=False))

# %%
# Stata: summarize testscr str expn_stu el_pct, detail
sec11_1_caschool = summ(CAschool, ["testscr", "str", "expn_stu", "el_pct"])
print(sp.sumstats(CAschool, vars=["testscr", "str", "expn_stu", "el_pct"], percentile_method="stata"))

# %% [markdown]
# ## Time series data — Table 11.2 and Figure 11.1

# %%
tsdata = read("tsdata.xlsx")
tsdata["Quarter"] = pd.PeriodIndex(tsdata.Date, freq="Q")
data = tsdata[["Quarter", "YGROWTH", "RSPREAD"]].copy()
data.columns = ["Date (YearQuarter)", "GDP Growth Rate", "Term Spread"]
print(data.round({"GDP Growth Rate": 2, "Term Spread": 2}).tail(5).to_string(index=False))

# %%
# Stata: summarize YGROWTH RSPREAD, detail; the last quarter (2017Q4); count of recession quarters
sec11_2_tsdata = summ(tsdata, ["YGROWTH", "RSPREAD"])
last = tsdata.iloc[-1]
sec11_2_last = scalars(YGROWTH=last.YGROWTH, RSPREAD=last.RSPREAD,
                       recession_quarters=tsdata.RECESSION.sum(), T=len(tsdata))
print(f"{last.Quarter}: growth {last.YGROWTH:.2f}%, term spread {last.RSPREAD:.2f} p.p.")

# %%
fig, axs = plt.subplots(2, 1, figsize=(7, 6))
for ax, col, lim in ((axs[0], "YGROWTH", None), (axs[1], "RSPREAD", (-2, 4))):
    lo, hi = tsdata[col].min() - 0.5, tsdata[col].max() + 0.5
    ax.plot(tsdata.Date, tsdata[col], color="steelblue", linewidth=1.5)
    ax.axhline(0, color="black", linewidth=1, alpha=0.5)
    ax.fill_between(tsdata.Date, lo, hi, where=tsdata.RECESSION == 1, color="steelblue", alpha=0.3)
    ax.set_ylim(lim or (lo, hi))
    ax.set_ylabel("Percentage Point")
axs[0].set_title("GDP growth rate")
axs[1].set_title("Term spread")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Panel data — Table 11.3
#
# The book describes the data as 48 states over 1985–1995 (528
# observations), but `cig_ch12.xlsx` in the authors' data repository holds
# only the years 1985 and 1995: 96 observations.

# %%
pdata = read("cig_ch12.xlsx")[["state", "year", "packpc", "avgprs", "taxs"]]
print(pdata.round(2).head(10).to_string(index=False))
print(pdata.year.value_counts().sort_index().to_dict(), "states:", pdata.state.nunique())

# %%
# Stata: summarize packpc avgprs taxs, detail
sec11_3_cig = summ(pdata, ["packpc", "avgprs", "taxs"])
# Stata: summarize packpc avgprs taxs if year == 1995, detail
sec11_3_cig_1995 = summ(pdata[pdata.year == 1995], ["packpc", "avgprs", "taxs"])

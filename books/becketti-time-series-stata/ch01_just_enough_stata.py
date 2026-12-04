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
# # Chapter 1 — Just enough Stata
#
# Becketti, *Introduction to Time Series Using Stata* (rev. ed., 2020),
# Chapter 1, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
# the author's `juststata-1.do`, `juststata-2.do`, `juststata-3.do` and
# `juststata-5.do`. Stata reference: [`stata/ch01.do`](stata/ch01.do).
#
# The do-files have no section numbers; `sec1_1` is `juststata-1.do`,
# `sec1_2` `juststata-2.do`, `sec1_3` `juststata-3.do` and `sec1_5`
# `juststata-5.do` (`juststata-4.do` is Chapter 2). `describe`, `list`,
# `input`/`infile` of a toy data set, labels and the graphs produce no
# estimate and are left out.
#
# Original code for this chapter: [`juststata-1.do`](original/juststata-1.do),
# [`juststata-2.do`](original/juststata-2.do),
# [`juststata-3.do`](original/juststata-3.do),
# [`juststata-4.do`](original/juststata-4.do) and
# [`juststata-5.do`](original/juststata-5.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read_data, mdy
from bkfit import Fit, scalars, summ

# %% [markdown]
# ## 1.1 — Action first (`juststata-1.do`)
#
# ```stata
# sysuse auto
# summarize
# tabulate foreign
# table foreign, contents(mean mpg) row
# ttest mpg, by(foreign)
# ttest mpg, by(foreign) unequal
# ```

# %%
auto = read_data("auto")
num = ["price", "mpg", "rep78", "headroom", "trunk", "weight", "length", "turn",
       "displacement", "gear_ratio", "foreign"]
sec1_1_summ = summ(auto, num)
print(sp.sumstats(auto, vars=num, stats=["n", "mean", "sd", "min", "max"]))

tab = sp.tab(auto, "foreign", output="dataframe")
print(tab)
sec1_1_tab = scalars(domestic=tab.loc[0.0, "Freq"], foreign=tab.loc[1.0, "Freq"])

means = auto.groupby("foreign").mpg.agg(["mean", "std"])
sec1_1_table = scalars(mean0=means.loc[0, "mean"], mean1=means.loc[1, "mean"], total=auto.mpg.mean(),
                       sd0=means.loc[0, "std"], sd1=means.loc[1, "std"], sdtotal=auto.mpg.std())


def ttest_fit(t) -> Fit:
    return scalars(t=t.statistic, df=t.df, diff=t.estimate, se=t.se, p=t.pvalue)


sec1_1_ttest = ttest_fit(sp.ttest(auto, "mpg", by="foreign"))
sec1_1_ttest_unequal = ttest_fit(sp.ttest(auto, "mpg", by="foreign", unequal=True))
print(sp.ttest(auto, "mpg", by="foreign"))
print(sp.ttest(auto, "mpg", by="foreign", unequal=True))

# %% [markdown]
# ## 1.2 — Getting started and all about data (`juststata-2.do`)
#
# ```stata
# sysuse auto, clear
# egen avgmpg = mean(mpg), by(foreign)
# by foreign: summarize mpg avgmpg
# ```

# %%
auto["avgmpg"] = sp.egen(auto, "mean", "mpg", by="foreign")
sec1_2_egen = scalars(avg0=auto.avgmpg[auto.foreign == 0].iloc[0], avg1=auto.avgmpg[auto.foreign == 1].iloc[0],
                      pct5=100 * auto.mpg[4] / auto.avgmpg[4])
print(auto.groupby("foreign")[["mpg", "avgmpg"]].describe().round(3))

# %% [markdown]
# ## 1.3 — World Bank data (`juststata-3.do`)
#
# ```stata
# use wbdata
# summarize year
# count if year==2011
# generate degmin = real(substr(degrees,1,index(degrees,"/")-1))
# generate degmax = real(substr(degrees,index(degrees,"/")+1,.))
# table year, contents(count gnppcap)
# summarize gnppcap if year==2007, detail
# summarize girlstoboys if year==2007
# ```

# %%
wb = read_data("wbdata")
sec1_3_year = summ(wb, ["year"])
sec1_3_count2011 = float((wb.year == 2011).sum())


def stata_real(s: pd.Series) -> pd.Series:
    return pd.to_numeric(s.str.strip(), errors="coerce")


slash = wb.degrees.str.find("/")
wb["degmin"] = stata_real(pd.Series([d[:i] if i >= 0 else "" for d, i in zip(wb.degrees, slash)]))
wb["degmax"] = stata_real(pd.Series([d[i + 1:] for d, i in zip(wb.degrees, slash)]))
sec1_3_degrees = summ(wb, ["degmin", "degmax"])
sec1_3_degrees_n = float((wb.degrees != "").sum())

counts = wb.groupby("year").gnppcap.count()
sec1_3_table = scalars(**{f"y{int(y)}": n for y, n in counts.items()})
sec1_3_gnp2007 = summ(wb[wb.year == 2007], ["gnppcap"])
print(sp.sumstats(wb[wb.year == 2007], vars=["gnppcap"], percentile_method="stata",
                  stats=["n", "mean", "sd", "min", "p1", "p5", "p10", "p25", "p50", "p75", "p90", "p95", "p99", "max"]))
sec1_3_girls2007 = summ(wb[wb.year == 2007], ["girlstoboys"])

# %% [markdown]
# ## 1.5 — Making a date (`juststata-5.do`)
#
# Stata stores a `%td` date as days since 1 January 1960. These are the
# numbers the do-file displays, computed with pandas (no StatsPAI function is
# involved).
#
# ```stata
# display mdy(1,1,1960)
# display mdy(3,27,2009)
# generate date = mdy(month,day,year)   // 1 Jan 1492, 2 Jan, 3 Jan
# generate week = week(date)  ...  dow = dow(date)  doy = doy(date)
# generate month = mofd(date)
# ```

# %%
d1492 = [mdy(1, k, 1492) for k in (1, 2, 3)]
ts = pd.Timestamp("1960-01-01") + pd.to_timedelta(d1492, unit="D")
sec1_5_dates = scalars(d1=d1492[0], d2=d1492[1], d3=d1492[2], e1960=mdy(1, 2, 1960),
                       e1959=mdy(12, 31, 1959), d2009=mdy(3, 27, 2009),
                       dow1=(ts[0].dayofweek + 1) % 7, doy1=ts[0].dayofyear,
                       week1=min((ts[0].dayofyear - 1) // 7 + 1, 52),
                       mofd1=12 * (ts[0].year - 1960) + ts[0].month - 1)
print(sec1_5_dates.params)

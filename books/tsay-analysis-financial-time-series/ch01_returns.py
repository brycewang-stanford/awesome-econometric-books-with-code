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
# # Chapter 1 — Financial time series and their characteristics
#
# Tsay, *Analysis of Financial Time Series*, 3rd ed. (Wiley 2010), Chapter 1,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch01.do`](stata/ch01.do).
#
# | Book (R, fBasics) | StatsPAI | Stata |
# |---|---|---|
# | `basicStats(x)` | `sp.sumstats(..., stats=[...])` | `summarize x, detail` |
# | `t.test(x)` | `sp.ttest(df, "x", mu=0)` | `ttest x == 0` |
#
# **How these numbers compare with the book's.** Table 1.2 reports, for the
# daily and monthly simple and log returns of the S&P 500, the CRSP
# value- and equal-weighted indices and five stocks, the mean, standard
# deviation, skewness, excess kurtosis, minimum and maximum, in percent.
# Stata's `summarize, detail` reports the kurtosis, not the excess kurtosis
# (subtract 3), and computes skewness and kurtosis with the population moments
# (divisor n), as fBasics does; the standard deviation uses n − 1 on every side.
#
# **Not covered.** The figures (time plots, histograms, density estimates).
#
# Chapter 1 has no code on the book's page; the data are listed there
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from af_data import read
from affit import summ, ttest_fit


def pct_returns(d: pd.DataFrame, cols, names) -> pd.DataFrame:
    """Simple and log returns in percent: <name>_s and <name>_l."""
    out = {}
    for c, n in zip(cols, names):
        r = d[c].to_numpy(float)
        out[f"{n}_s"] = 100 * r
        out[f"{n}_l"] = 100 * np.log1p(r)
    return pd.DataFrame(out)


# %% [markdown]
# ## Table 1.2 — daily returns
#
# Daily simple returns of the S&P 500 and the CRSP indices and IBM
# (`d-ibm3dx7008.txt`, 1970–2008), Intel (`d-intc7208.txt`), 3M
# (`d-3m7008.txt`), Microsoft (`d-msft8608.txt`) and Citigroup
# (`d-c8608.txt`).

# %%
d = read("d-ibm3dx7008")
day = pct_returns(d, ["sprtrn", "vwretd", "ewretd", "rtn"], ["sp", "vw", "ew", "ibm"])
sec1_2_daily_index = summ(day, list(day.columns))
stocks = {"intc": "d-intc7208", "mmm": "d-3m7008", "msft": "d-msft8608", "c": "d-c8608"}
daily_stocks = {k: pct_returns(read(f), ["rtn"], [k]) for k, f in stocks.items()}
sec1_2_daily_intc = summ(daily_stocks["intc"], ["intc_s", "intc_l"])
sec1_2_daily_mmm = summ(daily_stocks["mmm"], ["mmm_s", "mmm_l"])
sec1_2_daily_msft = summ(daily_stocks["msft"], ["msft_s", "msft_l"])
sec1_2_daily_c = summ(daily_stocks["c"], ["c_s", "c_l"])
print(sec1_2_daily_index)

# %% [markdown]
# ## Table 1.2 — monthly returns
#
# Monthly simple returns of IBM and the indices (`m-ibm3dx2608.txt`,
# 1926–2008), Intel (`m-intc7308.txt`), 3M (`m-3m4608.txt`), Microsoft
# (`m-msft8608.txt`) and Citigroup (`m-c8608.txt`).

# %%
m = read("m-ibm3dx2608")
mon = pct_returns(m, ["sprtn", "vwrtn", "ewrtn", "ibmrtn"], ["sp", "vw", "ew", "ibm"])
sec1_2_monthly_index = summ(mon, list(mon.columns))
mstocks = {"intc": "m-intc7308", "mmm": "m-3m4608", "msft": "m-msft8608", "c": "m-c8608"}
monthly_stocks = {k: pct_returns(read(f), ["rtn"], [k]) for k, f in mstocks.items()}
sec1_2_monthly_intc = summ(monthly_stocks["intc"], ["intc_s", "intc_l"])
sec1_2_monthly_mmm = summ(monthly_stocks["mmm"], ["mmm_s", "mmm_l"])
sec1_2_monthly_msft = summ(monthly_stocks["msft"], ["msft_s", "msft_l"])
sec1_2_monthly_c = summ(monthly_stocks["c"], ["c_s", "c_l"])
print(sec1_2_monthly_index)

# %% [markdown]
# ## Section 1.2 — testing the mean of the daily IBM log returns
#
# The book tests whether the mean of the daily log returns of IBM is zero
# (a t ratio of the sample mean).

# %%
sec1_2_ttest = ttest_fit(sp.ttest(day[["ibm_l"]], "ibm_l", mu=0))
print(sec1_2_ttest)

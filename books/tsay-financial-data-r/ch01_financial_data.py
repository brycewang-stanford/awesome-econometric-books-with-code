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
# # Chapter 1 — Financial data and their properties
#
# Tsay, *An Introduction to Analysis of Financial Data with R* (2012),
# Chapter 1 (`ch1rscripts.txt`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch01.do`](stata/ch01.do).
#
# | R | StatsPAI |
# |---|---|
# | `basicStats(x)` (fBasics) | `sp.sumstats(df, stats=[...])` |
# | `t.test(x)` | `sp.ttest(df, "x", mu=0)` |
# | `normalTest(x, method="jb")` | Jarque–Bera from `sp.sumstats`'s skewness and kurtosis; `sp.sktest` |
# | `cor(x, y)` | `sp.pwcorr(df, method="pearson")` |
# | `lm(ibm ~ sp)` | `sp.regress("ibm ~ sp", data=df)` |
#
# **Not covered.** The `quantmod` downloads (`getSymbols` from Yahoo, FRED
# and Google) fetch prices that the providers revise or no longer serve;
# the plots (`chartSeries`, `ohlc`, `ma`, histograms and densities) compute
# no statistic; `rmnorm` draws random numbers that are only plotted.
#
# **Skewness and kurtosis.** fBasics' `skewness` and `kurtosis` divide the
# central moments by powers of the standard deviation with divisor n − 1;
# Stata's `summarize, detail` and `sp.sumstats` divide by powers of the
# moment with divisor n, so the book's 0.0280 and 4.65 (excess kurtosis)
# differ from these in the fourth digit. The tests below use the moment
# (divisor n) definitions on both sides.
#
# Original code for this chapter:
# [`ch1rscripts.txt`](original/ch1rscripts.txt)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from ts_data import read
from tsfit import Fit, scalars, summ, ttest_fit

# %% [markdown]
# ## 1.4 — Daily simple returns of 3M stock (`d-mmm-0111.txt`)
#
# ```r
# da=read.table("d-mmm-0111.txt",header=T); mmm=da[,2]
# basicStats(mmm); t.test(mmm)
# s3=skewness(mmm); t3=s3/sqrt(6/T); s4=kurtosis(mmm); t4=s4/sqrt(24/T)
# normalTest(mmm,method='jb')
# ```
#
# Stata: `summarize rtn, detail`, `ttest rtn == 0`, `sktest rtn`.

# %%
mmm = read("d-mmm-0111")
sec1_4_summ = summ(mmm, ["rtn"])
sec1_4_ttest = ttest_fit(sp.ttest(mmm, "rtn", mu=0))
print(sec1_4_summ, sec1_4_ttest, sep="\n\n")

# %%
T = len(mmm)
s3 = float(sec1_4_summ.params["skew_rtn"])
k4 = float(sec1_4_summ.params["kurt_rtn"]) - 3          # excess kurtosis
t3, t4 = s3 / np.sqrt(6 / T), k4 / np.sqrt(24 / T)
jb = t3 ** 2 + t4 ** 2
sec1_4_tests = scalars(t3=t3, p3=2 * stats.norm.sf(abs(t3)), t4=t4, p4=2 * stats.norm.sf(abs(t4)),
                       jb=jb, pjb=stats.chi2.sf(jb, 2))
print(sec1_4_tests)

# %% [markdown]
# D'Agostino–Belanger–D'Agostino skewness and kurtosis test (Stata's
# `sktest`, with the Royston adjustment of the joint statistic).

# %%
sk = sp.sktest(mmm, ["rtn"]).loc["rtn"]
sec1_4_sktest = scalars(p_skew=sk["p_skew"], p_kurt=sk["p_kurt"], chi2=sk["chi2"])
print(sk)

# %% [markdown]
# ## 1.5 — Monthly IBM and S&P composite returns (`m-ibmsp-2611.txt`)
#
# ```r
# ibm=log(da$ibm+1); sp=log(da$sp+1)
# cor(ibm,sp); m1=lm(ibm~sp); summary(m1)
# rt=cbind(ibm,sp); apply(rt,2,mean); cov(rt)
# ```

# %%
d = read("m-ibmsp-2611")
d["ibm"] = np.log(d.ibm + 1)
d["sp"] = np.log(d.sp + 1)
sec1_5_cor = float(sp.pwcorr(d, ["ibm", "sp"], output="dataframe", stars=False).loc["ibm", "sp"])
sec1_5_market = sp.regress("ibm ~ sp", data=d)
print(sec1_5_cor)
print(sec1_5_market.summary())

# %%
cov = d[["ibm", "sp"]].cov()
sec1_5_moments = scalars(mean_ibm=d.ibm.mean(), mean_sp=d.sp.mean(), var_ibm=cov.loc["ibm", "ibm"],
                         cov=cov.loc["ibm", "sp"], var_sp=cov.loc["sp", "sp"])
print(sec1_5_moments)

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
# # Chapter 2 — Just enough statistics
#
# Becketti, *Introduction to Time Series Using Stata* (rev. ed., 2020),
# Chapter 2: the author's `juststata-4.do` on the World Bank data, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata reference:
# [`stata/ch02.do`](stata/ch02.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `tabulate girlcat inccat, chi2` | `sp.tab(d, "girlcat", "inccat")` (`.attrs["test"]`) |
# | `correlate a b c` | `sp.pwcorr(d, vars=[...], listwise=True)` |
# | `nl (y = {b0} + {b1}*x1 + {b2}*x2)` | `sp.nls("y ~ {b0} + {b1}*x1 + {b2}*x2", data=d)` |
# | `test` / `testparm` | `sp.test(fit, "kgpcap = 0")` |
# | `nlcom _b[kgpcap]*_b[gnppcap]` | `sp.nlcom(fit, "_b[kgpcap]*_b[gnppcap]")` |
# | `estat ic` | `sp.estat(fit, "ic")` |
# | `lrtest big little` | `sp.lrtest(little, big)` |
#
# The do-file's `count if country=="Iceland"A` is a typo that stops Stata
# (`"Iceland"A` is invalid); it is left out.
#
# Original code for this chapter: [`juststata-4.do`](original/juststata-4.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read_data
from bkfit import Fit, nl, scalars, summ

wb = read_data("wbdata")


def recode(x: pd.Series, cuts) -> pd.Series:
    """Stata's recode(x, x1, ..., xn): the first cut-off at or above x, xn above all of them."""
    out = pd.Series(np.nan, index=x.index)
    for c in reversed(cuts):
        out[x <= c] = c
    out[(x > cuts[-1]) & x.notna()] = cuts[-1]
    return out


# %% [markdown]
# ## Basics
#
# ```stata
# generate int inccat = recode(gnppcap, 0, 100, 1000, 10000, 25000, 50000, 75000)
# tabulate inccat
# generate int girlcat = 10 * int(girlstoboys/10)
# tabulate girlcat inccat, nofreq cell chi2
# summarize girlstoboys if year==2007, detail
# correlate gnppcap girlstoboys co2pcap
# table year, contents(count gnppcap mean gnppcap max co2pcap sd girlstoboys)
# ```

# %%
# `generate int` stores at most 32,740: the categories 50,000 and 75,000 do
# not fit and become missing, so the book's table has four rows.
inccat = recode(wb.gnppcap, [0, 100, 1000, 10000, 25000, 50000, 75000])
wb["inccat"] = inccat.where(inccat <= 32740)
wb["girlcat"] = 10 * np.trunc(wb.girlstoboys / 10)
t1 = sp.tab(wb, "inccat", output="dataframe")
print(t1)
sec2_1_inccat = scalars(**{f"c{int(k)}": v for k, v in t1["Freq"].items() if k != "Total"})
t2 = sp.tab(wb, "girlcat", "inccat", output="dataframe")
print(t2)
chi = t2.attrs["test"]
print(chi)
sec2_1_chi2 = scalars(chi2=chi["chi2"], df=chi["df"], p=chi["pvalue"])
sec2_1_girls2007 = summ(wb[wb.year == 2007], ["girlstoboys"])
c = sp.pwcorr(wb, vars=["gnppcap", "girlstoboys", "co2pcap"], listwise=True, output="dataframe", stars=False)
sec2_1_corr = scalars(r12=c.loc["gnppcap", "girlstoboys"], r13=c.loc["gnppcap", "co2pcap"],
                      r23=c.loc["girlstoboys", "co2pcap"])
print(c)
g = wb.groupby("year")
tab_year = pd.DataFrame({"n": g.gnppcap.count(), "mean": g.gnppcap.mean(), "max": g.co2pcap.max(),
                         "sd": g.girlstoboys.std()})
sec2_1_table = scalars(**{f"{k}{int(y)}": v for y, row in tab_year.iterrows() for k, v in row.items()
                          if pd.notna(v)})
print(tab_year.round(1))

# %% [markdown]
# ## Estimation
#
# ```stata
# keep if year==2008
# regress co2pcap gnppcap
# regress co2pcap gnppcap kgpcap
# drop if co2pcap==. | gnppcap==. | kgpcap==.
# nl (co2pcap = {b0} + {b1}*gnppcap + {b2}*kgpcap)
# nl (co2pcap = {b0} + {b1}*gnppcap + {b1}*kgpcap)
# regress
# test kgpcap
# test gnppcap, accumulate
# testparm kgpcap gnppcap
# test kgpcap = 0.00165
# test kgpcap = gnppcap
# nlcom _b[kgpcap]*_b[gnppcap]
# estat ic
# lrtest big little
# ```

# %%
w8 = wb[wb.year == 2008].copy()
sec2_2_ols1 = sp.regress("co2pcap ~ gnppcap", data=w8)
sec2_2_ols2 = sp.regress("co2pcap ~ gnppcap + kgpcap", data=w8)
w8 = w8.dropna(subset=["co2pcap", "gnppcap", "kgpcap"])
sec2_2_nl1 = sp.nls("co2pcap ~ {b0} + {b1}*gnppcap + {b2}*kgpcap", data=w8)
sec2_2_nl2 = sp.nls("co2pcap ~ {b0} + {b1}*gnppcap + {b1}*kgpcap", data=w8)
print(sec2_2_nl1.summary())
print(sec2_2_nl2.summary())

big = sp.regress("co2pcap ~ gnppcap + kgpcap", data=w8)


def ftest(r):
    return scalars(F=r["statistic"], df1=r["df"][0], df2=r["df"][1], p=r["pvalue"])


sec2_2_test_k = ftest(sp.test(big, "kgpcap = 0"))
sec2_2_test_acc = ftest(sp.test(big, ["kgpcap = 0", "gnppcap = 0"]))
sec2_2_test_val = ftest(sp.test(big, "kgpcap = 0.00165"))
sec2_2_test_eq = ftest(sp.test(big, "kgpcap = gnppcap"))
sec2_2_nlcom = nl(sp.nlcom(big, "_b[kgpcap]*_b[gnppcap]"))
ic = sp.estat(big, "ic", print_results=False)
sec2_2_ic = scalars(ll=ic["ll"], aic=ic["AIC"], bic=ic["BIC"])
little = sp.regress("co2pcap ~ gnppcap", data=w8)
lr = sp.lrtest(little, big)
sec2_2_lrtest = scalars(chi2=lr.chi2, df=lr.df, p=lr.p_value)
print(lr)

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
# # Chapter 6 — Testing Hypotheses
#
# Békés and Kézdi, *Data Analysis for Business, Economics, and Policy*,
# Chapter 6, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Case studies *Comparing online and offline prices: testing the difference*
# (Billion Prices Project, USA) and *Testing the likelihood of loss on a
# stock portfolio*. The authors' code:
# [`ch06-online-offline-price-test.do`](original/ch06-online-offline-price-test/ch06-online-offline-price-test.do),
# [`ch06-stock-market-loss-test.do`](original/ch06-stock-market-loss-test/ch06-stock-market-loss-test.do).
# Stata reference: [`stata/ch06.do`](stata/ch06.do).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read
from bkfit import scalars, stats

# %% [markdown]
# ## Case study 6.1 — Online and offline prices

# %%
bpp = read("online_offline_ALL_clean.dta")
# Stata: keep if COUNTRY == "USA" & PRICETYPE == "Regular Price"; drop if sale_online == 1
#        drop if price == . | price_online == .
us = bpp[(bpp["COUNTRY"] == "USA") & (bpp["PRICETYPE"] == "Regular Price")
         & (bpp["sale_online"] != 1) & bpp["price"].notna() & bpp["price_online"].notna()].copy()
ex6_1_prices_all = scalars(**{f"{s}_{v}": stats(us[v], s).params[s] for v in ("price", "price_online")
                              for s in ("N", "mean", "sd", "min", "p50", "max")})
# Stata: drop if price > 1000
us = us[~(us["price"] > 1000)].copy()
us["pd"] = us["price_online"] - us["price"]
ex6_1_pd = stats(us["pd"], "N", "mean", "sd", "min", "p50", "max")
ex6_1_counts = scalars(same=(us["pd"] == 0).sum(), higher_online=(us["pd"] > 0).sum(),
                       lower_online=(us["pd"] < 0).sum(), within1=us["pd"].between(-1, 1).sum())
print(ex6_1_pd.params, ex6_1_counts.params, sep="\n")
fig, ax = plt.subplots(1, 2, figsize=(9, 3))
ax[0].hist(us["pd"], bins=np.arange(-400, 405, 5))
ax[1].hist(us.loc[us["pd"].between(-5, 5, inclusive="neither"), "pd"], bins=np.arange(-5, 5.5, 0.5))
plt.show()

# %%
# Stata: ttest pd = 0
t = sp.ttest(us, "pd", mu=0)
print(t.summary())
ex6_1_ttest = scalars(mean=t.estimate, se=t.se, t=t.statistic, p=t.pvalue)
# Stata: by retailer: ttest pd = 0
rows = {}
for r, g in us.groupby("retailer"):
    tr = sp.ttest(g, "pd", mu=0)
    rows.update({f"mean_{r:g}": tr.estimate, f"t_{r:g}": tr.statistic, f"N_{r:g}": tr.n_obs})
ex6_1_ttest_retailer = scalars(**rows)
print(pd.Series(rows).unstack() if False else pd.Series(rows).round(3))

# %% [markdown]
# ## Case study 6.2 — The likelihood of a large loss on a stock portfolio

# %%
sp500 = read("SP500_2006_16_data.dta").sort_values("date").reset_index(drop=True)
# Stata: generate gap = date - date[_n-1] - 1
sp500["gap"] = sp500["date"].diff().dt.days - 1
ex6_2_gap = stats(sp500["gap"], "N", "mean", "sd", "p50", "max")
# Stata: count if gap > 3 -- the first day has no gap, and a missing value
# counts as larger than 3 in Stata, so it is in the count
ex6_2_gap3 = scalars(N=((sp500["gap"] > 3) | sp500["gap"].isna()).sum())
sp500["pct_return"] = sp500["value"].pct_change() * 100
ex6_2_return = stats(sp500["pct_return"], "N", "mean", "sd", "min", "p1", "p50", "p99", "max")
# Stata: generate loss_5 = 100*(pct_return < -5) (a missing return is no loss)
sp500["loss_5"] = 100.0 * (sp500["pct_return"] < -5)
ex6_2_loss = scalars(mean=sp500["loss_5"].mean(), sd=sp500["loss_5"].std(),
                     days=(sp500["loss_5"] == 100).sum())
# Stata: ttest loss_5 = 1
t = sp.ttest(sp500, "loss_5", mu=1)
print(t.summary())
ex6_2_ttest = scalars(mean=t.estimate, t=t.statistic, p=t.pvalue, p_lower=t.pvalue_less)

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
# # Project 3 — Measuring the effect of a sugar tax
#
# CORE Econ, *Doing Economics*, Empirical Project 3, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# Shelf prices of beverages in Berkeley stores before and after the 2015
# sugar-sweetened beverage tax (Silver et al. 2017). Part 3.1: store and
# product counts, cross-tabulations, average prices per ounce by tax status,
# store type and period and their changes, and t-tests of the price change
# in large supermarkets. Part 3.2: average prices in the Berkeley and
# non-Berkeley point-of-sale data.
#
# Original code for this chapter:
# [`empirical_project_3.ipynb`](original/empirical_project_3.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import ce_data
from cefit import Fit, gstat, scalars, series, test

data = pd.read_excel(ce_data.path("Dataset Project 3.xlsx"), sheet_name="Data")
# the third survey was in March 2016; the file labels it MAR2015
data.loc[data["time"] == "MAR2015", "time"] = "MAR2016"
data.head()

# %% [markdown]
# ## 3.1 Before-and-after comparisons
#
# Number of stores and products; observations by store type (1 large
# supermarket, 2 small supermarket, 3 pharmacy, 4 gas station) and period,
# and by beverage type and period (`sp.tab`).

# %%
sec3_1_counts = scalars(stores=data["store_id"].nunique(), products=data["product_id"].nunique())
tab_store = sp.tab(data, "store_type", "time", output="dataframe", test=False, margins=False)
tab_type = sp.tab(data, "type", "time", output="dataframe", test=False, margins=False)
sec3_1_tab_store = series(tab_store.to_numpy(), "n")
sec3_1_tab_type = series(tab_type.to_numpy(), "n")
tab_store

# %% [markdown]
# Keep a product–store pair only if it is observed in all three periods,
# and only standard (not supplemental) products; then the average price per
# ounce and the number of observations by tax status, store type and
# period.

# %%
nper = data.groupby(["product_id", "store_id"])["time"].transform("nunique")
data["period_test"] = nper == data["time"].nunique()
data_c = data.loc[data["period_test"] & (data["supp"] == 0)].copy()
keys = ["taxed", "store_type", "time"]
sec3_1_avg_price = gstat(data_c, "price_per_oz", keys, "mean")
sec3_1_n = gstat(data_c, "price_per_oz", keys, "count")
table_res = (data_c.groupby(keys)["price_per_oz"].mean().unstack("time"))
table_res["d1"] = table_res["JUN2015"] - table_res["DEC2014"]
table_res["d2"] = table_res["MAR2016"] - table_res["DEC2014"]
sec3_1_changes = Fit(pd.concat([table_res["d1"].reset_index(drop=True).rename(lambda j: f"d1_{j + 1}"),
                                table_res["d2"].reset_index(drop=True).rename(lambda j: f"d2_{j + 1}")]),
                     pd.Series(0.0, index=[f"d{k}_{j}" for k in (1, 2) for j in range(1, 9)]))
table_res

# %% [markdown]
# Large supermarkets: the price change from December 2014 to June 2015 of
# each taxed product–store pair, a paired t-test (June against December);
# the change of untaxed pairs against zero; and the taxed change against
# the untaxed change (two samples of different sizes, so pingouin, as the
# book uses it, applies Welch's unequal-variance test).

# %%
def wide(taxed: int) -> pd.DataFrame:
    sub = data_c.loc[(data_c["store_type"] == 1) & (data_c["taxed"] == taxed)]
    return sub.pivot(index=["store_id", "product_id"], columns="time", values="price_per_oz")


alt, alt_nt = wide(1), wide(0)
sec3_1_ttest_taxed = test(sp.ttest(alt, "JUN2015", other="DEC2014", paired=True))
alt_nt["d"] = alt_nt["JUN2015"] - alt_nt["DEC2014"]
sec3_1_ttest_untaxed = test(sp.ttest(alt_nt, "d", mu=0))
deltas = pd.concat([pd.DataFrame({"d": alt["JUN2015"] - alt["DEC2014"], "taxed": 1}),
                    alt_nt[["d"]].assign(taxed=0)], ignore_index=True)
sec3_1_ttest_diff = test(sp.ttest(deltas, "d", by="taxed", unequal=True, reverse=True))
sec3_1_ttest_taxed.params, sec3_1_ttest_untaxed.params, sec3_1_ttest_diff.params

# %% [markdown]
# ## 3.2 Point-of-sale prices
#
# Average price by year, month, location (Berkeley, non-Berkeley) and tax
# status, from the point-of-sale data (`public_use_weighted_prices.dta`).

# %%
posd = pd.read_stata(ce_data.path("public_use_weighted_prices.dta"))
sec3_2_pos_mean = gstat(posd, "price", ["year", "month", "location", "tax"], "mean")
posd.groupby(["year", "month", "location", "tax"])["price"].mean().head(8)

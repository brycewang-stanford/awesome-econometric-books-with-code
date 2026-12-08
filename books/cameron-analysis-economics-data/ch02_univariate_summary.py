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
# # Chapters 1–2 — Analysis of economics data; univariate data summary
#
# A. Colin Cameron, *Analysis of Economics Data: An Introduction to
# Econometrics* (2022), Chapters 1 and 2, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Summary
# statistics, frequency tables and kernel density estimates of annual
# earnings, US real GDP per capita, health expenditure categories, the
# fishing-mode data and monthly home sales. The Stata reference run is
# [`stata/ch02.do`](stata/ch02.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `summarize` | `sp.sumstats(d, vars, stats=["mean", "sd", "min", "max", "n"])` |
# | `summarize x, detail` | `sp.sumstats(d, ["x"], stats=[...], percentile_method="stata")` |
# | `tabulate x` | `sp.tab(d, "x", output="dataframe")` |
# | `kdensity x` / `kdensity x, bwidth(5000)` | `sp.kdensity(d, "x", kernel="epanechnikov", bandwidth=√5·h, grid=g)` |
#
# The numbers are those the book prints (Table 2.1: mean 41,412.69,
# median 36,000, standard deviation 25,527.05).
#
# **Not covered.** The figures (box plot, histograms, line charts, bar and
# pie charts) are not redrawn; the kernel densities behind Figure 2.5 are
# compared at a grid of 50 points.
#
# Original code for this chapter: [`aed_ch01.do`](original/stata/aed_ch01.do),
# [`aed_ch02.do`](original/stata/aed_ch02.do)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from aed_data import read
from aedfit import Fit, detail, scalars, summ, vec


def numeric(d):
    return [c for c in d.columns if pd.api.types.is_numeric_dtype(d[c]) and not pd.api.types.is_datetime64_any_dtype(d[c])]


# %% [markdown]
# ## Chapter 1: house prices
#
# `summarize` of the 29 house sales in Davis, California.

# %%
house = read("house")
sec1_1_house = summ(house, numeric(house))
print(sp.sumstats(house, numeric(house), stats=["n", "mean", "sd", "min", "max"]))

# %% [markdown]
# ## 2.1 Summary statistics: Table 2.1
#
# `summarize earnings, detail` for 171 full-time female workers aged 30.

# %%
earn = read("earnings")
sec2_1_summ = summ(earn, numeric(earn))
d = detail(earn, "earnings")
sec2_1_detail = scalars(**d)
print(pd.Series(d).round(3))

# %% [markdown]
# ## 2.2 Charts for numerical data: Table 2.2 and Figure 2.5
#
# Frequencies of earnings in ranges of $15,000 (`int(earnings/15000)`).

# %%
earn["earningsrange"] = np.floor(earn["earnings"] / 15000)
tab = sp.tab(earn, "earningsrange", output="dataframe")
print(tab)
sec2_2_tab = vec(tab.drop(index="Total")["Freq"].astype(float))

# %% [markdown]
# Kernel density estimates of earnings, Stata's default (Epanechnikov
# kernel on [−√5, √5], bandwidth 0.9 min(sd, IQR/1.349) n^(−1/5)) and with
# bandwidth 5,000. `sp.kdensity`'s `"epanechnikov"` kernel is Stata's
# `epan2` (support [−1, 1]); the same function as Stata's default kernel is
# `epan2` with the bandwidth multiplied by √5.

# %%
lo, hi = earn["earnings"].min(), earn["earnings"].max()
grid = lo + np.arange(50) * (hi - lo) / 49
k0 = sp.kdensity(earn, "earnings", kernel="epanechnikov", bw_method="stata", grid=grid)
sec2_2_bw = scalars(bw=k0.bandwidth)
kd = sp.kdensity(earn, "earnings", kernel="epanechnikov", bandwidth=np.sqrt(5) * k0.bandwidth, grid=grid)
k5 = sp.kdensity(earn, "earnings", kernel="epanechnikov", bandwidth=np.sqrt(5) * 5000, grid=grid)
sec2_2_kdens = scalars(**{f"d{j + 1}": v for j, v in enumerate(np.asarray(kd.density))})
sec2_2_kdens5000 = scalars(**{f"d{j + 1}": v for j, v in enumerate(np.asarray(k5.density))})
plt.plot(grid, kd.density, label=f"default bandwidth ({k0.bandwidth:,.0f})")
plt.plot(grid, k5.density, label="bandwidth 5,000")
plt.xlabel("Annual earnings (in dollars)"); plt.ylabel("Density"); plt.legend()
plt.show()

# %% [markdown]
# ## US real GDP per capita (Figure 2.6, Table 2.5)

# %%
gdp = read("realgdppc")
sec2_2_gdp = summ(gdp, numeric(gdp))
print(gdp[["gdp", "realgdp", "gdppc", "realgdppc", "gdpdef", "popthm", "year"]].iloc[[0, -1]])

# %% [markdown]
# ## 2.3 Charts by category: health expenditures (Table 2.3)

# %%
hc = read("healthcategories")
sec2_3_health = summ(hc, numeric(hc))
print(hc[["category", "expenditures"]])

# %% [markdown]
# ## 2.4 Categorical data: fishing mode (Table 2.4)

# %%
fish = read("fishing")
sec2_4_fishing = summ(fish, numeric(fish))
tab = sp.tab(fish, "mode", output="dataframe")
print(tab)
sec2_4_mode = vec(tab.drop(index="Total")["Freq"].astype(float))

# %% [markdown]
# ## 2.5 Data transformation: log earnings (Figure 2.10)

# %%
earn["lnearns"] = np.log(earn["earnings"])
sec2_5_lnearns = summ(earn, ["lnearns"])

# %% [markdown]
# ## 2.6 Time series: monthly existing home sales (Figure 2.11)

# %%
sales = read("monthlyhomesales")
sec2_6_sales = summ(sales, numeric(sales))
sales05 = sales[sales["year"] >= 2005]
sec2_6_sales05 = summ(sales05, numeric(sales05))
plt.plot(sales05["daten"], sales05["exsales"], label="exsales")
plt.plot(sales05["daten"], sales05["exsales_ma11"], label="11-month moving average")
plt.legend(); plt.show()

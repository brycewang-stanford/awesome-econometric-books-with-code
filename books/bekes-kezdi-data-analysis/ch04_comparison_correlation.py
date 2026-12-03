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
# # Chapter 4 — Comparison and Correlation
#
# Békés and Kézdi, *Data Analysis for Business, Economics, and Policy*,
# Chapter 4, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Case study *Management quality and firm size: describing patterns of
# association* (World Management Survey, Mexico 2013). The authors' code:
# [`ch04-wms-management-size.do`](original/ch04-management-firm-size/ch04-wms-management-size.do).
# Stata reference: [`stata/ch04.do`](stata/ch04.do).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read
from bkfit import bystats, cut_group, scalars, stats

# %% [markdown]
# ## The sample

# %%
# Stata: keep if country=="Mexico" & wave==2013 & emp_firm>=100 & emp_firm<=5000
wms = read("wms_da_textbook.dta")
wms = wms[(wms["country"] == "Mexico") & (wms["wave"] == 2013) & (wms["emp_firm"] >= 100)
          & (wms["emp_firm"] <= 5000)].copy()
ex4_1_n = scalars(N=len(wms))
# Stata: summarize emp_firm, d
ex4_1_emp = stats(wms["emp_firm"], "N", "mean", "sd", "min", "p1", "p5", "p10", "p25", "p50", "p75",
                  "p90", "p95", "p99", "max", "skewness", "kurtosis")
# Stata: tabstat management emp_firm, s(min max mean median sd n)
ex4_1_tabstat = scalars(**{f"{s}_{v}": stats(wms[v], s).params[s] for v in ("management", "emp_firm")
                           for s in ("min", "max", "mean", "p50", "sd", "N")})
print(sp.sumstats(wms, vars=["management", "emp_firm"], output="numeric"))

# %%
fig, ax = plt.subplots(1, 3, figsize=(12, 3))
ax[0].hist(wms["management"], bins=np.arange(1, 5.25, 0.25))
ax[1].hist(wms["emp_firm"], bins=np.arange(0, 5200, 200))
wms["lnemp"] = np.log(wms["emp_firm"])
ax[2].hist(wms["lnemp"], bins=np.arange(4, 8.75, 0.25))
plt.show()

# %% [markdown]
# ## Management quality by firm size bins

# %%
# Stata: generate emp3bins = 1 if emp_firm<200; 2 if 200-999; 3 if >=1000
wms["emp3bins"] = np.select([wms["emp_firm"] < 200, wms["emp_firm"] < 1000], [1, 2], 3)
ex4_2_emp3 = bystats(wms, "emp_firm", "emp3bins", "min", "max", "p50", "N")
# Stata: tabulate lean1 emp3bins, col nofre; tabulate perf2 emp3bins, col nofre
for item in ("lean1", "perf2"):
    print(pd.crosstab(wms[item], wms["emp3bins"], normalize="columns").round(3))
ex4_2_lean1 = scalars(**{f"s{r}_b{c}": v for (r, c), v in
                         pd.crosstab(wms["lean1"], wms["emp3bins"], normalize="columns").stack().items()})
ex4_2_perf2 = scalars(**{f"s{r}_b{c}": v for (r, c), v in
                         pd.crosstab(wms["perf2"], wms["emp3bins"], normalize="columns").stack().items()})

# %%
# Stata: egen emp10bins = cut(emp_firm), group(10)
wms["emp10bins"] = cut_group(wms["emp_firm"], 10)
ex4_2_emp10 = bystats(wms, "emp_firm", "emp10bins", "min", "max", "p50", "N")
# Stata: egen management_emp3bins = mean(management), by(emp3bins), and the same by emp10bins
ex4_2_mean3 = bystats(wms, "management", "emp3bins", "mean")
ex4_2_mean10 = bystats(wms, "management", "emp10bins", "mean")
m10 = wms.groupby("emp10bins")[["emp_firm", "management"]].agg({"emp_firm": "median", "management": "mean"})
fig, ax = plt.subplots(1, 2, figsize=(9, 3))
ax[0].scatter(m10["emp_firm"], m10["management"])
ax[1].scatter(wms["lnemp"], wms["management"], s=5)
plt.show()

# %% [markdown]
# ## Correlation, overall and within industries

# %%
# Stata: corr management emp_firm
corr = sp.pwcorr(wms, vars=["management", "emp_firm"], output="dataframe", stars=False, decimals=16)
ex4_3_corr = scalars(r=corr.loc["management", "emp_firm"])
print(ex4_3_corr.params)

# %%
sic = wms["sic"]
wms["industry_broad"] = np.select(
    [sic <= 21, sic.isin([22, 23, 31]), (sic >= 24) & (sic <= 27), (sic >= 28) & (sic <= 30),
     (sic >= 32) & (sic < 35), (sic >= 35) & (sic < 37), sic == 37,
     (sic >= 38) | sic.isna()],  # in Stata a missing sic is >= 38
    ["food_drinks_tobacco", "textile_apparel_leather_etc", "wood_furniture_paper", "chemicals_etc",
     "materials_metals", "electronics, equipment, machinery", "auto", "other"], default="")
# Stata: by industry_broad: corr management emp_firm
#        tabulate industry_broad, mis sum(management)
ind = wms.groupby("industry_broad")
ex4_3_corr_ind = scalars(**{
    f"r_{i}": sp.pwcorr(g, vars=["management", "emp_firm"], output="dataframe", stars=False,
                        decimals=16).loc["management", "emp_firm"]
    for i, (_, g) in enumerate(ind)})
ex4_3_mgmt_ind = bystats(wms, "management", "industry_broad", "mean", "sd", "N")
print(pd.DataFrame({"corr": [g["management"].corr(g["emp_firm"]) for _, g in ind],
                    "mean": ind["management"].mean(), "n": ind.size()}))

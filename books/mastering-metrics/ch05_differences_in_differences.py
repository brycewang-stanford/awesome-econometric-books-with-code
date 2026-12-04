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
# # Chapter 5 — Differences-in-Differences
#
# Joshua Angrist and Jörn-Steffen Pischke, *Mastering 'Metrics* (2014),
# Chapter 5, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI)
# from the book's official Stata code. The do-file
# [`stata/ch05.do`](stata/ch05.do) runs that code;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# The DD regressions carry state and year dummies and, in some columns,
# state-specific trends. The parity check compares the coefficients the book
# reports: the effect of legal drinking and of the beer tax.
#
# Original code for this chapter:
# [`master_banks.do`](original/Chapter-5-Fig-5-1-5-2-5-3/master_banks.do) and
# [`analysis.do`](original/Chapter-5-Tables-5-2-5-3/analysis.do)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import pandas as pd
import statspai as sp
from mm_data import read_data

# %% [markdown]
# ## Figures 5.1–5.3 — Bank failures in Mississippi, 1929–1934
#
# In 1930 the Atlanta Fed (6th district) lent freely to banks in trouble; the
# St. Louis Fed (8th district) did not (Richardson and Troost 2009). Stata
# (`master_banks.do`):
# ```stata
# keep if month == 7 & day == 1
# gen diff = bib8 - bib6
# gen bibc = bib6*(year==1929) + (bib8 - diff[2])*(year>=1930)
# ```
# `bib6` and `bib8` count the banks in business in each district on July 1.
# The counterfactual `bibc` moves the 6th district in parallel with the 8th
# after 1930: `diff[2]` is the gap in the second year, 1930.

# %%
banks = read_data("banks.csv")
banks = banks[(banks.month == 7) & (banks.day == 1)].sort_values("year").reset_index(drop=True)
banks["diff"] = banks.bib8 - banks.bib6
banks["bibc"] = banks.bib6 * (banks.year == 1929) + (banks.bib8 - banks["diff"][1]) * (banks.year >= 1930)
for _, row in banks.iterrows():
    for v in ["bib6", "bib8", "bibc"]:
        globals()[f"ex5_1_{v}_{int(row.year)}"] = row[v]
by_year = banks.set_index("year")
ex5_1_dd_1931 = by_year.loc[1931, "bib6"] - by_year.loc[1931, "bibc"]
print(by_year[["bib6", "bib8", "bibc"]])
print(f"DD estimate for 1931: {ex5_1_dd_1931:.0f} more banks in business in the 6th district")

plt.plot(by_year.index, by_year.bib8, "o-", color="black", label="8th district")
plt.plot(by_year.index, by_year.bib6, "o-", color="gray", label="6th district")
plt.plot(by_year.index[1:], by_year.bibc.iloc[1:], "o--", color="gray", label="counterfactual 6th")
plt.ylabel("Number of banks in business")
plt.legend()
plt.title("Figures 5.2 and 5.3")
plt.show()

# %% [markdown]
# ## Table 5.2 — Regression DD estimates of MLDA-induced deaths among 18–20-year-olds, 1970–1983
#
# States lowered their drinking age at different times; `legal` is the share
# of 18–20-year-olds allowed to drink. Stata (`analysis.do`):
# ```stata
# xi: reg mrate legal i.state i.year if year <= 1983 & agegr == 2 & dtype == `i', cluster(state)
# xi: reg mrate legal i.state*year i.year if ..., cluster(state)
# xi: reg mrate legal i.state i.year if ... [aw=pop], cluster(state)
# xi: reg mrate legal i.state*year i.year if ... [aw=pop], cluster(state)
# ```
# `i.state*year` adds a linear trend for each state. One trend is collinear
# with the year dummies; Stata and StatsPAI each drop one such column, which
# leaves `legal` unchanged.

# %%
deaths = read_data("deaths.dta")
causes = {1: "All deaths", 2: "Motor vehicle accidents", 3: "Suicide", 6: "All internal causes"}
fe = "C(state) + C(year)"
trends = "C(state) + C(state):year + C(year)"
table52, table53 = {}, {}
for i, cause in causes.items():
    df = deaths[(deaths.year <= 1983) & (deaths.agegr == 2) & (deaths.dtype == i)]
    specs = [sp.regress(f"mrate ~ legal + {fe}", data=df, cluster="state"),
             sp.regress(f"mrate ~ legal + {trends}", data=df, cluster="state"),
             sp.regress(f"mrate ~ legal + {fe}", data=df, cluster="state", weights="pop"),
             sp.regress(f"mrate ~ legal + {trends}", data=df, cluster="state", weights="pop")]
    for k, m in enumerate(specs, start=1):
        globals()[f"ex5_2_d{i}_{k}"] = m.params["legal"]
        globals()[f"ex5_2_d{i}_{k}_se"] = m.std_errors["legal"]
    globals()[f"ex5_2_d{i}_1_n"] = specs[0].nobs
    table52[cause] = [f"{m.params['legal']:.2f} ({m.std_errors['legal']:.2f})" for m in specs]

print(pd.DataFrame(table52, index=["(1) state, year", "(2) + state trends",
                                   "(3) weighted", "(4) weighted + trends"]).T)

# %% [markdown]
# Legal drinking raises the death rate of 18–20-year-olds by about 10 per
# 100,000, mostly through motor vehicle accidents.
#
# ## Table 5.3 — Regression DD estimates controlling for beer taxes
#
# ```stata
# xi: reg mrate legal beertax i.state i.year if ..., cluster(state)
# xi: reg mrate legal beertax i.state*year i.year if ..., cluster(state)
# ```
# The book's code writes `beertax`, but the variable is `beertaxa`: Stata
# accepts an unambiguous abbreviation of a variable name. A formula needs the
# full name.

# %%
for i, cause in causes.items():
    df = deaths[(deaths.year <= 1983) & (deaths.agegr == 2) & (deaths.dtype == i)]
    specs = [sp.regress(f"mrate ~ legal + beertaxa + {fe}", data=df, cluster="state"),
             sp.regress(f"mrate ~ legal + beertaxa + {trends}", data=df, cluster="state")]
    row = []
    for k, m in enumerate(specs, start=1):
        globals()[f"ex5_3_d{i}_{k}"] = m.params["legal"]
        globals()[f"ex5_3_d{i}_{k}_se"] = m.std_errors["legal"]
        globals()[f"ex5_3_d{i}_{k}_tax"] = m.params["beertaxa"]
        globals()[f"ex5_3_d{i}_{k}_tax_se"] = m.std_errors["beertaxa"]
        row += [f"{m.params['legal']:.2f} ({m.std_errors['legal']:.2f})",
                f"{m.params['beertaxa']:.2f} ({m.std_errors['beertaxa']:.2f})"]
    table53[cause] = row

print(pd.DataFrame(table53, index=["legal", "beer tax", "legal (trends)", "beer tax (trends)"]).T)

# %% [markdown]
# Controlling for beer taxes leaves the MLDA effect almost unchanged.

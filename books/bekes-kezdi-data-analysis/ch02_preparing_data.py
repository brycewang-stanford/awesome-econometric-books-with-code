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
# # Chapter 2 — Preparing Data for Analysis
#
# Békés and Kézdi, *Data Analysis for Business, Economics, and Policy*,
# Chapter 2, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Three case studies: *Finding a good deal among hotels* (data preparation),
# *Identifying successful football managers* and *Displaying immunization
# rates across countries*. The authors' code:
# [`ch02-hotels-data-prep.do`](original/ch02-hotels-data-prep/ch02-hotels-data-prep.do),
# [`ch02-football-manager-success.do`](original/ch02-football-manager-success/ch02-football-manager-success.do),
# [`ch02-immunization-crosscountry.do`](original/ch02-immunization-crosscountry/ch02-immunization-crosscountry.do).
# Stata reference: [`stata/ch02.do`](stata/ch02.do).
#
# The chapter is about data tables, not estimates: the numbers checked
# against Stata are the counts, frequencies and summaries the do-files print.

# %%
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read
from bkfit import counts, scalars

# %% [markdown]
# ## Case study 2.1 — Finding a good deal among hotels: data preparation
#
# The tidy Vienna hotels file: types of accommodation, then hotels only.

# %%
# Stata: use hotels-vienna, clear
#        keep hotel_id price accommodation_type distance stars rating rating_count
vienna = read("hotels-vienna.dta")[["hotel_id", "price", "accommodation_type", "distance",
                                     "stars", "rating", "rating_count"]]
# Stata: tabulate accommodation_type
print(sp.tab(vienna, "accommodation_type"))
ex2_1_types = counts(vienna["accommodation_type"])
# Stata: keep if accommodation_type == "Hotel"; count
hotels = vienna[vienna["accommodation_type"] == "Hotel"].sort_values("hotel_id")
ex2_1_nhotels = scalars(N=len(hotels))
print(hotels[["hotel_id", "price", "distance"]].head(3))

# %% [markdown]
# The raw booking data: distances are strings with units, the rating a
# string such as `4.4 /5`, the accommodation type carries a prefix, and some
# rows are exact duplicates.

# %%
# Stata: import delimited hotelbookingdata-vienna.csv
raw = read("hotelbookingdata-vienna.csv")
ex2_1_raw = scalars(N=len(raw))
df = raw.copy()
# Stata: destring center1distance, generate(distance) ignore(" miles")
# (ignore() drops each of the characters " ", "m", "i", "l", "e", "s")
df["distance"] = pd.to_numeric(df["center1distance"].str.replace("[ miles]", "", regex=True))
df["distance_alter"] = pd.to_numeric(df["center2distance"].str.replace("[ miles]", "", regex=True))
# Stata: split accommodationtype, p("@")
df["accommodation_type"] = df["accommodationtype"].str.split("@").str[1]
df = df.drop(columns="accommodationtype")
df["nnights"] = np.where(df["price_night"] == "price for 4 nights", 4, 1)
# Stata: generate rating = substr(guestreviewsrating, 1, strpos(guestreviewsrating, " ") - 1)
df["rating"] = pd.to_numeric(df["guestreviewsrating"].str.split(" ").str[0], errors="coerce")
# Stata: destring rating_reviewcount, gen(rating_count) force
df["rating_count"] = pd.to_numeric(df["rating_reviewcount"], errors="coerce")
df = df.rename(columns={"rating2_ta": "ratingta", "rating2_ta_reviewcount": "ratingta_count",
                        "addresscountryname": "country", "s_city": "city", "starrating": "stars"})
# Stata: tabulate stars
ex2_1_stars_raw = counts(df["stars"])
df.loc[df["stars"] == 0, "stars"] = np.nan
# Stata: drop if hotel_id == .
df = df[df["hotel_id"].notna()]
df = df.drop(columns=["center2distance", "center1distance", "price_night", "guestreviewsrating",
                      "rating_reviewcount"])
# Stata: duplicates report -- observations that are a surplus copy
dup_surplus = int(df.duplicated().sum())
print(df[df["hotel_id"].isin([22050, 22185])][["hotel_id", "accommodation_type", "price", "distance",
                                                 "stars", "rating", "rating_count"]])
# Stata: duplicates drop; drop if hotel_id == . | price == .
df = df.drop_duplicates()
n_dedup = len(df)
df = df[df["hotel_id"].notna() & df["price"].notna()]
ex2_1_clean = scalars(surplus=dup_surplus, N_dedup=n_dedup, N=len(df),
                      missing_rating_count=df["rating_count"].isna().sum())
print(ex2_1_clean.params)

# %%
# Stata: summarize (the numeric variables of the clean table)
num = ["hotel_id", "price", "distance", "distance_alter", "stars", "rating", "rating_count",
       "scarce_room", "offer", "year", "month", "weekend", "holiday",
       "nnights"]
summary = sp.sumstats(df, vars=num, stats=["n", "mean", "sd", "min", "max"], output="numeric")
print(summary)
ex2_1_summarize = scalars(**{f"{s}_{v}": summary.loc[v, k] for v in num
                             for s, k in (("N", "N"), ("mean", "Mean"), ("sd", "Std. Dev."),
                                          ("min", "Min"), ("max", "Max"))})

# %%
# Stata: generate misrating = rating_count == .
#        tabulate accommodation_type misrating, sum(price) mean
df["misrating"] = df["rating_count"].isna().astype(int)
cell = df.groupby(["accommodation_type", "misrating"])["price"].agg(["mean", "size"])
print(cell)
ex2_1_misrating = scalars(**{f"{a}_{m}_{s}": cell.loc[(a, m), s]
                             for a, m in cell.index for s in ("size", "mean")})
print(df[(df["misrating"] == 1) & (df["accommodation_type"] == "Hotel")]
      [["hotel_id", "accommodation_type", "price", "distance", "stars", "rating", "rating_count"]])

# %% [markdown]
# ## Case study 2.2 — Identifying successful football managers

# %%
# Stata: use epl_games; keep if season == 2016
games = read("epl_games.dta")
teams_games = read("epl_teams_games.dta")
managers = read("football_managers.dta")
ex2_2_tables = scalars(games=len(games), games_2016=(games["season"] == 2016).sum(),
                       team_games=len(teams_games), team_games_2016=(teams_games["season"] == 2016).sum(),
                       managers=len(managers))

# %%
# Stata: use football-managers-workfile
#        bysort team manager_id: egen manager_games = count(_n)
#        bysort team manager_id: egen manager_points = sum(points)
#        collapse (mean) manager_games manager_points manager_win_ratio, by(manager_name team)
wf = read("football_managers_workfile.dta")
g = wf.groupby(["team", "manager_id"])["points"]
wf["manager_games"] = g.transform("size")
wf["manager_points"] = g.transform("sum")
wf["manager_win_ratio"] = wf["manager_points"] / wf["manager_games"]
mgr = (wf.groupby(["manager_name", "team"])[["manager_games", "manager_points", "manager_win_ratio"]]
       .mean().reset_index()
       # Stata: gsort -manager_win_ratio manager_games (ties broken by games)
       .sort_values(["manager_win_ratio", "manager_games"], ascending=[False, True]))
top = mgr[mgr["manager_win_ratio"] >= 2]
print(top)
ex2_2_top = scalars(N_pairs=len(mgr), N_top=len(top),
                    **{f"ratio{i + 1}": r for i, r in enumerate(top["manager_win_ratio"])},
                    **{f"games{i + 1}": r for i, r in enumerate(top["manager_games"])})

# %% [markdown]
# ## Case study 2.3 — Displaying immunization rates across countries
#
# The same panel in long and wide format.

# %%
# Stata: keep if imm != . & year >= 2015 & inlist(countryname, "Pakistan", "India")
imm = read("worldbank-immunization-panel.dta")[["countryname", "year", "imm", "gdppc"]]
imm = imm[imm["imm"].notna() & (imm["year"] >= 2015)
          & imm["countryname"].isin(["Pakistan", "India"])].sort_values(["countryname", "year"])
print(imm)
# Stata: reshape wide imm gdppc, i(countryname) j(year)
wide = sp.reshape(imm, "wide", stubs=["imm", "gdppc"], id="countryname", j="year")
wide = wide[["countryname"] + [c for c in wide.columns if c.startswith("imm")]
            + [c for c in wide.columns if c.startswith("gdppc")]]
print(wide)
ex2_3_wide = scalars(**{f"{c}_{r.countryname}": getattr(r, c) for r in wide.itertuples()
                        for c in wide.columns[1:]})

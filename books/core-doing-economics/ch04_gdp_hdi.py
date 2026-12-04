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
# # Project 4 — Measuring wellbeing
#
# CORE Econ, *Doing Economics*, Empirical Project 4, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# Part 4.1: GDP components from the UN national accounts (constant 2015
# US$): how many countries have the longest series, and the shares of
# capital formation, final consumption and net exports in 2015 for nine
# countries. Part 4.2: the Human Development Index recomputed from its
# components (UNDP 2020 Statistical Annex, Table 1), and an alternative
# index built from World Bank indicators for 2018, with its ranking compared
# to the HDI's.
#
# Original code for this chapter:
# [`empirical_project_4.ipynb`](original/empirical_project_4.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import ce_data
from cefit import Fit, scalars, series

df = pd.read_excel(ce_data.path("Download-GDPconstant-USD-all.xlsx"), skiprows=2)
ids = ["Area/CountryID", "Area/Country", "IndicatorName"]
df_long = df.melt(id_vars=ids, var_name="year")
df_long.head()

# %% [markdown]
# ## 4.1 GDP and its components
#
# Years with final consumption expenditure per country, and the number of
# countries that have the most years.

# %%
cons = df_long.loc[df_long["IndicatorName"] == "Final consumption expenditure"]
years = cons.groupby("Area/Country")["value"].count()
sec4_1_full_years = scalars(max_years=years.max(), countries=(years == years.max()).sum())
sec4_1_full_years.params

# %% [markdown]
# Capital formation, final consumption expenditure and net exports as shares
# of their sum, in 2015, for nine countries (in alphabetical order).

# %%
short = {"Final consumption expenditure": "final_expenditure",
         "Gross capital formation": "capital",
         "Imports of goods and services": "imports",
         "Exports of goods and services": "exports"}
sub = df_long.loc[df_long["IndicatorName"].isin(short) & (df_long["year"] == 2015)].copy()
sub["IndicatorName"] = sub["IndicatorName"].map(short)
tab = sub.pivot(index="Area/Country", columns="IndicatorName", values="value")
tab["net_exports"] = tab["exports"] - tab["imports"]
cols = ["capital", "final_expenditure", "net_exports"]
countries = ["Albania", "Brazil", "China", "Germany", "India", "Japan",
             "Russian Federation", "Ukraine", "United States"]
props = tab.loc[countries, cols].div(tab.loc[countries, cols].sum(axis=1), axis=0)
sec4_1_props_2015 = series(props.to_numpy(), "p")
(100 * props).round(1)

# %% [markdown]
# ## 4.2 The Human Development Index
#
# Read Table 1 of the 2020 Statistical Annex (HDI rank, country, HDI, life
# expectancy, expected and mean years of schooling, GNI per capita, GNI rank
# minus HDI rank, 2018 HDI rank), keep the countries ranked in both years,
# and recompute the index: expected schooling capped at 18 years; health
# index (life expectancy − 20)/65; education index the mean of expected
# schooling/18 and mean schooling/15; income index
# (ln GNI − ln 100)/(ln 75000 − ln 100); the HDI their geometric mean.

# %%
raw = pd.read_excel(ce_data.path("2020_Statistical_Annex_Table_1.xlsx"), header=None)
names = {0: "hdi_rank", 1: "country", 2: "hdi", 4: "life_exp", 6: "exp_yrs_school",
         8: "mean_yrs_school", 10: "gni_capita", 12: "gni_hdi_rank", 14: "hdi_rank_2018"}
df_hdr = raw.loc[8:, list(names)].rename(columns=names)
num = [c for c in names.values() if c != "country"]
df_hdr[num] = df_hdr[num].apply(pd.to_numeric, errors="coerce")
df_hdr = df_hdr.dropna(subset=["hdi_rank", "hdi_rank_2018"]).reset_index(drop=True)
df_hdr.loc[df_hdr["exp_yrs_school"] > 18, "exp_yrs_school"] = 18
df_hdr["i_health"] = (df_hdr["life_exp"] - 20) / (85 - 20)
df_hdr["i_education"] = (df_hdr["exp_yrs_school"] / 18 + df_hdr["mean_yrs_school"] / 15) / 2
df_hdr["i_income"] = (np.log(df_hdr["gni_capita"]) - np.log(100)) / (np.log(75000) - np.log(100))
df_hdr["hdi_calc"] = np.power(df_hdr["i_health"] * df_hdr["i_education"] * df_hdr["i_income"], 1 / 3)
sec4_2_hdi_calc = series(df_hdr["hdi_calc"], "h")
gap = (df_hdr["hdi_calc"] - df_hdr["hdi"]).abs()
sec4_2_hdi_gap = scalars(N=len(df_hdr), max_abs_gap=gap.max(), mean_hdi_calc=df_hdr["hdi_calc"].mean())
df_hdr[["country", "hdi", "hdi_calc"]].head()

# %% [markdown]
# An alternative index from World Bank indicators for 2018: each indicator
# min–max scaled across countries; education the mean of the scaled adult
# literacy, tertiary enrolment and trained-teacher shares; health one minus
# the mean of the scaled stunting and male and female adult mortality;
# income the scaled GNI per capita; the index their geometric mean.

# %%
wb = pd.read_csv(ce_data.path("world_bank_data.csv")).dropna(subset=["Country Code"])
codes = {"SE.TER.ENRR": "enrollment", "SE.PRM.TCAQ.ZS": "trained_teachers",
         "SE.ADT.LITR.ZS": "literacy", "SP.DYN.AMRT.MA": "mortality_m",
         "SP.DYN.AMRT.FE": "mortality_f", "SH.STA.STNT.ZS": "stunting",
         "NY.GNP.PCAP.KD": "income"}
wb = wb[["Country Name", "Country Code", "Series Code", "2018 [YR2018]"]].copy()
wb["value"] = pd.to_numeric(wb["2018 [YR2018]"], errors="coerce")
wb["indicator"] = wb["Series Code"].map(codes)
mm = wb.groupby("indicator")["value"]
wb["index"] = (wb["value"] - mm.transform("min")) / (mm.transform("max") - mm.transform("min"))
w = wb.pivot(index=["Country Code", "Country Name"], columns="indicator", values="index")
w["educ_index"] = w[["enrollment", "literacy", "trained_teachers"]].mean(axis=1)
w["health_index"] = 1 - w[["mortality_f", "mortality_m", "stunting"]].mean(axis=1)
w["income_index"] = w["income"]
w["hdi_own"] = np.power(w["educ_index"] * w["health_index"] * w["income_index"], 1 / 3)
w = w.dropna(subset=["hdi_own"]).reset_index()
sec4_2_hdi_own = series(w.sort_values("Country Code")["hdi_own"], "h")

# %% [markdown]
# Countries whose World Bank and UNDP names agree: rank the new index (1 the
# highest) and compare with the 2018 HDI rank.

# %%
merged = w.rename(columns={"Country Name": "country"}).merge(
    df_hdr[["country", "hdi", "hdi_rank_2018"]], on="country", how="inner")
merged["hdi_own_rank"] = merged["hdi_own"].rank(ascending=False).astype(int)
merged["rank_diff"] = merged["hdi_rank_2018"] - merged["hdi_own_rank"]
merged = merged.sort_values("Country Code")
sec4_2_rank_diff = series(merged["rank_diff"], "d")
r = sp.pwcorr(merged, ["hdi_own", "hdi"], output="dataframe")
sec4_2_corr = scalars(N=len(merged), r=r.loc["hdi_own", "hdi"])
merged.sort_values("rank_diff")[["country", "hdi_rank_2018", "hdi_own_rank", "rank_diff"]].head()

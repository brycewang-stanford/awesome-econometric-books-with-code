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
# # Project 8 — Measuring the non-monetary cost of unemployment
#
# CORE Econ, *Doing Economics*, Empirical Project 8, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch08.do`](stata/ch08.do).
#
# Four waves of the European Values Study (1981–2010). Part 8.1: recode the
# answers, drop incomplete responses as the book does, build a work-ethic
# score and each respondent's income percentile in waves 3 and 4. Part 8.2:
# for wave 4, employment shares by country, means and standard deviations
# by gender, average life satisfaction by wave and country, a correlation
# matrix, the life-satisfaction gaps between the employed and the
# unemployed or retired and their correlation with work ethic, standard
# errors of those gaps, and a t-test for Turkey.
#
# Original code for this chapter:
# [`empirical_project_8.ipynb`](original/empirical_project_8.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import ce_data
from cefit import Fit, gstat, scalars, series, test

f = ce_data.path("doing-economics-datafile-working-in-excel-project-8.xlsx")
data = pd.concat([pd.read_excel(f, sheet_name=f"Wave {i}") for i in range(1, 5)],
                 ignore_index=True)
data = data.replace(".a", np.nan)
data.head()

# %% [markdown]
# ## 8.1 Cleaning the data
#
# Life satisfaction 1–10 ("Dissatisfied" is 1, "Satisfied" 10); number of
# children ("No children" is 0); the five work questions on a 1–5 agreement
# scale; health 1–5; the education level's ISCED digit.

# %%
agree = {"Strongly disagree": 1, "Disagree": 2, "Neither agree nor disagree": 3,
         "Agree": 4, "Strongly agree": 5}
work = ["C036", "C037", "C038", "C039", "C041"]
data["A170"] = pd.to_numeric(data["A170"].replace({"Satisfied": 10, "Dissatisfied": 1}))
data["X011_01"] = pd.to_numeric(data["X011_01"].replace({"No children": 0}))
data[work] = data[work].replace(agree).apply(pd.to_numeric)
data["A009"] = pd.to_numeric(data["A009"].replace(
    {"Very poor": 1, "Poor": 2, "Fair": 3, "Good": 4, "Very good": 5}))
data["X025A_num"] = pd.to_numeric(data["X025A"].str.split(" : ").str[0])
data["X003"] = pd.to_numeric(data["X003"])
data["X047D"] = pd.to_numeric(data["X047D"])

# %% [markdown]
# Drop respondents missing age, life satisfaction, employment, marital
# status or sex; in waves 3 and 4 those missing a work question or income;
# in wave 4 those missing the number of children or education; in waves 1,
# 2 and 4 those missing health. The work-ethic score is the mean of the five
# work questions. The income percentile is the empirical CDF of income
# within wave 3 and within wave 4, times 100, rounded to one decimal (NumPy
# rounds halves to even).

# %%
data = data.dropna(subset=["X003", "A170", "X028", "X007", "X001"])
w = data["S002EVS"]
data = data.loc[data[work + ["X047D"]].notna().all(axis=1) | w.isin(["1981-1984", "1990-1993"])]
w = data["S002EVS"]
data = data.loc[data[["X011_01", "X025A"]].notna().all(axis=1) | (w != "2008-2010")]
w = data["S002EVS"]
data = data.loc[data["A009"].notna() | (w == "1999-2001")]
data["work_ethic"] = data[work].mean(axis=1)
cond = data["S002EVS"].isin(["1999-2001", "2008-2010"]) & data["X047D"].notna()


def ecdf_pct(x: pd.Series) -> pd.Series:
    F = sp.ecdf(x)  # one row per distinct value: value, ecdf
    pos = np.searchsorted(F["value"].to_numpy(), x.to_numpy(), side="right") - 1
    return pd.Series(np.round(F["ecdf"].to_numpy()[pos] * 100, 1), index=x.index)


data["inc_percentile"] = np.nan
data.loc[cond, "inc_percentile"] = data.loc[cond].groupby("S002EVS")["X047D"].transform(ecdf_pct)
sec8_1_sample = gstat(data, "A170", "S002EVS", "count", "n")
sec8_1_sample.params

# %% [markdown]
# ## 8.2 Wave 4 (2008–2010)
#
# Employment shares (%) within each country: every country–status cell
# with at least one respondent, sorted by country and status.

# %%
w4 = data.loc[data["S002EVS"] == "2008-2010"].copy()
cnt = w4.groupby(["S003", "X028"]).size()
share = 100 * cnt / cnt.groupby(level="S003").transform("sum")
sec8_2_employment = series(share, "s")
share.unstack().round(2).head()

# %% [markdown]
# Mean and standard deviation, by sex (female, male), of health, life
# satisfaction, work ethic, age, education and number of children.

# %%
vars6 = ["A009", "A170", "work_ethic", "X003", "X025A_num", "X011_01"]
parts = [gstat(w4, v, "X001", s, f"{s}_{v}_") for v in vars6 for s in ("mean", "std")]
sec8_2_by_gender = Fit(pd.concat([p.params for p in parts]), pd.concat([p.std_errors for p in parts]))
w4.groupby("X001")[vars6].agg(["mean", "std"]).round(2)

# %% [markdown]
# Average life satisfaction by wave and country (all four waves).

# %%
sec8_2_lifesat = gstat(data, "A170", ["S002EVS", "S003"], "mean")
data.groupby(["S002EVS", "S003"])["A170"].mean().unstack(0).dropna().round(2).head()

# %% [markdown]
# Pairwise correlations (`sp.pwcorr`) in wave 4 of age, education,
# employment (1 full time, 0 unemployed, missing otherwise), gender (0 male,
# 1 female), health, income, children, income percentile, life satisfaction
# and work ethic.

# %%
w4["gender"] = np.where(w4["X001"] == "Male", 0, 1)
w4["employment"] = np.where(w4["X028"] == "Full time", 1.0,
                            np.where(w4["X028"] == "Unemployed", 0.0, np.nan))
cvars = ["X003", "X025A_num", "employment", "gender", "A009", "X047D", "X011_01",
         "inc_percentile", "A170", "work_ethic"]
corr = sp.pwcorr(w4, cvars, output="dataframe")
sec8_2_corr = series(corr.to_numpy(), "r")
corr.loc[:, ["A170", "work_ethic"]].round(3)

# %% [markdown]
# Life satisfaction of the full-time employed minus that of the unemployed
# (D1) and of the retired (D2), by country, and their correlation across
# countries with the country's average work ethic.

# %%
emp = w4.loc[w4["X028"].isin(["Full time", "Retired", "Unemployed"])]
means = emp.groupby(["S003", "X028"])["A170"].mean().unstack()
means["D1"] = means["Full time"] - means["Unemployed"]
means["D2"] = means["Full time"] - means["Retired"]
sec8_2_D1 = series(means["D1"].dropna(), "d")
sec8_2_D2 = series(means["D2"].dropna(), "d")
comb = means[["D1", "D2"]].join(w4.groupby("S003")["work_ethic"].mean(), how="inner")
cc = sp.pwcorr(comb, ["D1", "D2", "work_ethic"], output="dataframe")
sec8_2_corr_ethic = scalars(D1=cc.loc["D1", "work_ethic"], D2=cc.loc["D2", "work_ethic"])
cc.loc[["D1", "D2"], ["work_ethic"]]

# %% [markdown]
# Standard errors of mean life satisfaction (sd/√n) by employment status in
# Great Britain, Spain and Turkey, and of the differences D1 and D2 (the
# square root of the sum of the two squared standard errors).

# %%
three = emp.loc[emp["S003"].isin(["Turkey", "Spain", "Great Britain"])]
se = three.groupby(["S003", "X028"])["A170"].agg(lambda x: x.std() / np.sqrt(x.count())).unstack()
se["D1_SE"] = np.sqrt(se["Full time"] ** 2 + se["Unemployed"] ** 2)
se["D2_SE"] = np.sqrt(se["Full time"] ** 2 + se["Retired"] ** 2)
sec8_2_se = series(se.to_numpy(), "se")
se.round(3)

# %% [markdown]
# Turkey: life satisfaction of the full-time employed against the
# unemployed, Welch's t-test (the groups differ in size, so pingouin, as the
# book uses it, applies the unequal-variance test).

# %%
tk = w4.loc[(w4["S003"] == "Turkey") & w4["X028"].isin(["Full time", "Unemployed"])].copy()
tk["unemployed"] = (tk["X028"] == "Unemployed").astype(int)
sec8_2_ttest_turkey = test(sp.ttest(tk, "A170", by="unemployed", unequal=True))
sec8_2_ttest_turkey.params

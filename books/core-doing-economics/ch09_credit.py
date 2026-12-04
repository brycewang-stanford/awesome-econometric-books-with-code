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
# # Project 9 — Credit-excluded households in a developing country
#
# CORE Econ, *Doing Economics*, Empirical Project 9, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch09.do`](stata/ch09.do).
#
# The Ethiopia Socioeconomic Survey (2013–2014), households and their
# loans. Part 9.1: who applies for credit, who is refused and who is
# discouraged from applying; characteristics of successful and denied
# applicants and t-tests of the differences. Part 9.2: the terms of the
# loans households got — length, interest rate and lender.
#
# Original code for this chapter:
# [`empirical_project_9.ipynb`](original/empirical_project_9.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import ce_data
from cefit import Fit, gstat, scalars, series, test

f = ce_data.path("doing-economics-working-in-excel-project-9-datafile.xlsx")
all_hh = pd.read_excel(f, sheet_name="All households")
got_l = pd.read_excel(f, sheet_name="Got loan")
all_hh.head()

# %% [markdown]
# ## 9.1 Households and credit
#
# Share of rural, small-town and large-town households in each region (row
# proportions of `sp.tab`), the share of households headed by a woman, and
# the cross-tabulation of applying for a loan against being refused.

# %%
ct = sp.tab(all_hh, "region", "rural", output="dataframe", test=False, margins=False)
sec9_1_region_rural = series(ct.div(ct.sum(axis=1), axis=0).to_numpy(), "p")
sec9_1_gender = series(all_hh["gender"].value_counts(normalize=True).sort_index(), "p")
ct2 = sp.tab(all_hh, "did_not_apply", "loan_rejected", output="dataframe", test=False, margins=False)
sec9_1_apply_reject = series(ct2.to_numpy(), "n")
ct2

# %% [markdown]
# Drop the households that did not apply but report being refused. A
# household is "successful" if it applied and was not refused, "denied" if
# it applied and was refused, and "not applied" otherwise; "discouraged" if
# either reason for not applying is "Believe Would Be Refused"; "credit
# constrained" if either reason is anything but "Have Adequate Farm" or
# "Other (Specify)".

# %%
hh = all_hh.loc[~((all_hh["loan_rejected"] == "Yes") & (all_hh["did_not_apply"] == "Did not apply"))].copy()
hh["hh_status"] = "not applied"
hh.loc[(hh["did_not_apply"] == "Applied") & (hh["loan_rejected"] == "No"), "hh_status"] = "successful"
hh.loc[(hh["did_not_apply"] == "Applied") & (hh["loan_rejected"] == "Yes"), "hh_status"] = "denied"
reasons = [r for r in hh["reason_not_apply1"].dropna().unique()
           if r not in ("Have Adequate Farm", "Other (Specify)")]
r1, r2 = hh["reason_not_apply1"], hh["reason_not_apply2"]
hh["discouraged"] = ((r1 == "Believe Would Be Refused") | (r2 == "Believe Would Be Refused")).astype(int)
hh["constrained"] = (r1.isin(reasons) | r2.isin(reasons)).astype(int)
status_n = hh["hh_status"].value_counts().sort_index()
sec9_1_status = scalars(N=len(hh), denied=status_n["denied"], not_applied=status_n["not applied"],
                        successful=status_n["successful"], discouraged=hh["discouraged"].sum(),
                        constrained=hh["constrained"].sum(),
                        both=(hh["discouraged"] & hh["constrained"]).sum())
sec9_1_status.params

# %% [markdown]
# Mean household size and education by status (denied, not applied,
# successful); households by location and status; mean household size and
# working-age adults by status and location.

# %%
parts = [gstat(hh, v, "hh_status", "mean", f"{v}_") for v in ["hhsize", "max_education"]]
parts += [gstat(hh, v, ["hh_status", "rural"], "mean", f"{v}_sr_") for v in ["hhsize", "working_age_adults"]]
sec9_1_means = Fit(pd.concat([p.params for p in parts]), pd.concat([p.std_errors for p in parts]))
sec9_1_rural_status = series(sp.tab(hh, "rural", "hh_status", output="dataframe", test=False,
                                    margins=False).to_numpy(), "n")
hh.groupby(["hh_status", "rural"])[["hhsize", "working_age_adults"]].mean().round(2)

# %% [markdown]
# Successful against denied applicants: the difference in means of six
# characteristics with Welch's t-test (the two groups differ in size, so
# pingouin, as the book uses it, applies the unequal-variance test).

# %%
app = hh.loc[hh["hh_status"].isin(["successful", "denied"])].copy()
app["denied"] = (app["hh_status"] == "denied").astype(int)
sel_var = ["age", "max_education", "number_assets", "hhsize", "young_children", "working_age_adults"]
for v in sel_var:
    globals()[f"sec9_1_ttest_{v}"] = test(sp.ttest(app, v, by="denied", unequal=True))
pd.DataFrame({v: globals()[f"sec9_1_ttest_{v}"].params for v in sel_var}).T.round(3)

# %% [markdown]
# ## 9.2 Loan terms
#
# Loan start and end dates from month and year (years below 500 are
# errors; the month "Pagume", the 13th month of the Ethiopian calendar, is
# read as September), loan length in days (its absolute value where the end
# precedes the start), and long-term loans (more than 365 days).

# %%
g = got_l.copy()
bad = (g["loan_startyear"] < 500) | (g["loan_endyear"] < 500)
g.loc[bad, ["loan_startyear", "loan_endyear"]] = np.nan
g.loc[g["loan_endmonth"] == "Pagume", "loan_endmonth"] = "September"


def to_date(month, year):
    s = month.fillna("missing") + "-" + year.astype("Int64").astype("string").fillna("missing")
    return pd.to_datetime(s, format="%B-%Y", errors="coerce")


g["length"] = (to_date(g["loan_endmonth"], g["loan_endyear"])
               - to_date(g["loan_startmonth"], g["loan_startyear"])).dt.days.abs()
g["long_term"] = np.where(g["length"] > 365, 1.0, np.where(g["length"] < 365, 0.0, np.nan))
sec9_2_length = scalars(N=g["length"].count(), mean=g["length"].mean(),
                        long=(g["long_term"] == 1).sum(), short=(g["long_term"] == 0).sum())
sec9_2_length.params

# %% [markdown]
# The interest rate (interest over amount): its summary statistics, the
# share of loans at zero, then — dropping rates of 200 or more — its mean,
# standard deviation, minimum, maximum, median and count by loan term.

# %%
g["interest_rate"] = g["loan_interest"] / g["loan_amount"]
s = sp.sumstats(g, vars=["interest_rate"], stats=["n", "mean", "sd", "min", "p25", "median", "p75", "max"],
                output="numeric", percentile_method="linear").loc["interest_rate"]
sec9_2_rate = scalars(count=s["N"], mean=s["Mean"], std=s["Std. Dev."], min=s["Min"], q25=s["P25"],
                      q50=s["Median"], q75=s["P75"], max=s["Max"],
                      pct_zero=100 * (g["interest_rate"] == 0).sum() / g["interest_rate"].count())
g = g.loc[g["interest_rate"] < 200]
parts = [gstat(g, "interest_rate", "long_term", st, f"{st}_")
         for st in ["mean", "std", "min", "max", "median", "count"]]
sec9_2_rate_by_term = Fit(pd.concat([p.params for p in parts]), pd.concat([p.std_errors for p in parts]))
g.groupby("long_term")["interest_rate"].agg(["mean", "std", "min", "max", "median", "count"]).round(2)

# %% [markdown]
# Correlations of the interest rate with household characteristics
# (`sp.pwcorr`, pairwise).

# %%
cr = sp.pwcorr(g, sel_var + ["interest_rate"], output="dataframe")
sec9_2_corr = series(cr["interest_rate"], "r")
cr["interest_rate"].round(4)

# %% [markdown]
# By lender and location: the share of each lender within each location
# (column proportions), and the mean loan length (days), the share of loans
# at zero interest and the share of borrowers headed by a woman. The book
# keeps a "missing lender" group in the last three tables and truncates
# mean lengths to whole days; here groups with no lender are left out and
# lengths are not truncated.

# %%
ct = sp.tab(g, "borrowed_from", "rural", output="dataframe", test=False, margins=False)
sec9_2_lender_share = series(ct.div(ct.sum(axis=0), axis=1).to_numpy(), "p")
g["zero"] = (g["interest_rate"] == 0).astype(float)
g["female"] = (g["gender"] == "Female").astype(float)
sec9_2_lender_length = gstat(g, "length", ["borrowed_from", "rural"], "mean")
sec9_2_lender_zero = gstat(g, "zero", ["borrowed_from", "rural"], "mean")
sec9_2_lender_female = gstat(g, "female", ["borrowed_from", "rural"], "mean")
g.groupby(["borrowed_from", "rural"])[["length", "zero", "female"]].mean().round(2).head()

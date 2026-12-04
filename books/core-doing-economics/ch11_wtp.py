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
# # Project 11 — Measuring willingness to pay for climate change mitigation
#
# CORE Econ, *Doing Economics*, Empirical Project 11, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch11.do`](stata/ch11.do).
#
# A German survey (Uehleke 2016) asking willingness to pay for climate
# policy in two formats: a referendum on a stated cost, or a payment ladder.
# Part 11.1: attitude scales from survey items, their internal consistency
# (Cronbach's alpha), and balance between the two formats. Part 11.2:
# willingness to pay from the payment ladder, its correlates, the share
# voting yes at each cost, and a t-test comparing the two formats.
#
# StatsPAI has no Cronbach's alpha; it is computed here from its formula,
# k/(k − 1) × (1 − sum of item variances / variance of the sum).
#
# Original code for this chapter:
# [`empirical_project_11.ipynb`](original/empirical_project_11.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import ce_data
from cefit import Fit, gstat, scalars, series, test

wtp = pd.read_excel(ce_data.path("doing-economics-datafile-working-in-excel-project-11.xlsx"),
                    sheet_name="Data")
wtp.head(3)

# %% [markdown]
# ## 11.1 Attitude scales
#
# Reverse the 1–5 scale of `cog_2`, `cog_5`, `scepticism_6` and
# `scepticism_7`; convert the payment-ladder categories 1–14 to euros; the
# three scales are item means.

# %%
for col in ["cog_2", "cog_5", "scepticism_6", "scepticism_7"]:
    wtp[col] = 6 - wtp[col]
euros = dict(zip(range(1, 15), [48, 72, 84, 108, 156, 192, 252, 324, 432, 540, 720, 960, 1200, 1440]))
wtp["WTP_plmin_euro"] = wtp["WTP_plmin"].map(euros)
wtp["WTP_plmax_euro"] = wtp["WTP_plmax"].map(euros)
scales = {"climate": ["scepticism_2", "scepticism_6", "scepticism_7"],
          "gov_intervention": ["cog_1", "cog_2", "cog_3", "cog_4", "cog_5", "cog_6"],
          "pro_environment": ["PN_1", "PN_2", "PN_3", "PN_4", "PN_6", "PN_7"]}
for name, items in scales.items():
    wtp[name] = wtp[items].mean(axis=1)

# %% [markdown]
# Correlations among each scale's items (`sp.pwcorr`) and Cronbach's alpha.

# %%
def cronbach(items: pd.DataFrame) -> float:
    k = items.shape[1]
    return k / (k - 1) * (1 - items.var().sum() / items.sum(axis=1).var())


for name, items in scales.items():
    globals()[f"sec11_1_corr_{name}"] = series(sp.pwcorr(wtp, items, output="dataframe").to_numpy(), "r")
sec11_1_alpha = scalars(**{name: cronbach(wtp[items]) for name, items in scales.items()})
sec11_1_alpha.params

# %% [markdown]
# Balance: the distribution of sex, age, number of children, household
# income, membership of an environmental organisation and education within
# each format (column shares of `sp.tab`), and the mean, standard
# deviation, minimum and maximum of each scale by format (ladder, ref).

# %%
for var in ["sex", "age", "kids_nr", "hhnetinc", "member", "education"]:
    ct = sp.tab(wtp, var, "abst_format", output="dataframe", test=False, margins=False)
    globals()[f"sec11_1_balance_{var}"] = series(ct.div(ct.sum(axis=0), axis=1).to_numpy(), "p")
parts = [gstat(wtp, v, "abst_format", st, f"{st}_{v}_") for v in scales
         for st in ["mean", "std", "min", "max"]]
sec11_1_scales = Fit(pd.concat([p.params for p in parts]), pd.concat([p.std_errors for p in parts]))
wtp.groupby("abst_format")[list(scales)].agg(["mean", "std", "min", "max"]).round(2)

# %% [markdown]
# ## 11.2 Willingness to pay
#
# Average WTP is the mean of the ladder's minimum and maximum; its mean and
# median, and its correlation with education, gender (1 male), and the
# three scales.

# %%
wtp["wtp_average"] = wtp[["WTP_plmin_euro", "WTP_plmax_euro"]].mean(axis=1)
wtp["gender"] = np.where(wtp["sex"] == "female", 0, 1)
cvars = ["wtp_average", "education", "gender", "climate", "gov_intervention", "pro_environment"]
cm = sp.pwcorr(wtp, cvars, output="dataframe")
sec11_2_wtp = scalars(mean=wtp["wtp_average"].mean(), median=wtp["wtp_average"].median(),
                      N=wtp["wtp_average"].count())
sec11_2_corr = series(cm["wtp_average"], "r")
cm["wtp_average"].round(3)

# %% [markdown]
# Referendum format: votes at each cost; the share voting yes counting
# abstentions as no, and excluding them.

# %%
ref = wtp.dropna(subset=["DC_ref_outcome"])
cnt = ref.groupby(["costs", "DC_ref_outcome"])["id"].count().unstack(fill_value=0)
cnt.columns = ["no", "yes", "abstain"]
cnt["prop_yes"] = cnt["yes"] / cnt[["no", "yes", "abstain"]].sum(axis=1)
cnt["prop_yes_ex"] = cnt["yes"] / cnt[["no", "yes"]].sum(axis=1)
sec11_2_referendum = series(cnt.to_numpy(), "v")
cnt.round(2)

# %% [markdown]
# The costs accepted in the referendum (those voting yes) against average
# WTP on the ladder: summary statistics and a Welch t-test (the samples
# differ in size). The book asks pingouin for `confidence=0.05`, a 5%
# confidence interval, and that is the interval reported here
# (`alpha=0.95`); Stata's `ttest` accepts levels from 10 up, so its 5%
# interval is computed from its standard error and degrees of freedom.

# %%
dc = ref.loc[ref["DC_ref_outcome"] == "support referendum and pay", ["costs"]].rename(columns={"costs": "x"})
lad = wtp.loc[wtp["wtp_average"].notna(), ["wtp_average"]].rename(columns={"wtp_average": "x"})
both = pd.concat([dc.assign(g=0), lad.assign(g=1)], ignore_index=True)
sec11_2_samples = scalars(dc_mean=dc["x"].mean(), dc_sd=dc["x"].std(), dc_n=len(dc), dc_median=dc["x"].median(),
                          pl_mean=lad["x"].mean(), pl_sd=lad["x"].std(), pl_n=len(lad))
sec11_2_ttest = test(sp.ttest(both, "x", by="g", unequal=True, alpha=0.95))
sec11_2_ttest.params

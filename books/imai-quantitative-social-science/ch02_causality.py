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
# # Chapter 2 — Causality
#
# Imai, *Quantitative Social Science* (2017), Chapter 2, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The book's R
# code is `CAUSALITY/causality.R`; Stata reference:
# [`stata/ch02.do`](stata/ch02.do).
#
# Three studies: the résumé experiment on racial discrimination (Bertrand
# and Mullainathan), the social-pressure experiment on turnout (Gerber,
# Green and Larimer), and the New Jersey minimum-wage study (Card and
# Krueger). The book's `tapply(y, group, mean)` becomes `sp.sumstats(...,
# by=)`, its `table()` / `prop.table()` `sp.tab`, its `summary()` and
# `quantile()` `sp.sumstats` with R's quantile rule
# (`percentile_method="linear"`). Two additions show what the book computes
# by hand as one StatsPAI call: the difference in means with its *t* test
# (`sp.ttest`) and the difference-in-differences as a regression
# (`sp.regress`).
#
# Original code for this chapter: [`CAUSALITY/`](original/CAUSALITY/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from qss_data import qss
from qssfit import gmeans, props, q7, rsumm, scalars, series, test

# %% [markdown]
# ## 2.1 Racial discrimination in the labor market
#
# R: `table(race, call)`, the overall callback rate and the rate for each
# race.

# %%
resume = qss("CAUSALITY", "resume.csv")
print(resume.shape)
print(sp.tab(resume, "race", "call", test=False))
sec2_1_table = props(resume, "race", "call")
sec2_1_rate = scalars(all=sp.sumstats(resume, vars=["call"], stats=["mean"], output="numeric").loc["call", "Mean"])
sec2_1_by_race = gmeans(resume, "call", "race")
print(sp.sumstats(resume, vars=["call"], by="race", stats=["n", "mean"]))

# %% [markdown]
# ## 2.2.3 Subsetting the data
#
# R: the callback rate of black-sounding names, then the racial gap among
# female and among male names. `sp.ttest(..., by="race", reverse=True)` is
# white minus black, with the two-sample *t* test the book leaves for
# Chapter 7 (Stata `ttest call, by(race) reverse`).

# %%
sec2_2_female = test(sp.ttest(resume[resume.sex == "female"], "call", by="race", reverse=True))
sec2_2_male = test(sp.ttest(resume[resume.sex == "male"], "call", by="race", reverse=True))
print(sec2_2_female.params["est"], sec2_2_male.params["est"])

# %% [markdown]
# ## 2.2.4 Simple conditional statements, 2.2.5 Factor variables
#
# R: `BlackFemale <- ifelse(race == "black" & sex == "female", 1, 0)`, the
# four types of résumé, `table(type)` and `tapply(call, type, mean)`, and
# the callback rate of every first name.

# %%
resume["BlackFemale"] = ((resume.race == "black") & (resume.sex == "female")).astype(float)
resume["type"] = np.select(
    [(resume.race == "black") & (resume.sex == "female"), (resume.race == "black") & (resume.sex == "male"),
     (resume.race == "white") & (resume.sex == "female"), (resume.race == "white") & (resume.sex == "male")],
    ["BlackFemale", "BlackMale", "WhiteFemale", "WhiteMale"], default="")
sec2_2_blackfemale = scalars(share=resume["BlackFemale"].mean())
sec2_2_type = gmeans(resume, "call", "type")
sec2_2_firstname = gmeans(resume, "call", "firstname")
callback_name = resume.groupby("firstname")["call"].mean().sort_values()
print(sp.sumstats(resume, vars=["call"], by="type", stats=["n", "mean"]))
print(callback_name.round(3))

# %% [markdown]
# ## 2.4.2 Social pressure and voter turnout
#
# R: turnout in the 2006 primary for each message, the effect of each
# message against the control group, and the balance of age, 2004 turnout
# and household size across the four groups (levels sorted: Civic Duty,
# Control, Hawthorne, Neighbors).

# %%
social = qss("CAUSALITY", "social.csv")
social["age"] = 2006 - social["yearofbirth"]
sec2_4_turnout = gmeans(social, "primary2006", "messages")
turnout = social.groupby("messages")["primary2006"].mean()
sec2_4_effects = series(turnout - turnout["Control"], "e")
sec2_4_age = gmeans(social, "age", "messages")
sec2_4_primary2004 = gmeans(social, "primary2004", "messages")
sec2_4_hhsize = gmeans(social, "hhsize", "messages")
print(sp.sumstats(social, vars=["primary2006", "age", "primary2004", "hhsize"], by="messages", stats=["mean"]))
print(turnout - turnout["Control"])

# %% [markdown]
# ## 2.5.1 Minimum wage and unemployment
#
# R: the share of restaurants paying less than \$5.05 in New Jersey and
# Pennsylvania, before and after the increase, and the difference in the
# proportion of full-time employees after it (NJ minus PA, with its *t* test:
# `sp.ttest(..., reverse=True)`, Stata `ttest ..., by(NJ) reverse`).

# %%
minwage = qss("CAUSALITY", "minwage.csv")
minwage["NJ"] = (minwage.location != "PA").astype(float)
minwage["fullPropAfter"] = minwage.fullAfter / (minwage.fullAfter + minwage.partAfter)
minwage["fullPropBefore"] = minwage.fullBefore / (minwage.fullBefore + minwage.partBefore)
minwage["lowBefore"] = (minwage.wageBefore < 5.05).astype(float)
minwage["lowAfter"] = (minwage.wageAfter < 5.05).astype(float)
NJ, PA = minwage[minwage.NJ == 1], minwage[minwage.NJ == 0]
s_nj = sp.sumstats(NJ, vars=["lowBefore", "lowAfter"], stats=["mean"], output="numeric")["Mean"]
s_pa = sp.sumstats(PA, vars=["lowBefore", "lowAfter"], stats=["mean"], output="numeric")["Mean"]
sec2_5_below = scalars(nj_before=s_nj["lowBefore"], nj_after=s_nj["lowAfter"],
                       pa_before=s_pa["lowBefore"], pa_after=s_pa["lowAfter"])
sec2_5_diff = test(sp.ttest(minwage, "fullPropAfter", by="NJ", reverse=True))
print(sec2_5_below.params, sec2_5_diff.params, sep="\n")

# %% [markdown]
# ## 2.5.2 Confounding bias
#
# R: the share of each chain in each state, then the same comparison within
# Burger King restaurants, and within those Burger Kings away from the shore
# and central New Jersey.

# %%
sec2_5_chain_nj = props(NJ, "chain")
sec2_5_chain_pa = props(PA, "chain")
bk = minwage[minwage.chain == "burgerking"]
sec2_5_bk = test(sp.ttest(bk, "fullPropAfter", by="NJ", reverse=True))
bk_sub = bk[~bk.location.isin(["shoreNJ", "centralNJ"])]
sec2_5_bk_subset = test(sp.ttest(bk_sub, "fullPropAfter", by="NJ", reverse=True))
print(sp.tab(minwage, "chain", "location", test=False))
print(sec2_5_bk.params["est"], sec2_5_bk_subset.params["est"])

# %% [markdown]
# ## 2.5.3 Before-and-after and difference-in-differences designs
#
# R: the before-and-after difference in New Jersey and in Pennsylvania, and
# their difference. The same number is the interaction coefficient of a
# regression on the two periods stacked (Stata `regress fullprop
# i.NJ##i.after, vce(cluster id)`), with a standard error clustered by
# restaurant.

# %%
NJdiff = NJ.fullPropAfter.mean() - NJ.fullPropBefore.mean()
PAdiff = PA.fullPropAfter.mean() - PA.fullPropBefore.mean()
sec2_5_did = scalars(NJdiff=NJdiff, PAdiff=PAdiff, did=NJdiff - PAdiff)
long = pd.concat([
    minwage.assign(id=np.arange(len(minwage)), after=0.0, fullProp=minwage.fullPropBefore),
    minwage.assign(id=np.arange(len(minwage)), after=1.0, fullProp=minwage.fullPropAfter),
])
long["NJ_after"] = long.NJ * long.after
sec2_5_did_reg = sp.regress("fullProp ~ NJ + after + NJ_after", data=long, cluster="id")
print(sec2_5_did.params)
print(sec2_5_did_reg.summary())

# %% [markdown]
# ## 2.6.1 Quantiles
#
# R: the median version of the three comparisons, `summary()` of the wage
# before and after in New Jersey, the interquartile range and the deciles
# (R's type-7 quantiles; `sp.sumstats` has the quartiles, the deciles come
# from `sp.sample_quantile(type=7)` through `qssfit.q7`).

# %%
med = lambda x: q7(x, 0.5)
NJdiff_med = med(NJ.fullPropAfter) - med(NJ.fullPropBefore)
PAdiff_med = med(PA.fullPropAfter) - med(PA.fullPropBefore)
sec2_6_medians = scalars(cross=med(NJ.fullPropAfter) - med(PA.fullPropAfter), NJdiff=NJdiff_med,
                         did=NJdiff_med - PAdiff_med)
sec2_6_summary = rsumm(NJ, ["wageBefore", "wageAfter"])
s = sp.sumstats(NJ, vars=["wageBefore", "wageAfter"], stats=["iqr"], output="numeric", percentile_method="linear")
sec2_6_iqr = scalars(before=s.loc["wageBefore", "IQR"], after=s.loc["wageAfter", "IQR"])
deciles = np.arange(0, 1.01, 0.1)
sec2_6_deciles_before = series([q7(NJ.wageBefore, p) for p in deciles], "d")
sec2_6_deciles_after = series([q7(NJ.wageAfter, p) for p in deciles], "d")
print(sp.sumstats(NJ, vars=["wageBefore", "wageAfter"], percentile_method="linear"))
print(pd.DataFrame({"before": sec2_6_deciles_before.params.values,
                    "after": sec2_6_deciles_after.params.values}, index=deciles.round(1)))

# %% [markdown]
# ## 2.6.2 Standard deviation
#
# R: the root-mean-square of the change in the full-time share, its mean,
# and the standard deviation and variance before and after (`sp.sumstats`).

# %%
change = NJ.fullPropAfter - NJ.fullPropBefore
s = sp.sumstats(NJ, vars=["fullPropBefore", "fullPropAfter"], stats=["sd", "variance"], output="numeric")
sec2_6_sd = scalars(rms=np.sqrt(np.mean(change ** 2)), mean=change.mean(),
                    sd_before=s.loc["fullPropBefore", "Std. Dev."], sd_after=s.loc["fullPropAfter", "Std. Dev."],
                    var_before=s.loc["fullPropBefore", "Variance"], var_after=s.loc["fullPropAfter", "Variance"])
print(sec2_6_sd.params)

# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 1 — Review of linear regression
#
# Rabe-Hesketh & Skrondal (2022), Chapter 1, with StatsPAI: is there gender
# discrimination in faculty salaries? The t test, one-way ANOVA, simple and
# multiple regression, dummies, interactions and a quadratic term on
# `faculty.dta`. Stata reference run: [`stata/ch01.do`](stata/ch01.do);
# the book's own do-file is [`original/ch1.do`](original/ch1.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `ttest salary, by(male) [unequal]` | `sp.ttest(df, y="salary", by="male", unequal=...)` |
# | `anova salary male` | `sp.regress` + `sp.test` (the ANOVA F is the regression F) |
# | `regress y x, vce(robust)` | `sp.regress("y ~ x", data=df, robust="hc1")` |
# | `margins male [, at(...)]` | `sp.margins_at(fit, data=df, at={...})` |
# | `lincom`, `testparm` | `sp.lincom`, `sp.test` |
#
# `generate` stores floats in Stata, so the centred and product variables
# are rounded to float (`f32`) as in the do-file.

# %%
import numpy as np
import statspai as sp

import rh_data
from rhfit import f32, fx, lc, mg, scalars, test_dict

df = rh_data.load("faculty").astype(float)

# %% [markdown]
# ## 1.3 Independent-samples t test

# %%
def tt(r):
    return scalars(t=r.statistic, df=r.df, p=r.pvalue, se=r.se)


r = sp.ttest(df, y="salary", by="male")
print(r)
sec1_3_ttest = tt(r)
r = sp.ttest(df, y="salary", by="male", unequal=True)
print(r)
sec1_3_ttest_uneq = tt(r)

# %% [markdown]
# ## 1.4 One-way analysis of variance
#
# The ANOVA F statistic for one factor is the F test of its dummies.

# %%
fit = sp.regress("salary ~ male", data=df)
t = sp.test(fit, ["male"])
sec1_4_anova = scalars(F=t["statistic"], df_m=t["df"][0], df_r=t["df"][1],
                       rmse=np.sqrt(np.sum(np.asarray(fit.residuals()) ** 2) / t["df"][1]))
print(sec1_4_anova.params)
sec1_4_margins = mg(sp.margins_at(fit, data=df, at={"male": [0, 1]}))

# %% [markdown]
# ## 1.5 Simple linear regression
#
# Market value centred at its mean.

# %%
fit = sp.regress("salary ~ market", data=df)
sec1_5_market = fx(fit, ["market"])
df["marketc"] = f32(df["market"] - f32(df["market"].mean()))
fit = sp.regress("salary ~ marketc", data=df)
print(fit.summary())
sec1_5_marketc = fx(fit, ["marketc"])
sec1_5_fit = scalars(r2=fit.r2, rmse=np.sqrt(np.sum(np.asarray(fit.residuals()) ** 2) / (fit.nobs - 2)),
                     F=sp.test(fit, ["marketc"])["statistic"])

# %% [markdown]
# ## 1.6 Dummy variables

# %%
fit = sp.regress("salary ~ male", data=df)
sec1_6_male = fx(fit, ["male"])
fit = sp.regress("salary ~ male", data=df, robust="hc1")
sec1_6_male_robust = fx(fit, ["male"])

# %% [markdown]
# ## 1.7 Multiple linear regression

# %%
fit = sp.regress("salary ~ male + marketc", data=df)
sec1_7_two = fx(fit, ["male", "marketc"])
fit = sp.regress("salary ~ male + marketc + yearsdg", data=df)
print(fit.summary())
sec1_7_three = fx(fit, ["male", "marketc", "yearsdg"])
sec1_7_margins_at = mg(sp.margins_at(fit, data=df, at={"male": [0, 1], "marketc": [0], "yearsdg": [10]}))
sec1_7_margins = mg(sp.margins_at(fit, data=df, at={"male": [0, 1]}))

# %% [markdown]
# ## 1.8 Interactions
#
# The male gap grows with years since degree; `lincom` gives the gap at 10
# years. The predicted salaries by sex at 0, 10, ..., 40 years follow.

# %%
df["male_years"] = df["male"] * df["yearsdg"]
fit = sp.regress("salary ~ male + marketc + yearsdg + male_years", data=df)
print(fit.summary())
sec1_8_inter = fx(fit, ["male", "marketc", "yearsdg", "male_years"])
sec1_8_lincom = lc(sp.lincom(fit, "male + 10*male_years"))
rows = []
for y in range(0, 41, 10):
    for m in (0, 1):

        rows.append(sp.lincom(fit, f"Intercept + {m}*male + {y}*yearsdg + {m * y}*male_years"))
from rhfit import _terms  # noqa: E402

sec1_8_margins = _terms([r["estimate"] for r in rows], [r["se"] for r in rows])

# %% [markdown]
# ## 1.9 Dummies for more than two groups
#
# Rank: assistant (base), associate, full professor.

# %%
df["associate"] = (df["rank"] == 2).astype(float)
df["full"] = (df["rank"] == 3).astype(float)
fit = sp.regress("salary ~ associate + full", data=df)
sec1_9_rank = fx(fit, ["associate", "full"])
sec1_9_lc_assoc = lc(sp.lincom(fit, "Intercept + associate"))
sec1_9_lc_full_assoc = lc(sp.lincom(fit, "full - associate"))
t = sp.test(fit, ["associate", "full"])
sec1_9_anova = scalars(F=t["statistic"], df_m=t["df"][0], df_r=t["df"][1])
fit = sp.regress("salary ~ male + marketc + yearsdg + male_years + associate + full", data=df)
print(fit.summary())
sec1_9_full_model = fx(fit, ["male", "marketc", "yearsdg", "male_years", "associate", "full"])
sec1_9_testparm = test_dict(sp.test(fit, ["associate", "full"]))
sec1_9_lincom = lc(sp.lincom(fit, "male + 10*male_years"))

# %% [markdown]
# ## 1.10 Other types of interactions
#
# Sex by rank, and market value by years since degree.

# %%
df["male_assoc"] = df["male"] * df["associate"]
df["male_full"] = df["male"] * df["full"]
fit = sp.regress("salary ~ male + marketc + yearsdg + associate + full + male_assoc + male_full", data=df)
sec1_10_dummy_inter = fx(fit, ["male", "marketc", "yearsdg", "associate", "full", "male_assoc", "male_full"])
sec1_10_testparm = test_dict(sp.test(fit, ["male_assoc", "male_full"]))
df["market_yrs"] = f32(df["marketc"] * df["yearsdg"])
fit = sp.regress("salary ~ male + marketc + yearsdg + associate + full + market_yrs", data=df)
sec1_10_cont_inter = fx(fit, ["male", "marketc", "yearsdg", "associate", "full", "market_yrs"])

# %% [markdown]
# ## 1.11 Nonlinear effects

# %%
df["yearsdg2"] = f32(df["yearsdg"] ** 2)
fit = sp.regress("salary ~ male + marketc + yearsdg + male_years + associate + full + market_yrs + yearsdg2",
                 data=df)
print(fit.summary())
sec1_11_quadratic = fx(fit, ["male", "marketc", "yearsdg", "male_years", "associate", "full",
                             "market_yrs", "yearsdg2"])

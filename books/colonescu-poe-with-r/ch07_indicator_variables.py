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
# # Chapter 7 — Using Indicator Variables
#
# Colonescu, *Principles of Econometrics with R*, Chapter 7, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# Formulas carry over: `utown*sqft` and `black*female` add the main
# effects and the interaction, `C(schid)` is `as.factor(schid)`. R's
# `south/(educ + black*female)` is written out as `south +
# south:(educ + black*female)`. `anova(small, big)` for nested models is
# `sp.test(big, [...])` on the added terms (the same F); the Chow test is
# that F for all the `south` terms.
#
# Original code for this chapter: [`ch07_indvars.R`](original/ch07_indvars.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from rp_data import read_data
from rpfit import lc, nl, scalars, summ

# %% [markdown]
# ## 7.1–7.2 Factor variables; the *utown* house prices
#
# `lm(price ~ utown*sqft + age + pool + fplace)` and the value of an
# additional 1,000 square feet outside and inside University Town,
# `1000*b_sqft` and `1000*(b_sqft + b_utown:sqft)`.

# %%
utown = read_data("utown")
sec7_1 = sp.regress("price ~ utown*sqft + age + pool + fplace", data=utown)
sec7_1_bsqft = nl(sp.lincom(sec7_1, "1000*sqft"), sp.lincom(sec7_1, "1000*sqft + 1000*utown:sqft"))
print(sec7_1.summary())

# %% [markdown]
# The wage-discrimination model `wage ~ educ + black*female`, the
# black-female differential `delta1 + delta2 + gamma`, and the joint test
# that all three indicator terms are zero.

# %%
cps = read_data("cps4_small")
mod5 = sp.regress("wage ~ educ + black*female", data=cps)
sec7_2 = mod5
sec7_2_blfm = lc(sp.lincom(mod5, "black + female + black:female"))
sec7_2_joint = sp.test(mod5, ["black = 0", "female = 0", "black:female = 0"])
print(sec7_2_joint["statistic"])

# %% [markdown]
# ## 7.3 The Chow test
#
# The wage equation separately for the non-South and the South, the fully
# interacted model, and the F test that every `south` term is zero.

# %%
sec7_3_nosouth = sp.regress("wage ~ educ + black*female", data=cps[cps.south == 0])
sec7_3_south = sp.regress("wage ~ educ + black*female", data=cps[cps.south == 1])
mod6 = sp.regress("wage ~ educ + black*female + south + south:(educ + black*female)", data=cps)
sec7_3_full = mod6
sec7_3_chow = sp.test(mod6, ["south = 0", "south:educ = 0", "south:black = 0", "south:female = 0",
                             "south:black:female = 0"])
print(sec7_3_chow)

# %% [markdown]
# ## 7.4 Indicator variables in log-linear models
#
# The gender gap in `log(wage) ~ educ + female`: the approximation
# `100*b` and the exact `100*(exp(b) - 1)`.

# %%
sec7_4 = sp.regress("np.log(wage) ~ educ + female", data=cps)
sec7_4_gap = nl(sp.lincom(sec7_4, "100*female"), sp.nlcom(sec7_4, "100*(exp(_b[female]) - 1)"))
print(sec7_4_gap.params.values)

# %% [markdown]
# ## 7.5 The linear probability model

# %%
coke = read_data("coke")
sec7_5 = sp.regress("coke ~ pratio + disp_coke + disp_pepsi", data=coke)

# %% [markdown]
# ## 7.6 Treatment effects: Project STAR
#
# Summary statistics for regular and small classes (`stargazer`: N, mean,
# sd, min, max), the difference estimator `totalscore ~ small`, with
# teacher experience, with school fixed effects (`as.factor(schid)`) and
# the F test of the school effects (`anova(mod4, mod5)`), and the check of
# random assignment, `small ~ boy + white_asian + tchexper + freelunch`.

# %%
star = read_data("star")
vars_ = ["totalscore", "small", "tchexper", "boy", "freelunch", "white_asian", "tchwhite",
         "tchmasters", "schurban", "schrural"]
sec7_6_regular = summ(star[star.small == 0], [v for v in vars_ if v != "small"])
sec7_6_small = summ(star[star.small == 1], [v for v in vars_ if v != "small"])
sec7_6_diff = sp.regress("totalscore ~ small", data=star)
sec7_6_exper = sp.regress("totalscore ~ small + tchexper", data=star)
sec7_6_school = sp.regress("totalscore ~ small + tchexper + C(schid)", data=star)
school_terms = [t for t in sec7_6_school.params.index if t.startswith("C(schid)")]
sec7_6_anova = sp.test(sec7_6_school, [f"{t} = 0" for t in school_terms])
sec7_6_check = sp.regress("small ~ boy + white_asian + tchexper + freelunch", data=star)
sec7_6_check_f = scalars(F=sec7_6_check.diagnostics["F-statistic"], p=sec7_6_check.diagnostics["Prob (F-statistic)"])
print(sec7_6_diff.params["small"], sec7_6_exper.params["small"], sec7_6_school.params["small"])
print(sec7_6_anova["statistic"], sec7_6_check_f.params.values)

# %% [markdown]
# ## 7.7 The difference-in-differences estimator
#
# Card and Krueger's minimum-wage data: `fte ~ nj*d`, with chain and
# ownership controls, and with regional controls; the t ratio of the DiD
# estimate; and the four group means of the DiD picture (A control
# before, B treated before, E control after, C treated after) with the
# counterfactual `D = E + (B - A)`.

# %%
nj = read_data("njmin3")
sec7_7_1 = sp.regress("fte ~ nj*d", data=nj)
sec7_7_2 = sp.regress("fte ~ nj*d + kfc + roys + wendys + co_owned", data=nj)
sec7_7_3 = sp.regress("fte ~ nj*d + kfc + roys + wendys + co_owned + southj + centralj + pa1", data=nj)
sec7_7_tdelta = float(sec7_7_1.tvalues["nj:d"])
sec7_7_points = nl(sp.lincom(sec7_7_1, "Intercept"), sp.lincom(sec7_7_1, "Intercept + nj"),
                   sp.lincom(sec7_7_1, "Intercept + d"), sp.lincom(sec7_7_1, "Intercept + nj + d + nj:d"),
                   sp.lincom(sec7_7_1, "Intercept + d + nj"))
print(sec7_7_points.params.values)

# %% [markdown]
# ## 7.8 Using panel data
#
# With the change in employment of each restaurant, `demp ~ nj`.
# (Section 7.9, the "R practicum", only prints parts of the model of
# Section 7.2 again.)

# %%
sec7_8 = sp.regress("demp ~ nj", data=nj)
print(sec7_8.summary())

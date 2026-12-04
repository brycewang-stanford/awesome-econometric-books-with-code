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
# Hill, Griffiths and Lim, *Principles of Econometrics* (5th ed.), Chapter 7,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch07.do`](stata/ch07.do) runs Adkins and Hill's
# `chap07.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# The indicators are 0/1 columns entered as numbers. For a linear model the
# derivative `sp.margins` reports for such a column is the same as Stata's
# discrete change for `i.utown`, so the average marginal effects agree.
#
# Original code for this chapter: [`chap07.do`](original/chap07.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from poe_data import read_data
from poefit import lc, mg, nl, summ

# %% [markdown]
# ## Example 7.1 — The University Town house price equation
#
# ```stata
# reg price i.utown##c.sqft age i.pool i.fplace
# test 1.utown 1.utown#c.sqft
# lincom _cons + 1.utown
# lincom c.sqft + 1.utown#c.sqft
# margins, dydx(*)
# ```

# %%
utown = read_data("utown")
ex7_1_data = summ(utown, ["price", "sqft", "age", "utown", "pool", "fplace"])
ex7_1 = sp.regress("price ~ utown + sqft + age + pool + fplace + utown:sqft", data=utown)
print(ex7_1.summary())
ex7_1_f = sp.test(ex7_1, "utown utown:sqft")["statistic"]
ex7_1_cons_utown = lc(sp.lincom(ex7_1, "_cons + utown"))
ex7_1_sqft_utown = lc(sp.lincom(ex7_1, "sqft + _b[utown:sqft]"))
ex7_1_ame = mg(sp.margins(ex7_1, utown, variables=["utown", "sqft", "age", "pool", "fplace"]))
print(f"F test of no University Town effect: {ex7_1_f:.3f}")

# %% [markdown]
# ## Examples 7.2–7.3 — Race and sex; regional indicators
#
# ```stata
# reg wage educ i.black##i.female
# lincom 1.black + 1.female + 1.black#1.female
# test 1.female 1.black 1.black#1.female
# reg wage educ i.black##i.female i.south i.midwest i.west
# test 1.south 1.midwest 1.west
# ```

# %%
cps = read_data("cps5_small")
ex7_2 = sp.regress("wage ~ educ + black + female + black:female", data=cps)
ex7_2_bf = lc(sp.lincom(ex7_2, "black + female + _b[black:female]"))
ex7_2_f = sp.test(ex7_2, "female black black:female")["statistic"]
ex7_2_ame = mg(sp.margins(ex7_2, cps, variables=["educ", "black", "female"]))
ex7_3 = sp.regress("wage ~ educ + black + female + south + midwest + west + black:female", data=cps)
ex7_3_f = sp.test(ex7_3, "south midwest west")["statistic"]
print(sp.regtable(ex7_2, ex7_3))

# %% [markdown]
# ## Example 7.4 — Testing the equivalence of two regressions (Chow test)
#
# ```stata
# reg wage i.south##(c.educ i.black##i.female)
# test 1.south 1.south#c.educ 1.south#1.black 1.south#1.female 1.south#1.black#1.female
# ```

# %%
ex7_4 = sp.regress("wage ~ south + educ + black + female + black:female + south:educ"
                   " + south:black + south:female + south:black:female", data=cps)
ex7_4_f = sp.test(ex7_4, "south south:educ south:black south:female south:black:female")["statistic"]
ex7_4_black_south = lc(sp.lincom(ex7_4, "black + _b[south:black]"))
ex7_4_female_south = lc(sp.lincom(ex7_4, "female + _b[south:female]"))
f74 = "wage ~ educ + black + female + black:female"
ex7_4_nonsouth = sp.regress(f74, data=cps[cps.south == 0])
ex7_4_south = sp.regress(f74, data=cps[cps.south == 1])
print(f"Chow F = {ex7_4_f:.4f}")

# %% [markdown]
# ## Examples 7.5–7.6 — Indicators in log-linear models
#
# ```stata
# reg lwage educ i.female
# nlcom 100*(exp(_b[1.female]) - 1)
# reg lwage c.educ##c.exper
# lincom 100*(exper + c.educ#c.exper*16)
# nlcom 100*(exp(_b[exper]+_b[c.educ#c.exper]*16) - 1)
# ```

# %%
cps["lwage"] = np.log(cps.wage)
ex7_5 = sp.regress("lwage ~ educ + female", data=cps)
ex7_6_female = nl(sp.nlcom(ex7_5, "100*(exp(female) - 1)"))
ex7_6 = sp.regress("lwage ~ educ + exper + educ:exper", data=cps)
# sp.lincom does not take parentheses around a sum, so 100*(exper + 16*educ:exper) is expanded
ex7_6_exper16 = lc(sp.lincom(ex7_6, "100*exper + 1600*_b[educ:exper]"))
ex7_6_exper16_exact = nl(sp.nlcom(ex7_6, "100*(exp(exper + _b[educ:exper]*16) - 1)"))
print(f"wage gap of women: {ex7_6_female.params.iloc[0]:.3f}%")

# %% [markdown]
# ## Example 7.7 — A linear probability model of buying Coke

# %%
coke = read_data("coke")
ex7_7 = sp.regress("coke ~ pratio + disp_coke + disp_pepsi", data=coke)
phat = pd.DataFrame({"phat": np.asarray(ex7_7.predict()).astype("float32").astype(float)})
ex7_7_phat = summ(phat, ["phat"])
ex7_7_negative = int((phat.phat < 0).sum())
print(ex7_7.summary())
print(f"{ex7_7_negative} predicted probabilities are negative")

# %% [markdown]
# ## Examples 7.8–7.10 — Project STAR
#
# Kindergarten classes without a teacher aide; `small` is a small class.
# Example 7.10 adds school fixed effects (Stata `i.schid`, here `C(schid)`).

# %%
star = read_data("star")
star = star[star.aide != 1]
x = {1: ["small"], 2: ["small", "tchexper"]}
x[3] = x[2] + ["boy", "freelunch", "white_asian"]
x[4] = x[3] + ["tchwhite", "tchmasters", "schurban", "schrural"]
for g in ("regular", "small"):
    globals()[f"ex7_8_{g}"] = summ(star[star[g] == 1], ["totalscore"] + x[4])
for k in range(1, 5):
    globals()[f"ex7_9_m{k}"] = sp.regress(f"totalscore ~ {' + '.join(x[k])}", data=star)
    globals()[f"ex7_10_fe{k}"] = sp.regress(f"totalscore ~ C(schid) + {' + '.join(x[k])}", data=star)
print(sp.regtable(ex7_9_m1, ex7_9_m2, ex7_9_m3, ex7_9_m4))
print("with school fixed effects, small class effect:",
      [round(globals()[f"ex7_10_fe{k}"].params["small"], 3) for k in range(1, 5)])

# %% [markdown]
# ## Example 7.11 — Checking random assignment
#
# If classes were assigned at random, student and teacher characteristics
# should not predict a small class.

# %%
f711 = "boy + white_asian + tchexper + freelunch"
ex7_11 = sp.regress(f"small ~ {f711}", data=star)
ex7_11_fe = sp.regress(f"small ~ C(schid) + {f711}", data=star)
ex7_11_robust = sp.regress(f"small ~ {f711}", data=star, robust="hc1")
ex7_11_probit = sp.probit(data=star, formula=f"small ~ {f711}")
print(sp.regtable(ex7_11, ex7_11_robust))

# %% [markdown]
# ## Examples 7.12–7.13 — Difference-in-differences: New Jersey's minimum wage
#
# ```stata
# reg fte nj d d_nj
# lincom _cons + nj + d + d_nj
# reg fte nj d d_nj kfc roys wendys co_owned southj centralj pa1
# ```

# %%
nj = read_data("njmin3")
ex7_12 = sp.regress("fte ~ nj + d + d_nj", data=nj)
ex7_12_nj_before = lc(sp.lincom(ex7_12, "_cons + nj"))
ex7_12_pa_after = lc(sp.lincom(ex7_12, "_cons + d"))
ex7_12_nj_after = lc(sp.lincom(ex7_12, "_cons + nj + d + d_nj"))
ex7_12_b = sp.regress("fte ~ nj + d + d_nj + kfc + roys + wendys + co_owned", data=nj)
ex7_12_c = sp.regress("fte ~ nj + d + d_nj + kfc + roys + wendys + co_owned + southj + centralj + pa1", data=nj)
ex7_13 = sp.regress("fte ~ nj + d + d_nj", data=nj[nj.demp.notna()])
print(sp.regtable(ex7_12, ex7_12_b, ex7_12_c, ex7_13))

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
# # Chapter 5 — Hypothesis tests and model selection
#
# Greene, *Econometric Analysis* (8th ed., 2018), Chapter 5, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do). The sections follow
# Negash's R replication; the ids number the examples of this port. The
# bootstrap at the end of Negash's page is in Chapter 4 here (`sec4_3`).
#
# | R | StatsPAI |
# |---|---|
# | `coeftest(m, vcovHC(m, type = "HC1"))` | `sp.regress(..., robust="hc1")` |
# | `vcov(m)` | `r.vcov()` |
# | `anova(restricted, unrestricted)` | `sp.test(r, [...])` (Wald F) |
# | `dynlm(... + trend(x), start = 2)` | a trend column and the first row dropped |
# | `jtest(m1, m2)` (lmtest) | the fitted values of each model added to the other, `sp.regress` |
#
# Original code for this chapter:
# [`chapter05.R`](original/negash-r/chapter05.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from gr_data import read
from grfit import scalars

# %% [markdown]
# ## 5.1 — Monet paintings with heteroskedasticity-robust standard errors
#
# Stata: `regress lnP lnArea Aratio, vce(robust)`.

# %%
art = read("F4.1")
art["lnP"] = np.log(art["PRICE"])
art["lnArea"] = np.log(art["HEIGHT"] * art["WIDTH"])
art["Aratio"] = art["WIDTH"] / art["HEIGHT"]
sec5_1 = sp.regress("lnP ~ lnArea + Aratio", data=art, robust="hc1")
print(sec5_1.summary())

# %% [markdown]
# ## 5.2 — Earnings equation with children at home (Mroz)
#
# ln earnings on age, age², education and a dummy for children under 18,
# for the 428 women who work; the covariance matrix and the F test that
# all slopes are zero. Stata: `regress lnearn WA WA2 WE KIDS`, `e(F)`.

# %%
mroz = read("F5.1")
mroz["KIDS"] = ((mroz["KL6"] + mroz["K618"]) > 0).astype(float)
work = mroz[mroz["LFP"] == 1].copy()
work["lnearn"] = np.log(work["WHRS"] * work["WW"])
sec5_2 = sp.regress("lnearn ~ WA + I(WA**2) + WE + KIDS", data=work)
print(sec5_2.vcov())
sec5_2_F = sec5_2.diagnostics["F-statistic"]
print(sec5_2_F)

# %% [markdown]
# ## 5.3 — Investment and the real interest rate (Table F5.2)
#
# ln real investment on the T-bill rate, inflation, ln real GDP and a
# trend, quarters 2 to 204; then the test that investors respond to the
# real rate only (β_TBILRATE + β_INFL = 0), and the restricted model.
# Stata: `regress lninv TBILRATE INFL lngdp trend if trend > 1`,
# `test TBILRATE + INFL = 0`.

# %%
macro = read("F5.2")
macro["trend"] = np.arange(1, len(macro) + 1)
macro["lninv"] = np.log(macro["REALINVS"])
macro["lngdp"] = np.log(macro["REALGDP"])
macro["realr"] = macro["TBILRATE"] - macro["INFL"]
m2 = macro[macro["trend"] > 1]
sec5_3 = sp.regress("lninv ~ TBILRATE + INFL + lngdp + trend", data=m2)
sec5_3_test = sp.test(sec5_3, "TBILRATE + INFL = 0")
sec5_3_r = sp.regress("lninv ~ realr + lngdp + trend", data=m2)
sec5_3_rss = scalars(unrestricted=(sec5_3.residuals() ** 2).sum(),
                     restricted=(sec5_3_r.residuals() ** 2).sum())
print(sec5_3_test, sec5_3_rss, sep="\n")

# %% [markdown]
# ## 5.4 — Translog production function, SIC 33 (Table F5.3)
#
# ln value added on ln L, ln K, ½ ln² L, ½ ln² K and ln L × ln K; the
# F test of the Cobb–Douglas restrictions (the three second-order terms
# are zero), the Cobb–Douglas fit and its test of constant returns to
# scale. Stata: `regress ...`, `test lnL2 lnK2 lnLK`, `test lnL + lnK = 1`.

# %%
pf = read("F5.3")
pf["lnY"] = np.log(pf["VALUEADD"])
pf["lnL"] = np.log(pf["LABOR"])
pf["lnK"] = np.log(pf["CAPITAL"])
pf["lnL2"] = 0.5 * pf["lnL"] ** 2
pf["lnK2"] = 0.5 * pf["lnK"] ** 2
pf["lnLK"] = pf["lnL"] * pf["lnK"]
sec5_4 = sp.regress("lnY ~ lnL + lnK + lnL2 + lnK2 + lnLK", data=pf)
sec5_4_cd_test = sp.test(sec5_4, ["lnL2 = 0", "lnK2 = 0", "lnLK = 0"])
sec5_4_cd = sp.regress("lnY ~ lnL + lnK", data=pf)
sec5_4_crs = sp.test(sec5_4_cd, "lnL + lnK = 1")
print(sec5_4.summary(), sec5_4_cd_test, sec5_4_crs, sep="\n")

# %% [markdown]
# ## 5.5 — Non-nested consumption functions: the J test
#
# Model A: ln C on ln Y and ln C₋₁; model B: ln C on ln Y and ln Y₋₁
# (203 quarters). Each model is refitted with the other's fitted values
# added; the t ratio of those values is the J test. Stata: the same
# regressions with `predict`.

# %%
macro["lnC"] = np.log(macro["REALCONS"])
macro["lnY"] = np.log(macro["REALDPI"])
macro["lagC"] = macro["lnC"].shift(1)
macro["lagY"] = macro["lnY"].shift(1)
m1 = macro.dropna(subset=["lagC"]).copy()
sec5_5_a = sp.regress("lnC ~ lnY + lagC", data=m1)
sec5_5_b = sp.regress("lnC ~ lnY + lagY", data=m1)
m1["fitA"] = sec5_5_a.fitted_values()
m1["fitB"] = sec5_5_b.fitted_values()
sec5_5_jb = sp.regress("lnC ~ lnY + lagY + fitA", data=m1)   # B against A
sec5_5_ja = sp.regress("lnC ~ lnY + lagC + fitB", data=m1)   # A against B
print(sec5_5_jb.tvalues["fitA"], sec5_5_ja.tvalues["fitB"])

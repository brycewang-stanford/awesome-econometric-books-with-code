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
# # Chapter 6 — Functional form, dummy variables and structural change
#
# Greene, *Econometric Analysis* (8th ed., 2018), Chapter 6, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# Greene publishes no code for this chapter (Negash's page is gone). The
# examples use the chapter's data tables with the standard model for each
# application; the ids number the examples of this port, not Greene's
# example numbers, and the specifications are not checked against the
# printed book.
#
# | Stata | StatsPAI |
# |---|---|
# | `regress y f2-f6 t2-t15 x`, `testparm f2-f6` | `sp.regress(...)`, `sp.test(r, ["f2 = 0", ...])` |
# | `nlcom 1/_b[lnQ]` | `sp.nlcom(r, "1/lnQ")` |
# | `regress y i.post##c.(x...)`, `testparm` (Chow) | `sp.chow_test(df, y, x, break_point=...)` |
#
# **Not covered.** The baseball attendance data (Table F6.5): the model
# Greene fits to them could not be pinned down without the book.
#
# Original code: none for this chapter ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from gr_data import read
from grfit import scalars

# %% [markdown]
# ## 6.1 — Airline costs with firm and year dummies (Table F6.1)
#
# ln cost on firm dummies (firms 2–6), year dummies (years 2–15), ln
# output, ln fuel price and the load factor; F tests that the firm effects
# and the year effects are zero. Stata: `regress lnC f2-f6 t2-t15 lnQ lnPF LF`,
# `testparm f2-f6`, `testparm t2-t15`.

# %%
air = read("F6.1")
air["lnC"], air["lnQ"], air["lnPF"] = np.log(air["C"]), np.log(air["Q"]), np.log(air["PF"])
firms = [f"f{i}" for i in range(2, 7)]
years = [f"t{t}" for t in range(2, 16)]
for i in range(2, 7):
    air[f"f{i}"] = (air["I"] == i).astype(float)
for t in range(2, 16):
    air[f"t{t}"] = (air["T"] == t).astype(float)
sec6_1 = sp.regress("lnC ~ " + " + ".join(firms + years) + " + lnQ + lnPF + LF", data=air)
sec6_1_firms = sp.test(sec6_1, [f"{f} = 0" for f in firms])
sec6_1_years = sp.test(sec6_1, [f"{t} = 0" for t in years])
sec6_1_pooled = sp.regress("lnC ~ lnQ + lnPF + LF", data=air)
print(sec6_1.params[["lnQ", "lnPF", "LF"]], sec6_1_firms["statistic"], sec6_1_years["statistic"])

# %% [markdown]
# ## 6.2 — Nerlove's electricity cost function (Table F6.2)
#
# The 145 firms of 1955 (the file's last rows are aggregates): ln(C/Pf) on
# ln Q, ln(Pl/Pf) and ln(Pk/Pf), returns to scale 1/β_q, then with ½ ln² Q
# added and the output at which returns to scale are constant,
# exp((1 − β_q)/β_qq). Stata: `regress`, `nlcom`.

# %%
ner = read("F6.2").iloc[:145].copy()
ner["lnC"] = np.log(ner["COST"] / ner["FPRICE"])
ner["lnQ"] = np.log(ner["OUTPUT"])
ner["lnQ2"] = 0.5 * ner["lnQ"] ** 2
ner["lnPL"] = np.log(ner["LPRICE"] / ner["FPRICE"])
ner["lnPK"] = np.log(ner["KPRICE"] / ner["FPRICE"])
sec6_2 = sp.regress("lnC ~ lnQ + lnPL + lnPK", data=ner)
rts = sp.nlcom(sec6_2, "1/lnQ")
sec6_2_rts = scalars(estimate=rts["estimate"], se=rts["se"])
sec6_2_quad = sp.regress("lnC ~ lnQ + lnQ2 + lnPL + lnPK", data=ner)
q = sp.nlcom(sec6_2_quad, "exp((1 - lnQ)/lnQ2)")
sec6_2_scale = scalars(estimate=q["estimate"], se=q["se"])
print(sec6_2_rts, sec6_2_quad.params, sec6_2_scale, sep="\n\n")

# %% [markdown]
# ## 6.3 — Solow's technical change data (Table F6.4)
#
# Output per man-hour adjusted for technical change, q/A, against capital
# per man-hour k in four functional forms: linear and log-linear in ln k
# and in 1/k. Then a Chow test of a break after 1942 in the log-linear
# form. Stata: `regress`, `regress lnqa i.post##c.lnk`, `testparm`.

# %%
sol = read("F6.4")
sol["qa"] = sol["Q"] / sol["A"]
sol["lnqa"] = np.log(sol["qa"])
sol["lnk"] = np.log(sol["K"])
sol["invk"] = 1 / sol["K"]
sec6_3_lin_ln = sp.regress("qa ~ lnk", data=sol)
sec6_3_lin_inv = sp.regress("qa ~ invk", data=sol)
sec6_3_log_ln = sp.regress("lnqa ~ lnk", data=sol)
sec6_3_log_inv = sp.regress("lnqa ~ invk", data=sol)
chow = sp.chow_test(sol, "lnqa", ["lnk"], break_point=1943, time="YEAR")
sec6_3_chow = chow["statistic"]
print(sp.esttab(sec6_3_lin_ln, sec6_3_lin_inv, sec6_3_log_ln, sec6_3_log_inv), chow["statistic"], chow["pvalue"])

# %% [markdown]
# ## 6.4 — Structural change in the gasoline market, 1953–1973 and 1974–2004
#
# The Chapter 2 model (Table F2.2). The Chow F test assumes the same
# disturbance variance in both periods; the Wald test
# (b₁ − b₂)'(V₁ + V₂)⁻¹(b₁ − b₂) does not. Stata: `regress ... i.post##c.(...)`,
# `testparm`, and the Wald statistic from the two subsample regressions.

# %%
gas = read("F2.2")
gas["lnG"] = np.log(gas["GASEXP"] / (gas["POP"] * gas["GASP"]))
for v, c in [("lninc", "INCOME"), ("lnpg", "GASP"), ("lnpnc", "PNC"), ("lnpuc", "PUC")]:
    gas[v] = np.log(gas[c])
xs = ["lninc", "lnpg", "lnpnc", "lnpuc"]
chow = sp.chow_test(gas, "lnG", xs, break_point=1974, time="YEAR")
sec6_4_chow = chow["statistic"]
f = "lnG ~ " + " + ".join(xs)
r1 = sp.regress(f, data=gas[gas["YEAR"] < 1974])
r2 = sp.regress(f, data=gas[gas["YEAR"] >= 1974])
sec6_4_early, sec6_4_late = r1, r2
d = (r1.params - r2.params).to_numpy()
sec6_4_wald = float(d @ np.linalg.solve(r1.vcov().to_numpy() + r2.vcov().to_numpy(), d))
print(sec6_4_chow, sec6_4_wald, stats.chi2.sf(sec6_4_wald, len(d)))

# %% [markdown]
# ## 6.5 — Health care attainment, WHO data for 1997 (Table F6.3)
#
# ln COMP (WHO's composite measure) on ln health expenditure per capita,
# ln education and its square, for the 1997 observations; then a Chow test
# of equal coefficients for OECD and other countries. Stata: `regress`,
# `regress ... i.OECD##c.(...)`, `testparm`.

# %%
who = read("F6.3")
w97 = who[who["YEAR"] == 1997].copy()
w97["lnCOMP"] = np.log(w97["COMP"])
w97["lnHEXP"] = np.log(w97["HEXP"])
w97["lnEDUC"] = np.log(w97["HC3"])
w97["lnEDUC2"] = w97["lnEDUC"] ** 2
sec6_5 = sp.regress("lnCOMP ~ lnHEXP + lnEDUC + lnEDUC2", data=w97)
chow = sp.chow_test(w97, "lnCOMP", ["lnHEXP", "lnEDUC", "lnEDUC2"], break_point=1, time="OECD")
sec6_5_oecd = chow["statistic"]
print(sec6_5.summary(), sec6_5_oecd)

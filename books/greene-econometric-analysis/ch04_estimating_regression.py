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
# # Chapter 4 — Estimating the regression model by least squares
#
# Greene, *Econometric Analysis* (8th ed., 2018), Chapter 4, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# Greene publishes no code for this chapter. The examples use the data
# tables of Chapter 4 (Monet paintings, the Longley data, the movie buzz
# data, the Christensen–Greene cost data and NIST's Filippelli test) with
# the models Greene's table list describes; the ids number the examples of
# this port, not Greene's example numbers. The bootstrap of the Monet
# regression follows Negash's R code (on his Chapter 5 page).
#
# | Stata | StatsPAI |
# |---|---|
# | `regress y x1 x2` | `sp.regress("y ~ x1 + x2", data=df)` |
# | `lincom _cons + a*x1 + b*x2` | `sp.lincom(r, "Intercept + a*x1 + b*x2")` |
# | `nlcom exp(...)` | `sp.nlcom(r, "exp(...)")` |
# | `estat vif` | `sp.vif(df, [...])` |
# | `bootstrap _b, reps(5000)` | `sp.bootstrap(df, lambda d: sp.regress(...), n_boot=5000, seed=123)` |
#
# Original code: [`chapter05.R`](original/negash-r/chapter05.R) (bootstrap)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from gr_data import CACHE, read
from grfit import scalars

# %% [markdown]
# ## 4.1 — Monet paintings: ln price on ln area and the aspect ratio (Table F4.1)
#
# Stata: `regress lnP lnArea Aratio`.

# %%
art = read("F4.1")
art["lnP"] = np.log(art["PRICE"])
art["lnArea"] = np.log(art["HEIGHT"] * art["WIDTH"])
art["Aratio"] = art["WIDTH"] / art["HEIGHT"]
sec4_1 = sp.regress("lnP ~ lnArea + Aratio", data=art)
print(sec4_1.summary())

# %% [markdown]
# ## 4.2 — Prediction for one painting
#
# The predicted ln price of a 25.6 × 31.9 inch painting (height × width),
# its standard error as an estimate of the conditional mean, and the
# standard error of the forecast, √(se² + s²). Stata:
# `lincom _cons + ln(25.6*31.9)*lnArea + (31.9/25.6)*Aratio`.

# %%
la, ar = float(np.log(25.6 * 31.9)), 31.9 / 25.6
pred = sp.lincom(sec4_1, f"Intercept + {la!r}*lnArea + {ar!r}*Aratio")
s2 = float((sec4_1.residuals() ** 2).sum()) / sec4_1.df_resid
sec4_2 = scalars(fit=pred["estimate"], se_mean=pred["se"], se_forecast=np.sqrt(pred["se"] ** 2 + s2))
print(sec4_2)

# %% [markdown]
# ## 4.3 — Bootstrap standard errors of the Monet regression
#
# 5,000 resamples of the 430 paintings, as in Negash's R code. The draws
# are `sp.bootstrap`'s own (`seed=123`); they are written to the data cache
# so that the Stata run uses the same 5,000 resamples and the two can be
# compared number for number (Stata's `bootstrap` would draw others).
# Stata: a loop of `regress` over the stored draws (see the do-file).

# %%
B, n = 5000, len(art)
draw_file = CACHE / "csv" / "monet_boot.csv"
if not draw_file.exists():
    rs = np.random.RandomState(123)              # what sp.bootstrap(seed=123) draws
    idx = np.vstack([rs.choice(n, size=n, replace=True) for _ in range(B)])
    draw_file.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(idx + 1).to_csv(draw_file, index=False, header=False)
sec4_3 = sp.bootstrap(art, lambda d: sp.regress("lnP ~ lnArea + Aratio", data=d),
                      n_boot=B, seed=123)
print(sec4_3.std_errors)

# %% [markdown]
# ## 4.4 — The Longley data: multicollinearity (Table F4.2)
#
# Employment on the year, the GNP deflator, GNP and armed forces, over
# 1947–1962 and over 1947–1961, and the variance inflation factors. Stata:
# `regress EMPLOY YEAR PRICE GNP ARMED [if YEAR < 1962]`, `estat vif`.

# %%
longley = read("F4.2")
sec4_4 = sp.regress("EMPLOY ~ YEAR + PRICE + GNP + ARMED", data=longley)
sec4_4_short = sp.regress("EMPLOY ~ YEAR + PRICE + GNP + ARMED", data=longley[longley["YEAR"] < 1962])
v = sp.vif(longley, ["YEAR", "PRICE", "GNP", "ARMED"]).set_index("variable")["VIF"]
sec4_4_vif = scalars(**v.to_dict())
print(sp.esttab(sec4_4, sec4_4_short), sec4_4_vif, sep="\n\n")

# %% [markdown]
# ## 4.5 — Movie box office receipts and internet buzz (Table F4.3)
#
# ln box office on the MPAA rating (G, PG and PG-13 against R), ln budget,
# star power, the genre dummies and the buzz measures. Stata:
# `regress lnBOX G PG PG13 lnBUDGET STARPOWR SEQUEL ACTION COMEDY ANIMATED HORROR lnADDICT lnCMNGSOON lnFANDANGO CNTWAIT3`.

# %%
mv = read("F4.3")
for k, name in [(1, "G"), (2, "PG"), (3, "PG13")]:
    mv[name] = (mv["MPRATING"] == k).astype(float)
for c in ["BOX", "BUDGET", "ADDICT", "CMNGSOON", "FANDANGO"]:
    mv["ln" + c] = np.log(mv[c])
sec4_5 = sp.regress("lnBOX ~ G + PG + PG13 + lnBUDGET + STARPOWR + SEQUEL + ACTION + COMEDY"
                    " + ANIMATED + HORROR + lnADDICT + lnCMNGSOON + lnFANDANGO + CNTWAIT3", data=mv)
print(sec4_5.summary())

# %% [markdown]
# ## 4.6 — Christensen and Greene's cost function (Table F4.4)
#
# The 123 electricity firms (the file's last 35 rows are holding
# companies): ln(C/Pf) on ln Q, ½ ln² Q, ln(Pl/Pf) and ln(Pk/Pf), and the
# efficient scale Q* = exp((1 − β_q)/β_qq), where average cost is lowest.
# Stata: `regress ...`, `nlcom exp((1-_b[lnQ])/_b[lnQ2])`.

# %%
cg = read("F4.4").iloc[:123].copy()
cg["lnC"] = np.log(cg["COST"] / cg["PF"])
cg["lnQ"] = np.log(cg["Q"])
cg["lnQ2"] = 0.5 * cg["lnQ"] ** 2
cg["lnPL"] = np.log(cg["PL"] / cg["PF"])
cg["lnPK"] = np.log(cg["PK"] / cg["PF"])
sec4_6 = sp.regress("lnC ~ lnQ + lnQ2 + lnPL + lnPK", data=cg)
mes = sp.nlcom(sec4_6, "exp((1 - lnQ)/lnQ2)")
sec4_6_scale = scalars(estimate=mes["estimate"], se=mes["se"])
print(sec4_6.summary(), sec4_6_scale, sep="\n\n")

# %% [markdown]
# ## 4.7 — Numerical accuracy: NIST's Filippelli data (Table F4.5)
#
# A tenth-degree polynomial in x; NIST certifies the estimates to 15
# digits (b0 = −1467.48961422980, b10 = −4.02962525080404e−5). The X'X
# matrix is close to singular. StatsPAI reproduces NIST's certified
# values. Stata's `regress Y X X2 ... X10` declares X2 and X4 collinear
# and drops them, so the reference in `stata/ch04.do` is the
# least-squares solution by a QR decomposition in Mata.

# %%
fil = read("F4.5")
for k in range(2, 11):
    fil[f"X{k}"] = fil["X"] ** k
sec4_7 = sp.regress("Y ~ X + " + " + ".join(f"X{k}" for k in range(2, 11)), data=fil)
print(sec4_7.params)

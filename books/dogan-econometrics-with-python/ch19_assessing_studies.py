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
# # Chapter 19 — Assessing Studies Based on Multiple Regression
#
# Doğan and Taşpınar, *Introduction to Econometrics with Python* (2026),
# [Chapter 19](https://osmdogan.github.io/Python_Book/Chapter9-AssessingStudies.html)
# (Stock and Watson, Chapter 9): two simulations of threats to internal
# validity (functional form, measurement error) and the Massachusetts test
# scores as a check of external validity, redone with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch19.do`](stata/ch19.do).
#
# The simulated data are drawn here with the book's seed and written to
# `<cache>/sim/`, where the Stata run reads them. The simulations use
# classical standard errors (`regress`), the Massachusetts models `HC1`
# (`vce(robust)`).
#
# Original code for this chapter:
# [`Chapter9-AssessingStudies.qmd`](original/Chapter9-AssessingStudies.qmd)
# ([sources and licence](original/README.md)).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from dg_data import CACHE, read
from dgfit import scalars, summ

warnings.filterwarnings("ignore", message="Unknown extension", module="openpyxl")

SIM = CACHE / "sim"
SIM.mkdir(parents=True, exist_ok=True)


def ftest(res, terms):
    t = sp.test(res, terms)
    return scalars(F=t["statistic"], p=t["pvalue"])


# %% [markdown]
# ## Misspecification of the functional form
#
# The true regression function is quadratic, Y = 3 + 2X + 1.5X² + u.

# %%
np.random.seed(123)
n = 300
X = np.random.uniform(0, 10, n)
Y = 3 + 2 * X + 1.5 * X ** 2 + np.random.normal(0, 2, n)
sim1 = pd.DataFrame({"X": X, "Y": Y})
sim1.to_csv(SIM / "ch19_functional_form.csv", index=False)

# regress Y X
sec19_1_linear = sp.regress("Y ~ X", data=sim1)
# regress Y X X2
sec19_1_quadratic = sp.regress("Y ~ X + I(X**2)", data=sim1)
print(sp.regtable(sec19_1_linear, sec19_1_quadratic))

xs = np.sort(X)
plt.figure(figsize=(6, 4))
plt.scatter(X, Y, color="steelblue", s=10)
plt.plot(xs, sec19_1_linear.params.iloc[0] + sec19_1_linear.params.iloc[1] * xs, label="Linear model", color="red")
b = sec19_1_quadratic.params.to_numpy()
plt.plot(xs, b[0] + b[1] * xs + b[2] * xs ** 2, label="Nonlinear model", color="black")
plt.xlabel("$X$")
plt.ylabel("$Y$")
plt.legend(frameon=False)
plt.show()

# %% [markdown]
# ## Errors-in-variables
#
# Y depends on X, but we observe X̃ = X + v with Var(v) = 4. The bias-corrected
# slope multiplies the OLS slope by (σ²_X + σ²_v)/σ²_X with σ²_X = 10²/12
# (the book: 1.358 → 2.009).

# %%
np.random.seed(123)
X = np.random.uniform(0, 10, n)
v = np.random.normal(0, 2, n)
X_tilde = X + v
Y = 3 + 2 * X + np.random.normal(0, 2, n)
sim2 = pd.DataFrame({"X": X, "X_tilde": X_tilde, "Y": Y})
sim2.to_csv(SIM / "ch19_measurement_error.csv", index=False)

# regress Y X_tilde
sec19_2_error = sp.regress("Y ~ X_tilde", data=sim2)
# regress Y X
sec19_2_true = sp.regress("Y ~ X", data=sim2)
print(sp.regtable(sec19_2_error, sec19_2_true))
s2x = 10 ** 2 / 12
sec19_2_corrected = scalars(b=sec19_2_error.params["X_tilde"] * (s2x + 4) / s2x)
print(sec19_2_corrected.params)

plt.figure(figsize=(6, 4))
plt.scatter(X, Y, color="steelblue", s=10)
plt.plot(xs, sec19_2_error.params.iloc[0] + sec19_2_error.params.iloc[1] * xs, label="Error model", color="red")
plt.plot(xs, sec19_2_true.params.iloc[0] + sec19_2_true.params.iloc[1] * xs, label="True model", color="black")
plt.xlabel("$X$")
plt.ylabel("$Y$")
plt.legend(frameon=False)
plt.show()

# %% [markdown]
# ## Test scores in Massachusetts and California
#
# Table 19.3, descriptive statistics. The book uses `DataFrame.describe()`,
# whose quartiles interpolate; here they follow Stata's `summarize, detail`.

# %%
mcas = read("mcas.xlsx")
ca = read("caschool.xlsx")
# summarize totsc4 tchratio pctel lnch_pct percap, detail
sec19_3_summ_ma = summ(mcas, ["totsc4", "tchratio", "pctel", "lnch_pct", "percap"])
# summarize testscr str el_pct meal_pct avginc, detail
sec19_3_summ_ca = summ(ca, ["testscr", "str", "el_pct", "meal_pct", "avginc"])
print(sp.sumstats(mcas, vars=["totsc4", "tchratio", "pctel", "lnch_pct", "percap"]))
print(sp.sumstats(ca, vars=["testscr", "str", "el_pct", "meal_pct", "avginc"]))

# %% [markdown]
# Test scores and district income in Massachusetts: linear, cubic and
# linear-log fits (classical standard errors, as in the book's figure).

# %%
# regress totsc4 percap
sec19_4_linear = sp.regress("totsc4 ~ percap", data=mcas)
# regress totsc4 percap percap2 percap3
sec19_4_cubic = sp.regress("totsc4 ~ percap + I(percap**2) + I(percap**3)", data=mcas)
# regress totsc4 lpercap
sec19_4_linlog = sp.regress("totsc4 ~ np.log(percap)", data=mcas)

grid = np.linspace(mcas.percap.min(), mcas.percap.max(), 500)
b = sec19_4_cubic.params.to_numpy()
plt.figure(figsize=(6, 4))
plt.scatter(mcas.percap, mcas.totsc4, color="steelblue", alpha=0.7)
plt.plot(grid, sec19_4_linear.params.iloc[0] + sec19_4_linear.params.iloc[1] * grid,
         label="Linear regression", color="black")
plt.plot(grid, b[0] + b[1] * grid + b[2] * grid ** 2 + b[3] * grid ** 3, label="Cubic regression", color="green")
plt.plot(grid, sec19_4_linlog.params.iloc[0] + sec19_4_linlog.params.iloc[1] * np.log(grid),
         label="Linear-log regression", color="red")
plt.xlabel("District income")
plt.ylabel("Test score")
plt.legend(frameon=False)
plt.show()

# %% [markdown]
# ### Table 19.4 — Models 1–6 for Massachusetts
#
# HiEL is 1 when the share of English learners is above its median.

# %%
mcas["hiel"] = (mcas.pctel > np.median(mcas.pctel)).astype(float)
inc3 = "percap + I(percap**2) + I(percap**3)"
specs = {
    1: "totsc4 ~ tchratio",
    2: "totsc4 ~ tchratio + pctel + lnch_pct + np.log(percap)",
    3: f"totsc4 ~ tchratio + pctel + lnch_pct + {inc3}",
    4: f"totsc4 ~ tchratio + I(tchratio**2) + I(tchratio**3) + pctel + lnch_pct + {inc3}",
    5: f"totsc4 ~ tchratio + hiel + hiel:tchratio + lnch_pct + {inc3}",
    6: f"totsc4 ~ tchratio + lnch_pct + {inc3}",
}
# regress totsc4 <regressors>, vce(robust)
for k, formula in specs.items():
    res = sp.regress(formula, data=mcas, robust="hc1")
    globals()[f"sec19_5_m{k}"] = res
    globals()[f"sec19_5_m{k}_fit"] = scalars(r2=res.r2, r2a=res.r2_adj)
print(sp.regtable(*[globals()[f"sec19_5_m{k}"] for k in specs]))

# %% [markdown]
# Robust F tests: the income polynomial in Model 3 (the book: 7.74), the STR
# polynomial in Model 4 (0.45) and the English-learner terms in Model 5 (1.58).

# %%
# test percap2 percap3          (Model 3)
sec19_5_m3_F = ftest(sec19_5_m3, "I(percap ** 2) I(percap ** 3)")
# test tchratio2 tchratio3          (Model 4)
sec19_5_m4_F = ftest(sec19_5_m4, "I(tchratio ** 2) I(tchratio ** 3)")
# test hiel hiel_tchratio          (Model 5)
sec19_5_m5_F = ftest(sec19_5_m5, "hiel hiel:tchratio")
for k in (3, 4, 5):
    print(f"Model {k}:", globals()[f"sec19_5_m{k}_F"].params.round(4).to_dict())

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
# # Chapter 18 — Nonlinear Regression Functions
#
# Doğan and Taşpınar, *Introduction to Econometrics with Python* (2026),
# [Chapter 18](https://osmdogan.github.io/Python_Book/Chapter8-NonlinearRegressions.html)
# (Stock and Watson, Chapter 8): polynomial, logarithmic and interaction
# models of the California test scores, redone with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch18.do`](stata/ch18.do).
#
# The book fits every model with `statsmodels` and `cov_type="HC1"`, which is
# Stata's `regress ..., vce(robust)`: `sp.regress(..., robust="hc1")`. Model 5
# of the empirical application uses `HC3` in the book; we keep it
# (`vce(hc3)` in Stata). StatsPAI keeps `I(x**2)` and `np.log(x)` terms of
# the formula; the Stata run generates the same variables.
#
# Original code for this chapter:
# [`Chapter8-NonlinearRegressions.qmd`](original/Chapter8-NonlinearRegressions.qmd)
# ([sources and licence](original/README.md)).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from dg_data import read
from dgfit import lc, scalars

warnings.filterwarnings("ignore", message="Unknown extension", module="openpyxl")

ca = read("caschool.xlsx", sheet_name="caschool", header=0)


def fit(res):
    """R-squared and adjusted R-squared of a model, as in the book's tables."""
    return scalars(r2=res.r2, r2a=res.r2_adj)


def ftest(res, terms):
    t = sp.test(res, terms)
    return scalars(F=t["statistic"], p=t["pvalue"])


# %% [markdown]
# ## Polynomials in district income

# %%
# regress testscr str, vce(robust)          (the scatter plots)
sec18_1_str = sp.regress("testscr ~ str", data=ca, robust="hc1")
# regress testscr avginc, vce(robust)
sec18_1_inc = sp.regress("testscr ~ avginc", data=ca, robust="hc1")

fig, axs = plt.subplots(1, 2, figsize=(10, 4))
for ax, res, x in zip(axs, (sec18_1_str, sec18_1_inc), ("str", "avginc")):
    ax.scatter(ca[x], ca.testscr, s=12, color="steelblue")
    xs = np.sort(ca[x].to_numpy())
    ax.plot(xs, res.params.iloc[0] + res.params.iloc[1] * xs, color="black", lw=1)
    ax.set_xlabel(x)
    ax.set_ylabel("testscr")
plt.tight_layout()
plt.show()

# %% [markdown]
# ### Table 18.1 — Linear, quadratic and cubic models

# %%
# regress testscr avginc, vce(robust)
sec18_2_linear = sp.regress("testscr ~ avginc", data=ca, robust="hc1")
# regress testscr avginc avginc2, vce(robust)
sec18_2_quadratic = sp.regress("testscr ~ avginc + I(avginc**2)", data=ca, robust="hc1")
# regress testscr avginc avginc2 avginc3, vce(robust)
sec18_2_cubic = sp.regress("testscr ~ avginc + I(avginc**2) + I(avginc**3)", data=ca, robust="hc1")
for k in ("linear", "quadratic", "cubic"):
    globals()[f"sec18_2_{k}_fit"] = fit(globals()[f"sec18_2_{k}"])
print(sp.regtable(sec18_2_linear, sec18_2_quadratic, sec18_2_cubic))

# %% [markdown]
# The cubic model in detail, and the robust F test that the quadratic and
# cubic terms are both zero (the book: F ≈ 37.7, p ≈ 9.0e-16).

# %%
print(sec18_2_cubic.summary())
# test avginc2 avginc3
sec18_2_cubic_F = ftest(sec18_2_cubic, "I(avginc ** 2) I(avginc ** 3)")
print(sec18_2_cubic_F.params)

# %%
xs = np.sort(ca.avginc.to_numpy())
plt.figure(figsize=(6, 5))
plt.scatter(ca.avginc, ca.testscr, s=12, color="black")
for res, label, color in ((sec18_2_linear, "Linear model", "steelblue"),
                          (sec18_2_quadratic, "Quadratic model", "red"),
                          (sec18_2_cubic, "Cubic model", "green")):
    b = res.params.to_numpy()
    plt.plot(xs, sum(b[j] * xs ** j for j in range(len(b))), color=color, lw=1, label=label)
plt.xlabel("District Income (X)")
plt.ylabel("Test Score (Y)")
plt.legend(frameon=False)
plt.show()

# %% [markdown]
# ## Logarithms
#
# Table 18.3: linear, quadratic, linear-log, log-linear and log-log models.

# %%
# regress testscr lavginc, vce(robust)
sec18_3_linlog = sp.regress("testscr ~ np.log(avginc)", data=ca, robust="hc1")
# regress ltestscr avginc, vce(robust)
sec18_3_loglin = sp.regress("np.log(testscr) ~ avginc", data=ca, robust="hc1")
# regress ltestscr lavginc, vce(robust)
sec18_3_loglog = sp.regress("np.log(testscr) ~ np.log(avginc)", data=ca, robust="hc1")
for k in ("linlog", "loglin", "loglog"):
    globals()[f"sec18_3_{k}_fit"] = fit(globals()[f"sec18_3_{k}"])
print(sp.regtable(sec18_2_linear, sec18_2_quadratic, sec18_3_linlog, sec18_3_loglin, sec18_3_loglog))

# %% [markdown]
# The predicted difference in test scores between districts with incomes of
# \$10,000 and \$11,000, and of \$40,000 and \$41,000, in the linear-log model
# (the book: 3.47 and 0.90), with their standard errors.

# %%
# lincom ln(1.1)*lavginc
sec18_3_linlog_10_11 = lc(sp.lincom(sec18_3_linlog, f"{float(np.log(11 / 10))!r}*np.log(avginc)"))
# lincom ln(41/40)*lavginc
sec18_3_linlog_40_41 = lc(sp.lincom(sec18_3_linlog, f"{float(np.log(41 / 40))!r}*np.log(avginc)"))
print(sec18_3_linlog_10_11.params["est"], sec18_3_linlog_40_41.params["est"])

# %%
fig, axs = plt.subplots(1, 2, figsize=(11, 4))
axs[0].scatter(ca.avginc, ca.testscr, s=12, color="black")
for res, f, label, color in ((sec18_2_linear, lambda x: [1, x], "Linear model", "steelblue"),
                             (sec18_2_quadratic, lambda x: [1, x, x ** 2], "Quadratic model", "red"),
                             (sec18_3_linlog, lambda x: [1, np.log(x)], "Linear-log model", "green")):
    axs[0].plot(xs, [np.dot(res.params, f(x)) for x in xs], color=color, lw=1, label=label)
axs[0].legend(frameon=False)
axs[1].scatter(ca.avginc, np.log(ca.testscr), s=12, color="black")
axs[1].plot(xs, sec18_3_loglin.params.iloc[0] + sec18_3_loglin.params.iloc[1] * xs,
            color="steelblue", lw=1, label="Log-linear model")
axs[1].plot(xs, sec18_3_loglog.params.iloc[0] + sec18_3_loglog.params.iloc[1] * np.log(xs),
            color="red", lw=1, label="Log-log model")
axs[1].legend(frameon=False)
for ax in axs:
    ax.set_xlabel("District Income (X)")
axs[0].set_ylabel("Test Score (Y)")
axs[1].set_ylabel("log(Test Score (Y))")
plt.show()

# %% [markdown]
# ## Interactions between independent variables
#
# ### Two binary variables (Table 18.4)

# %%
ca["histr"] = (ca.str >= 20).astype(float)
ca["hiel"] = (ca.el_pct >= 10).astype(float)
# regress testscr histr hiel histr_hiel, vce(robust)
sec18_4_binbin = sp.regress("testscr ~ histr + hiel + histr:hiel", data=ca, robust="hc1")
sec18_4_binbin_fit = fit(sec18_4_binbin)
print(sec18_4_binbin.summary())

# %% [markdown]
# ### A continuous and a binary variable (Table 18.5)
#
# The slope on STR is −0.97 when HiEL = 0 and −0.97 − 1.28 = −2.25 when
# HiEL = 1; the robust F test that HiEL and STR × HiEL are both zero
# (the book: F ≈ 89.9).

# %%
# regress testscr str hiel str_hiel, vce(robust)
sec18_4_conbin = sp.regress("testscr ~ str + hiel + str:hiel", data=ca, robust="hc1")
sec18_4_conbin_fit = fit(sec18_4_conbin)
# lincom str + str_hiel
sec18_4_conbin_slope1 = lc(sp.lincom(sec18_4_conbin, "str + str:hiel"))
# test hiel str_hiel
sec18_4_conbin_F = ftest(sec18_4_conbin, "hiel str:hiel")
print(sec18_4_conbin.summary())
print(sec18_4_conbin_F.params)

b = sec18_4_conbin.params
x = np.sort(ca.str.to_numpy())
plt.figure(figsize=(5, 3))
plt.plot(x, b["Intercept"] + b["str"] * x, color="steelblue", label="HiEL = 0")
plt.plot(x, b["Intercept"] + b["hiel"] + (b["str"] + b["str:hiel"]) * x, color="black", label="HiEL = 1")
plt.xlabel("Student-teacher ratio")
plt.ylabel("Predicted test score")
plt.legend(frameon=False)
plt.show()

# %% [markdown]
# ### Two continuous variables (Table 18.6)
#
# The effect of STR at the median share of English learners (the book uses
# the rounded median 8.85: −1.11).

# %%
# regress testscr str el_pct str_el, vce(robust)
sec18_4_concon = sp.regress("testscr ~ str + el_pct + str:el_pct", data=ca, robust="hc1")
sec18_4_concon_fit = fit(sec18_4_concon)
med_el = float(np.median(ca.el_pct))
# summarize el_pct, detail; lincom str + r(p50)*str_el
sec18_4_concon_median = lc(sp.lincom(sec18_4_concon, f"str + {med_el!r}*str:el_pct"))
print(sec18_4_concon.summary())
print("median PctEL", med_el, "effect of STR", sec18_4_concon_median.params["est"])

# %% [markdown]
# ## Nonlinear effects on test scores of the student–teacher ratio
#
# Table 18.7: seven models.

# %%
cubic = "str + I(str**2) + I(str**3)"
specs = {
    1: ("testscr ~ str + el_pct + meal_pct", "hc1"),
    2: ("testscr ~ str + el_pct + meal_pct + np.log(avginc)", "hc1"),
    3: ("testscr ~ str + hiel + hiel:str", "hc1"),
    4: ("testscr ~ str + hiel + hiel:str + meal_pct + np.log(avginc)", "hc1"),
    5: (f"testscr ~ {cubic} + hiel + meal_pct + np.log(avginc)", "hc3"),
    6: (f"testscr ~ {cubic} + hiel + hiel:str + hiel:I(str**2) + hiel:I(str**3) + meal_pct + np.log(avginc)",
        "hc1"),
    7: (f"testscr ~ {cubic} + el_pct + meal_pct + np.log(avginc)", "hc1"),
}
# regress testscr <regressors>, vce(robust)   (Model 5: vce(hc3))
for k, (formula, vce) in specs.items():
    res = sp.regress(formula, data=ca, robust=vce)
    globals()[f"sec18_5_m{k}"] = res
    globals()[f"sec18_5_m{k}_fit"] = fit(res)
print(sp.regtable(*[globals()[f"sec18_5_m{k}"] for k in specs]))

# %% [markdown]
# Is the relation nonlinear (Model 5: F ≈ 5)? Does the effect of STR depend on
# HiEL (Model 6)? The book's text gives F ≈ 2.19 for Model 6; the data give
# 2.69 (p = 0.046), the value in Stock and Watson's Table 8.3.

# %%
# test str2 str3          (Model 5)
sec18_5_m5_F = ftest(sec18_5_m5, "I(str ** 2) I(str ** 3)")
# test hiel_str hiel_str2 hiel_str3          (Model 6)
sec18_5_m6_F = ftest(sec18_5_m6, "hiel:str hiel:I(str ** 2) hiel:I(str ** 3)")
print(sec18_5_m5_F.params, sec18_5_m6_F.params, sep="\n")

# %% [markdown]
# The effect of reducing STR by two: in Model 2 it is −2 × β̂₁ (the book: 1.46),
# in Model 5 it depends on where one starts; from 20 to 18 (the book: 3.3,
# from rounded coefficients; the unrounded estimates give 3.0).

# %%
# lincom -2*str          (Model 2)
sec18_5_m2_effect = lc(sp.lincom(sec18_5_m2, "-2*str"))
# lincom -2*str + (18^2-20^2)*str2 + (18^3-20^3)*str3          (Model 5)
sec18_5_m5_effect = lc(sp.lincom(
    sec18_5_m5, f"-2*str + {18 ** 2 - 20 ** 2}*I(str ** 2) + {18 ** 3 - 20 ** 3}*I(str ** 3)"))
print(sec18_5_m2_effect.params["est"], sec18_5_m5_effect.params["est"])

# %% [markdown]
# The estimated regression functions, with the other regressors at their
# sample means (Figures 18.9 and 18.10).

# %%
grid = np.arange(14, 26.01, 0.01)
means = {v: ca[v].mean() for v in ("el_pct", "meal_pct", "hiel")}
lninc = np.log(ca.avginc.mean())  # the book takes the log of the mean income


def predict(res, values):
    return sum(res.params[t] * values[t] for t in res.params.index)


def row(s, hiel):
    return {"Intercept": 1, "str": s, "I(str ** 2)": s ** 2, "I(str ** 3)": s ** 3, "hiel": hiel,
            "hiel:str": hiel * s, "hiel:I(str ** 2)": hiel * s ** 2, "hiel:I(str ** 3)": hiel * s ** 3,
            "el_pct": means["el_pct"], "meal_pct": means["meal_pct"], "np.log(avginc)": lninc}


fig, axs = plt.subplots(1, 2, figsize=(11, 5))
axs[0].scatter(ca.str, ca.testscr, s=12, color="steelblue")
for k, color in ((2, "blue"), (5, "red"), (7, "black")):
    res = globals()[f"sec18_5_m{k}"]
    axs[0].plot(grid, predict(res, row(grid, means["hiel"])), color=color, lw=2, label=f"Model {k}")
for h, color in ((0, "steelblue"), (1, "black")):
    sel = ca.hiel == h
    axs[1].scatter(ca.str[sel], ca.testscr[sel], s=12, color=color, label=f"HiEL = {h}")
    axs[1].plot(grid, predict(sec18_5_m6, row(grid, h)), lw=2, color="blue" if h == 0 else "red",
                label=f"Model 6 with HiEL = {h}")
for ax in axs:
    ax.set_xlim(13, 27)
    ax.set_ylim(600, 725)
    ax.set_xlabel("STR (X)")
    ax.set_ylabel("Test Score (Y)")
    ax.legend(loc="upper right", frameon=False)
plt.show()

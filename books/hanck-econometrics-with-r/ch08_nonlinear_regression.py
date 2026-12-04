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
# # Chapter 8 — Nonlinear Regression Functions
#
# Hanck, Arnold, Gerber and Schmelzer, *Introduction to Econometrics with R*
# ([online book](https://www.econometrics-with-r.org/8-nrf.html)), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch08.do`](stata/ch08.do).
#
# R formulas carry over to `sp.regress` almost unchanged: `I(income^2)`
# becomes `I(income**2)`, `log(income)` `np.log(income)`,
# `poly(income, degree = 3, raw = TRUE)` the three powers, and `HiSTR *
# HiEL` / `size:HiEL` stay as they are. `predict(model, newdata = ...)` is
# `model.predict(newdata)`. Every table of the book uses HC1 standard
# errors (`vcovHC(..., type = "HC1")`), i.e. `robust="hc1"`; Stata
# `vce(robust)`.
#
# Original code for this chapter: [`08-ch8.Rmd`](original/08-ch8.Rmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from hk_data import CACHE, aer
from hkfit import scalars

SIM = CACHE / "sim"
SIM.mkdir(parents=True, exist_ok=True)

CASchools = aer("CASchools")
CASchools["size"] = CASchools.students / CASchools.teachers
CASchools["score"] = (CASchools.read + CASchools.math) / 2

# %% [markdown]
# ## 8.1 A general strategy: test scores and district income
#
# R: `cor(income, score)`; the linear and the quadratic regression on
# district income, the latter with robust standard errors.

# %%
sec8_1_cor = sp.pwcorr(CASchools, vars=["income", "score"], output="dataframe").loc["income", "score"]
sec8_1_linear = sp.regress("score ~ income", data=CASchools)
sec8_1_quadratic = sp.regress("score ~ income + I(income**2)", data=CASchools, robust="hc1")
print(sp.regtable(sec8_1_linear, sec8_1_quadratic, model_names=["Linear", "Quadratic (HC1)"]))

order = np.argsort(CASchools.income.to_numpy())
plt.scatter(CASchools.income, CASchools.score, s=8, color="steelblue")
plt.plot(CASchools.income.iloc[order], sec8_1_linear.fitted_values()[order], color="red", lw=2, label="linear")
plt.plot(CASchools.income.iloc[order], sec8_1_quadratic.fitted_values()[order], color="green", lw=2, label="quadratic")
plt.xlabel("District Income (thousands of dollars)")
plt.ylabel("Test Score")
plt.legend()
plt.show()

# %% [markdown]
# ## 8.2 Nonlinear functions of a single independent variable
#
# ### Polynomials
#
# R: `lm(score ~ poly(income, degree = 3, raw = TRUE))`; the test that the
# quadratic and cubic terms are zero, first with
# `linearHypothesis(..., white.adj = "hc1")`, then the classical
# `summary()` and `coeftest()` with HC1, then
# `linearHypothesis(..., vcov. = vcovHC, type = "HC1")` (the same robust
# test again).

# %%
cubic = sp.regress("score ~ income + I(income**2) + I(income**3)", data=CASchools)
sec8_2_cubic = cubic
sec8_2_cubic_hc1 = sp.regress("score ~ income + I(income**2) + I(income**3)", data=CASchools, robust="hc1")
sec8_2_cubic_F = sp.test(sec8_2_cubic_hc1, ["I(income ** 2) = 0", "I(income ** 3) = 0"])
sec8_2_cubic_F_p = sec8_2_cubic_F["pvalue"]
print(sec8_2_cubic.summary())
print(sec8_2_cubic_hc1.summary())
print(f"F = {sec8_2_cubic_F['statistic']:.4f}, p = {sec8_2_cubic_F['pvalue']:.3g}")

# %% [markdown]
# R: the predicted change in test scores when income rises from 10 to 11
# and from 40 to 41 (thousand dollars), from the quadratic model.

# %%
quad = sp.regress("score ~ income + I(income**2)", data=CASchools)
yh = quad.predict(pd.DataFrame({"income": [10.0, 11.0, 40.0, 41.0]}))
sec8_2_quad_change = scalars(d10=yh[1] - yh[0], d40=yh[3] - yh[2])
print(sec8_2_quad_change.params)

# %% [markdown]
# ### Logarithms
#
# R: the linear-log model with HC1 standard errors and its predicted
# changes at the same incomes; the log-linear and log-log models; the
# polynomial in `log(income)`; and the adjusted $R^2$ of all six
# nonlinear specifications.

# %%
sec8_2_linlog = sp.regress("score ~ np.log(income)", data=CASchools, robust="hc1")
yh = sec8_2_linlog.predict(pd.DataFrame({"income": [10.0, 11.0, 40.0, 41.0]}))
sec8_2_linlog_change = scalars(d10=yh[1] - yh[0], d40=yh[3] - yh[2])
sec8_2_loglin = sp.regress("np.log(score) ~ income", data=CASchools, robust="hc1")
sec8_2_loglog = sp.regress("np.log(score) ~ np.log(income)", data=CASchools, robust="hc1")
sec8_2_polylog = sp.regress("score ~ np.log(income) + I(np.log(income)**2) + I(np.log(income)**3)",
                            data=CASchools, robust="hc1")
print(sp.regtable(sec8_2_linlog, sec8_2_loglin, sec8_2_loglog, sec8_2_polylog,
                  model_names=["linear-log", "log-linear", "log-log", "polyLog"]))
sec8_2_adj_R2 = scalars(quadratic=quad.r2_adj, cubic=cubic.r2_adj, LinearLog=sec8_2_linlog.r2_adj,
                        LogLinear=sec8_2_loglin.r2_adj, LogLog=sec8_2_loglog.r2_adj,
                        polyLog=sec8_2_polylog.r2_adj)
print(sec8_2_adj_R2.params.rename("adj_R2"))

fig, axs = plt.subplots(1, 2, figsize=(10, 3.5))
inc = CASchools.income.iloc[order]
axs[0].scatter(CASchools.income, CASchools.score, s=8, color="steelblue")
axs[0].plot(inc, sec8_2_linlog.fitted_values()[order], color="red", lw=2, label="Linear-Log")
axs[0].plot(inc, sec8_2_cubic.fitted_values()[order], color="magenta", lw=2, label="Cubic")
axs[0].legend()
axs[1].scatter(np.log(CASchools.income), np.log(CASchools.score), s=8, color="steelblue")
axs[1].plot(np.log(inc), sec8_2_loglog.fitted_values()[order], color="green", lw=2, label="Log-Log")
axs[1].legend()
plt.tight_layout()
plt.show()

# %% [markdown]
# ## 8.3 Interactions between independent variables
#
# ### Two binary variables
#
# R: `HiSTR <- size >= 20`, `HiEL <- english >= 10`,
# `lm(score ~ HiSTR * HiEL)` with HC1 standard errors and the predicted
# score in the four cells.

# %%
CASchools["HiSTR"] = (CASchools["size"] >= 20).astype(float)
CASchools["HiEL"] = (CASchools.english >= 10).astype(float)
sec8_3_bi = sp.regress("score ~ HiSTR * HiEL", data=CASchools, robust="hc1")
print(sec8_3_bi.summary())
cells = pd.DataFrame({"HiSTR": [0.0, 0, 1, 1], "HiEL": [0.0, 1, 0, 1]})
yh = sec8_3_bi.predict(cells)
sec8_3_bi_pred = scalars(**{f"S{int(s)}E{int(e)}": v for s, e, v in zip(cells.HiSTR, cells.HiEL, yh)})
print(sec8_3_bi_pred.params)

# %% [markdown]
# R: `set.seed(1)`; an artificial example with $Y = 450 + 150 X + 500 D
# + 50 XD + u$ to show three specifications of a continuous and a binary
# regressor: different intercepts, different intercepts and slopes, and
# the same intercept with different slopes, all for `log(Y)`. About 9% of
# the simulated $Y$ are negative; R's `log()` gives `NaN` and `lm()` drops
# those rows, as `sp.regress` (and Stata's `ln()`, missing) do.

# %%
rng = np.random.default_rng(1)
art = pd.DataFrame({"X": rng.uniform(0, 15, 200), "D": rng.integers(0, 2, 200).astype(float)})
art["Y"] = 450 + 150 * art.X + 500 * art.D + 50 * art.X * art.D + rng.normal(0, 300, 200)
art.to_csv(SIM / "ch08_interactions.csv", index=False)
sec8_3_mod1 = sp.regress("np.log(Y) ~ X + D", data=art)
sec8_3_mod2 = sp.regress("np.log(Y) ~ X + D + X:D", data=art)
sec8_3_mod3 = sp.regress("np.log(Y) ~ X + X:D", data=art)
print(sp.regtable(sec8_3_mod1, sec8_3_mod2, sec8_3_mod3))

# %% [markdown]
# ### A continuous and a binary variable; two continuous variables
#
# R: `lm(score ~ size + HiEL + size * HiEL)` and
# `lm(score ~ size + english + english * size)`, both with HC1 standard
# errors (R keeps one `size:HiEL` term), and `summary(english)`.

# %%
sec8_3_bci = sp.regress("score ~ size + HiEL + size:HiEL", data=CASchools, robust="hc1")
sec8_3_cci = sp.regress("score ~ size + english + size:english", data=CASchools, robust="hc1")
print(sp.regtable(sec8_3_bci, sec8_3_cci))
print(sp.sumstats(CASchools, vars=["english"], stats=["min", "p25", "median", "mean", "p75", "max"],
                  percentile_method="linear"))

# %% [markdown]
# ### Application: demand for economic journals
#
# R: `data("Journals")`; price per citation, age, characters (in
# millions); four log-log specifications with HC1 standard errors, and the
# robust test that the quadratic and cubic terms of model (III) are zero.

# %%
J = aer("Journals")
J["PricePerCitation"] = J.price / J.citations
J["Age"] = 2000 - J.foundingyear
J["Characters"] = J.charpp * J.pages / 10**6
J["Subscriptions"] = J.subs
print(sp.sumstats(J, vars=["PricePerCitation"], stats=["min", "p25", "median", "mean", "p75", "max"]))

lp, la, lc = "np.log(PricePerCitation)", "np.log(Age)", "np.log(Characters)"
sec8_3_J1 = sp.regress(f"np.log(Subscriptions) ~ {lp}", data=J, robust="hc1")
sec8_3_J2 = sp.regress(f"np.log(Subscriptions) ~ {lp} + {la} + {lc}", data=J, robust="hc1")
sec8_3_J3 = sp.regress(f"np.log(Subscriptions) ~ {lp} + I({lp}**2) + I({lp}**3) + {la} + {la}:{lp} + {lc}",
                       data=J, robust="hc1")
sec8_3_J4 = sp.regress(f"np.log(Subscriptions) ~ {lp} + {la} + {la}:{lp} + {lc}", data=J, robust="hc1")
print(sp.regtable(sec8_3_J1, sec8_3_J2, sec8_3_J3, sec8_3_J4, model_names=["(I)", "(II)", "(III)", "(IV)"]))
names = sec8_3_J3.params.index
sec8_3_J3_F = sp.test(sec8_3_J3, [f"{names[2]} = 0", f"{names[3]} = 0"])
print(f"F = {sec8_3_J3_F['statistic']:.4f}, p = {sec8_3_J3_F['pvalue']:.4f}")

fig, axs = plt.subplots(1, 2, figsize=(10, 3.5))
lx, ly = np.log(J.PricePerCitation), np.log(J.Subscriptions)
g = np.linspace(lx.min(), lx.max(), 2)
b = sec8_3_J1.params
axs[0].scatter(lx, ly, s=8, color="steelblue")
axs[0].plot(g, b.iloc[0] + b.iloc[1] * g, color="darkred", lw=2)
b = sec8_3_J4.params
for age, col in ((80, "darkred"), (5, "darkgreen")):
    axs[1].plot(g, b.iloc[0] + b.iloc[2] * np.log(age) + b.iloc[4] * np.log(J.Characters.mean())
                + (b.iloc[1] + b.iloc[3] * np.log(age)) * g, color=col, lw=2, label=f"Age = {age}")
axs[1].scatter(lx, ly, s=8, color="steelblue")
axs[1].legend()
plt.tight_layout()
plt.show()

# %% [markdown]
# ## 8.4 Nonlinear effects on test scores of the student–teacher ratio
#
# R: seven specifications (the book's `stargazer` table, HC1 standard
# errors) and the robust test that the three interactions of model (6)
# are zero.

# %%
li = "np.log(income)"
specs = {
    1: "size + english + lunch",
    2: f"size + english + lunch + {li}",
    3: "size + HiEL + HiEL:size",
    4: f"size + HiEL + HiEL:size + lunch + {li}",
    5: f"size + I(size**2) + I(size**3) + HiEL + lunch + {li}",
    6: f"size + I(size**2) + I(size**3) + HiEL + HiEL:size + HiEL:I(size**2) + HiEL:I(size**3) + lunch + {li}",
    7: f"size + I(size**2) + I(size**3) + english + lunch + {li}",
}
for j, rhs in specs.items():
    globals()[f"sec8_4_TS{j}"] = sp.regress(f"score ~ {rhs}", data=CASchools, robust="hc1")
print(sp.regtable(*[globals()[f"sec8_4_TS{j}"] for j in specs], model_names=[f"({j})" for j in specs]))
sec8_4_TS6_F = sp.test(sec8_4_TS6, ["HiEL:size = 0", "HiEL:I(size ** 2) = 0", "HiEL:I(size ** 3) = 0"])
print(f"F = {sec8_4_TS6_F['statistic']:.4f}, p = {sec8_4_TS6_F['pvalue']:.4f}")

# %% [markdown]
# The book's two figures: regression functions (2), (5) and (7) at the
# means of the other regressors, and model (6) for `HiEL` 0 and 1.

# %%
grid = np.arange(16, 24.0001, 0.05)
new = pd.DataFrame({"size": grid, "english": CASchools.english.mean(), "lunch": CASchools.lunch.mean(),
                    "income": CASchools.income.mean(), "HiEL": CASchools.HiEL.mean()})
fig, axs = plt.subplots(1, 2, figsize=(10, 3.5))
axs[0].scatter(CASchools["size"], CASchools.score, s=8, color="steelblue")
for j, col in ((2, "red"), (5, "black"), (7, "green")):
    axs[0].plot(grid, globals()[f"sec8_4_TS{j}"].predict(new), color=col, lw=2, label=f"({j})")
axs[0].legend()
grid = np.arange(12, 28.0001, 0.05)
new = pd.DataFrame({"size": grid, "english": CASchools.english.mean(), "lunch": CASchools.lunch.mean(),
                    "income": CASchools.income.mean(), "HiEL": 0.0})
axs[1].scatter(CASchools["size"][CASchools.HiEL == 0], CASchools.score[CASchools.HiEL == 0], s=8, color="gray")
axs[1].scatter(CASchools["size"][CASchools.HiEL == 1], CASchools.score[CASchools.HiEL == 1], s=8, color="steelblue")
axs[1].plot(grid, sec8_4_TS6.predict(new), color="gray", lw=2, label="HiEL = 0")
axs[1].plot(grid, sec8_4_TS6.predict(new.assign(HiEL=1.0)), color="steelblue", lw=2, label="HiEL = 1")
axs[1].legend()
plt.tight_layout()
plt.show()

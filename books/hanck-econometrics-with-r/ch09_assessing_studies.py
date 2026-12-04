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
# # Chapter 9 — Assessing Studies Based on Multiple Regression
#
# Hanck, Arnold, Gerber and Schmelzer, *Introduction to Econometrics with R*
# ([online book](https://www.econometrics-with-r.org/9-asbomr.html)), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch09.do`](stata/ch09.do).
#
# The threats to internal validity are illustrated with simulated data
# (drawn once with NumPy and saved for the Stata run); the external
# validity study re-estimates the California models on AER's
# `MASchools`, with HC1 standard errors (`robust="hc1"`) and robust
# $F$-tests (`sp.test`), as in the book's Table 9.2.
#
# Original code for this chapter: [`09-ch9.Rmd`](original/09-ch9.Rmd)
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
CASchools["STR"] = CASchools.students / CASchools.teachers
CASchools["score"] = (CASchools.read + CASchools.math) / 2
CASchools["HiEL"] = (CASchools.english >= 10).astype(float)
TestScore_mod2 = sp.regress("score ~ STR + english + lunch + np.log(income)", data=CASchools)

# %% [markdown]
# ## 9.2 Threats to internal validity
#
# ### Misspecification of the functional form
#
# R: `set.seed(3)`; $Y = X^2 + u$, fitted with a straight line.

# %%
rng = np.random.default_rng(3)
ms = pd.DataFrame({"X": rng.uniform(-5, 5, 100)})
ms["Y"] = ms.X**2 + rng.standard_normal(100)
ms.to_csv(SIM / "ch09_misspec.csv", index=False)
sec9_2_misspec = sp.regress("Y ~ X", data=ms)
print(sec9_2_misspec.params)
g = np.linspace(-5, 5, 200)
plt.scatter(ms.X, ms.Y, s=10, color="steelblue")
plt.plot(g, sec9_2_misspec.params.iloc[0] + sec9_2_misspec.params.iloc[1] * g, color="darkred", label="Linear")
plt.plot(g, g**2, color="black", ls="--", label="True")
plt.legend()
plt.show()

# %% [markdown]
# ### Measurement error and errors-in-variables bias
#
# R: 1,000 draws of $(X, Y)$ from a bivariate normal with means (50, 100),
# variances 10 and covariance 5, so the population slope is 0.5; adding
# noise with variance 10 to $X$ halves the estimated slope (classical
# measurement error: attenuation by $10/(10+10)$).

# %%
rng = np.random.default_rng(1)
dat = pd.DataFrame(rng.multivariate_normal([50, 100], [[10, 5], [5, 10]], 1000), columns=["X", "Y"])
dat["Xerr"] = dat.X + rng.normal(0, np.sqrt(10), 1000)
dat.to_csv(SIM / "ch09_measerr.csv", index=False)
sec9_2_noerror = sp.regress("Y ~ X", data=dat)
sec9_2_error = sp.regress("Y ~ Xerr", data=dat)
print(sp.regtable(sec9_2_noerror, sec9_2_error, model_names=["no error", "with error"]))

# %% [markdown]
# ### Missing data and sample selection
#
# R: from the same kind of data, (1) drop 500 points at random,
# (2) drop all points with $X \ge 45$ (a selection on the regressor), (3) keep only the points with
# $X \le 55$ and $Y \ge 100$. Only the last, a selection on $Y$, biases
# the slope.

# %%
rng = np.random.default_rng(11)
sel = pd.DataFrame(rng.multivariate_normal([50, 100], [[10, 5], [5, 10]], 1000), columns=["X", "Y"])
sel["random"] = 0.0
sel.loc[rng.choice(1000, 500, replace=False), "random"] = 1.0
sel.to_csv(SIM / "ch09_selection.csv", index=False)
sec9_2_c1 = sp.regress("Y ~ X", data=sel[sel.random == 0])
sec9_2_c2 = sp.regress("Y ~ X", data=sel[sel.X < 45])
sec9_2_c3 = sp.regress("Y ~ X", data=sel[(sel.X <= 55) & (sel.Y >= 100)])
print(sp.regtable(sec9_2_c1, sec9_2_c2, sec9_2_c3, model_names=["random", "X < 45", "X <= 55, Y >= 100"]))

# %% [markdown]
# ### Simultaneous causality
#
# R: `CigarettesSW` in 1995, `lm(log(packs) ~ log(price))`: the slope is
# not a demand elasticity, since price and quantity are determined
# together.

# %%
cig = aer("CigarettesSW")
c1995 = cig[cig.year == 1995]
sec9_2_cigcon = sp.regress("np.log(packs) ~ np.log(price)", data=c1995)
print(sec9_2_cigcon.summary())

# %% [markdown]
# ## 9.4 Example: test scores and class size
#
# R: `data("MASchools")`, with `score4` and `stratio` as the score and the
# student–teacher ratio; the book's Table 9.1 compares the means and
# standard deviations of five variables in the two states.

# %%
MA = aer("MASchools")
MA["score"] = MA.score4
MA["STR"] = MA.stratio
vars_ = ["score", "STR", "english", "lunch", "income"]
tab = pd.DataFrame({"CA_mean": CASchools[vars_].mean(), "CA_sd": CASchools[vars_].std(),
                    "MA_mean": MA[vars_].mean(), "MA_sd": MA[vars_].std()})
print(tab.round(2))
sec9_4_table = scalars(**{f"{c}_{v}": tab.loc[v, c] for c in tab.columns for v in vars_})

# %% [markdown]
# R: the linear, linear-log and cubic regressions of the score on income
# in Massachusetts.

# %%
sec9_4_MA_linear = sp.regress("score ~ income", data=MA)
sec9_4_MA_linlog = sp.regress("score ~ np.log(income)", data=MA)
sec9_4_MA_cubic = sp.regress("score ~ income + I(income**2) + I(income**3)", data=MA)
print(sp.regtable(sec9_4_MA_linear, sec9_4_MA_linlog, sec9_4_MA_cubic,
                  model_names=["Linear", "Linear-Log", "Cubic"]))

order = np.argsort(MA.income.to_numpy())
plt.scatter(MA.income, MA.score, s=8, color="steelblue")
for fit, col, lab in ((sec9_4_MA_linear, "black", "Linear"), (sec9_4_MA_linlog, "red", "Linear-Log"),
                      (sec9_4_MA_cubic, "green", "Cubic")):
    plt.plot(MA.income.iloc[order], fit.fitted_values()[order], color=col, label=lab)
plt.xlim(0, 50)
plt.ylim(620, 780)
plt.legend()
plt.show()

# %% [markdown]
# R: Table 9.2, six specifications with HC1 standard errors
# (`HiEL` is English learners above the median), and the robust
# $F$-tests the book reports below it.

# %%
MA["HiEL"] = (MA.english > MA.english.median()).astype(float)
inc = "income + I(income**2) + I(income**3)"
TSMA = {
    1: "STR",
    2: "STR + english + lunch + np.log(income)",
    3: f"STR + english + lunch + {inc}",
    4: f"STR + I(STR**2) + I(STR**3) + english + lunch + {inc}",
    5: "STR + HiEL + I(income**2) + I(income**3) + HiEL:STR + lunch + income",
    6: "STR + I(income**2) + I(income**3) + lunch + income",
}
for j, rhs in TSMA.items():
    globals()[f"sec9_4_TSMA{j}"] = sp.regress(f"score ~ {rhs}", data=MA, robust="hc1")
print(sp.regtable(*[globals()[f"sec9_4_TSMA{j}"] for j in TSMA], model_names=[f"({j})" for j in TSMA]))

sq = ["I(income ** 2) = 0", "I(income ** 3) = 0"]
sec9_4_F3_inc = sp.test(sec9_4_TSMA3, sq)
sec9_4_F4_str = sp.test(sec9_4_TSMA4, ["STR = 0", "I(STR ** 2) = 0", "I(STR ** 3) = 0"])
sec9_4_F4_str23 = sp.test(sec9_4_TSMA4, ["I(STR ** 2) = 0", "I(STR ** 3) = 0"])
sec9_4_F4_inc = sp.test(sec9_4_TSMA4, sq)
sec9_4_F5_str = sp.test(sec9_4_TSMA5, ["STR = 0", "HiEL:STR = 0"])
sec9_4_F5_inc = sp.test(sec9_4_TSMA5, sq)
sec9_4_F5_hiel = sp.test(sec9_4_TSMA5, ["HiEL = 0", "HiEL:STR = 0"])
sec9_4_F6_inc = sp.test(sec9_4_TSMA6, sq)
for k in ("F3_inc", "F4_str", "F4_str23", "F4_inc", "F5_str", "F5_inc", "F5_hiel", "F6_inc"):
    t = globals()[f"sec9_4_{k}"]
    print(f"{k:>9}: F = {t['statistic']:.3f}, p = {t['pvalue']:.4f}")

# %% [markdown]
# R: the effect of reducing the student–teacher ratio by two, in standard
# deviations of the score: model (3) for Massachusetts, model (2) for
# California.

# %%
sec9_4_effect = scalars(MA=sec9_4_TSMA3.params["STR"] / MA.score.std() * (-2),
                        CA=TestScore_mod2.params["STR"] / CASchools.score.std() * (-2))
print(sec9_4_effect.params)

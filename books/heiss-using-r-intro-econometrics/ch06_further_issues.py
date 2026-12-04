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
# # Chapter 6 — Multiple regression analysis: further issues
#
# Heiss and Brunner, *Using R for Introductory Econometrics* (2nd ed.),
# Chapter 6, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch06.do`](stata/ch06.do).
#
# The book's `predict(reg, X, interval="confidence")` (or
# `interval="prediction"`) is
# `model.predict(newdata=X, what="confidence")` (the interval for the
# expected value) or `what="prediction"` (for a new observation); both
# return the prediction, its standard error and the interval. Stata:
# `predict, xb`, `predict, stdp` and `predict, stdf` on appended rows.
#
# Original code for this chapter:
# [`URfIE-downloads/06/`](original/URfIE-downloads/06/)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from hr_data import data
from hrfit import scalars


def pred(model, newdata, what="confidence", alpha=0.05):
    """Prediction, standard error and interval, as one example (terms yhat1, se1, lo1, hi1, ...)."""
    p = model.predict(newdata=newdata, what=what, alpha=alpha)
    out = {}
    for i, row in enumerate(p.itertuples(index=False), start=1):
        out.update({f"yhat{i}": row.yhat, f"se{i}": row.se, f"lo{i}": row.lower, f"hi{i}": row.upper})
    return scalars(**out)


# %% [markdown]
# ## 6.1 Model formulae
#
# ### `Data-Scaling.R` — effects of data scaling
#
# Birth weight in ounces and in pounds, cigarettes and packs: the formula
# can rescale a variable itself, `I(bwght/16)`.
#
# Stata: `regress bwght cigs faminc`, then `bwght_lbs` and `packs`.

# %%
bwght = data("bwght")
sec6_1_scaling_oz = sp.regress("bwght ~ cigs + faminc", data=bwght)
bwght["bwght_lbs"] = bwght["bwght"] / 16
sec6_1_scaling_lbs = sp.regress("bwght_lbs ~ cigs + faminc", data=bwght)
sec6_1_scaling_lbs2 = sp.regress("I(bwght/16) ~ cigs + faminc", data=bwght)
sec6_1_scaling_packs = sp.regress("bwght ~ I(cigs/20) + faminc", data=bwght)
print(sp.regtable(sec6_1_scaling_oz, sec6_1_scaling_lbs, sec6_1_scaling_lbs2, sec6_1_scaling_packs))

# %% [markdown]
# ### `Example-6-1.R` — effects of pollution on housing prices, standardized variables
#
# The book standardizes every variable and fits the model through the
# origin (so the residual degrees of freedom are n − 5). The coefficients
# are Stata's `regress ..., beta`; the standard errors are those of the
# regression of the standardized variables without a constant.
#
# Stata: `egen std(...)`, `regress price_sc nox_sc crime_sc rooms_sc dist_sc stratio_sc, noconstant`.

# %%
hprice2 = data("hprice2")


def scale(x):
    return (x - np.mean(x)) / np.std(x, ddof=1)


for v in ["price", "nox", "crime", "rooms", "dist", "stratio"]:
    hprice2[f"{v}_sc"] = scale(hprice2[v])
ex6_1 = sp.regress("price_sc ~ 0 + nox_sc + crime_sc + rooms_sc + dist_sc + stratio_sc", data=hprice2)
print(pd.DataFrame({"b": ex6_1.params, "se": ex6_1.std_errors, "t": ex6_1.tvalues,
                    "pval": ex6_1.pvalues}).round(4))

# %% [markdown]
# ### `Formula-Logarithm.R`
#
# Stata: `regress lprice lnox rooms`.

# %%
sec6_2_formula_log = sp.regress("np.log(price) ~ np.log(nox) + rooms", data=hprice2)
print(sec6_2_formula_log.summary())

# %% [markdown]
# ### `Example-6-2.R`, `Example-6-2-Anova.R` — a quadratic in rooms
#
# `linearHypothesis(res, matchCoefs(res, "rooms"))` is the joint F test of
# both `rooms` terms; `car::Anova(res)` gives one F test per term (type II;
# the quadratic is one term with two degrees of freedom).
#
# Stata: `regress lprice lnox ldist rooms c.rooms#c.rooms stratio`, `test rooms c.rooms#c.rooms`,
# and `test` of each other regressor.

# %%
f6_2 = "np.log(price) ~ np.log(nox) + np.log(dist) + rooms + I(rooms**2) + stratio"
ex6_2 = sp.regress(f6_2, data=hprice2)
print(pd.DataFrame({"b": ex6_2.params, "se": ex6_2.std_errors, "t": ex6_2.tvalues,
                    "pval": ex6_2.pvalues}).round(4))
ex6_2_ftest = sp.test(ex6_2, ["rooms = 0", "I(rooms ** 2) = 0"])
ex6_2_fpval = ex6_2_ftest["pvalue"]
print(ex6_2_ftest)
ex6_2_anova = scalars(
    F_nox=sp.test(ex6_2, "np.log(nox) = 0")["statistic"],
    F_dist=sp.test(ex6_2, "np.log(dist) = 0")["statistic"],
    F_rooms=ex6_2_ftest["statistic"],
    F_stratio=sp.test(ex6_2, "stratio = 0")["statistic"])
print(ex6_2_anova.params)

# %% [markdown]
# ### `Example-6-3.R` — effects of attendance on final exam performance
#
# `atndrte*priGPA` expands to both main effects and the interaction. The
# partial effect of attendance at `priGPA` = 2.59 and its F test.
#
# Stata: `regress stndfnl c.atndrte##c.priGPA ACT c.priGPA#c.priGPA c.ACT#c.ACT`,
# `test atndrte + 2.59*c.atndrte#c.priGPA = 0`.

# %%
attend = data("attend")
ex6_3 = sp.regress("stndfnl ~ atndrte*priGPA + ACT + I(priGPA**2) + I(ACT**2)", data=attend)
print(pd.DataFrame({"b": ex6_3.params, "se": ex6_3.std_errors, "t": ex6_3.tvalues,
                    "pval": ex6_3.pvalues}).round(4))
ex6_3_partial = ex6_3.params["atndrte"] + 2.59 * ex6_3.params["atndrte:priGPA"]
ex6_3_ftest = sp.test(ex6_3, "atndrte + 2.59 * atndrte:priGPA = 0")
ex6_3_fpval = ex6_3_ftest["pvalue"]
print(f"partial effect: {ex6_3_partial}", ex6_3_ftest, sep="\n")

# %% [markdown]
# ## 6.2 Prediction
#
# ### `Example-6-5.R` — predicted college GPA of new students
#
# Stata: `regress colgpa sat hsperc hsize c.hsize#c.hsize`, then `predict` on new rows.

# %%
gpa2 = data("gpa2")
sec6_3_predictions = sp.regress("colgpa ~ sat + hsperc + hsize + I(hsize**2)", data=gpa2)
print(pd.DataFrame({"b": sec6_3_predictions.params, "se": sec6_3_predictions.std_errors}).round(4))
cvalues2 = pd.DataFrame({"sat": [1200, 900, 1400], "hsperc": [30, 20, 5], "hsize": [5, 3, 1]},
                        index=["newPerson1", "newPerson2", "newPerson3"])
colgpa_pred2 = sec6_3_predictions.predict(newdata=cvalues2)
sec6_3_yhat = scalars(**{f"yhat{i + 1}": v for i, v in enumerate(colgpa_pred2)})
print(sec6_3_yhat.params)

# %% [markdown]
# ### `Example-6-5.R`, `Example-6-6.R` — confidence and prediction intervals for college GPA
#
# `predict(reg, cvalues, interval = "confidence")` and
# `interval = "prediction"` are `predict(newdata=..., what="confidence")` and
# `what="prediction"`.
#
# Stata: `predict yhat, xb`, `predict sep, stdp`, `predict sef, stdf`;
# interval `yhat ± invttail(e(df_r), α/2) × se`.

# %%
ex6_5_ci95 = pred(sec6_3_predictions, cvalues2, "confidence", 0.05)
ex6_5_pi95 = pred(sec6_3_predictions, cvalues2, "prediction", 0.05)
ex6_5_ci99 = pred(sec6_3_predictions, cvalues2, "confidence", 0.01)
ex6_5_pi99 = pred(sec6_3_predictions, cvalues2, "prediction", 0.01)
print(sec6_3_predictions.predict(newdata=cvalues2, what="prediction", alpha=0.05))
print(sec6_3_predictions.predict(newdata=cvalues2, what="prediction", alpha=0.01))

# %% [markdown]
# ### `Effects-Manual.R`, `Effects-Automatic.R` — the effect of rooms
#
# Predictions with 95% confidence intervals for `rooms` = 4, 5, …, 8, from
# the model of Example 6.2, with the other regressors at the values of the
# book (their means, rounded). The `effects` package of `Effects-Automatic.R`
# draws the same curve with the other regressors at their exact means.
#
# Stata: `predict` on rows with `nox` = 5.5498, `dist` = 3.7958, `stratio` = 18.4593.

# %%
X = pd.DataFrame({"rooms": np.linspace(4, 8, num=5), "nox": 5.5498, "dist": 3.7958,
                  "stratio": 18.4593})
sec6_5_effects = pred(ex6_2, X)
lpr = ex6_2.predict(newdata=X, what="confidence")
print(lpr)
plt.plot(X["rooms"], lpr["yhat"], color="black")
plt.plot(X["rooms"], lpr["lower"], color="lightgrey")
plt.plot(X["rooms"], lpr["upper"], color="lightgrey")
plt.xlabel("rooms")
plt.ylabel("lprice")
plt.show()

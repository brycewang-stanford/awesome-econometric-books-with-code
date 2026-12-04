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
# # Chapter 13 — Experiments and Quasi-Experiments
#
# Hanck, Arnold, Gerber and Schmelzer, *Introduction to Econometrics with R*
# ([online book](https://www.econometrics-with-r.org/13-eaqe.html)), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch13.do`](stata/ch13.do).
#
# The Tennessee STAR experiment is AER's `STAR` (one row per student,
# grade-specific columns); the regressions use HC1 standard errors
# (`robust="hc1"`, Stata `vce(robust)`). The class type is a factor with
# `regular` as the base; the dummies `small` and `aide` (regular class with
# a teacher's aide) are made explicitly so that they keep R's order.
#
# The difference-in-differences and regression discontinuity examples
# use simulated data (drawn with NumPy, saved for the Stata run). The book
# fits the RDD models with `rddtools::rdd_reg_lm(slope = "same")`, which
# is OLS of $Y$ on the threshold dummy and the running variable (sharp)
# or 2SLS with the dummy as instrument (fuzzy); here `sp.regress` and
# `sp.ivreg`.
#
# Original code for this chapter: [`13-ch13.Rmd`](original/13-ch13.Rmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from hk_data import CACHE, aer
from hkfit import scalars, stata_order

SIM = CACHE / "sim"
SIM.mkdir(parents=True, exist_ok=True)

# %% [markdown]
# ## 13.3 Experimental estimates of the effect of class size reductions
#
# R: `data(STAR)`; for each grade (K, 1, 2, 3), the sum of the reading
# and math scores regressed on the class type,
# `lm(I(readk + mathk) ~ stark)`.

# %%
STAR = aer("STAR")
print(STAR.shape)
grades = ("k", "1", "2", "3")
for g in grades:
    STAR[f"score{g}"] = STAR[f"read{g}"] + STAR[f"math{g}"]
    STAR[f"small{g}"] = np.where(STAR[f"star{g}"].isna(), np.nan, (STAR[f"star{g}"] == "small").astype(float))
    STAR[f"aide{g}"] = np.where(STAR[f"star{g}"].isna(), np.nan, (STAR[f"star{g}"] == "regular+aide").astype(float))
    globals()[f"sec13_3_fm{g}"] = sp.regress(f"score{g} ~ small{g} + aide{g}", data=STAR, robust="hc1")
print(sp.regtable(sec13_3_fmk, sec13_3_fm1, sec13_3_fm2, sec13_3_fm3, model_names=["K", "1", "2", "3"]))

# %% [markdown]
# R: kindergarten with more regressors: teacher experience, then school
# effects (`schoolidk`, a factor with 79 levels), then the student's sex,
# free lunch, and two race dummies (`black`; `race`, black or white).

# %%
K = STAR[["gender", "ethnicity", "stark", "readk", "mathk", "lunchk", "experiencek", "schoolidk",
          "scorek", "smallk", "aidek"]].copy()
dummy = lambda v, cond: np.where(K[v].isna(), np.nan, cond.astype(float))  # NA stays NA, as in R
K["black"] = dummy("ethnicity", K.ethnicity == "afam")
K["race"] = dummy("ethnicity", K.ethnicity.isin(["afam", "cauc"]))
K["boy"] = dummy("gender", K.gender == "male")
K["free"] = dummy("lunchk", K.lunchk == "free")
K["schoolidk"] = K.schoolidk.astype(float)
sec13_3_K1 = sp.regress("scorek ~ smallk + aidek + experiencek", data=K, robust="hc1")
sec13_3_K2 = sp.regress("scorek ~ smallk + aidek + experiencek + C(schoolidk)", data=K, robust="hc1")
sec13_3_K3 = sp.regress("scorek ~ smallk + aidek + experiencek + boy + free + black + race + C(schoolidk)",
                        data=K, robust="hc1")
keep = ["Intercept", "smallk", "aidek", "experiencek", "boy", "free", "black", "race"]
print(pd.DataFrame({m: globals()[f"sec13_3_{m}"].params.reindex(keep) for m in ("fmk", "K1", "K2", "K3")})
      .round(3).astype(object).fillna(""))
print("N:", [globals()[f"sec13_3_{m}"].nobs for m in ("fmk", "K1", "K2", "K3")])

# %% [markdown]
# R: the class-size effects in standard deviations of the test score
# (the coefficient and its robust standard error divided by the sample
# standard deviation of the score in that grade).

# %%
rows = {}
for g in grades:
    m = globals()[f"sec13_3_fm{g}"]
    ssd = STAR[f"score{g}"].std()
    rows[g.upper()] = [m.params.iloc[1] / ssd, m.std_errors.iloc[1] / ssd,
                       m.params.iloc[2] / ssd, m.std_errors.iloc[2] / ssd, ssd]
    globals()[f"sec13_3_sd_{g}"] = scalars(Small=rows[g.upper()][0], SmallSE=rows[g.upper()][1],
                                           RegAide=rows[g.upper()][2], RegAideSE=rows[g.upper()][3],
                                           SSD=rows[g.upper()][4])
print(pd.DataFrame(rows, index=["Small", "SmallSE", "RegAide", "RegAideSE", "SSD"]).round(2))

# %% [markdown]
# ## 13.4 Quasi experiments
#
# ### The differences-in-differences estimator
#
# R: 200 units, half treated, with a treatment effect of 4; the DID
# estimate by hand, as the regression of the change on the treatment
# dummy, and as the interaction in the regression on the stacked data.

# %%
rng = np.random.default_rng(13)
n, TEffect = 200, 4
TDummy = np.r_[np.zeros(n // 2), np.ones(n // 2)]
y_pre = 7 + rng.standard_normal(n)
y_pre[: n // 2] -= 1
y_post = 7 + 2 + TEffect * TDummy + rng.standard_normal(n)
y_post[: n // 2] -= 1
did = pd.DataFrame({"y_pre": y_pre, "y_post": y_post, "TDummy": TDummy})
did.to_csv(SIM / "ch13_did.csv", index=False)

sec13_4_did_hand = float(y_post[TDummy == 1].mean() - y_pre[TDummy == 1].mean()
                         - (y_post[TDummy == 0].mean() - y_pre[TDummy == 0].mean()))
sec13_4_did_diff = sp.regress("dy ~ TDummy", data=did.assign(dy=did.y_post - did.y_pre))
stacked = pd.DataFrame({"Y": np.r_[y_pre, y_post], "Treatment": np.r_[TDummy, TDummy],
                        "Period2": np.r_[np.zeros(n), np.ones(n)]})
sec13_4_did_inter = sp.regress("Y ~ Treatment * Period2", data=stacked)
print(f"by hand: {sec13_4_did_hand:.4f}")
print(sp.regtable(sec13_4_did_diff, sec13_4_did_inter))

fig, ax = plt.subplots()
for (yy, x0), col in (((y_pre, 0), "steelblue"), ((y_post, 1), "darkred")):
    ax.scatter(x0 + rng.normal(0, 0.03, n // 2) - 0.05, yy[TDummy == 0], s=6, color="gray", alpha=0.6)
    ax.scatter(x0 + rng.normal(0, 0.03, n // 2) + 0.05, yy[TDummy == 1], s=6, color=col, alpha=0.6)
ax.set_xticks([0, 1], ["before", "after"])
plt.show()

# %% [markdown]
# ### Regression discontinuity estimators
#
# R: a sharp design, $Y = 3 + 2W + 10 \cdot 1\{W \ge 0\} + u$,
# $W \sim U(-1, 1)$; `rdd_reg_lm(slope = "same")` is OLS of $Y$ on the
# threshold dummy $D$ and $W$.

# %%
W = rng.uniform(-1, 1, 1000)
sharp = pd.DataFrame({"W": W, "D": (W >= 0).astype(float)})
sharp["y"] = 3 + 2 * W + 10 * sharp.D + rng.standard_normal(1000)
sharp.to_csv(SIM / "ch13_sharp.csv", index=False)
sec13_4_sharp = sp.regress("y ~ D + W", data=sharp)
print(sec13_4_sharp.summary())

bins = pd.cut(sharp.W, np.linspace(-1, 1, 41))
binned = sharp.groupby(bins, observed=True)[["W", "y"]].mean()
plt.scatter(binned.W, binned.y, color="steelblue", s=15)
b = sec13_4_sharp.params
for side in (-1, 1):
    g = np.linspace(0, side, 2)
    plt.plot(g, b["Intercept"] + b["W"] * g + b["D"] * (side > 0), color="black")
plt.axvline(0, ls="--")
plt.xlabel("W")
plt.ylabel("Y")
plt.show()

# %% [markdown]
# R: a fuzzy design with `set.seed(1234)`: $(W, Y)$ bivariate normal with
# correlation 0.7; above the cutoff a unit is treated with probability 0.8,
# and treatment adds 2. The book passes the treatment *probability*
# (0 or 0.8) as the treatment variable `z` of `rdd_data()`, so the fuzzy
# estimate is the 2SLS regression of $Y$ on that probability and $W$ with
# $D = 1\{W \ge 0\}$ as instrument. Since the probability is exactly
# $0.8 D$, the first stage fits perfectly (hence the infinite first-stage
# $F$ below): the "fuzzy" estimate is the reduced-form jump divided by
# 0.8, and the sharp estimate on the same data is the jump itself. Stata's
# `ivregress` refuses such a model (the instrument is collinear with the
# endogenous regressor); the do-file uses the equivalent OLS regression
# of $Y$ on the probability and $W$.

# %%
rng = np.random.default_rng(1234)
fz = pd.DataFrame(rng.multivariate_normal([0, 0], [[1, 0.7], [0.7, 1]], 2000), columns=["W", "Y"])
fz["treatProb"] = np.where(fz.W < 0, 0.0, 0.8)
fz["D"] = (fz.W >= 0).astype(float)
fuzz = rng.binomial(1, fz.treatProb)
fz["Y"] = fz.Y + fuzz * 2
plt.scatter(fz.W, fz.Y, s=3, c=np.where(fuzz == 1, "darkred", "steelblue"))
plt.axvline(0, ls="--")
plt.xlabel("W")
plt.ylabel("Y")
plt.show()
fz.to_csv(SIM / "ch13_fuzzy.csv", index=False)
frdd = sp.ivreg("Y ~ W + (treatProb ~ D)", data=fz)
sec13_4_fuzzy = stata_order(frdd, ["treatProb"])
sec13_4_fuzzy_sharp = sp.regress("Y ~ D + W", data=fz)
print(sp.regtable(frdd, sec13_4_fuzzy_sharp, model_names=["fuzzy (2SLS)", "sharp (OLS)"]))

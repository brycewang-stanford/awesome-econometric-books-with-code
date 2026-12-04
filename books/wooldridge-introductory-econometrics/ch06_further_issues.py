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
# # Chapter 6 — Multiple Regression Analysis: Further Issues
#
# Wooldridge, *Introductory Econometrics: A Modern Approach* (7th ed.), Chapter 6,
# re-estimated with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Each example lists the Stata command it replaces; the do-file
# [`stata/ch06.do`](stata/ch06.do) runs the same examples, and
# [`parity/PARITY.md`](parity/PARITY.md) compares the two number by number.
#
# Original code for this chapter:
# [`upfie/Python/06/`](original/upfie/Python/06/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
import wooldridge as woo

# %% [markdown]
# ## Example 6.1 — Effects of pollution on housing prices (beta coefficients)
#
# A beta coefficient is the effect of a one-standard-deviation change in a
# regressor, measured in standard deviations of the outcome.
#
# Stata: `regress price nox crime rooms dist stratio, beta`

# %%
hprice2 = woo.data("hprice2")
ex6_1 = sp.regress("price ~ nox + crime + rooms + dist + stratio", data=hprice2)
beta = sp.estat(ex6_1, "beta", print_results=False)
print(beta["beta_table"])
ex6_1_beta_nox = beta["beta"]["nox"]
ex6_1_beta_crime = beta["beta"]["crime"]
ex6_1_beta_rooms = beta["beta"]["rooms"]
ex6_1_beta_dist = beta["beta"]["dist"]
ex6_1_beta_stratio = beta["beta"]["stratio"]

# %% [markdown]
# The same numbers come from regressing the z-scores on each other
# (Stata: `egen z... = std(...)`, then `regress` on the z-scores):

# %%
cols = ["price", "nox", "crime", "rooms", "dist", "stratio"]
z = (hprice2[cols] - hprice2[cols].mean()) / hprice2[cols].std()
zreg = sp.regress("price ~ nox + crime + rooms + dist + stratio", data=z)
print(zreg.params.round(4))

# %% [markdown]
# A one-standard-deviation rise in `nox` lowers price by 0.34 standard
# deviations; a one-standard-deviation rise in `crime` lowers it by only 0.14.
#
# ## Example 6.2 — Effects of pollution on housing prices (a quadratic in rooms)
#
# Stata: `regress lprice lnox ldist rooms roomsq stratio`

# %%
ex6_2 = sp.regress(
    "np.log(price) ~ np.log(nox) + np.log(dist) + rooms + I(rooms**2) + stratio",
    data=hprice2,
)
print(ex6_2.summary())
b = ex6_2.params
ex6_2_turn = -b["rooms"] / (2 * b["I(rooms ** 2)"])
print(f"turning point: rooms = {ex6_2_turn:.2f}")

# %% [markdown]
# Below 4.4 rooms an extra room lowers the predicted price, but only 1% of
# the sample has so few rooms. The effect of one more room, starting from
# `rooms` rooms, is $100\,(\hat\beta_3 + 2\hat\beta_4\,rooms)$ percent:

# %%
for r in (5, 6, 7):
    print(f"rooms = {r}: {100 * (b['rooms'] + 2 * b['I(rooms ** 2)'] * r):.1f}%")

# %% [markdown]
# ## Example 6.3 — Effects of attendance on final exam performance
#
# Stata:
# ```stata
# regress stndfnl atndrte priGPA ACT priGPAsq ACTsq priGPA_atndrte
# lincom atndrte + 2.59*priGPA_atndrte
# test atndrte priGPA_atndrte
# ```

# %%
attend = woo.data("attend")
ex6_3 = sp.regress(
    "stndfnl ~ atndrte + priGPA + ACT + I(priGPA**2) + I(ACT**2) + priGPA:atndrte",
    data=attend,
)
print(ex6_3.summary())

# %% [markdown]
# The partial effect of `atndrte` depends on `priGPA`. At the mean prior GPA
# (2.59), it is $\hat\beta_1 + 2.59\,\hat\beta_6$:

# %%
print(f"mean priGPA: {attend['priGPA'].mean():.3f}")
pe = ex6_3.lincom("atndrte + 2.59*priGPA:atndrte")
ex6_3_pe = pe["estimate"]
print(f"effect = {pe['estimate']:.4f} (se {pe['se']:.4f}), t = {pe['statistic']:.2f}")
ex6_3_f = sp.test(ex6_3, ["atndrte = 0", "priGPA:atndrte = 0"])
print(f"joint test that attendance has no effect: F = {ex6_3_f['statistic']:.2f}, p = {ex6_3_f['pvalue']:.3f}")

# %% [markdown]
# Ten more percentage points of attendance raise the final exam score by
# about 0.078 standard deviations for a student with an average prior GPA.
#
# ## Example 6.4 — CEO compensation and firm performance (comparing models)
#
# R-squared cannot compare models with different dependent variables, but
# within each functional form the adjusted R-squared ranks the fit.
#
# Stata: `regress salary sales roe` and `regress lsalary lsales roe`

# %%
ceosal1 = woo.data("ceosal1")
ex6_4_level = sp.regress("salary ~ sales + roe", data=ceosal1)
ex6_4_log = sp.regress("np.log(salary) ~ np.log(sales) + roe", data=ceosal1)
ex6_4_r2_level, ex6_4_r2_log = ex6_4_level.r2, ex6_4_log.r2
ex6_4_r2a_level, ex6_4_r2a_log = ex6_4_level.r2_adj, ex6_4_log.r2_adj
print(sp.regtable(ex6_4_level, ex6_4_log, model_labels=["salary", "log(salary)"]))

# %% [markdown]
# ## Example 6.5 — Confidence interval for predicted college GPA
#
# Predicted `colgpa` for `sat` = 1200, `hsperc` = 30, `hsize` = 5 (hundreds).
#
# Stata:
# ```stata
# regress colgpa sat hsperc hsize hsizesq
# lincom _cons + 1200*sat + 30*hsperc + 5*hsize + 25*hsizesq
# ```

# %%
gpa2 = woo.data("gpa2")
ex6_5 = sp.regress("colgpa ~ sat + hsperc + hsize + I(hsize**2)", data=gpa2)
x0 = pd.DataFrame({"sat": [1200], "hsperc": [30], "hsize": [5]})
ci = ex6_5.predict(newdata=x0, what="confidence")
print(ci)
ex6_5_yhat = float(ci["yhat"].iloc[0])
ex6_5_se = float(ci["se"].iloc[0])

# %% [markdown]
# The textbook obtains the same standard error by recentering: subtract the
# chosen values from each regressor, and the intercept becomes the prediction.

# %%
ex6_5_recentered = sp.regress(
    "colgpa ~ I(sat - 1200) + I(hsperc - 30) + I(hsize - 5) + I(hsize**2 - 25)",
    data=gpa2,
)
print(ex6_5_recentered.tidy()[["term", "estimate", "std_error"]].head(1))

# %% [markdown]
# ## Example 6.6 — Confidence interval for future college GPA
#
# A prediction interval for one student adds the error variance:
# $\mathrm{se}(\hat e^0) = \sqrt{\mathrm{se}(\hat y^0)^2 + \hat\sigma^2}$.
#
# Stata: `display sqrt(r(se)^2 + e(rmse)^2)` after the `lincom` above.

# %%
pi = ex6_5.predict(newdata=x0, what="prediction")
print(pi)
ex6_6_se_pred = float(pi["se"].iloc[0])

# %% [markdown]
# The 95% interval runs from about 1.60 to 3.80: it is wide because most of
# the variation in college GPA is not explained by the regressors.
#
# ## Example 6.7 — Predicting CEO salaries
#
# With $\log(y)$ as the dependent variable, $\exp(\widehat{\log y})$
# underpredicts $y$. Scale it by $\hat\alpha_0$, estimated either by the
# mean of $\exp(\hat u)$ (Duan's smearing estimate) or by the slope of $y$ on
# $\exp(\widehat{\log y})$ without an intercept.
#
# Stata:
# ```stata
# regress lsalary lsales lmktval ceoten
# predict lsalhat, xb
# predict uhat, residuals
# gen mhat = exp(lsalhat)
# summarize uhat ... / regress salary mhat, noconstant
# ```

# %%
ceosal2 = woo.data("ceosal2")
ex6_7 = sp.regress("np.log(salary) ~ np.log(sales) + np.log(mktval) + ceoten", data=ceosal2)
print(ex6_7.summary())

ceosal2["mhat"] = np.exp(ex6_7.fitted_values())
ex6_7_alpha_smear = float(np.mean(np.exp(ex6_7.residuals())))
ex6_7_alpha_reg = sp.regress("salary ~ 0 + mhat", data=ceosal2)
print(f"alpha (smearing)   : {ex6_7_alpha_smear:.3f}")
print(f"alpha (regression) : {ex6_7_alpha_reg.params['mhat']:.3f}")

x0 = pd.DataFrame({"sales": [5000], "mktval": [10000], "ceoten": [10]})
ex6_7_lyhat = float(ex6_7.predict(newdata=x0)[0])
print(f"log(salary) prediction: {ex6_7_lyhat:.3f}")
print(f"naive exp(.)          : {np.exp(ex6_7_lyhat):,.1f}")
print(f"smearing prediction   : {ex6_7_alpha_smear * np.exp(ex6_7_lyhat):,.1f}")

# %% [markdown]
# ## Example 6.8 — Predicting CEO salaries: goodness of fit in levels
#
# Compare the level model's R-squared with the squared correlation between
# `salary` and the (scaled) predictions of the log model.
#
# Stata: `regress salary sales mktval ceoten` and `correlate salary mhat`

# %%
ex6_8_level = sp.regress("salary ~ sales + mktval + ceoten", data=ceosal2)
ex6_8_r2_level = ex6_8_level.r2
ex6_8_r2_log = ceosal2[["salary", "mhat"]].corr().iloc[0, 1] ** 2
print(f"R-squared, level model                 : {ex6_8_r2_level:.3f}")
print(f"squared corr(salary, exp(log fit)) : {ex6_8_r2_log:.3f}")

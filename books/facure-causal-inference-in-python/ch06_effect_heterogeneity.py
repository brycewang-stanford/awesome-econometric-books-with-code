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
# # Chapter 6 — Effect Heterogeneity
#
# Facure, *Causal Inference in Python* (O'Reilly, 2023), Chapter 6, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# Daily sales of restaurants under different discounts. A regression with
# discount × covariate interactions predicts the conditional effect (CATE)
# of one more point of discount; the chapter evaluates it on 2018 data with
# effect-by-quantile plots, cumulative effect and gain curves, and a
# weighted mean squared error against the "transformed outcome". Two
# benchmarks are scored the same way: a gradient-boosting model of sales
# (a prediction model, not a CATE model) and random numbers. Their
# predictions are written to the cache and read by the do-file, so both
# programs score the same numbers.
#
# `sp.cate_gain_curve(normalize=False)` evaluates a CATE score: at step j
# it is the OLS slope of sales on discounts among the top round(N j / 100)
# units by the score, and by decile of the score. The book's own
# `cumulative_effect_curve` uses `index <= row`, one unit more than the top
# `row` units at each step; the curves below follow StatsPAI's definition.
#
# Original code for this chapter:
# [`06-Effect-Heterogeneity.ipynb`](original/causal-inference-in-python/06-Effect-Heterogeneity.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from sklearn.ensemble import GradientBoostingRegressor
from cip_data import read, save_sim
from cipfit import gain, scalars

# %%
data = read("daily_restaurant_sales.csv")
print(data.head())

# %% [markdown]
# ## CATE with a linear regression
#
# ```stata
# regress sales i.month i.weekday i.is_holiday c.discounts c.discounts#i.month ///
#     c.discounts#i.weekday c.discounts#i.is_holiday competitors_price c.discounts#c.competitors_price
# ```

# %%
X = ["C(month)", "C(weekday)", "is_holiday", "competitors_price"]
formula = f"sales ~ discounts*({'+'.join(X)})"
regr_cate = sp.regress(formula, data=data)
ex6_1 = regr_cate
ols_cate_pred = (np.asarray(regr_cate.predict(data.assign(discounts=data["discounts"] + 1)))
                 - np.asarray(regr_cate.predict(data)))
ex6_2 = scalars(mean=ols_cate_pred.mean(), min=ols_cate_pred.min(), max=ols_cate_pred.max())
print(ex6_2.params)

# %% [markdown]
# ## Evaluating CATE predictions
#
# Fit on the days before 2018, predict on 2018.
#
# ```stata
# regress <same> if day < "2018-01-01"
# predict, then predict again with discounts + 1, on 2018
# ```

# %%
train = data.query("day<'2018-01-01'")
test = data.query("day>='2018-01-01'")
regr_model = sp.regress(formula, data=train)
ex6_3 = regr_model
cate_pred = (np.asarray(regr_model.predict(test.assign(discounts=test["discounts"] + 1)))
             - np.asarray(regr_model.predict(test)))
# The linear CATE takes few distinct values, so many days tie. Rounding to 1e-8
# makes the ties the same in Python and Stata (the two differ in the last bits),
# and the gain curve averages over a tied group at each cut.
cate_pred = np.round(cate_pred, 8)

# %% [markdown]
# The benchmarks: the book's prediction model is LightGBM's cousin,
# scikit-learn's `GradientBoostingRegressor(n_estimators=50)` (seed 1); the
# random scores are uniform on (−1, 1) (seed 123).

# %%
Xml = ["month", "weekday", "is_holiday", "competitors_price", "discounts"]
np.random.seed(1)
ml_model = GradientBoostingRegressor(n_estimators=50).fit(train[Xml], train["sales"])
ml_pred = ml_model.predict(test[Xml])
np.random.seed(123)
test_pred = test.assign(ml_pred=ml_pred, cate_pred=cate_pred,
                        rand_m_pred=np.random.uniform(-1, 1, len(test)))
save_sim(test_pred[["rest_id", "day", "ml_pred", "rand_m_pred"]], "ch06_scores.csv")
print(test_pred[["rest_id", "day", "sales", "ml_pred", "cate_pred", "rand_m_pred"]].head())

# %% [markdown]
# ### Effect by quantile and cumulative effect curves
#
# The effect on the whole test set is the OLS slope of sales on discounts.
#
# ```stata
# regress sales discounts if day >= "2018-01-01"
# gaincurve ex6_5 sales discounts cate_pred   // and ml_pred, rand_m_pred
# ```

# %%
ex6_4 = sp.regress("sales ~ discounts", data=test)
print("effect on the test set:", ex6_4.params["discounts"])

curves = {m: sp.cate_gain_curve(test_pred, test_pred[m].to_numpy(), y="sales", treat="discounts",
                                normalize=False)
          for m in ["cate_pred", "ml_pred", "rand_m_pred"]}
ex6_5, ex6_5_q = gain(curves["cate_pred"])
ex6_6, ex6_6_q = gain(curves["ml_pred"])
ex6_7, ex6_7_q = gain(curves["rand_m_pred"])
print(curves["cate_pred"].by_quantile)

fig, axs = plt.subplots(1, 3, sharey=True, figsize=(15, 4))
for (m, res), ax in zip(curves.items(), axs):
    res.by_quantile.plot.bar(x="quantile", y="effect", ax=ax, legend=False)
    ax.set_title(m)
plt.show()

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 5))
size = len(test_pred)
for m, res in curves.items():
    c = res.curve
    ax1.plot(c["n"] / size, c["cumulative_effect"], label=m)
    ax2.plot(c["n"] / size, (c["cumulative_effect"] - ex6_4.params["discounts"]) * c["n"] / size, label=m)
ax1.set_title("Cumulative Effect Curve")
ax2.set_title("Cumulative Gain Curve (Normalized)")
ax1.legend()
plt.show()

for m, res in curves.items():
    c = res.curve
    print(f"AUC for {m}:", ((c["cumulative_effect"] - ex6_4.params["discounts"]) * c["n"] / size).sum())

# %% [markdown]
# ## Target transformation
#
# Residualise sales and discounts on the covariates in the test set; the
# ratio of residuals is a noisy unit-level effect, and the mean squared
# error of each score against it, weighted by the squared discount
# residual, ranks the models.
#
# ```stata
# regress sales i.month i.weekday i.is_holiday competitors_price if test
# predict double y_res, resid   // and t_res for discounts
# gen double tau_hat = y_res/t_res
# summarize (tau_hat - score)^2 [aweight = t_res^2]
# ```

# %%
Xf = "+".join(X)
y_res = np.asarray(sp.regress(f"sales ~ {Xf}", data=test).residuals())
t_res = np.asarray(sp.regress(f"discounts ~ {Xf}", data=test).residuals())
tau_hat = y_res / t_res
wmse = {m: np.average((tau_hat - test_pred[m].to_numpy()) ** 2, weights=t_res ** 2)
        for m in ["rand_m_pred", "ml_pred", "cate_pred"]}
for m, v in wmse.items():
    print(f"MSE for {m}:", v)
ex6_8 = scalars(**wmse)

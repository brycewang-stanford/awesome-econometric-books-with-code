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
# # Chapter 22 — Debiased/Orthogonal Machine Learning
#
# Facure, *Causal Inference for the Brave and True*,
# [Chapter 22](https://matheusfacure.github.io/python-causality-handbook/22-Debiased-Orthogonal-Machine-Learning.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch22.do`](stata/ch22.do).
#
# Frisch–Waugh–Lovell with machine learning: residualise sales and price on
# the confounders with cross-fitted models, then regress residual on
# residual. The OLS version is `sp.regress` (Stata `regress`); the
# cross-fitted version is `sp.dml(model="plr")` (Stata's `ddml partial`).
#
# **What is compared with Stata.** The book's nuisance models are LightGBM,
# which is not a dependency of this repository. `sp.dml` and the R-learner
# are run with linear nuisance models and the book's folds
# (`cross_val_predict(cv=5)` is `KFold(5)` without shuffling: five
# consecutive blocks of rows), so `ddml` with `foldvar()` and `regress`
# learners reproduces them. The gradient-boosting versions (scikit-learn,
# the book's depth) are plotted and not compared, as are the simulated
# discount curve and the monotone model of the last section.
#
# Original code for this chapter:
# [`22-Debiased-Orthogonal-Machine-Learning.ipynb`](original/causal-inference-for-the-brave-and-true/22-Debiased-Orthogonal-Machine-Learning.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from sklearn.ensemble import GradientBoostingRegressor, HistGradientBoostingRegressor
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import KFold, cross_val_predict
from fb_data import read
from fbfit import effect, gain, slope

PARITY_NOTES = {
    "ex22_5": "sp.dml regresses residual on residual without an intercept and reports the HC0 standard "
              "error; the reference is ddml estimate, robust noconstant with the factor n/(n-1) taken "
              "out of the variance. ddml's default (an intercept, factor n/(n-2)) gives a standard "
              "error of 0.1475643, 1.1e-4 larger",
}

# %%
test = read("ice_cream_sales_rnd.csv")
train = read("ice_cream_sales.csv")
print(train.head())

sample = train.sample(1000, random_state=123)
plt.scatter(sample["price"], sample["sales"], c=sample["weekday"], cmap="viridis", s=8)
plt.xlabel("price")
plt.ylabel("sales")
plt.show()

# %% [markdown]
# ## Frisch–Waugh–Lovell
#
# ```stata
# regress sales i.weekday temp cost
# predict double sales_res, residuals
# regress price i.weekday temp cost
# predict double price_res, residuals
# regress sales_res price_res
# regress sales i.weekday price temp cost
# ```
#
# The intercept of the residual regression is zero by construction, so only
# the slope is compared.

# %%
ex22_1 = sp.regress("sales ~ temp + C(weekday) + cost", data=train)
ex22_2 = sp.regress("price ~ temp + C(weekday) + cost", data=train)
fwl = train.assign(sales_res=np.asarray(ex22_1.residuals()), price_res=np.asarray(ex22_2.residuals()))
ex22_3 = slope(sp.regress("sales_res ~ price_res", data=fwl), "price_res")
ex22_4 = sp.regress("sales ~ price + temp + C(weekday) + cost", data=train)
print(sp.regtable(sp.regress("sales_res ~ price_res", data=fwl), ex22_4))

# %% [markdown]
# ## Double/debiased ML
#
# Cross-fitted residuals of price and sales on `temp`, `weekday` and `cost`
# (five consecutive folds, as `cross_val_predict(cv=5)`), then the
# regression of one residual on the other.
#
# ```stata
# gen fold = floor((_n - 1)/(_N/5)) + 1
# ddml init partial, foldvar(fold)
# ddml E[Y|X]: reg sales temp weekday cost
# ddml E[D|X]: reg price temp weekday cost
# ddml crossfit
# ddml estimate, robust
# ```

# %%
y, T = "sales", "price"
X = ["temp", "weekday", "cost"]
folds = list(KFold(5).split(train))

dml_lin = sp.dml(train, y, T, X, ml_g=LinearRegression(), ml_m=LinearRegression(), fold_indices=folds)
print(dml_lin.summary())
ex22_5 = effect(dml_lin, "price")

train_pred = train.assign(price_res=train[T] - cross_val_predict(LinearRegression(), train[X], train[T], cv=folds),
                          sales_res=train[y] - cross_val_predict(LinearRegression(), train[X], train[y], cv=folds))
ex22_6 = sp.regress("sales_res ~ price_res", data=train_pred)
print(ex22_6.summary())

# %% [markdown]
# With linear nuisance models, and `weekday` entered as a number as in the
# book's feature list, the cross-fitted estimate is positive: a straight
# line in `weekday` cannot remove the weekday confounding that the dummies
# of the OLS model above do remove. The book's gradient-boosting nuisance
# models (not compared) can, and the estimate turns negative, close to the
# OLS coefficient with weekday dummies; the debiased price is no longer
# related to the confounders.

# %%
gbm = GradientBoostingRegressor(max_depth=3, random_state=123)
dml_gbm = sp.dml(train, y, T, X, ml_g=gbm, ml_m=gbm, fold_indices=folds)
print("DML with gradient boosting:", dml_gbm.estimate, "(se", dml_gbm.se, ")")

gbm_pred = train.assign(
    price_res=train[T] - cross_val_predict(gbm, train[X], train[T], cv=folds) + train[T].mean(),
    sales_res=train[y] - cross_val_predict(gbm, train[X], train[y], cv=folds) + train[y].mean())
sample = gbm_pred.sample(1000, random_state=123)
fig, axs = plt.subplots(1, 2, figsize=(12, 4))
axs[0].scatter(sample["price_res"], sample["sales"], c=sample["weekday"], s=8)
axs[0].set_xlabel("debiased price")
axs[1].scatter(sample["price_res"], sample["sales_res"], c=sample["weekday"], s=8)
axs[1].set_xlabel("debiased price")
axs[1].set_ylabel("denoised sales")
plt.show()

# %% [markdown]
# ## CATE with the R-learner
#
# Interact the residualised price with the features: the CATE is the
# coefficient on `price_res` plus its interactions.
#
# ```stata
# regress sales_res i.weekday c.price_res i.weekday#c.price_res temp cost ///
#     c.price_res#c.temp c.price_res#c.cost
# ```

# %%
ex22_7 = sp.regress("sales_res ~ price_res * (temp + C(weekday) + cost)", data=train_pred)
print(ex22_7.summary())
# rounded to 8 decimals: the difference of two predictions carries floating-point
# noise that would split days with the same features (and so the same effect)
cate_test = test.assign(cate=(np.asarray(ex22_7.predict(test.assign(price_res=1)))
                              - np.asarray(ex22_7.predict(test.assign(price_res=0)))).round(8))
param_curve = sp.cate_gain_curve(cate_test, "cate", y=y, treat=T, normalize=False)
ex22_8, ex22_8_q = gain(param_curve)

# %% [markdown]
# The non-parametric R-learner: boosting on the target
# `sales_res / price_res` with weights `price_res²` (not compared).

# %%
model_final = GradientBoostingRegressor(max_depth=3, random_state=123)
w = train_pred["price_res"] ** 2
y_star = train_pred["sales_res"] / train_pred["price_res"]
model_final.fit(train[X], y_star, sample_weight=w)
non_param_curve = sp.cate_gain_curve(test, model_final.predict(test[X]), y=y, treat=T, normalize=False)

baseline = sp.regress("sales ~ price", data=test).params["price"]
for label, res in [("Non-Parametric", non_param_curve), ("Parametric", param_curve)]:
    plt.plot(100 * res.curve["share"], res.curve["cumulative_gain"], label=label)
plt.plot([0, 100], [0, baseline], linestyle="--", color="black", label="Baseline")
plt.title("R-Learner")
plt.legend()
plt.show()

# %% [markdown]
# ## What is non-parametric about it?
#
# Simulated sales that grow with the square root of the discount
# (`np.random.seed(321)`); the effect of a discount falls as it grows. The
# non-parametric final stage recovers the falling curve. Plotted only.

# %%
np.random.seed(321)
n = 5000
discount = np.random.gamma(2, 10, n).reshape(-1, 1)
discount.sort(axis=0)
sales = np.random.normal(20 + 10 * np.sqrt(discount), 1)

ones = np.ones(discount.shape)
discount_res = discount.ravel() - cross_val_predict(GradientBoostingRegressor(max_depth=3), ones,
                                                    discount.ravel(), cv=5)
sales_res = sales.ravel() - cross_val_predict(GradientBoostingRegressor(max_depth=3), ones, sales.ravel(), cv=5)
non_param = GradientBoostingRegressor(max_depth=3, random_state=123)
non_param.fit(discount_res.reshape(-1, 1), sales_res / discount_res, sample_weight=discount_res ** 2)
cate = non_param.predict(discount)

plt.figure(figsize=(15, 5))
plt.subplot(1, 2, 1)
plt.scatter(discount, sales)
plt.plot(discount, 20 + 10 * np.sqrt(discount), label="Ground Truth", c="C1")
plt.title("Sales by Discount")
plt.legend()
plt.subplot(1, 2, 2)
plt.scatter(discount, cate, label=r"$\hat{\tau}(x)$", c="C4")
plt.plot(discount, 5 / np.sqrt(discount), label="Ground Truth", c="C2")
plt.title("CATE by Discount")
plt.legend()
plt.show()

# %% [markdown]
# ## Non-scientific double/debiased ML
#
# The book's last model predicts sales at counterfactual prices with a
# boosting model constrained to be decreasing in the residualised price
# (LightGBM's `monotone_constraints`; scikit-learn's
# `HistGradientBoostingRegressor(monotonic_cst=...)` here). Plotted only.

# %%
def cv_estimate(train_data, n_splits, model, model_params, X, y):
    cv = KFold(n_splits=n_splits)
    models = []
    cv_pred = pd.Series(np.nan, index=train_data.index)
    for tr, te in cv.split(train_data):
        m = model(**model_params)
        m.fit(train_data[X].iloc[tr], train_data[y].iloc[tr])
        cv_pred.iloc[te] = m.predict(train_data[X].iloc[te])
        models += [m]
    return cv_pred, models


params = dict(max_depth=3, random_state=123)
y_hat, models_y = cv_estimate(train, 5, HistGradientBoostingRegressor, params, X, y)
t_hat, models_t = cv_estimate(train, 5, HistGradientBoostingRegressor, params, X, T)
y_res, t_res = train[y] - y_hat, train[T] - t_hat

monotone = [-1 if col == T else 0 for col in X + [T]]
model_final = HistGradientBoostingRegressor(max_depth=3, monotonic_cst=monotone, random_state=123)
model_final.fit(train[X].assign(**{T: t_res}), y_res)


def ensemble_pred(df, models, X):
    return np.mean([m.predict(df[X]) for m in models], axis=0)


pred_test = (test.rename(columns={"price": "factual_price"}).reset_index()
             .merge(pd.DataFrame({"price": np.linspace(3, 30, 30)}), how="cross"))
t_res_test = pred_test[T] - ensemble_pred(pred_test, models_t, X)
pred_test["sales_pred"] = (model_final.predict(pred_test[X].assign(**{T: t_res_test}))
                           + ensemble_pred(pred_test, models_y, X))

np.random.seed(1)
sample_ids = np.random.choice(pred_test["index"].unique(), 10)
plot_df = pred_test.query("index in @sample_ids")
plot_df = plot_df.assign(sales_pred=plot_df["sales_pred"]
                         - plot_df.groupby("index")["sales_pred"].transform("max")
                         + plot_df["sales_pred"].mean())
for idx, g in plot_df.groupby("index"):
    plt.plot(g["price"], g["sales_pred"], label=str(idx))
plt.xlabel("price")
plt.ylabel("sales_pred")
plt.legend(fontsize=7)
plt.show()

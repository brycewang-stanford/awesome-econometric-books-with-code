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
# # Appendix 1 (chapter 26 here) — Debiasing with Orthogonalization
#
# Facure, *Causal Inference for the Brave and True*,
# [Debiasing with Orthogonalization](https://matheusfacure.github.io/python-causality-handbook/Debiasing-with-Orthogonalization.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch26.do`](stata/ch26.do).
#
# With only observational ice cream data, a price-sensitivity model can be
# evaluated on a test set that has been "debiased": price and sales are
# replaced by their residuals on the confounders (Frisch–Waugh–Lovell), so
# that the slope of residual sales on residual price within any subset is
# no longer confounded. `smf.ols` becomes `sp.regress`; the book's
# `cumulative_elast_curve_ci` is `fbfit.cumulative_curve` (the slope and
# standard error of `sp.regress` among the top-k days, see Chapter 19).
#
# The book splits the data at random **without a seed**; here the split
# uses `random_state=123` and is written to the data cache. The random
# forest residuals of the last section are plotted and not compared.
#
# Original code for this chapter:
# [`Debiasing-with-Orthogonalization.ipynb`](original/causal-inference-for-the-brave-and-true/Debiasing-with-Orthogonalization.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import cross_val_predict, train_test_split
from fb_data import read, save_sim
from fbfit import cumulative_curve

# %%
prices = read("ice_cream_sales.csv")
train, test = train_test_split(prices, test_size=0.5, random_state=123)
# back in the order of the data, so that tied days keep the same order as in Stata
train, test = train.sort_index(), test.sort_index()
print(train.shape, test.shape)
save_sim(pd.DataFrame({"train": prices.index.isin(train.index).astype(int)}), "ch26_split.csv")
print(test.corr())

# %% [markdown]
# ## Debiasing the test set
#
# ```stata
# regress price i.weekday cost temp if !train
# predict double t_res if !train, residuals
# regress sales i.weekday cost temp if !train
# predict double y_res if !train, residuals
# ```

# %%
ex26_1 = sp.regress("price ~ cost + C(weekday) + temp", data=test)
ex26_2 = sp.regress("sales ~ cost + C(weekday) + temp", data=test)
print(sp.regtable(ex26_1, ex26_2))
debiased_test = test.assign(t_res=test["price"] - np.asarray(ex26_1.predict(test)),
                            y_res=test["sales"] - np.asarray(ex26_2.predict(test)))

sample = debiased_test.sample(1000, random_state=123)
fig, axs = plt.subplots(1, 3, figsize=(16, 4))
axs[0].scatter(sample["price"], sample["sales"], c=sample["weekday"], s=8)
axs[0].set_xlabel("price")
axs[1].scatter(sample["t_res"], sample["sales"], c=sample["weekday"], s=8)
axs[1].set_xlabel("price - M_t(X)")
axs[2].scatter(sample["t_res"], sample["y_res"], c=sample["weekday"], s=8)
axs[2].set_xlabel("price - M_t(X)")
axs[2].set_ylabel("sales - M_y(X)")
plt.show()

# %% [markdown]
# ## Evaluating a sensitivity model on the debiased data
#
# The model of Chapter 18 (price interacted with everything), fitted on
# the training half. Its predicted sensitivity is rounded to 8 decimals in
# both programs (floating-point noise of the finite difference would
# otherwise break ties between days with the same features at random).
#
# ```stata
# regress sales i.weekday c.price i.weekday#c.price c.cost c.price#c.cost c.temp c.price#c.temp if train
# cumcurve ex26_4 y_res t_res m3_pred 50 200
# ```

# %%
ex26_3 = sp.regress("sales ~ price*cost + price*C(weekday) + price*temp", data=train)


def predict_elast(model, price_df, h=0.01):
    return (np.asarray(model.predict(price_df.assign(price=price_df["price"] + h)))
            - np.asarray(model.predict(price_df))) / h


debiased_test_pred = debiased_test.assign(m3_pred=predict_elast(ex26_3, debiased_test).round(8))
print(debiased_test_pred.head())

ex26_4 = cumulative_curve(debiased_test_pred, "m3_pred", "y_res", "t_res", min_periods=50, steps=200)
ex26_5 = cumulative_curve(debiased_test_pred, "m3_pred", "sales", "price", min_periods=50, steps=200)

size = debiased_test_pred.shape[0]
avg_debiased = sp.regress("y_res ~ t_res", data=debiased_test_pred).params["t_res"]
avg_biased = sp.regress("sales ~ price", data=debiased_test_pred).params["price"]
fig, axs = plt.subplots(1, 3, figsize=(18, 5))
for ax, curve, avg, gain, title in [
        (axs[0], ex26_4, avg_debiased, False, "Cumulative Elasticity"),
        (axs[1], ex26_4, avg_debiased, True, "Cumulative Gain on Debiased Sample"),
        (axs[2], ex26_5, avg_biased, True, "Cumulative Gains on Biased Sample")]:
    rows = np.array([int(k[1:]) for k in curve.params.index])
    scale = rows / size if gain else 1
    x = np.arange(len(rows)) / (len(rows) - 1)
    for z in (-1.96, 1.96):
        ax.plot(x, (curve.params.values + z * curve.std_errors.values) * scale, color="C0")
    if gain:
        ax.plot([0, 1], [0, avg], linestyle="--", color="black", label="Random Model")
    else:
        ax.hlines(avg, 0, 1, linestyles="--", color="black", label="Avg. Elast.")
    ax.set_title(title)
    ax.legend()
plt.show()

# %% [markdown]
# ## Debiasing with machine learning
#
# Random-forest residuals with 5-fold cross prediction (not compared).

# %%
X = ["cost", "weekday", "temp"]
m_t = RandomForestRegressor(n_estimators=100, random_state=123)
m_y = RandomForestRegressor(n_estimators=100, random_state=123)
ml_debiased_test = test.assign(y_res_ml=test["sales"] - cross_val_predict(m_y, test[X], test["sales"], cv=5),
                               t_res_ml=test["price"] - cross_val_predict(m_t, test[X], test["price"], cv=5))
sample = ml_debiased_test.sample(1000, random_state=123)
plt.scatter(sample["t_res_ml"], sample["y_res_ml"], c=sample["weekday"], s=8)
plt.xlabel("price - ML_t(X)")
plt.ylabel("sales - ML_y(X)")
plt.show()

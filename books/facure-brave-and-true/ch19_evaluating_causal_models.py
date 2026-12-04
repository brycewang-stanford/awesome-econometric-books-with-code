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
# # Chapter 19 — Evaluating Causal Models
#
# Facure, *Causal Inference for the Brave and True*,
# [Chapter 19](https://matheusfacure.github.io/python-causality-handbook/19-Evaluating-Causal-Models.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch19.do`](stata/ch19.do).
#
# A model of price sensitivity is fitted on observational ice cream data
# and judged on data with random prices: the price slope of sales within
# bands of predicted sensitivity, and the cumulative sensitivity curve (the
# slope among the top-k most sensitive days, for growing k). The book's
# hand-written slope `sensitivity(df, y, t)` and its standard error
# `sensitivity_ci` are the coefficient and classical standard error of
# `sp.regress("sales ~ price")` (Stata `regress sales price`).
#
# Compared with Stata: the sensitivity model, the band slopes and the
# cumulative curves of the sensitivity model and of the random model. The
# random scores (`np.random.seed(123)`) are written to the data cache. The
# predictive model is scikit-learn's gradient boosting and is not compared.
#
# Two details make the bands and curves reproducible across programs:
#
# * the predicted sensitivity is the finite difference
#   `(m(price + h) - m(price)) / h`; the model is linear in price, so it is
#   the derivative exactly, but floating-point noise in the difference
#   would break ties between days with the same features at random. It is
#   rounded to 8 decimals, in both programs;
# * days are ordered by the score with a stable sort (`kind="mergesort"`,
#   Stata `sort, stable`), so tied days keep the order of the data.
#
# Original code for this chapter:
# [`19-Evaluating-Causal-Models.ipynb`](original/causal-inference-for-the-brave-and-true/19-Evaluating-Causal-Models.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from sklearn.ensemble import GradientBoostingRegressor
from fb_data import read, save_sim
from fbfit import Fit, cumulative_curve

# %%
prices = read("ice_cream_sales.csv")  # observational data
prices_rnd = read("ice_cream_sales_rnd.csv")  # random prices
print(prices_rnd.shape)
print(prices.head())

# %% [markdown]
# ## The sensitivity model and the predictive model
#
# ```stata
# regress sales i.weekday c.price i.weekday#c.price c.cost c.price#c.cost c.temp c.price#c.temp
# ```

# %%
ex19_1 = sp.regress("sales ~ price*cost + price*C(weekday) + price*temp", data=prices)
print(ex19_1.summary())

X = ["temp", "weekday", "cost", "price"]
y = "sales"
np.random.seed(1)
m2 = GradientBoostingRegressor(random_state=1)
m2.fit(prices[X], prices[y])
print("Train Score:", m2.score(prices[X], prices[y]))
print("Test Score:", m2.score(prices_rnd[X], prices_rnd[y]))


# %%
def predict_sensitivity(model, price_df, h=0.01):
    return (np.asarray(model.predict(price_df.assign(price=price_df["price"] + h)))
            - np.asarray(model.predict(price_df))) / h


np.random.seed(123)
prices_rnd_pred = prices_rnd.assign(
    sensitivity_m_pred=predict_sensitivity(ex19_1, prices_rnd).round(8),
    pred_m_pred=m2.predict(prices_rnd[X]),
    rand_m_pred=np.random.uniform(size=prices_rnd.shape[0]),
)
save_sim(prices_rnd_pred[["rand_m_pred"]], "ch19_random_scores.csv")
print(prices_rnd_pred.head())


# %% [markdown]
# ## Sensitivity by model band
#
# The price slope within each decile of each model's score.
#
# ```stata
# xtile band = sens, nquantiles(10)
# forvalues b = 1/10 { regress sales price if band == `b' }
# ```

# %%
def sensitivity_by_band(df, pred, bands=10):
    band = pd.qcut(df[pred], q=bands, labels=False)
    fits = {f"b{b + 1}": sp.regress("sales ~ price", data=df[band == b]) for b in range(bands)}
    return Fit(pd.Series({k: m.params["price"] for k, m in fits.items()}),
               pd.Series({k: m.std_errors["price"] for k, m in fits.items()}))


ex19_2_sens = sensitivity_by_band(prices_rnd_pred, "sensitivity_m_pred")
ex19_2_rand = sensitivity_by_band(prices_rnd_pred, "rand_m_pred")
pred_bands = sensitivity_by_band(prices_rnd_pred, "pred_m_pred")  # boosting model: not compared

fig, axs = plt.subplots(1, 3, sharey=True, figsize=(10, 4))
for fit, name, ax in zip([ex19_2_sens, pred_bands, ex19_2_rand],
                         ["sensitivity_m_pred", "pred_m_pred", "rand_m_pred"], axs):
    fit.params.plot.bar(ax=ax)
    ax.set_title(name)
plt.show()


# %% [markdown]
# ## Cumulative sensitivity curve and cumulative gain
#
# The slope among the top `rows` days by score, for `rows` = 100, 150, ...,
# and all 5,000 days, with its standard error (the book's
# `sensitivity_ci`). The cumulative gain is that slope times `rows / size`.
#
# ```stata
# gen double neg = -sens
# sort neg, stable
# regress sales price in 1/`rows'
# ```

# %%
size = prices_rnd_pred.shape[0]
avg_sens = sp.regress("sales ~ price", data=prices_rnd_pred).params["price"]
curves = {m: cumulative_curve(prices_rnd_pred, m, "sales", "price", min_periods=100, steps=100)
          for m in ["sensitivity_m_pred", "pred_m_pred", "rand_m_pred"]}
ex19_3_sens = curves["sensitivity_m_pred"]
ex19_3_rand = curves["rand_m_pred"]

plt.figure(figsize=(10, 6))
for m, curve in curves.items():
    x = np.arange(len(curve.params))
    plt.plot(x / x.max(), curve.params.values, label=m)
plt.hlines(avg_sens, 0, 1, linestyles="--", color="black", label="Avg. Sens.")
plt.xlabel("% of Top Sensitivity Days")
plt.ylabel("Cumulative Sensitivity")
plt.title("Cumulative Sensitivity Curve")
plt.legend()
plt.show()

plt.figure(figsize=(10, 6))
for m, curve in curves.items():
    rows = np.array([int(k[1:]) for k in curve.params.index])
    x = np.arange(len(rows))
    plt.plot(x / x.max(), curve.params.values * rows / size, label=m)
plt.plot([0, 1], [0, avg_sens], linestyle="--", label="Random Model", color="black")
plt.xlabel("% of Top Sensitivity Days")
plt.ylabel("Cumulative Gain")
plt.title("Cumulative Gain")
plt.legend()
plt.show()

# %% [markdown]
# With 95% confidence intervals (`min_periods=50, steps=200`).

# %%
ex19_4 = cumulative_curve(prices_rnd_pred, "sensitivity_m_pred", "sales", "price", min_periods=50, steps=200)
rows = np.array([int(k[1:]) for k in ex19_4.params.index])
lo = ex19_4.params.values - 1.96 * ex19_4.std_errors.values
hi = ex19_4.params.values + 1.96 * ex19_4.std_errors.values
x = np.arange(len(rows)) / (len(rows) - 1)

fig, axs = plt.subplots(1, 2, figsize=(14, 5))
axs[0].plot(x, lo, color="C0")
axs[0].plot(x, hi, color="C0")
axs[0].hlines(avg_sens, 0, 1, linestyles="--", color="black", label="Avg. Sens.")
axs[0].set_title("Cumulative Sensitivity with 95% CI")
axs[1].plot(x, lo * rows / size, color="C0")
axs[1].plot(x, hi * rows / size, color="C0")
axs[1].plot([0, 1], [0, avg_sens], linestyle="--", label="Random Model", color="black")
axs[1].set_title("Cumulative Gain with 95% CI")
for ax in axs:
    ax.legend()
plt.show()

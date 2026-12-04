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
# # Chapter 18 — Heterogeneous Treatment Effects and Personalization
#
# Facure, *Causal Inference for the Brave and True*,
# [Chapter 18](https://matheusfacure.github.io/python-causality-handbook/18-Heterogeneous-Treatment-Effects-and-Personalization.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch18.do`](stata/ch18.do).
#
# Ice cream sales with randomised prices. Linear models of sales on price
# with interactions predict how sensitive sales are to price, day by day;
# `smf.ols` becomes `sp.regress`. The book's random train/test split
# (`np.random.seed(123)`, a quarter of the days to the test set) is written
# to the data cache for the do-file. The gradient boosting model of sales
# is scikit-learn's and is not compared.
#
# StatsPAI lists the `C(weekday)` dummies before the numeric terms, as
# patsy does, so the do-file names `i.weekday` first.
#
# Original code for this chapter:
# [`18-Heterogeneous-Treatment-Effects-and-Personalization.ipynb`](original/causal-inference-for-the-brave-and-true/18-Heterogeneous-Treatment-Effects-and-Personalization.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from sklearn.ensemble import GradientBoostingRegressor
from sklearn.model_selection import train_test_split
from fb_data import read, save_sim
from fbfit import scalars

# %%
prices_rnd = read("ice_cream_sales_rnd.csv")
print(prices_rnd.shape)
print(prices_rnd.head())

np.random.seed(123)
train, test = train_test_split(prices_rnd)
save_sim(pd.DataFrame({"train": prices_rnd.index.isin(train.index).astype(int)}), "ch18_split.csv")

# %% [markdown]
# ## From outcomes to treatment effects
#
# ```stata
# regress sales i.weekday price temp cost if train
# regress sales i.weekday c.price##c.temp cost if train
# regress sales i.weekday c.price i.weekday#c.price c.cost c.price#c.cost c.temp c.price#c.temp if train
# ```

# %%
ex18_1 = sp.regress("sales ~ price + temp + C(weekday) + cost", data=train)
print(ex18_1.summary())
ex18_2 = sp.regress("sales ~ price*temp + C(weekday) + cost", data=train)
print(ex18_2.summary())
ex18_3 = sp.regress("sales ~ price*cost + price*C(weekday) + price*temp", data=train)
print(ex18_3.summary())


# %% [markdown]
# The predicted sensitivity of each test day: the change in predicted sales
# when the price goes up by one. In the first model it is the price
# coefficient for every day; in the others it varies. Compared: its mean and
# standard deviation in the test set for models 2 and 3.

# %%
def pred_sensitivity(m, df, t="price"):
    return df.assign(pred_sens=np.asarray(m.predict(df.assign(**{t: df[t] + 1})))
                     - np.asarray(m.predict(df)))


print(pred_sensitivity(ex18_1, test).head())
pred_sens2 = pred_sensitivity(ex18_2, test)
pred_sens3 = pred_sensitivity(ex18_3, test)
print(pred_sens3.sample(5, random_state=1))
ex18_4 = scalars(mean_m2=pred_sens2["pred_sens"].mean(), sd_m2=pred_sens2["pred_sens"].std(),
                 mean_m3=pred_sens3["pred_sens"].mean(), sd_m3=pred_sens3["pred_sens"].std())

# %% [markdown]
# ## Sensitivity bands
#
# Split the test days at the median predicted sensitivity and regress sales
# on price in each half: the price slope is much steeper in the more
# sensitive half. The book shows the two slopes in a `seaborn` plot; here
# they are `sp.regress` fits.
#
# ```stata
# summarize pred_sens if !train, detail
# regress sales price if !train & pred_sens <= r(p50)
# ```

# %%
X = ["temp", "weekday", "cost", "price"]
y = "sales"
ml = GradientBoostingRegressor(random_state=0)
ml.fit(train[X], train[y])
print("test R2 of the boosting model (not compared):", ml.score(test[X], test[y]))

bands_df = pred_sens3.assign(
    sens_band=pd.qcut(pred_sens3["pred_sens"], 2, labels=False),
    pred_sales=ml.predict(pred_sens3[X]),
    pred_band=pd.qcut(ml.predict(pred_sens3[X]), 2, labels=False),
)
ex18_5_low = sp.regress("sales ~ price", data=bands_df.query("sens_band == 0"))
ex18_5_high = sp.regress("sales ~ price", data=bands_df.query("sens_band == 1"))
print(sp.regtable(ex18_5_low, ex18_5_high))

fig, axs = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
for ax, band in zip(axs, [0, 1]):
    sub = bands_df.query(f"sens_band == {band}")
    ax.scatter(sub["price"], sub["sales"], alpha=0.2)
    m = ex18_5_low if band == 0 else ex18_5_high
    grid = pd.DataFrame({"price": np.linspace(sub["price"].min(), sub["price"].max(), 10)})
    ax.plot(grid["price"], np.asarray(m.predict(grid)), color="C1")
    ax.set_title(f"Sens. band {band}")
plt.show()

# %% [markdown]
# Bands of predicted *sales* (from the boosting model) do not separate the
# price slopes nearly as well. Not compared: the bands come from the
# boosting model.

# %%
for band in [0, 1]:
    m = sp.regress("sales ~ price", data=bands_df.query(f"pred_band == {band}"))
    print(f"pred band {band}: price slope {m.params['price']:.3f}")

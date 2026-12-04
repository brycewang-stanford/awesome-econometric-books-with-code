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
# # Chapter 20 — Plug-and-Play Estimators
#
# Facure, *Causal Inference for the Brave and True*,
# [Chapter 20](https://matheusfacure.github.io/python-causality-handbook/20-Plug-and-Play-Estimators.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch20.do`](stata/ch20.do).
#
# The target transformation: with a randomised treatment of known
# propensity, `Y* = Y (T - p) / (p (1 - p))` has the conditional average
# treatment effect as its expectation, so any regression of `Y*` on the
# features estimates the CATE. The book fits LightGBM to `Y*`; LightGBM is
# not a dependency of this repository, so the boosting learner here is
# scikit-learn's `GradientBoostingRegressor` with the same depth and leaf
# size, and it is not compared with Stata. The comparison uses the linear
# version: `sp.regress` of `Y*` on the features (Stata `regress`), ranked
# on the test set with `sp.cate_gain_curve`, the book's `cumulative_gain`.
#
# **Gain curves.** `sp.cate_gain_curve(..., normalize=False)` evaluates the
# slope of the outcome on the treatment among the top `k` units at 100 equal
# steps (the book's `cumulative_gain` steps from `min_periods`, here the
# first step is 1% of the sample); a step that cuts a group of tied scores
# takes the whole group with fractional weights. `stata/gaincurve.ado` does
# the same. The cumulative effects and the effects by decile of the score
# are compared; the gain is the effect times the share of the sample.
#
# The random train/test splits (`np.random.seed(123)`) are written to the
# data cache for the do-file.
#
# Original code for this chapter:
# [`20-Plug-and-Play-Estimators.ipynb`](original/causal-inference-for-the-brave-and-true/20-Plug-and-Play-Estimators.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from sklearn.ensemble import GradientBoostingRegressor
from sklearn.model_selection import train_test_split
from fb_data import read, save_sim
from fbfit import gain, scalars


def plot_gains(curves, baseline, title):
    for label, res in curves.items():
        plt.plot(100 * res.curve["share"], res.curve["cumulative_gain"], label=label)
    plt.plot([0, 100], [0, baseline], linestyle="--", color="black", label="Baseline")
    plt.xlabel("% of the sample, top predicted effect first")
    plt.ylabel("Cumulative gain")
    plt.title(title)
    plt.legend()
    plt.show()


# %% [markdown]
# ## Binary treatment: investment emails
#
# ```stata
# summarize em1 if train
# gen double ystar = converted*(em1 - r(mean))/(r(mean)*(1 - r(mean))) if train
# ```

# %%
email = read("invest_email_rnd.csv")
print(email.head())

np.random.seed(123)
train, test = train_test_split(email, test_size=0.4)
print(train.shape, test.shape)
save_sim(pd.DataFrame({"train": email.index.isin(train.index).astype(int)}), "ch20_email_split.csv")

y, T = "converted", "em1"
X = ["age", "income", "insurance", "invested"]

ps = train[T].mean()
train = train.assign(y_star=train[y] * (train[T] - ps) / (ps * (1 - ps)))
ex20_1 = scalars(ps=ps, mean_y_star=train["y_star"].mean(),
                 ate_test=sp.regress(f"{y} ~ {T}", data=test).params[T])
print(ex20_1.params)

# %% [markdown]
# The transformed outcome regressed on the features: a linear CATE model.
#
# ```stata
# regress ystar age income insurance invested if train
# predict double cate
# gaincurve ex20_3 converted em1 cate          (test set)
# ```

# %%
ex20_2 = sp.regress("y_star ~ age + income + insurance + invested", data=train)
print(ex20_2.summary())

lin_test = sp.cate_gain_curve(test, np.asarray(ex20_2.predict(test)), y=y, treat=T, normalize=False)
lin_train = sp.cate_gain_curve(train, np.asarray(ex20_2.predict(train)), y=y, treat=T, normalize=False)
ex20_3, ex20_3_q = gain(lin_test)
ex20_4, ex20_4_q = gain(lin_train)
print(lin_test.by_quantile)
print("normalized area (test):",
      sp.cate_gain_curve(test, np.asarray(ex20_2.predict(test)), y=y, treat=T).auc)

# %% [markdown]
# The book's boosting learner (scikit-learn in place of LightGBM): not
# compared.

# %%
cate_learner = GradientBoostingRegressor(max_depth=3, min_samples_leaf=300, n_estimators=100,
                                         random_state=123)
cate_learner.fit(train[X], train["y_star"])
gbm_test = sp.cate_gain_curve(test, cate_learner.predict(test[X]), y=y, treat=T, normalize=False)
gbm_train = sp.cate_gain_curve(train, cate_learner.predict(train[X]), y=y, treat=T, normalize=False)

baseline = sp.regress(f"{y} ~ {T}", data=test).params[T]
plot_gains({"Test (linear)": lin_test, "Train (linear)": lin_train,
            "Test (boosting)": gbm_test, "Train (boosting)": gbm_train}, baseline,
           "Transformed outcome, binary treatment")

# %% [markdown]
# ## Continuous treatment: ice cream prices
#
# For a continuous treatment the transformed outcome is
# `(T - mean T)(Y - mean Y)`, whose regression on the features estimates
# the sensitivity of `Y` to `T` up to scale.
#
# ```stata
# summarize price if train
# ...
# regress ystar temp weekday cost if train
# gaincurve ex20_7 sales price cate          (test set)
# ```

# %%
prices_rnd = read("ice_cream_sales_rnd.csv")
np.random.seed(123)
train, test = train_test_split(prices_rnd, test_size=0.3)
print(train.shape, test.shape)
save_sim(pd.DataFrame({"train": prices_rnd.index.isin(train.index).astype(int)}), "ch20_ice_split.csv")

train = train.assign(y_star_cont=(train["price"] - train["price"].mean())
                     * (train["sales"] - train["sales"].mean()))
ex20_5 = scalars(mean_y_star=train["y_star_cont"].mean())

features = ["temp", "weekday", "cost"]
ex20_6 = sp.regress("y_star_cont ~ temp + weekday + cost", data=train)
print(ex20_6.summary())

lin_test = sp.cate_gain_curve(test, np.asarray(ex20_6.predict(test)), y="sales", treat="price",
                              normalize=False)
lin_train = sp.cate_gain_curve(train, np.asarray(ex20_6.predict(train)), y="sales", treat="price",
                               normalize=False)
ex20_7, ex20_7_q = gain(lin_test)
ex20_8, ex20_8_q = gain(lin_train)

cate_learner = GradientBoostingRegressor(max_depth=3, min_samples_leaf=300, n_estimators=100,
                                         random_state=123)
cate_learner.fit(train[features], train["y_star_cont"])
gbm_test = sp.cate_gain_curve(test, cate_learner.predict(test[features]), y="sales", treat="price",
                              normalize=False)
gbm_train = sp.cate_gain_curve(train, cate_learner.predict(train[features]), y="sales",
                               treat="price", normalize=False)
print(test.assign(cate=cate_learner.predict(test[features])).sample(5, random_state=1))

baseline = sp.regress("sales ~ price", data=test).params["price"]
plot_gains({"Test (linear)": lin_test, "Train (linear)": lin_train,
            "Test (boosting)": gbm_test, "Train (boosting)": gbm_train}, baseline,
           "Transformed outcome, continuous treatment")

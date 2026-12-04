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
# # Chapter 17 — Predictive Models 101
#
# Facure, *Causal Inference for the Brave and True*,
# [Chapter 17](https://matheusfacure.github.io/python-causality-handbook/17-Predictive-Models-101.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch17.do`](stata/ch17.do).
#
# Customer net value: which regions, and which customers by a machine
# learning model's prediction, are worth investing in. The region averages
# and their confidence bounds (`sp.ttest`, Stata `mean`) and the value of the
# region policy are compared with Stata. The gradient boosting model is
# scikit-learn's, as in the book; Stata has no counterpart, so its R² and the
# value of the model policy are printed but not compared.
#
# The book's random train/test split (`random_state=13`) is written to the
# data cache, so that the do-file uses the same split.
#
# Original code for this chapter:
# [`17-Predictive-Models-101.ipynb`](original/causal-inference-for-the-brave-and-true/17-Predictive-Models-101.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from sklearn import ensemble
from sklearn.metrics import r2_score
from sklearn.model_selection import train_test_split
from fb_data import read, save_sim
from fbfit import Fit, scalars

# %%
transactions = read("customer_transactions.csv")
print(transactions.shape)
profitable = (transactions[["customer_id"]]
              .assign(net_value=transactions.drop(columns="customer_id").sum(axis=1)))
customer_features = read("customer_features.csv").merge(profitable, on="customer_id")
print(customer_features.head())

train, test = train_test_split(customer_features, test_size=0.3, random_state=13)
print(train.shape, test.shape)
save_sim(pd.DataFrame({"customer_id": customer_features["customer_id"],
                       "train": customer_features.index.isin(train.index).astype(int)}),
         "ch17_split.csv")

# %% [markdown]
# ## Average net value and the region policy
#
# ```stata
# mean net_value if train
# forvalues r = ... { mean net_value if train & region == `r' }
# ```

# %%
ex17_1 = scalars(mean_train=train["net_value"].mean())
print(train["net_value"].mean())

by_region = {int(r): sp.ttest(g, "net_value") for r, g in train.groupby("region")}
names = [f"r{r}" for r in by_region]
ex17_2 = Fit(pd.Series([t.estimate for t in by_region.values()], index=names),
             pd.Series([t.se for t in by_region.values()], index=names))

# the book's lower bound: mean - 1.96 sd / sqrt(n)
lower_bound = {r: t.estimate - 1.96 * t.se for r, t in by_region.items()}
regions_to_invest = {r: lb for r, lb in lower_bound.items() if lb > 0}
print(regions_to_invest)

region_policy = test[test["region"].isin(regions_to_invest.keys())]
region_gain = region_policy["net_value"].sum() / test.shape[0]
print("Average Net Income of the region policy:", region_gain)
ex17_3 = scalars(n_regions=len(regions_to_invest), region_policy_gain=region_gain)

plt.figure(figsize=(12, 4))
means = pd.Series({r: t.estimate for r, t in by_region.items()})
ses = pd.Series({r: t.se for r, t in by_region.items()})
plt.bar(means.index.astype(str), means, yerr=1.96 * ses)
plt.xticks(rotation=70)
plt.show()

# %% [markdown]
# ## Machine learning model
#
# The book's gradient boosting regressor (`loss="ls"` is called
# `"squared_error"` in current scikit-learn). Not compared with Stata.

# %%
regions_to_net = train.groupby("region")["net_value"].mean().to_dict()


def encode(df):
    return df.replace({"region": regions_to_net})


model_params = {"n_estimators": 400, "max_depth": 4, "min_samples_split": 10,
                "learning_rate": 0.01, "loss": "squared_error"}
features = ["region", "income", "age"]
target = "net_value"

np.random.seed(123)
reg = ensemble.GradientBoostingRegressor(**model_params, random_state=123)
encoded_train = train[features].pipe(encode)
reg.fit(encoded_train, train[target])

train_pred = encoded_train.assign(predictions=reg.predict(encoded_train[features]))
print("Train R2: ", r2_score(y_true=train[target], y_pred=train_pred["predictions"]))
print("Test R2: ", r2_score(y_true=test[target], y_pred=reg.predict(test[features].pipe(encode))))

model_policy = test.assign(prediction=reg.predict(test[features].pipe(encode)))
model_gain = model_policy.loc[model_policy["prediction"] > 0, "net_value"].sum() / test.shape[0]
print("Model policy gain:", model_gain, " Region policy gain:", region_gain)

# %%
bands = (model_policy.assign(model_band=pd.qcut(model_policy["prediction"], q=20, labels=False))
         .groupby("model_band")["net_value"].mean())
bands.plot.bar(figsize=(12, 4))
plt.ylabel("net_value")
plt.show()

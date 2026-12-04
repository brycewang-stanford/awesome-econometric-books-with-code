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
# # Appendix 3 (chapter 28 here) — When Prediction Fails
#
# Facure, *Causal Inference for the Brave and True*,
# [When Prediction Fails](https://matheusfacure.github.io/python-causality-handbook/When-Prediction-Fails.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch28.do`](stata/ch28.do).
#
# A simulated customer base (the book's `nb18.ltv_with_coupons`, copied
# below) in which older customers got bigger coupons. A prediction model of
# net value, used to pick each band's best coupon, does worse than giving
# everyone the same coupon: it learns the correlation between coupons and
# value, not the effect of coupons.
#
# Compared with Stata: the descriptive statistics of the simulated data
# (counts and mean net value by coupon, correlations) and the value of the
# simple policy, computed by the do-file from the simulated data written to
# the cache. The gradient-boosting policy is scikit-learn and is not
# compared (`loss="ls"` is `"squared_error"` in current scikit-learn).
#
# Original code for this chapter:
# [`When-Prediction-Fails.ipynb`](original/causal-inference-for-the-brave-and-true/When-Prediction-Fails.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from sklearn import ensemble
from sklearn.metrics import r2_score
from sklearn.model_selection import train_test_split
from fb_data import save_sim
from fbfit import Fit, scalars


# %%
def ltv_with_coupons(coupons=None):
    """The book's simulator (nb18.py, MIT licence), unchanged."""
    n = 10000
    t = 30
    np.random.seed(12)
    age = 18 + np.random.poisson(10, n)
    income = 500 + np.random.exponential(2000, size=n).astype(int)
    region = np.random.choice(np.random.lognormal(4, size=50), size=n)
    if coupons is None:
        coupons = np.clip(np.random.normal((age - 18), 0.01, size=n) // 5 * 5, 0, 15)
    assert len(coupons) == n
    np.random.seed(12)
    freq_mu = 0.5 * coupons * age + age
    freq_mu = (freq_mu - 150) / 30
    freq_mu += 2
    freq = np.random.lognormal(freq_mu.astype(int))
    churn = np.random.poisson((income - 500) / 2000 + 22, n)
    ones = np.ones((n, t))
    alive = (np.cumsum(ones, axis=1) <= churn.reshape(n, 1)).astype(int)
    buy = np.random.binomial(1, ((1 / (freq + 1)).reshape(n, 1) * ones))
    cacq = -1 * abs(np.random.normal(region, 2, size=n).astype(int))
    np.random.seed(12)
    transactions = np.random.lognormal(2, size=(n, t)).astype(int) * buy * alive
    transaction_mu = 0.1 + (((income - 500) / 900) * (coupons / 8)) + coupons / 9
    transaction_mu = np.clip(transaction_mu, 0, 5)
    transaction_mu = np.tile(transaction_mu.reshape(-1, 1), t)
    np.random.seed(12)
    transactions = np.random.lognormal(transaction_mu, size=(n, t)).astype(int) * buy * alive
    data = pd.DataFrame({"customer_id": range(n), "cacq": cacq,
                         **{f"day_{day}": trans for day, trans in enumerate(transactions.T)}})
    encoded = {value: index for index, value in enumerate(np.random.permutation(np.unique(region)))}
    customer_features = pd.DataFrame(dict(customer_id=range(n), region=region, income=income,
                                          coupons=coupons, age=age)).replace({"region": encoded}).astype(int)
    return data, customer_features


def process_data(transactions, customer_data):
    profitable = transactions[["customer_id"]].assign(
        net_value=transactions.drop(columns="customer_id").sum(axis=1))
    return (customer_data.merge(profitable, on="customer_id")
            .assign(net_value=lambda d: d["net_value"] - d["coupons"]))


transactions, customer_features = ltv_with_coupons()
print(transactions.shape)
customer_features = process_data(transactions, customer_features)
print(customer_features.head())

# %% [markdown]
# ## The data
#
# ```stata
# tabulate coupons
# correlate customer_id region income age net_value coupons
# mean net_value, over(coupons)
# ```

# %%
counts = customer_features.groupby("coupons")["customer_id"].count()
print(counts)
ex28_1 = scalars(**{f"n{int(c)}": v for c, v in counts.items()})
corr = customer_features.corr()["coupons"].drop("coupons")
ex28_2 = scalars(**corr.to_dict())
print(corr)

by_coupon = {int(c): sp.ttest(g, "net_value") for c, g in customer_features.groupby("coupons")}
ex28_3 = Fit(pd.Series({f"c{c}": t.estimate for c, t in by_coupon.items()}),
             pd.Series({f"c{c}": t.se for c, t in by_coupon.items()}))
plt.bar([str(c) for c in by_coupon], [t.estimate for t in by_coupon.values()],
        yerr=[1.96 * t.se for t in by_coupon.values()])
plt.title("Net Value by Coupon Value")
plt.show()

# %% [markdown]
# ## The simple policy: a coupon of 5 for everyone
#
# ```stata
# summarize net_value       (simulated data with coupons = 5)
# ```

# %%
simple_policy = 5 * np.ones(customer_features["coupons"].shape)
transactions_simple, features_simple = ltv_with_coupons(simple_policy)
features_simple = process_data(transactions_simple, features_simple)
simple_policy_gain = features_simple["net_value"].mean()
print("Simple policy gain:", simple_policy_gain)
ex28_4 = scalars(simple_policy_gain=simple_policy_gain)
save_sim(customer_features, "ch28_customers.csv")
save_sim(features_simple[["customer_id", "net_value"]], "ch28_simple_policy.csv")


# %% [markdown]
# ## The policy built on a prediction model (not compared)

# %%
def model_bands(train_set, features, target, model_params, n_bands, seed=1):
    np.random.seed(seed)
    reg = ensemble.GradientBoostingRegressor(**model_params, random_state=seed)
    reg.fit(train_set[features], train_set[target])
    bands = pd.qcut(reg.predict(train_set[features]), q=n_bands, retbins=True)[1]

    def predict(test_set):
        predictions = reg.predict(test_set[features])
        pred_bands = np.digitize(predictions, bands, right=False)
        return test_set.assign(predictions=predictions, pred_bands=np.clip(pred_bands, 1, n_bands))

    return predict


train, test = train_test_split(customer_features, test_size=0.3, random_state=1)
model_params = {"n_estimators": 150, "max_depth": 4, "min_samples_split": 10,
                "learning_rate": 0.01, "loss": "squared_error"}
features = ["region", "income", "age"]
target = "net_value"
model = model_bands(train, features, target, model_params, n_bands=10)
print("Train Score: ", r2_score(train["net_value"], model(train)["predictions"]))
print("Test Score: ", r2_score(test["net_value"], model(test)["predictions"]))

pred_bands = (model(customer_features).groupby(["pred_bands", "coupons"])[["net_value"]].mean()
              .reset_index())
pred_bands["max_net"] = pred_bands.groupby("pred_bands")["net_value"].rank(ascending=False)
best_coupons_per_band = pred_bands.query("max_net == 1")[["pred_bands", "coupons"]]
print(best_coupons_per_band)

pivot = pred_bands.pivot(index="pred_bands", columns="coupons", values="net_value")
pivot.plot.bar(figsize=(12, 5))
plt.title("Net Value by Coupon Value within prediction bands")
plt.show()

coupons_per_id = (model(customer_features).drop(columns=["coupons"])
                  .merge(best_coupons_per_band, on="pred_bands")[["customer_id", "coupons"]]
                  .sort_values("customer_id"))
transactions_model, features_model = ltv_with_coupons(coupons_per_id[["coupons"]].values.flatten())
features_model = process_data(transactions_model, features_model)
policy_w_model_gain = features_model["net_value"].mean()
print("Policy with model gain:", policy_w_model_gain, " simple policy gain:", simple_policy_gain)

plt.figure(figsize=(10, 6))
plt.hist(features_model["net_value"], bins=40, alpha=0.5, label="Policy W/ Model")
plt.hist(features_simple["net_value"], bins=40, alpha=0.5, label="Simple Policy")
plt.legend()
plt.title(f"Simple Policy Gain: {simple_policy_gain:.2f}; Policy w/ Model Gain: {policy_w_model_gain:.2f}")
plt.show()

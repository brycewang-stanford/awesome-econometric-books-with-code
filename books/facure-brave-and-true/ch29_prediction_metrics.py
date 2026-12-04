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
# # Appendix 4 (chapter 29 here) — Prediction Metrics for Causal Models
#
# Facure, *Causal Inference for the Brave and True*,
# [Prediction Metrics For Causal Models](https://matheusfacure.github.io/python-causality-handbook/Prediction-Metrics-For-Causal-Models.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch29.do`](stata/ch29.do).
#
# Simulated data (`np.random.seed(12321)`, 100,000 rows) where the outcome
# depends strongly on 20 nuisance features `f` and the effect of the random
# treatment `T` varies with 10 other features `w`. A model with the wrong
# interactions (`T * f`) predicts the outcome better (higher R²) than the
# right one (`T * w`), yet ranks effects much worse: R² is the wrong metric
# for a causal model. `smf.ols` becomes `sp.regress`; the cumulative gain
# curve is `sp.cate_gain_curve` (see Chapter 20).
#
# The book splits the data without a seed; here `random_state=123`. The
# simulated data and the split are written to the data cache for the
# do-file.
#
# Original code for this chapter:
# [`Prediction-Metrics-For-Causal-Models.ipynb`](original/causal-inference-for-the-brave-and-true/Prediction-Metrics-For-Causal-Models.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from sklearn.metrics import r2_score
from sklearn.model_selection import train_test_split
from fb_data import save_sim
from fbfit import gain, scalars

# %%
n = 100000
n_features = 20
n_heter = 10
np.random.seed(12321)
X = np.random.normal(1, 10, (n, n_features))
nuisance = np.random.uniform(-1, 1, (n_features, 1))
W = np.random.normal(1, 10, (n, n_heter))
heter_y = np.random.uniform(-1, 1, (n_heter, 1))
T = np.random.normal(10, 2, (n, 1))  # T is random!
Y = np.random.normal(T + T * W.dot(heter_y) + 20 * X.dot(nuisance), 0.1)

df = pd.concat([pd.DataFrame(X, columns=[f"f{f}" for f in range(n_features)]),
                pd.DataFrame(W, columns=[f"w{f}" for f in range(n_heter)])], axis=1).assign(T=T, Y=Y)
train, test = train_test_split(df, test_size=0.5, random_state=123)
train, test = train.sort_index(), test.sort_index()
df["train"] = df.index.isin(train.index).astype(int)
save_sim(df, "ch29_sim.csv")
df = df.drop(columns="train")
print(train.shape, test.shape)

# %% [markdown]
# ## Two models
#
# ```stata
# regress Y T f0-f19 c.T#c.(f0-f19)
# regress Y T w0-w9 c.T#c.(w0-w9)
# ```

# %%
fs = "+".join(f"f{f}" for f in range(n_features))
ws = "+".join(f"w{f}" for f in range(n_heter))
ex29_1 = sp.regress(f"Y ~ T*({fs})", data=df)
ex29_2 = sp.regress(f"Y ~ T*({ws})", data=df)

r2 = {"m1": r2_score(test["Y"], ex29_1.predict(test)), "m2": r2_score(test["Y"], ex29_2.predict(test))}
print("M1:", r2["m1"])
print("M2:", r2["m2"])
ex29_3 = scalars(**r2)

# %% [markdown]
# ## Ranking effects
#
# The effect of one more unit of `T` predicted by each model, and the
# cumulative gain of each ranking on the test set.
#
# ```stata
# gen double cate_1 = _b[T] + _b[c.T#c.f0]*f0 + ...
# gaincurve ex29_4 Y T cate_1
# ```

# %%
test_pred = test.assign(
    cate_1=np.asarray(ex29_1.predict(test)) - np.asarray(ex29_1.predict(test.assign(T=test["T"] - 1))),
    cate_2=np.asarray(ex29_2.predict(test)) - np.asarray(ex29_2.predict(test.assign(T=test["T"] - 1))),
)
g1 = sp.cate_gain_curve(test_pred, "cate_1", y="Y", treat="T", normalize=False)
g2 = sp.cate_gain_curve(test_pred, "cate_2", y="Y", treat="T", normalize=False)
ex29_4, ex29_4_q = gain(g1)
ex29_5, ex29_5_q = gain(g2)

baseline = sp.regress("Y ~ T", data=test_pred).params["T"]
plt.plot(100 * g1.curve["share"], g1.curve["cumulative_gain"], label="M1")
plt.plot(100 * g2.curve["share"], g2.curve["cumulative_gain"], label="M2")
plt.plot([0, 100], [0, baseline], linestyle="--", label="Random Model", color="black")
plt.legend()
plt.ylabel("Cumulative Elasticity")
plt.show()

# %% [markdown]
# ## R² on a denoised outcome
#
# Remove the part of `Y` that the features predict (a regression on the
# training half) and the R² ranks the models the right way.
#
# ```stata
# regress Y w0-w9 f0-f19 if train
# ```

# %%
ex29_6 = sp.regress(f"Y ~ {ws} + {fs}", data=train)
test_res = test.assign(Y_res=test["Y"] - np.asarray(ex29_6.predict(test)) + test["Y"].mean())
r2_res = {"m1": r2_score(test_res["Y_res"], ex29_1.predict(test_res)),
          "m2": r2_score(test_res["Y_res"], ex29_2.predict(test_res))}
print("M1:", r2_res["m1"])
print("M2:", r2_res["m2"])
ex29_7 = scalars(**r2_res)

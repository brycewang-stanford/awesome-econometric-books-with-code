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
# # Chapter 6 — Grouped and Dummy Regression
#
# Facure, *Causal Inference for the Brave and True*,
# [Chapter 6](https://matheusfacure.github.io/python-causality-handbook/06-Grouped-and-Dummy-Regression.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# `smf.wls(..., weights=count)` is `sp.regress(..., weights="count")`,
# Stata's `[aweight=count]`: the same coefficients and standard errors.
#
# Original code for this chapter:
# [`06-Grouped-and-Dummy-Regression.ipynb`](original/causal-inference-for-the-brave-and-true/06-Grouped-and-Dummy-Regression.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from fb_data import read, save_sim
from fbfit import scalars

# %% [markdown]
# ## Grouped data
#
# ```stata
# regress lhwage educ
# collapse (mean) lhwage (count) count=lhwage, by(educ)
# regress lhwage educ [aweight=count]
# regress lhwage educ
# ```

# %%
wage = read("wage.csv")[["wage", "lhwage", "educ", "IQ"]]
ex6_1 = sp.regress("lhwage ~ educ", data=wage)
print(ex6_1.summary())

group_wage = (wage.assign(count=1).groupby("educ")
              .agg({"lhwage": "mean", "count": "count"}).reset_index())
print(group_wage)

ex6_2 = sp.regress("lhwage ~ educ", data=group_wage, weights="count")
ex6_3 = sp.regress("lhwage ~ educ", data=group_wage)
print(sp.regtable(ex6_2, ex6_3, model_labels=["Weighted", "Non weighted"]))

# %%
plt.scatter(group_wage["educ"], group_wage["lhwage"], s=group_wage["count"] / 2)
grid = pd.DataFrame({"educ": np.sort(wage["educ"].unique())})
plt.plot(grid["educ"], ex6_2.predict(grid), c="C1", label="Weighted")
plt.plot(grid["educ"], ex6_3.predict(grid), c="C2", label="Non Weighted")
plt.xlabel("Years of Education")
plt.ylabel("Log Hourly Wage")
plt.legend()
plt.show()

# %% [markdown]
# With a second regressor, averaged within the education groups:
#
# ```stata
# collapse (mean) lhwage IQ (count) count=lhwage, by(educ)
# regress lhwage educ IQ [aweight=count]
# ```

# %%
group_wage = (wage.assign(count=1).groupby("educ")
              .agg({"lhwage": "mean", "IQ": "mean", "count": "count"}).reset_index())
ex6_4 = sp.regress("lhwage ~ educ + IQ", data=group_wage, weights="count")
print("Number of observations:", ex6_4.nobs)
print(ex6_4.summary())

# %% [markdown]
# ## Regression with dummies
#
# T = 1 for more than 12 years of education.
#
# ```stata
# gen hwage = wage/hours
# gen T = educ > 12
# regress hwage T
# regress hwage T IQ
# regress hwage i.T##c.IQ
# ```

# %%
wage = (read("wage.csv")
        .assign(hwage=lambda d: d["wage"] / d["hours"])
        .assign(T=lambda d: (d["educ"] > 12).astype(int)))
ex6_5 = sp.regress("hwage ~ T", data=wage)
ex6_6 = sp.regress("hwage ~ T + IQ", data=wage)
ex6_7 = sp.regress("hwage ~ T * IQ", data=wage)
print(sp.regtable(ex6_5, ex6_6, ex6_7))

for m in (ex6_6, ex6_7):
    plt_df = wage.assign(y_hat=m.fitted_values())
    for t, c in ((1, "C1"), (0, "C2")):
        sub = plt_df[plt_df["T"] == t].sort_values("IQ")
        plt.plot(sub["IQ"], sub["y_hat"], c=c, label=f"T={t}")
    plt.title(f"E[T=1|IQ] - E[T=0|IQ] = {round(m.params['T'], 2)}")
    plt.ylabel("Wage")
    plt.xlabel("IQ")
    plt.legend()
    plt.show()

# %% [markdown]
# One dummy per year of education: the fitted values are the group means.
#
# ```stata
# regress hwage i.educ
# ```

# %%
ex6_8 = sp.regress("hwage ~ C(educ)", data=wage)
print(ex6_8.summary())

t1 = wage.query("educ==17")["hwage"]
t0 = wage.query("educ==9")["hwage"]
print("E[Y|T=9]:", t0.mean())
print("E[Y|T=17]-E[Y|T=9]:", t1.mean() - t0.mean())
ex6_9 = scalars(mean_9=t0.mean(), diff_17_9=t1.mean() - t0.mean())

# %% [markdown]
# Adding the quartiles of IQ as dummies. `pd.qcut` cuts at the quartiles
# computed by linear interpolation (NumPy's default); the do-file computes
# the same cut points.
#
# ```stata
# regress hwage i.educ i.IQ_bins
# ```

# %%
wage_ed_bins = (wage.assign(IQ_bins=lambda d: pd.qcut(d["IQ"], q=4, labels=range(4)))
                [["hwage", "educ", "IQ_bins"]])
wage_ed_bins["IQ_bins"] = wage_ed_bins["IQ_bins"].astype(int)
ex6_10 = sp.regress("hwage ~ C(educ) + C(IQ_bins)", data=wage_ed_bins)
print(ex6_10.summary())

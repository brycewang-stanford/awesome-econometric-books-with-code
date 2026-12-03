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
# # Chapter 13 — A Framework for Prediction
#
# Békés and Kézdi, *Data Analysis for Business, Economics, and Policy*,
# Chapter 13, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Case study *Predicting used car value with linear regressions* (Toyota
# Camrys in Chicago). The authors' code:
# [`ch13-used-cars.do`](original/ch13-used-cars-reg/ch13-used-cars.do).
# Stata reference: [`stata/ch13.do`](stata/ch13.do).
#
# The authors cross-validate with `crossfold` (4 random folds). Stata and
# NumPy draw different random numbers, so the folds are drawn once in
# `bk_sim.py` and both sides use them; the fold RMSEs therefore differ from
# the book's, but Python and Stata agree on them.

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read
from bk_sim import draws
from bkfit import bystats, scalars

# %% [markdown]
# ## Data: Toyota Camrys in Chicago

# %%
def used_cars() -> pd.DataFrame:
    """The authors' sample: gas, automatic, not trucks, in Chicago, with the
    price and mileage filters of ch13-used-cars.do."""
    d = read("used-cars_2cities_prep.dta")
    d["rowid"] = np.arange(1, len(d) + 1)                    # row of the raw file (for the folds)
    d = d[d["Hybrid"] != 1]
    d = d[d["fuel"] == "gas"]
    d = d[~d["condition"].isin(["new", "fair"])]
    d = d[(d["price"] >= 500) & (d["price"] <= 25000)]
    d = d[d["odometer"] <= 100]                               # drop if odometer>100 (drops missing too)
    d = d[~((d["price"] < 1000) & ((d["condition"] == "like new") | (d["age"] < 8)))]
    d = d[d["price"].notna() & (d["transmission"] != "manual") & (d["type"] != "truck")]
    d = d[d["area"] == "chicago"].copy()
    d["cond_excellent"] = (d["condition"] == "excellent").astype(int)
    d["cond_good"] = (d["condition"] == "good").astype(int)
    d["cond_likenew"] = (d["condition"] == "like new").astype(int)
    d["cylind6"] = (d["cylinders"] == "6 cylinders").astype(int)
    d["agesq"], d["agecu"] = d["age"] ** 2, d["age"] ** 3
    d["odometersq"] = d["odometer"] ** 2
    return d.reset_index(drop=True)


cars = used_cars()
# table condition / drive / dealer / area, statistic(frequency) statistic(mean price)
for v in ("condition", "drive", "dealer", "area"):
    globals()[f"ex13_1_by_{v}"] = bystats(cars, "price", v, "N", "mean")
print(cars.groupby("condition")["price"].agg(["size", "mean"]).round(1))
print(cars[["price", "age", "odometer"]].describe().round(2))

# %% [markdown]
# ## Five regression models

# %%
# c.age##c.odometer c.age##c.odometersq i.LE##c.age ... i.cylind6##c.age:
# the main effects are in M4 already, so M5 adds the interactions
for v in ("odometer", "odometersq", "LE", "XLE", "SE", "cond_likenew", "cond_excellent", "cond_good", "dealer", "cylind6"):
    cars[f"age_x_{v}"] = cars["age"] * cars[v]
M = {1: "age + agesq",
     2: "age + agesq + odometer",
     3: "age + agesq + odometer + odometersq + LE + cond_excellent + cond_good + dealer",
     4: "age + agesq + odometer + odometersq + LE + XLE + SE + cond_likenew + cond_excellent + cond_good + dealer + cylind6"}
M[5] = M[4] + " + " + " + ".join(f"age_x_{v}" for v in ("odometer", "odometersq", "LE", "XLE", "SE", "cond_likenew",
                                                          "cond_excellent", "cond_good", "dealer", "cylind6"))
fits = {i: sp.regress(f"price ~ {M[i]}", data=cars, robust="hc1") for i in M}
for i in M:
    globals()[f"ex13_2_m{i}"] = fits[i]
print(sp.esttab(*fits.values()))

# %%
# R-squared, RMSE and BIC (estat ic) of each model
ex13_2_fit = scalars(**{f"{s}_M{i}": x for i, r in fits.items()
                        for s, x in (("r2", r.r2), ("rmse", np.sqrt((np.asarray(r.residuals()) ** 2).sum() / r.df_resid)),
                                     ("bic", r.diagnostics["BIC"]))})
print(pd.Series(ex13_2_fit.params).round(3))

# %% [markdown]
# ## Prediction for a new car
#
# A ten-year-old LE in excellent condition with 120,000 miles, sold by a
# private seller: point prediction, the standard error of the forecast
# (`predict, stdf`) and the 80% and 95% prediction intervals.

# %%
new = pd.DataFrame({"age": [10.0], "odometer": [12.0], "LE": [1.0], "XLE": [0.0], "SE": [0.0],
                    "cond_likenew": [0], "cond_excellent": [1], "cond_good": [0], "cylind6": [0], "dealer": [0]})
new["agesq"], new["odometersq"] = new["age"] ** 2, new["odometer"] ** 2


def interval(model: str) -> dict:
    """``regress price M; predict p; predict spe, stdf`` at the new car."""
    r = sp.regress(f"price ~ {model}", data=cars)
    p = r.predict(new, what="prediction")
    yhat, spe = float(p["yhat"].iloc[0]), float(p["se"].iloc[0])
    return {"p": yhat, "spe": spe, "80lo": yhat - 1.28 * spe, "80hi": yhat + 1.28 * spe,
            "95lo": yhat - 1.96 * spe, "95hi": yhat + 1.96 * spe}


ex13_3_pred_m1 = scalars(**interval(M[1]))
ex13_3_pred_m3 = scalars(**interval(M[3]))
print(pd.DataFrame({"M1": ex13_3_pred_m1.params, "M3": ex13_3_pred_m3.params}).round(1))

# %% [markdown]
# ## Four-fold cross-validation
#
# For each fold: fit on the other three, the RMSE of the predictions on the
# fold (what `crossfold` reports); then the square root of the average MSE.

# %%
cars = cars.merge(draws("ch13_folds"), on="rowid", how="left")
rmse = {}
for i in M:
    for k in range(1, 5):
        train, test = cars[cars["fold"] != k], cars[cars["fold"] == k]
        r = sp.regress(f"price ~ {M[i]}", data=train, robust="hc1")
        e = test["price"] - np.asarray(r.predict(test), float)
        rmse[f"M{i}_f{k}"] = np.sqrt((e ** 2).mean())
for i in M:
    rmse[f"M{i}_avg"] = np.sqrt(np.mean([rmse[f"M{i}_f{k}"] ** 2 for k in range(1, 5)]))
ex13_4_cv = scalars(**rmse)
print(pd.DataFrame({f"M{i}": [rmse[f"M{i}_f{k}"] for k in range(1, 5)] + [rmse[f"M{i}_avg"]] for i in M},
                   index=["fold 1", "fold 2", "fold 3", "fold 4", "average"]).round(1))

# %%
fig, ax = plt.subplots(figsize=(6, 4))
ax.scatter(cars["age"], cars["price"], s=8)
grid = pd.DataFrame({"age": np.linspace(cars["age"].min(), cars["age"].max(), 50)})
grid["agesq"] = grid["age"] ** 2
ax.plot(grid["age"], fits[1].predict(grid), color="C2")
ax.set(xlabel="Age (years)", ylabel="Price (US dollars)")
plt.show()

# %%
PARITY_NOTES = {}

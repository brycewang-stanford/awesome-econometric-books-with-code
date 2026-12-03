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
# # Chapter 14 — Model Building for Prediction
#
# Békés and Kézdi, *Data Analysis for Business, Economics, and Policy*,
# Chapter 14, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Case studies *Predicting used car value: log prices* and *Predicting Airbnb
# apartment prices: selecting a regression model* (Hackney, London). The
# authors' code:
# [`ch14-used-cars-log.do`](original/ch14-used-cars-log/ch14-used-cars-log.do),
# [`ch14-airbnb-prepare.do`](original/ch14-airbnb-reg/ch14-airbnb-prepare.do),
# [`ch14-airbnb-prediction.do`](original/ch14-airbnb-reg/ch14-airbnb-prediction.do).
# Stata reference: [`stata/ch14.do`](stata/ch14.do).
#
# The holdout set and the cross-validation folds are random. They are drawn
# once in `bk_sim.py` and shared with Stata, so the numbers differ from the
# book's but agree between the two. The LASSO of the chapter follows the
# authors' R code (`caret` + `glmnet` on model M8, λ = 0.05, 0.10, ..., 1,
# five-fold cross-validation): `sp.glmnet(cv=True, foldid=)` with the five
# folds above, so that Stata can use the same ones (the Stata do-file's
# `cvlasso` draws its own random inner folds).

# %%
import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read
from bk_sim import SIM, draws
from bkfit import bystats, scalars, stats

# %% [markdown]
# ## Case study 14.1 — Used cars: predicting log prices
#
# The sample and the model M3 of Chapter 13; the prediction for the same new
# car, in logs and transformed back to dollars with exp(σ²/2).

# %%
def used_cars() -> pd.DataFrame:
    """The authors' sample of ch13-used-cars.do / ch14-used-cars-log.do."""
    d = read("used-cars_2cities_prep.dta")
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
    d["agesq"] = d["age"] ** 2
    d["odometersq"] = d["odometer"] ** 2
    return d.reset_index(drop=True)


cars = used_cars()
M3 = "age + agesq + odometer + odometersq + LE + cond_excellent + cond_good + dealer"
new = pd.DataFrame({"age": [10.0], "odometer": [12.0], "LE": [1.0], "cond_excellent": [1], "cond_good": [0], "dealer": [0]})
new["agesq"], new["odometersq"] = new["age"] ** 2, new["odometer"] ** 2

# regress lnprice $M3; predict lnpM3, stdf; e(rmse)
ex14_1_log = sp.regress(f"lnprice ~ {M3}", data=cars)
p = ex14_1_log.predict(new, what="prediction")
lnp, spe = float(p["yhat"].iloc[0]), float(p["se"].iloc[0])
sig = np.sqrt((np.asarray(ex14_1_log.residuals()) ** 2).sum() / ex14_1_log.df_resid)
lo, hi = lnp - 1.28 * spe, lnp + 1.28 * spe
corr = np.exp(sig ** 2 / 2)
# regress price $M3 (levels)
ex14_1_level = sp.regress(f"price ~ {M3}", data=cars)
q = ex14_1_level.predict(new, what="prediction")
plev, slev = float(q["yhat"].iloc[0]), float(q["se"].iloc[0])
ex14_1_pred = scalars(lnp=lnp, lnp_sig=sig, lnp_spe=spe, lnp_80lo=lo, lnp_80hi=hi,
                      p_log=np.exp(lnp) * corr, p_log_80lo=np.exp(lo) * corr, p_log_80hi=np.exp(hi) * corr,
                      p_level=plev, p_level_spe=slev, p_level_80lo=plev - 1.28 * slev, p_level_80hi=plev + 1.28 * slev)
print(pd.Series(ex14_1_pred.params).round(3))

# %% [markdown]
# ## Case study 14.2 — Airbnb apartments in Hackney: data preparation
#
# After `ch14-airbnb-prepare.do`. The CSV codes missing values as `NA`, which
# `import delimited` reads as strings; the reference run `destring`s them,
# as in the authors' commented-out lines.

# %%
raw = read("airbnb_london_cleaned.csv", low_memory=False)
ab = raw[raw["neighbourhood_cleansed"] == "Hackney"].copy()
# the amenities: Stata's names (lower case, letters and digits only), prefixed d_
amen = list(raw.loc[:, "24-hour check-in":].columns)
stata_name = lambda c: re.sub(r"^[0-9]+", "", re.sub(r"[^a-z0-9]", "", c.lower()))
ab = ab.rename(columns={c: "d_" + stata_name(c) for c in amen})
ab = ab.rename(columns={"cleaning_fee": "usd_cleaning_fee", "host_response_rate": "p_host_response_rate"})
for v in ("accommodates", "bathrooms", "review_scores_rating", "number_of_reviews", "guests_included",
          "reviews_per_month", "extra_people", "minimum_nights", "beds"):
    ab[f"n_{v}"] = ab[v].astype(float)
ab["n_days_since"] = (pd.to_datetime(ab["calendar_last_scraped"], errors="coerce")
                      - pd.to_datetime(ab["first_review"], errors="coerce")).dt.days
ab["property_type"] = ab["property_type"].replace("Townhouse", "House")
ab = ab[ab["property_type"].isin(["Apartment", "House"])].copy()
ab["cancellation_policy"] = ab["cancellation_policy"].replace({"super_strict_30": "strict", "super_strict_60": "strict"})
ab["bed_type"] = ab["bed_type"].replace({"Futon": "Couch", "Pull-out Sofa": "Couch", "Airbed": "Couch"})


def encode(s: pd.Series) -> pd.Series:
    """Stata's ``encode``: codes 1, 2, ... in the sorted order of the strings."""
    return s.map({v: i for i, v in enumerate(sorted(s.dropna().unique()), start=1)})


for v in ("property_type", "room_type", "cancellation_policy", "bed_type", "neighbourhood_cleansed"):
    ab[f"f_{v}"] = encode(ab[v])
ab["n_days_since"] = ab["n_days_since"].fillna(0)
for x in ("bathrooms", "beds", "review_scores_rating", "reviews_per_month"):
    ab[f"d_missing_{x}"] = ab[f"n_{x}"].isna().astype(int)
    ab[f"n_{x}"] = ab[f"n_{x}"].fillna(ab[f"n_{x}"].mean())
ex14_2_price_all = stats(ab["price"], "N", "mean", "sd", "min", "max", "p50", "p99")
print(len(ab), "listings (apartments and houses)")

# %%
ab["lnprice"] = np.log(ab["price"])
ab = ab[ab["price"].notna() & (ab["price"] < 1000)]
ab = ab[ab["n_accommodates"] <= 7].copy()
ex14_2_by_acc = bystats(ab, "price", "n_accommodates", "N", "mean", "min", "max")
ab["n_accommodates2"] = ab["n_accommodates"] ** 2
ab["ln_accommodates"] = np.log(ab["n_accommodates"])
ex14_2_acc_quad = sp.regress("lnprice ~ n_accommodates + n_accommodates2", data=ab)
ex14_2_acc_log = sp.regress("lnprice ~ ln_accommodates", data=ab)
ex14_2_acc_lin = sp.regress("lnprice ~ n_accommodates", data=ab)
ex14_2_by_beds = bystats(ab, "price", "n_beds", "N", "mean", "min", "max")
ab["f_bathroom"] = np.select([ab["n_bathrooms"] < 1, ab["n_bathrooms"] >= 2], [0, 2], 1)
ex14_2_by_bath = bystats(ab, "price", "f_bathroom", "N", "p50", "mean")
ab["ln_number_of_reviews"] = np.log(ab["n_number_of_reviews"] + 1)
ab["f_number_of_reviews"] = np.select([ab["n_number_of_reviews"] == 0, ab["n_number_of_reviews"] > 50], [0, 2], 1)
ex14_2_by_reviews = bystats(ab, "price", "f_number_of_reviews", "N", "p50", "mean")
ex14_2_reviews_cat = sp.regress("lnprice ~ C(f_number_of_reviews)", data=ab)
ex14_2_reviews_log = sp.regress("lnprice ~ ln_number_of_reviews", data=ab)
# ln(0) is missing in Stata
ab["ln_days_since"] = np.log(ab["n_days_since"].where(ab["n_days_since"] > 0))
ab["ln_days_since2"] = ab["ln_days_since"] ** 2
ex14_2_days = sp.regress("lnprice ~ ln_days_since + ln_days_since2", data=ab)
ab["ln_days_since3"] = ab["ln_days_since"] ** 3
ab["n_days_since2"], ab["n_days_since3"] = ab["n_days_since"] ** 2, ab["n_days_since"] ** 3
ab["ln_review_scores_rating"] = np.log(ab["n_review_scores_rating"])
ex14_2_rating = sp.regress("lnprice ~ n_review_scores_rating", data=ab)
ex14_2_rating_log = sp.regress("lnprice ~ ln_review_scores_rating", data=ab)
ex14_2_minnights = sp.regress("lnprice ~ n_minimum_nights", data=ab)
ab["f_minimum_nights"] = np.select([ab["n_minimum_nights"] > 2, ab["n_minimum_nights"] == 2], [3, 2], 1)
ex14_2_minnights_cat = sp.regress("lnprice ~ C(f_minimum_nights)", data=ab)
for v in ("f_property_type", "f_room_type", "f_cancellation_policy", "f_bed_type"):
    globals()[f"ex14_2_by_{v[2:]}"] = bystats(ab, "price", v, "N", "mean")
print(sp.esttab(ex14_2_acc_quad, ex14_2_acc_log, ex14_2_acc_lin, ex14_2_days, ex14_2_rating))

# %% [markdown]
# ## The eight models
#
# The do-file writes them with Stata's factor-variable notation. `design()`
# expands it the same way: `i.x` is a dummy for each level but the lowest,
# `a##b` the main effects and the products of the dummies; a term already in
# the model is not repeated, and StatsPAI drops collinear columns as Stata
# does.

# %%
AMEN = ("hourcheckin doorman freeparkingonpremises internet paidparkingoffpremises shampoo wheelchairaccessible "
        "doormanentry freeparkingonstreet iron smartlock wirelessinternet breakfast dryer gym keypad "
        "petsliveonthisproperty smokedetector buzzerwirelessintercom elevatorinbuilding hairdryer kitchen pool "
        "smokingallowed cabletv essentials hangers laptopfriendlyworkspace privateentrance suitableforevents "
        "carbonmonoxidedetector familykidfriendly heating lockonbedroomdoor privatelivingroom tv cats "
        "fireextinguisher hottub lockbox safetycard washer dogs firstaidkit indoorfireplace otherpets selfcheckin "
        "washerdryer").split()
M = {1: "n_accommodates".split()}
M[2] = M[1] + "n_beds n_days_since i.f_property_type i.f_room_type i.f_bed_type".split()
M[3] = M[2] + ("i.f_bathroom i.f_cancellation_policy n_review_scores_rating d_missing_review_scores_rating "
               "i.f_number_of_reviews").split()
M[4] = M[3] + "n_accommodates2 n_days_since2 n_days_since3".split()
M[5] = M[4] + "i.f_room_type##i.f_property_type i.f_number_of_reviews##i.f_property_type".split()
M[6] = M[5] + "d_airconditioning##i.f_property_type d_petsallowed##i.f_property_type".split()
M[7] = M[6] + [f"d_{a}" for a in AMEN]
M[8] = M[6] + [f"i.f_property_type##i.d_{a}" for a in AMEN] + [f"i.f_bed_type##i.d_{a}" for a in AMEN]


def design(df: pd.DataFrame, terms) -> pd.DataFrame:
    """The columns of a Stata factor-variable varlist (levels of the full sample)."""
    cols = {}

    def dummies(v):
        v = v.removeprefix("i.")
        levels = sorted(ab[v].dropna().unique())[1:]
        return {f"{v}_{int(k)}": (df[v] == k).astype(float) for k in levels}

    for t in terms:
        if "##" in t:
            a, b = (dummies(x) for x in t.split("##"))
            cols.update({k: v for k, v in {**a, **b}.items() if k not in cols})
            cols.update({f"{ka}_X_{kb}": va * vb for ka, va in a.items() for kb, vb in b.items()})
        elif t.startswith("i."):
            cols.update({k: v for k, v in dummies(t).items() if k not in cols})
        else:
            cols.setdefault(t, df[t].astype(float))
    return pd.DataFrame(cols, index=df.index)


def fit(df: pd.DataFrame, terms):
    X = design(df, terms)
    return sp.regress("price ~ " + " + ".join(X.columns), data=pd.concat([df[["price"]], X], axis=1)), X


print({i: design(ab, M[i]).shape[1] for i in M})

# %% [markdown]
# Holdout set (20%) and work set, then the fit of each model on the work
# set: R², RMSE and BIC.

# %%
u = draws("ch14_airbnb")
ab = ab.merge(u, on="id", how="left")
# centile temprand, centile(20): the (n + 1) p / 100-th order statistic, interpolated
s = np.sort(ab["u_holdout"].to_numpy())
r = (len(s) + 1) * 0.20
c20 = s[int(r) - 1] + (r - int(r)) * (s[int(r)] - s[int(r) - 1])
ab["holdout"] = (ab["u_holdout"] < c20).astype(int)
ab["workset"] = (ab["u_holdout"] >= c20).astype(int)
ex14_2_split = scalars(c20=c20, n_holdout=ab["holdout"].sum(), n_workset=ab["workset"].sum())

work = ab[ab["workset"] == 1].copy()
fitstats = {}
for i in M:
    r, X = fit(work, M[i])
    fitstats[f"r2_M{i}"] = r.r2
    fitstats[f"rmse_M{i}"] = np.sqrt((np.asarray(r.residuals()) ** 2).sum() / r.df_resid)
    fitstats[f"bic_M{i}"] = r.diagnostics["BIC"]
ex14_2_fit = scalars(**fitstats)
print(pd.Series(fitstats).round(3))

# %% [markdown]
# Five-fold cross-validation on the work set: the folds are consecutive
# fifths of the work set sorted by a uniform draw.

# %%
work = work.sort_values("u_fold", kind="mergesort").reset_index(drop=True)
n = len(work)
rank = np.arange(1, n + 1)
work["testfold"] = 0
for i in range(1, 6):
    work.loc[(work["testfold"] == 0) & (rank <= (i / 5) * n), "testfold"] = i
cv = {}
for i in M:
    mse_test, mse_train = [], []
    for j in range(1, 6):
        r, _ = fit(work[work["testfold"] != j], M[i])
        e2 = (work["price"] - np.asarray(r.predict(design(work, M[i])), float)) ** 2
        mse_test.append(e2[work["testfold"] == j].mean())
        mse_train.append(e2[work["testfold"] != j].mean())
    cv[f"train_M{i}"] = np.sqrt(np.mean(mse_train))
    cv[f"test_M{i}"] = np.sqrt(np.mean(mse_test))
ex14_2_cv = scalars(**cv)
print(pd.DataFrame({"training RMSE": [cv[f"train_M{i}"] for i in M], "test RMSE": [cv[f"test_M{i}"] for i in M]},
                   index=[f"M{i}" for i in M]).round(2))

# %% [markdown]
# LASSO on model M8 (the book's R code): the lasso path at λ = 1, 0.95, ...,
# 0.05 with standardized regressors, and its cross-validation error with
# the five folds above (`foldid`); the λ with the smallest mean squared
# error is kept and the lasso refitted on the whole work set at it. The
# error is glmnet's (the MSE pooled over the folds) rather than caret's
# (the mean of the folds' RMSEs). Columns without variation in the work set
# are dropped, and so is every column perfectly correlated with an earlier
# one, in the work set or in one of the five training sets (rare
# interaction dummies): with two identical columns the lasso can split the
# coefficient between them in any proportion, and when they differ in the
# test fold the cross-validation error is not unique (glmnet and Stata
# split differently). The design matrix is written to the shared cache: the
# do-file fits the same columns with `lasso linear ..., selection(none)
# lambda()` on each fold (Stata's `lasso` would expand `i.` factors with all
# levels).

# %%
X8 = design(work, M[8])
X8 = X8.loc[:, X8.std() > 0]
drop = set()
for rows in [np.ones(len(work), bool)] + [(work["testfold"] != j).to_numpy() for j in range(1, 6)]:
    sub = X8.loc[rows]
    ok = [c for c in X8.columns if sub[c].std() > 0]
    R = np.corrcoef(sub[ok].to_numpy(), rowvar=False)
    for a in range(len(ok)):
        for b in range(a):
            if ok[b] not in drop and abs(R[a, b]) > 1 - 1e-12:
                drop.add(ok[a])
                break
print("dropped:", sorted(drop))
X8 = X8.drop(columns=sorted(drop))
lasso_df = pd.concat([work[["price", "testfold"]], X8], axis=1).reset_index(drop=True)
xs = [f"x{j}" for j in range(1, X8.shape[1] + 1)]
lasso_df.columns = ["price", "testfold"] + xs
SIM.mkdir(parents=True, exist_ok=True)
lasso_df.to_csv(SIM / "ch14_lasso_design.csv", index=False, float_format="%.17g")
lam_grid = np.round(np.arange(1.0, 0.04, -0.05), 2)
las = sp.glmnet(lasso_df, "price", xs, alpha=1.0, lambda_=lam_grid, cv=True,
                foldid=lasso_df["testfold"].to_numpy(), rule="min")
cvt = las.cv.set_index("lambda")
ex14_2_lasso_cv = scalars(**{f"mse_l{round(l * 100)}": cvt.loc[l, "cvm"] for l in cvt.index})
ex14_2_lasso = scalars(lambda_min=las.lambda_min, nzero=las.n_nonzero,
                       cv_rmse=np.sqrt(cvt.loc[las.lambda_min, "cvm"]))
print(X8.shape, ex14_2_lasso.params.to_dict())

# %% [markdown]
# Model M7 on the work set, evaluated on the holdout set: predictions, 80%
# prediction intervals (`predict, stdf`), and their averages by the number of
# guests.

# %%
r7, _ = fit(ab[ab["workset"] == 1], M[7])
hold = ab[ab["holdout"] == 1].copy()
pr = r7.predict(design(hold, M[7]), what="prediction")
hold["phat"] = np.asarray(pr["yhat"], float)
hold["spe"] = np.asarray(pr["se"], float)
hold["pi80lo"], hold["pi80hi"] = hold["phat"] - 1.28 * hold["spe"], hold["phat"] + 1.28 * hold["spe"]
ex14_2_holdout = scalars(**{f"{s}_phat": stats(hold["phat"], s).params[s] for s in ("N", "mean", "sd", "min", "max")},
                         rmse=np.sqrt(((hold["price"] - hold["phat"]) ** 2).mean()))
ex14_2_holdout_phat = bystats(hold, "phat", "n_accommodates", "mean")
ex14_2_holdout_lo = bystats(hold, "pi80lo", "n_accommodates", "mean")
ex14_2_holdout_hi = bystats(hold, "pi80hi", "n_accommodates", "mean")
byacc = hold.groupby("n_accommodates")[["phat", "pi80lo", "pi80hi"]].mean()
print(byacc.round(1))

fig, ax = plt.subplots(figsize=(6, 4))
ax.bar(byacc.index, byacc["phat"], color="C0")
ax.errorbar(byacc.index, byacc["phat"], yerr=[byacc["phat"] - byacc["pi80lo"], byacc["pi80hi"] - byacc["phat"]],
            fmt="none", color="C2", capsize=3)
ax.set(xlabel="Accommodates (persons)", ylabel="Predicted price (US dollars)")
plt.show()

# %%
PARITY_NOTES = {}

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
# # Chapter 18 — Forecasting from Time Series Data
#
# Békés and Kézdi, *Data Analysis for Business, Economics, and Policy*,
# Chapter 18, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Case studies *Forecasting daily ticket sales for a swimming pool*
# (Albuquerque) and *Forecasting a house price index* (Case-Shiller, Los
# Angeles). The authors' code:
# [`ch18-swimmingpool-predict.do`](original/ch18-swimmingpool/ch18-swimmingpool-predict.do),
# [`ch18-pred-homeprices.do`](original/ch18-case-shiller-la/ch18-pred-homeprices.do).
# Stata reference: [`stata/ch18.do`](stata/ch18.do).
#
# The swimming-pool do-file starts from the 180 MB transaction file; both
# sides here start from its daily aggregate `swim_work.csv` in the authors'
# data repository (the input of their R script), and add the calendar
# variables as the do-file does. Cross-validation leaves out whole years,
# so nothing is random. ARIMA models are `sp.arima`, the VAR is `sp.var`.

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read
from bkfit import bystats, fvdesign, scalars, stats

# %% [markdown]
# ## Case study 18.1 — Daily ticket sales at a swimming pool

# %%
swim = read("swim_work.csv").rename(columns={"QUANTITY": "quantity"})
d = pd.to_datetime(swim["date"])
swim["year"], swim["month"], swim["day"] = d.dt.year, d.dt.month, d.dt.day
swim["dayofweek"] = d.dt.dayofweek + 1                      # Monday 1, ..., Sunday 7 (dow() recoded)
swim["weekend"] = swim["dayofweek"].isin([6, 7]).astype(int)
swim = swim[(swim["year"] >= 2010) & (swim["year"] <= 2016)].sort_values(["year", "month", "day"]).reset_index(drop=True)
swim["t"] = np.arange(1, len(swim) + 1)
m, dd, w = swim["month"], swim["day"], swim["dayofweek"]
swim["natholiday"] = np.select(
    [(m == 11) & (w == 4) & (dd >= 25), (m == 10) & (w == 1) & (dd >= 8) & (dd <= 14), (m == 9) & (w == 1) & (dd <= 7),
     (m == 5) & (w == 1) & (dd >= 25), (m == 2) & (w == 1) & (dd >= 15) & (dd <= 21),
     (m == 1) & (w == 1) & (dd >= 15) & (dd <= 21), (m == 12) & (dd == 25), (m == 11) & (dd == 11),
     (m == 7) & (dd == 14), (m == 1) & (dd == 1)],
    [10, 9, 8, 7, 6, 5, 4, 3, 2, 1], 0)                  # the do-file's replace order: later ones win
swim["school_off"] = (((dd > 15) & (m == 5) & (dd <= 30)) | m.isin([6, 7]) | ((dd < 15) & (m == 8))
                      | ((dd > 20) & (m == 12))).astype(int)
ex18_1_summ = scalars(**{f"{s}_{v}": stats(swim[v], s).params[s] for v in ("quantity",)
                         for s in ("N", "mean", "sd", "min", "max")},
                      school_off=swim["school_off"].sum(), holidays=(swim["natholiday"] > 0).sum())
ex18_1_by_month = bystats(swim, "quantity", "month", "mean")
ex18_1_by_dow = bystats(swim, "quantity", "dayofweek", "mean")
print(swim.groupby("month")["quantity"].mean().round(1).to_dict())

# %%
M = {1: ["t", "i.month"]}
M[2] = M[1] + ["i.dayofweek"]
M[3] = M[2] + ["i.natholiday"]
M[4] = M[3] + ["i.school_off##i.dayofweek"]
M[5] = M[4] + ["i.weekend##i.month"]


def ols(df, terms, y="quantity", levels=None):
    X = fvdesign(df, terms, levels)
    r = sp.regress(f"{y} ~ " + " + ".join(X.columns), data=pd.concat([df[[y]], X], axis=1))
    return r


def predict(r, df, terms, levels=None):
    return np.asarray(r.predict(fvdesign(df, terms, levels)), float)


# Leave one year (2010-2015) out; train on the other years of 2010-2016
cv = {}
for i in M:
    mse = []
    for y in range(2010, 2016):
        r = ols(swim[swim["year"] != y], M[i], levels=swim)
        test = swim[swim["year"] == y]
        mse.append(((test["quantity"] - predict(r, test, M[i], swim)) ** 2).mean())
    cv[f"M{i}"] = np.sqrt(np.mean(mse))
# M6: M4 in logs on 2010-2015 (days with no sales drop out), back to levels with exp(rmse^2 / 2)
w15 = swim[swim["year"] <= 2015].copy()
w15["lnq"] = np.log(w15["quantity"].where(w15["quantity"] > 0))
mse = []
for y in range(2010, 2016):
    tr = w15[(w15["year"] != y) & w15["lnq"].notna()]
    r = ols(tr, M[4], y="lnq", levels=swim)
    sig = np.sqrt((np.asarray(r.residuals()) ** 2).sum() / r.df_resid)
    test = w15[w15["year"] == y]
    yhat = np.exp(predict(r, test, M[4], swim)) * np.exp(sig ** 2 / 2)
    mse.append(((test["quantity"] - yhat) ** 2).mean())
cv["M6"] = np.sqrt(np.mean(mse))
ex18_1_cv = scalars(**cv)
print(pd.Series(cv).round(2))

# %%
# M5 on 2010-2015, forecasts for 2016: RMSE by month relative to mean sales
r5 = ols(swim[swim["year"] <= 2015], M[5], levels=swim)
s16 = swim[swim["year"] == 2016].copy()
s16["yhat"] = predict(r5, s16, M[5], swim)
s16["sqerror"] = (s16["quantity"] - s16["yhat"]) ** 2
by = s16.groupby("month").agg(mse=("sqerror", "mean"), q=("quantity", "mean"))
ex18_1_rmse_month = scalars(**{f"m{k}": v for k, v in (np.sqrt(by["mse"]) / by["q"]).items()})
ex18_1_holdout = scalars(rmse=np.sqrt(s16["sqerror"].mean()))

fig, ax = plt.subplots(figsize=(7, 3.5))
ax.plot(s16["t"], s16["quantity"], lw=0.8, label="actual")
ax.plot(s16["t"], s16["yhat"], lw=0.8, label="forecast (M5)")
ax.set(xlabel="Day (2016)", ylabel="Daily ticket sales")
ax.legend()
plt.show()

# %% [markdown]
# ## Case study 18.2 — Forecasting the Case-Shiller index for Los Angeles

# %%
hp = read("homeprices-data-2000-2018.csv")
hp["t"] = np.arange(1, len(hp) + 1)
hp["p"], hp["u"], hp["emp"] = hp["pn"], hp["us"], hp["emps"]
hp["dp"] = hp["p"].diff()
hp["lnp"] = np.log(hp["p"])
hp["dlnp"] = hp["lnp"].diff()
hp["du"] = hp["u"].diff()
hp["dlnemp"] = np.log(hp["emp"]).diff()
for k in range(1, 13):
    hp[f"mo{k}"] = (hp["month"] == k).astype(float)
mo = [f"mo{k}" for k in range(2, 13)]
cs = hp[hp["year"] <= 2017].reset_index(drop=True)
ex18_2_summ = scalars(**{f"{s}_{v}": stats(cs[v], s).params[s] for v in ("p", "dp", "u", "emp")
                         for s in ("N", "mean", "sd", "min", "max")})


def window(fold):
    """Fold 1-4: the test year 2013-2016 and the 13 years before it."""
    y = 2012 + fold
    return cs[(cs["year"] >= y - 13) & (cs["year"] <= y - 1)], cs[cs["year"] == y], y


def rebuild(last_level, dhat):
    """Levels from forecast differences: p[t] = p[t-1] + dp-hat, starting at the last actual level."""
    return last_level + np.cumsum(dhat)


def arima_forecast(train, test, y, order, exog=None):
    r = sp.arima(y, order=order, exog=exog, trend="c", data=train.reset_index(drop=True))
    fc = r.forecast(len(test), exog=None if exog is None else test[exog].to_numpy())
    return np.asarray(fc.iloc[:, 0], float), r


rmse = {f"M{m}_f{k}": np.nan for m in range(1, 8) for k in range(1, 5)}
for k in range(1, 5):
    train, test, y = window(k)
    p_test = test["p"].to_numpy()
    last_p = cs.loc[cs["year"] == y - 1, "p"].iloc[-1]
    # M1: p on a trend and months
    r = sp.regress("p ~ t + " + " + ".join(mo), data=train)
    rmse[f"M1_f{k}"] = np.sqrt(((p_test - np.asarray(r.predict(test), float)) ** 2).mean())
    # M2: ARIMA(1,1,2) -- arima dp, ar(1) ma(1/2)
    dph, _ = arima_forecast(train, test, "dp", (1, 0, 2))
    rmse[f"M2_f{k}"] = np.sqrt(((p_test - rebuild(last_p, dph)) ** 2).mean())
    # M3: arima dp mo2-mo12, ar(1)
    dph, _ = arima_forecast(train, test, "dp", (1, 0, 0), exog=mo)
    rmse[f"M3_f{k}"] = np.sqrt(((p_test - rebuild(last_p, dph)) ** 2).mean())
    # M4: arima p mo2-mo12 t, ar(1/2)
    ph, _ = arima_forecast(train, test, "p", (2, 0, 0), exog=mo + ["t"])
    rmse[f"M4_f{k}"] = np.sqrt(((p_test - ph) ** 2).mean())
    # M5: regress dp t mo2-mo12, levels rebuilt from the predicted differences
    r = sp.regress("dp ~ t + " + " + ".join(mo), data=train)
    rmse[f"M5_f{k}"] = np.sqrt(((p_test - rebuild(last_p, np.asarray(r.predict(test), float))) ** 2).mean())
    # M6: second differences of log p on months; back to levels (the do-file's
    # "sig" is the mean squared log forecast error of the test year)
    d2 = cs["dlnp"].diff()
    tr = train.assign(d2lnp=d2.loc[train.index])
    r = sp.regress("d2lnp ~ " + " + ".join(mo), data=tr)
    last = cs.loc[cs["year"] == y - 1].iloc[-1]
    dlnph = rebuild(last["dlnp"], np.asarray(r.predict(test), float))
    lnph = rebuild(last["lnp"], dlnph)
    sig = ((lnph - test["lnp"].to_numpy()) ** 2).mean()
    rmse[f"M6_f{k}"] = np.sqrt(((p_test - np.exp(lnph) * np.exp(sig ** 2 / 2)) ** 2).mean())
    # M7: VAR(1) of dp, du, dlnemp with month dummies; p = L.p + dp. The
    # month before the window supplies the first lags (Stata's L. operator).
    eqs = ["dp", "du", "dlnemp"]
    vdata = cs.loc[max(train.index.min() - 1, 0):train.index.max()].dropna(subset=eqs)
    B = sp.var(vdata, variables=eqs, lags=1, exog=mo).params
    state = dict(zip(eqs, train[eqs].iloc[-1]))
    path = []
    for _, row in test.iterrows():
        state = {eq: B[f"{eq}:_cons"] + sum(B[f"{eq}:L1.{c}"] * state[c] for c in eqs)
                 + sum(B[f"{eq}:{c}"] * row[c] for c in mo) for eq in eqs}
        path.append(state["dp"])
    rmse[f"M7_f{k}"] = np.sqrt(((p_test - rebuild(last_p, np.array(path))) ** 2).mean())
for m in range(1, 8):
    rmse[f"M{m}_cv"] = np.sqrt(np.mean([rmse[f"M{m}_f{k}"] ** 2 for k in range(1, 5)]))
ex18_2_cv = scalars(**rmse)
print(pd.DataFrame({f"M{m}": [rmse[f"M{m}_f{k}"] for k in range(1, 5)] + [rmse[f"M{m}_cv"]] for m in range(1, 8)},
                   index=["2013", "2014", "2015", "2016", "CV RMSE"]).round(2).T)

# %%
# The chosen model M4 on 2000-2016, forecast for 2017; and on 2000-2017, forecast for 2018
hold = {}
for last_year, data in ((2016, cs), (2017, hp)):
    tr, te = data[data["year"] <= last_year], data[data["year"] == last_year + 1]
    ph, r = arima_forecast(tr, te, "p", (2, 0, 0), exog=mo + ["t"])
    hold[f"rmse_{last_year + 1}"] = np.sqrt(((te["p"].to_numpy() - ph) ** 2).mean())
    if last_year == 2016:
        fc17, te17 = ph, te
ex18_2_holdout = scalars(**hold)
print(pd.Series(hold).round(3))

fig, ax = plt.subplots(figsize=(6, 3.5))
ax.plot(cs["year"] + (cs["month"] - 1) / 12, cs["p"], label="actual")
ax.plot(te17["year"] + (te17["month"] - 1) / 12, fc17, label="M4 forecast")
ax.set(xlim=(2015, 2018), xlabel="Date (month)", ylabel="Case-Shiller home price index")
ax.legend()
plt.show()

# %%
_arima = ("ARIMA forecasts (M2-M4) agree to about 1e-4 (relative). The likelihood of these "
          "near-unit-root models is flat: for M4 on 2000-2016 the two log-likelihoods agree to "
          "3e-8 (-257.47383169 Stata, -257.47383172 sp.arima) while the AR and month "
          "coefficients differ in the fifth digit -- where each optimizer stops, not a "
          "different model. The OLS and VAR forecasts agree to 1e-10.")
PARITY_NOTES = {"ex18_2_cv": _arima, "ex18_2_holdout": _arima}

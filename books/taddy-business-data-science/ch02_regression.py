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
# # Chapter 2 — Regression
#
# Matt Taddy, *Business Data Science* (McGraw-Hill, 2019), Chapter 2,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch02.do`](stata/ch02.do) is the Stata reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata reference |
# |---|---|---|
# | `glm(log(sales) ~ log(price)*brand*feat, data=oj)` | `sp.regress` (interactions written out) | `regress` |
# | elasticities from `coef()` sums | `result.lincom()` | `lincom` |
# | `predict(reg, newdata)` | `result.predict(newdata)` | `_b[]` sums |
# | `glm(spam ~ ., family="binomial")` | `sp.logit` | `logit` |
# | `deviance()`, `R2()` (out-of-sample) | `r2_dev` on `predict(..., type="prob")` | `predict, pr` and sums |
# | `lm(Ozone ~ ., airquality)`, `vcovHC(fit)` | `sp.regress(..., robust="hc3")` | `regress, vce(hc3)` |
# | `glm(log(passengers) ~ time + month)`, `acf(resid)` | `sp.regress`, `sp.corrgram` | `regress`, `corrgram` |
# | `glm(dja[2:n] ~ dja[1:(n-1)])` | `sp.regress` on the lagged series | `regress y L.y` |
# | `lm(exr ~ mkt)` (CAPM, one regression per stock) | `sp.regress` | `regress` |
#
# **How the numbers compare with the book's.** Same data, same models: the
# coefficients and standard errors are the book's. R's `glm` with the
# Gaussian family reports the least-squares standard errors. `vcovHC` of the
# R package sandwich is HC3 by default. The out-of-sample experiment on the
# spam data draws its 1,000 left-out e-mails with NumPy (`sample()` in the
# book); the draw is saved so that Stata uses the same rows.
#
# **Not covered:** the bootstrap of the ozone regression (10,000 random
# resamples; shown, not compared) and the simulated AR(1) series (random
# walk, exploding and stationary series, drawn for pictures).
#
# Original code for this chapter: [`oj.R`](original/examples/oj.R),
# [`spam.R`](original/examples/spam.R), [`deviance.R`](original/examples/deviance.R),
# [`ozone.R`](original/examples/ozone.R), [`timespace.R`](original/examples/timespace.R),
# [`pickup.R`](original/examples/pickup.R), [`stocks.R`](original/examples/stocks.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bds_data import read, save
from bdsfit import deviance, deviance_logit, nums

# %% [markdown]
# ## 2.1 Orange juice: log-log demand
#
# Weekly sales of three brands of orange juice at Dominick's stores. The
# brand is a factor with Dominick's own brand as the base level. The
# interactions are written out as variables in the order Stata's
# `regress` lists them.

# %%
oj = read("oj.csv")
oj["lsales"], oj["lp"] = np.log(oj["sales"]), np.log(oj["price"])
oj["mm"] = (oj["brand"] == "minute.maid").astype(float)
oj["trop"] = (oj["brand"] == "tropicana").astype(float)
for b in ("mm", "trop"):
    oj[f"lp_{b}"] = oj["lp"] * oj[b]
    oj[f"{b}_feat"] = oj[b] * oj["feat"]
    oj[f"lp_{b}_feat"] = oj["lp"] * oj[b] * oj["feat"]
oj["lp_feat"] = oj["lp"] * oj["feat"]

sec2_1_reg = sp.regress("lsales ~ lp + mm + trop", data=oj)
sec2_1_interact = sp.regress("lsales ~ lp + mm + trop + lp_mm + lp_trop", data=oj)
sec2_1_3way = sp.regress("lsales ~ lp + mm + trop + feat + lp_mm + lp_trop + lp_feat + mm_feat"
                         " + trop_feat + lp_mm_feat + lp_trop_feat", data=oj)
print(sp.regtable(sec2_1_reg, sec2_1_interact, sec2_1_3way))

# %% [markdown]
# The elasticities table: price elasticity of each brand without and with
# a feature advertisement, sums of the three-way model's coefficients.

# %%
el = {"dom": "lp", "mm": "lp + lp_mm", "trop": "lp + lp_trop", "dom_feat": "lp + lp_feat",
      "mm_feat": "lp + lp_mm + lp_feat + lp_mm_feat",
      "trop_feat": "lp + lp_trop + lp_feat + lp_trop_feat"}
elast = {k: sec2_1_3way.lincom(v)["estimate"] for k, v in el.items()}
sec2_1_elast = nums(**elast)
print(pd.Series(elast).round(3))

# %% [markdown]
# Fit: the in-sample R² is the squared correlation of fitted and observed
# log sales. Prediction at a price of 4 dollars for each brand (first
# model), in log units and in units moved.

# %%
sec2_1_r2 = float(np.corrcoef(sec2_1_3way.fitted_values(), oj["lsales"])[0, 1] ** 2)
newdata = pd.DataFrame({"lp": np.log(4.0), "mm": [0.0, 1.0, 0.0], "trop": [1.0, 0.0, 0.0]})
pred = np.asarray(sec2_1_reg.predict(newdata), float)
sec2_1_predict = nums(trop=pred[0], mm=pred[1], dom=pred[2])
print(f"R2 = {sec2_1_r2:.4f}; predicted units moved: {np.exp(pred).round(0)}")

fig, ax = plt.subplots()
for b, col in [("dominicks", "green"), ("minute.maid", "red"), ("tropicana", "gold")]:
    s = oj[oj["brand"] == b]
    ax.scatter(s["lp"], s["lsales"], s=1, color=col, label=b)
ax.set_xlabel("log(price)")
ax.set_ylabel("log(sales)")
ax.legend()
plt.show()

# %% [markdown]
# ## 2.2 Logistic regression: spam
#
# 4,601 e-mails, 57 word and character frequencies. R warns that some
# fitted probabilities are 0 or 1 (a few covariates nearly separate the
# classes); the maximum likelihood estimate still exists.

# %%
email = read("spam.csv")
words = [c for c in email.columns if c != "spam"]
sec2_2_spam = sp.logit(y="spam", x=words, data=email)
b = sec2_2_spam.params
print(f"odds multipliers: george {np.exp(b['word_george']):.4f}, free {np.exp(b['word_free']):.4f}")
xb = sec2_2_spam.params["Intercept"] + email.loc[[0, 3999], words].to_numpy() @ b[words].to_numpy()
sec2_2_predict = nums(xb1=xb[0], xb4000=xb[1], p1=1 / (1 + np.exp(-xb[0])),
                      p4000=1 / (1 + np.exp(-xb[1])))
print(sec2_2_predict.params)

# %% [markdown]
# Out-of-sample prediction: leave out 1,000 random e-mails, fit on the
# rest, and compute the out-of-sample deviance R² (`deviance.R`). The
# in-sample R² of the training fit, `1 - D/D0`, is McFadden's pseudo R².
# A few left-out e-mails get a fitted probability that rounds to exactly 1
# (or 0); `deviance.R` then computes `0 * log(0)`, which is `NaN` in R. The
# deviance is computed here from the linear index, `log(1 + exp(-eta))`,
# which is the same number without the rounding; the do-file does the same.

# %%
rng = np.random.default_rng(20190101)
leaveout = np.zeros(len(email), dtype=int)
leaveout[rng.choice(len(email), 1000, replace=False)] = 1
save(pd.DataFrame({"leaveout": leaveout}), "spam_leaveout")
train = email[leaveout == 0]
spamtrain = sp.logit(y="spam", x=words, data=train)
test = email[leaveout == 1]
eta = spamtrain.params["Intercept"] + test[words].to_numpy() @ spamtrain.params[words].to_numpy()
D = deviance_logit(test["spam"], eta)
D0 = deviance(test["spam"], np.full(len(test), test["spam"].mean()), "binomial")
eta_in = spamtrain.params["Intercept"] + train[words].to_numpy() @ spamtrain.params[words].to_numpy()
D_in = deviance_logit(train["spam"], eta_in)
D0_in = deviance(train["spam"], np.full(len(train), train["spam"].mean()), "binomial")
sec2_2_oos = nums(D=D, D0=D0, r2_oos=1 - D / D0, r2_in=1 - D_in / D0_in)
print(sec2_2_oos.params)

# %% [markdown]
# ## 2.3 Uncertainty: heteroskedasticity-consistent standard errors
#
# `lm(Ozone ~ ., data=airquality)` drops the rows with a missing value (111
# remain). `vcovHC(fit)` is HC3. The book compares both standard errors of
# the wind coefficient with a bootstrap (shown, not compared; 2,000 resamples
# here, 10,000 in the book, to keep the script quick).

# %%
air = read("airquality")
air.columns = [c.replace(".", "_") for c in air.columns]
ozone_f = "Ozone ~ Solar_R + Wind + Temp + Month + Day"
sec2_3_ozone = sp.regress(ozone_f, data=air)
sec2_3_ozone_hc3 = sp.regress(ozone_f, data=air, robust="hc3")
boot_oz = sp.bootstrap(air.dropna(), lambda d: sp.regress(ozone_f, data=d, coef_only=True), n_boot=2000, seed=5)
print(pd.DataFrame({"OLS se": sec2_3_ozone.std_errors, "HC3 se": sec2_3_ozone_hc3.std_errors,
                    "bootstrap se": boot_oz.std_errors}).round(3))

# %% [markdown]
# ## 2.4 Space and time: airline passengers
#
# Monthly international airline passengers, 1949–1960: a linear trend and
# month effects on the log scale, then the same with the lagged log count
# (an AR(1) term). The book looks at the autocorrelations of the residuals.

# %%
airline = read("airline.csv")
airline["lpass"] = np.log(airline["Passengers"])
airline["time"] = (airline["Year"] - airline["Year"].min()) * 12 + airline["Month"]
sec2_4_air = sp.regress("lpass ~ time + C(Month)", data=airline)
ac = sp.corrgram(sec2_4_air.residuals(), lags=20)["AC"].to_numpy()
sec2_4_air_acf = nums(**{f"ac{k}": ac[k - 1] for k in range(1, 21)})
airline["lag"] = airline["lpass"].shift(1)
sec2_4_air_ar = sp.regress("lpass ~ time + C(Month) + lag", data=airline)
ac_ar = sp.corrgram(sec2_4_air_ar.residuals(), lags=20)["AC"].to_numpy()
sec2_4_air_ar_acf = nums(**{f"ac{k}": ac_ar[k - 1] for k in range(1, 21)})
print(pd.DataFrame({"trend + month": ac[:6], "with lag": ac_ar[:6]}, index=range(1, 7)).round(3))

fig, axes = plt.subplots(1, 2, figsize=(9, 3))
axes[0].plot(airline["time"], sec2_4_air.residuals())
axes[0].set_title("residuals")
axes[1].bar(range(1, 21), ac)
axes[1].set_title("ACF of residuals")
plt.show()

# %% [markdown]
# The Dow Jones average: an AR(1) on the level (coefficient near one, a
# random walk) and on the daily returns (coefficient near zero). The book's
# `returns[2:n] ~ returns[1:(n-1)]` runs one past the end of `returns`; R
# drops the resulting missing value, which leaves the AR(1) of the returns.

# %%
dja = read("dja.csv")["DJA"].to_numpy()
dj = pd.DataFrame({"y": dja[1:], "ylag": dja[:-1]})
sec2_4_dja = sp.regress("y ~ ylag", data=dj)
ret = (dja[1:] - dja[:-1]) / dja[:-1]
rt = pd.DataFrame({"r": ret[1:], "rlag": ret[:-1]})
sec2_4_returns = sp.regress("r ~ rlag", data=rt)
print(sp.regtable(sec2_4_dja, sec2_4_returns))

# %% [markdown]
# ## Pickup trucks (`pickup.R`)
#
# Craigslist prices of full-size pickups (2008): log price on make, miles
# and year, then mileage depreciation by make.

# %%
trucks = read("pickup.csv")
trucks["lprice"] = np.log(trucks["price"])
sec2_5_pickup = sp.regress("lprice ~ C(make) + miles + year", data=trucks)
trucks["ford"] = (trucks["make"] == "Ford").astype(float)
trucks["gmc"] = (trucks["make"] == "GMC").astype(float)
trucks["miles_ford"], trucks["miles_gmc"] = trucks["miles"] * trucks["ford"], trucks["miles"] * trucks["gmc"]
sec2_5_pickup_int = sp.regress("lprice ~ year + miles + ford + gmc + miles_ford + miles_gmc", data=trucks)
print(sp.regtable(sec2_5_pickup, sec2_5_pickup_int))

# %% [markdown]
# ## CAPM regressions (`stocks.R`)
#
# Daily CRSP returns of large US stocks, 2010–2016, compounded to monthly
# returns; excess returns over the T-bill rate regressed on the S&P 500's
# excess return, one regression per stock (intercept = alpha, slope = beta).
# The data preparation follows `stocks.R`: non-numeric returns dropped,
# duplicate ticker-days dropped, the S&P 500 monthly return taken from the
# first ticker in each month.

# %%
stocks = read("stocks.csv")
stocks["RET"] = pd.to_numeric(stocks["RET"], errors="coerce")
stocks = stocks[stocks["TICKER"].notna() & (stocks["TICKER"] != "") & stocks["RET"].notna()]
stocks = stocks[~stocks.duplicated(["TICKER", "date"])]
stocks["month"] = pd.to_datetime(stocks["date"].astype(str), format="%Y%m%d").dt.to_period("M")
mnthly = (stocks.groupby(["TICKER", "month"])
          .agg(RET=("RET", lambda r: np.prod(1 + r.dropna()) - 1),
               SNP=("sprtrn", lambda r: np.prod(1 + r.dropna()) - 1))
          .reset_index())
RET = mnthly.pivot(index="month", columns="TICKER", values="RET").sort_index()
SNP = mnthly.drop_duplicates("month").set_index("month")["SNP"].reindex(RET.index)
tb = read("tbills.csv")["return"].to_numpy()
bigs = read("bigstocks.csv")["ticker"].tolist()
capm_data = pd.DataFrame({"mkt": SNP.to_numpy() - tb})
for t in bigs:
    capm_data[t] = RET[t].to_numpy() - tb
save(capm_data, "capm")
capm = {t: sp.regress(f"{t} ~ mkt", data=capm_data) for t in bigs}
ab = pd.DataFrame({"beta": [capm[t].params["mkt"] for t in bigs],
                   "alpha": [capm[t].params["Intercept"] for t in bigs]}, index=bigs)
print(ab.round(4))
for t in bigs:
    globals()[f"sec2_6_capm_{t}"] = capm[t]

fig, ax = plt.subplots()
ax.scatter(ab["beta"], ab["alpha"], s=0)
for t in bigs:
    ax.annotate(t, (ab.loc[t, "beta"], ab.loc[t, "alpha"]), ha="center")
ax.axvline(1, ls="--", color="gray")
ax.axhline(0, ls="--", color="gray")
ax.set_xlabel("beta")
ax.set_ylabel("alpha")
plt.show()

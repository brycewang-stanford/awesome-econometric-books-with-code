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
# # Chapter 6 — Smoking and mortality: duration models
#
# Jones, Rice, Bago d'Uva and Balia, *Applied Health Economics* (2nd ed., 2012),
# Chapter 6, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The Health and Lifestyle Survey (HALS, 1984–85) with deaths to 2005: the age
# at which people start smoking, how long smokers take to quit, and lifespan.
# Each is first described by the Kaplan–Meier survivor function, then by
# parametric accelerated-failure-time models (exponential, Weibull, log-normal,
# log-logistic) compared by AIC and BIC. The Stata reference run is
# [`stata/ch06.do`](stata/ch06.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `stset starting, failure(start)`; `sts graph` | `sp.kaplan_meier(d, duration="starting", event="start")` |
# | `streg $x, d(exp) time` / `d(w) time` | `sp.survreg(f, d, event=..., dist="exponential"` / `"weibull")` |
# | `streg $x, d(lognormal)` / `d(loglogistic)` | `dist="lognormal"` / `"loglogistic"` |
# | `estimates stats` | log likelihood of the log durations (`model_info["ll_log_time"]`), AIC, BIC |
# | `predict, median time` / `mean time` | from the AFT coefficients and the scale (NumPy) |
# | `stset lifespan, failure(death) enter(age)`; `streg ..., d(gompertz) nohr` | `sp.survreg("Surv(age, lifespan, death) ~ ...", d, dist="gompertz")` |
#
# Stata's ancillary parameters are functions of StatsPAI's `log(sigma)`:
# Weibull `ln_p` = −log σ, log-normal `lnsigma` and log-logistic `lngamma` =
# log σ. `sp.survreg`'s own log likelihood is that of the durations (as R's
# `survreg`); `model_info["ll_log_time"]` is Stata's. The Gompertz model is
# fitted in the proportional-hazards metric, as Stata's (`nohr`), with its
# ancillary `gamma`. The lifespan models use delayed entry: people enter the
# risk set at their age at interview, `Surv(age, lifespan, death)` in StatsPAI
# 1.48.0, `stset ..., enter(age)` in Stata.
#
# **Not covered.** The Cox–Snell residual plots, the `stcurve` and `sts graph`
# figures.
#
# Original code for this chapter: [`AHE_2ed_Ch_6.do`](original/AHE_2ed_Ch_6.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.special import gamma as gamma_fn
from ahefit import Fit, cons, km_at, only, scalars, summ
from ahe_data import read

PARITY_NOTES = {
    "sec6_8_life_llog": "StatsPAI problem: sp.survreg(dist='loglogistic') with delayed entry stops short of the "
                        "maximum and reports converged=True: its log likelihood is -8089.617, while its own "
                        "likelihood at Stata's estimates is -7957.437; sick runs off to -4.11 (Stata -0.096) "
                        "with a singular variance (SE NaN). The other four distributions agree with Stata",
    "sec6_8_life_llog_aux": "inherits sec6_8_life_llog (Stata's log likelihood 643.578 against 511.397 here, "
                            "lngamma -2.4615 against -2.2474)",
}

d = read("ch6")


def f32(x):
    """A variable made by ``generate`` without ``double``: Stata stores it as float."""
    return pd.Series(np.asarray(x, dtype=float), index=d.index).astype(np.float32).astype(float)


def mdy(m, day, y):
    """Stata's mdy(): days since 1 January 1960, missing for an impossible date."""
    y, m, day = (np.asarray(v, dtype=float) for v in np.broadcast_arrays(y, m, day, np.zeros(len(d)))[:3])
    dt = pd.to_datetime(pd.DataFrame({"year": y, "month": m, "day": day}), errors="coerce")
    return (dt - pd.Timestamp("1960-01-01")).dt.days.to_numpy(dtype=float)


# %% [markdown]
# ## Section 6.4 — Durations of starting, smoking and life
# The book's data step, line by line. In Stata a missing value is larger than any number,
# so `agestart > 0` is true when `agestart` is missing; the `start` flag keeps that.

# %%
d["agestart"] = f32(d["agestrt"].astype(float) * 10)
d = d[~((d["regfag"] == 1) & (d["agestart"] == 0))].copy()
d["start"] = ((d["agestart"] > 0) | d["agestart"].isna()).astype(float)
d["starting"] = np.where(d["start"] == 1, d["agestart"], d["age"])
d["quit"] = np.nan
d.loc[(d["exfag"] == 1) & (d["exfagan"] < 98), "quit"] = 1
d.loc[d["regfag"] == 1, "quit"] = 0
d["seenmdy"] = f32(mdy(d["seenmth"], d["seenday"], d["seenyr"].astype(int) + 1900))
by = d["birthyr"].astype(int)
d["birthmdy"] = f32(np.where(by >= 87, mdy(d["birthmth"], d["birthday"], by + 1800),
                             mdy(d["birthmth"], d["birthday"], by + 1900)))
d["startmdy"] = f32(np.where(d["start"] == 1, d["birthmdy"] + d["agestart"] * 365.25, d["birthmdy"] + 17 * 365.25))
start_dt = pd.Timestamp("1960-01-01") + pd.to_timedelta(d["startmdy"].apply(np.floor), unit="D")
d["year"] = f32(start_dt.dt.year - 1904)
d["lnyear"] = f32(np.log(d["year"].where(d["year"] > 0)))
sm = np.where(d["quit"] == 0, (d["seenmdy"] - d["startmdy"]) / 365.25,
              np.where(d["quit"] == 1, (d["seenmdy"] - d["startmdy"] - d["exfagan"] * 365.25) / 365.25, np.nan))
d["sm_years"] = f32(np.floor(f32(sm) + 0.5))  # round(sm_years, 1) of the float variable
d["ageATcens"] = f32(np.where(d["death"] == 0, (mdy(4, 1, 2005) - d["birthmdy"]) / 365.25, np.nan))
d["lifespan"] = f32(np.where(d["death"] == 1, d["deathage"], d["ageATcens"]))
d = d[~(d["sm_years"] <= 0)]
d = d[~((d["exfag"] == 1) & d["exfagan"].isna())]
d = d[~((d["exfag"] == 1) & (d["agestart"] == 0))].copy()
sec6_5_summ = summ(d, ["age", "death", "deathage", "start", "quit", "starting", "sm_years", "lifespan"])
print(sec6_5_summ.params.filter(like="mean_").round(3).to_string())

d["lnage"] = f32(np.log(d["age"]))
xstart = "sc12 sc45 lhqdg lhqhndA lhqnone lhqoth rural suburb mothsmo fathsmo bothsmo smother male lnage".split()
xquit = ("sc12 sc45 lhqdg lhqhndA lhqnone lhqoth widow sepdiv single part unemp sick retd keephse wkshft1 "
         "rural suburb housown hou mothsmo fathsmo bothsmo smother male lnage lnyear").split()

ANC = {"weibull": -1.0, "lognormal": 1.0, "loglogistic": 1.0}  # Stata's ancillary = sign * log(sigma)


def aft(duration, event, xs, data, dist, entry=None):
    """``streg`` in the AFT metric (the Gompertz in the PH metric): the coefficients and the
    information criteria. With ``entry``, delayed entry: ``stset ..., enter(entry)``."""
    if entry is None:
        s = data[(data[duration] > 0)].dropna(subset=[duration] + xs)
        r = sp.survreg(f"{duration} ~ " + " + ".join(xs), s, event=event, dist=dist)
    else:
        s = data[data[duration] > data[entry]].dropna(subset=[duration, entry] + xs)
        r = sp.survreg(f"Surv({entry}, {duration}, {event}) ~ " + " + ".join(xs), s, dist=dist)
    ll = r.model_info["ll_log_time"]
    k = len(r.params)
    aux = dict(ll=ll, aic=-2 * ll + 2 * k, bic=-2 * ll + np.log(r.nobs) * k)
    if dist in ANC:
        ls = [t for t in r.params.index if "sigma" in t.lower() or "scale" in t.lower()][0]
        aux.update(anc=ANC[dist] * r.params[ls], anc_se=r.std_errors[ls])
    if dist == "gompertz":
        aux.update(anc=r.params["gamma"], anc_se=r.std_errors["gamma"])
    return r, only(r, [cons(r.params)] + xs), scalars(**aux), s


def predict_time(r, s, xs, dist):
    """``predict, median time`` and ``mean time``: their sample means."""
    xb = r.params[cons(r.params)] + s[xs].to_numpy(float) @ r.params[xs].to_numpy()
    sigma = np.exp([v for k, v in r.params.items() if "sigma" in k.lower()][0])
    if dist == "loglogistic":
        median, mean = np.exp(xb), np.exp(xb) * np.pi * sigma / np.sin(np.pi * sigma)
    else:  # weibull, p = 1 / sigma
        median, mean = np.exp(xb) * np.log(2) ** sigma, np.exp(xb) * gamma_fn(1 + sigma)
    return scalars(mean=mean.mean(), median=median.mean())


# %% [markdown]
# ## Section 6.6 — Starting smoking: Kaplan–Meier and parametric models
# Stata: `stset starting, failure(start)`; `streg $xstart, d(exp) time`, `d(w) time`, `d(lognormal)`,
# `d(loglogistic)`; `estimates stats` (Table 6.1); `predict, median time` / `mean time` (Table 6.2)

# %%
km = sp.kaplan_meier(d[d["starting"] > 0], duration="starting", event="start")
sec6_6_km_start = scalars(**km_at(km, [10, 15, 18, 20, 25, 30, 40]))

r, sec6_6_start_exp, sec6_6_start_exp_aux, s = aft("starting", "start", xstart, d, "exponential")
r, sec6_6_start_weib, sec6_6_start_weib_aux, s = aft("starting", "start", xstart, d, "weibull")
r, sec6_6_start_lnorm, sec6_6_start_lnorm_aux, s = aft("starting", "start", xstart, d, "lognormal")
r, sec6_6_start_llog, sec6_6_start_llog_aux, s = aft("starting", "start", xstart, d, "loglogistic")
sec6_6_start_llog_pred = predict_time(r, s, xstart, "loglogistic")
print(r.summary())
print(pd.DataFrame({m: globals()[f"sec6_6_start_{m}_aux"].params[["ll", "aic", "bic"]]
                    for m in ("exp", "weib", "lnorm", "llog")}).round(2))

# %% [markdown]
# ### Starters only (Tables 6.3–6.4)
# Stata: `stset starting if start==1, failure(start)`, the same four models

# %%
st = d[d["start"] == 1]
r, sec6_6_starters_exp, sec6_6_starters_exp_aux, s = aft("starting", "start", xstart, st, "exponential")
r, sec6_6_starters_weib, sec6_6_starters_weib_aux, s = aft("starting", "start", xstart, st, "weibull")
r, sec6_6_starters_lnorm, sec6_6_starters_lnorm_aux, s = aft("starting", "start", xstart, st, "lognormal")
r, sec6_6_starters_llog, sec6_6_starters_llog_aux, s = aft("starting", "start", xstart, st, "loglogistic")
sec6_6_starters_llog_pred = predict_time(r, s, xstart, "loglogistic")
print(sec6_6_starters_llog_pred.params.round(3).to_string())

# %% [markdown]
# ## Section 6.7 — Quitting (Tables 6.5–6.6)
# Stata: `stset sm_years, failure(quit)`; the four models with `$xquit`; Weibull predictions

# %%
q = d.dropna(subset=["quit"])
km = sp.kaplan_meier(q[q["sm_years"] > 0], duration="sm_years", event="quit")
sec6_7_km_quit = scalars(**km_at(km, [5, 10, 20, 30, 40, 50]))
r, sec6_7_quit_exp, sec6_7_quit_exp_aux, s = aft("sm_years", "quit", xquit, q, "exponential")
r, sec6_7_quit_weib, sec6_7_quit_weib_aux, s = aft("sm_years", "quit", xquit, q, "weibull")
sec6_7_quit_weib_pred = predict_time(r, s, xquit, "weibull")
print(r.summary())
r, sec6_7_quit_lnorm, sec6_7_quit_lnorm_aux, s = aft("sm_years", "quit", xquit, q, "lognormal")
r, sec6_7_quit_llog, sec6_7_quit_llog_aux, s = aft("sm_years", "quit", xquit, q, "loglogistic")

# %% [markdown]
# ## Section 6.8 — Lifespan: Kaplan–Meier with delayed entry
# Stata: `stset lifespan, failure(death) enter(age)`. People enter the risk set at the age of
# the interview, so the survivor function is conditional on survival to that age.

# %%
life = d[d["lifespan"] > d["age"]]
km = sp.kaplan_meier(life, duration="lifespan", event="death", start="age")
sec6_8_km_life = scalars(**km_at(km, [50, 60, 70, 75, 80, 85, 90]))
print(sec6_8_km_life.params.round(4).to_string())


# %% [markdown]
# ## Section 6.8 — Lifespan: parametric models with delayed entry (Tables 6.7–6.9)
# Stata: `replace quit=0 if quit==.`; `stset lifespan, failure(death) enter(age)`;
# `streg $xls, d(exp) time`, `d(w) time`, `d(lognormal)`, `d(loglogistic)`, `d(gompertz)`;
# `estimates stats` (Table 6.7); `streg $xls, d(gompertz) nohr` (Table 6.8) and
# `predict median_ls, median time` (Table 6.9). The median is computed from the Gompertz
# survivor function from age 0, which is what `predict, median time` gives.

# %%
d["quit"] = d["quit"].fillna(0)
xls = ("sc12 sc45 lhqdg lhqhndA lhqnone lhqoth part unemp sick retd keephse wkshft1 rural suburb "
       "male lnage start quit").split()
r, sec6_8_life_exp, sec6_8_life_exp_aux, s = aft("lifespan", "death", xls, d, "exponential", entry="age")
r, sec6_8_life_weib, sec6_8_life_weib_aux, s = aft("lifespan", "death", xls, d, "weibull", entry="age")
r, sec6_8_life_lnorm, sec6_8_life_lnorm_aux, s = aft("lifespan", "death", xls, d, "lognormal", entry="age")
r, sec6_8_life_llog, sec6_8_life_llog_aux, s = aft("lifespan", "death", xls, d, "loglogistic", entry="age")
r, sec6_8_life_gomp, sec6_8_life_gomp_aux, s = aft("lifespan", "death", xls, d, "gompertz", entry="age")
print(pd.DataFrame({m: globals()[f"sec6_8_life_{m}_aux"].params[["ll", "aic", "bic"]]
                    for m in ("exp", "weib", "lnorm", "llog", "gomp")}).round(2))
print(r.summary())

# %%
# Gompertz median: S(t) = exp(-exp(xb) (exp(gamma t) - 1) / gamma) = 1/2
xb = r.params[cons(r.params)] + s[xls].to_numpy(float) @ r.params[xls].to_numpy()
gam = r.params["gamma"]
sec6_8_life_gomp_pred = scalars(median=(np.log1p(gam * np.log(2) / np.exp(xb)) / gam).mean())
print(sec6_8_life_gomp_pred.params.round(3).to_string())

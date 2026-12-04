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
# # Chapter 13 — Duration models
#
# Croissant, *Microeconometrics with R* (2025), Chapter 13, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch13.do`](stata/ch13.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `survfit()` (Kaplan–Meier) | `sp.kaplan_meier` | `sts generate` |
# | `survdiff()` (log-rank) | `sp.logrank_test` | `sts test` |
# | `survreg(dist = ...)` | `sp.survreg(dist = ...)` | `streg, time` |
# | `micsr::weibreg(model = "ph")`, `coxph()` | Weibull PH from the AFT fit, `sp.cox(ties = "efron")` | `streg, dist(weibull)`, `stcox, efron` |
# | `weibreg(mixing = TRUE)` (gamma frailty) | `sp.survreg(frailty = "gamma")` | `streg, frailty(gamma)` |
# | `survreg(Surv(type = "interval2"), dist = "lognormal")` | `sp.intreg` on the log bounds | `intreg` |
#
# Not compared: the generalized-residual moment tests (`cmtest`), the
# competing-risks and discrete-time models of §13.5, whose data
# (`recall`) are not in the book's packages, and the Weibull interval
# regression for `kakadu` (Stata's `stintreg` has no StatsPAI
# counterpart).
#
# Original code for this chapter:
# [`duration.qmd`](original/chapters/duration.qmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mx_data import read_data
from mxfit import Fit, scalars, subset, dummies

# %% [markdown]
# ## 13.2 Kaplan–Meier estimator
#
# Oil-field development (`oil`, no censoring), retirement of married
# women (`retirement`, one row per couple and censoring), and
# unemployment of teachers by gender (`unemp_teachers`): the survival
# function and its standard error at a few durations, the median
# duration, and the log-rank test of equality between men and women.

# %%
def km_at(km, times):
    tab = km.survival_table
    out, se = {}, {}
    for t in times:
        row = tab[tab.time <= t].iloc[-1]
        out[f"S{t:g}"], se[f"S{t:g}"] = row.survival, row.std_err
    return Fit(pd.Series(out), pd.Series(se))


oil = read_data("oil")
oil["ev"] = 1.0
km_oil = sp.kaplan_meier(oil, "dur", "ev")
sec13_2_km_oil = km_at(km_oil, [10, 30, 60, 100])
ret = read_data("retirement")[["id", "durf", "censf"]].drop_duplicates()
ret["ev"] = (ret.censf != 1).astype(float)
km_ret = sp.kaplan_meier(ret, "durf", "ev")
sec13_2_km_ret = km_at(km_ret, [6, 10, 15, 20])
sec13_2_medians = scalars(oil=km_oil.median_survival, ret=km_ret.median_survival)

un = read_data("unemp_teachers")
un = un[un.training == 0].copy()
un["time"] = un.time / 365.25
un["male"] = (un.gender == "male").astype(float)
un["lwage"] = np.log(un.wage)


# Stata: sts test male (log-rank)
lr = sp.logrank_test(un, "time", "spell", "male")
sec13_2_logrank = scalars(chi2=lr["test_statistic"])
km_by = {g: sp.kaplan_meier(un[un.gender == g], "time", "spell") for g in ("female", "male")}
sec13_2_km_female = km_at(km_by["female"], [0.25, 0.5, 1])
sec13_2_km_male = km_at(km_by["male"], [0.25, 0.5, 1])
sec13_2_logrank.params

# %% [markdown]
# ## 13.3 Parametric models
#
# The exponential model for the oil data (and OLS on log durations),
# then teachers' unemployment with exponential, Weibull, log-normal and
# log-logistic durations (accelerated-failure-time form), the scale
# parameters, and the hazard functions' parameters for a 35-year-old
# man earning 10.

# %%
sec13_3_oil_exp = sp.survreg("dur ~ p98 + varp98", data=oil, event="ev", dist="exponential")
oil["ldur"] = np.log(oil.dur)
sec13_3_oil_lm = sp.regress("ldur ~ p98 + varp98", data=oil)
fu = "time ~ age + male + lwage"
fits = {d: sp.survreg(fu, data=un, event="spell", dist=d) for d in ("exponential", "weibull", "lognormal", "loglogistic")}
sec13_3_un_exp, sec13_3_un_wei = fits["exponential"], fits["weibull"]
sec13_3_un_lnorm, sec13_3_un_llog = fits["lognormal"], fits["loglogistic"]
x0 = pd.Series({"_cons": 1, "age": 35, "male": 1, "lwage": np.log(10)})
lam = {d: np.exp(-(fits[d].params[x0.index] * x0).sum()) for d in ("weibull", "lognormal", "loglogistic")}
sig = {d: np.exp(fits[d].params["log(sigma)"]) for d in ("weibull", "lognormal", "loglogistic")}
sec13_3_hazard_par = scalars(l_llog=lam["loglogistic"], l_wei=lam["weibull"], l_lnorm=lam["lognormal"],
                             s_llog=1 / sig["loglogistic"], s_lnorm=sig["lognormal"], s_wei=1 / sig["weibull"])
sec13_3_hazard_par.params

# %% [markdown]
# Weibull model in proportional-hazards form ($\beta_{PH} = -\beta_{AFT}/\sigma$,
# shape $1/\sigma$) and the Cox model with Efron's ties.

# %%
w = fits["weibull"]
s_w = np.exp(w.params["log(sigma)"])
sec13_3_weib_ph = scalars(**{k: -w.params[k] / s_w for k in ("_cons", "age", "male", "lwage")}, shape=1 / s_w)
sec13_3_cox = sp.cox(fu, data=un, event="spell", ties="efron", hazard_ratio=False)
sec13_3_cox.params

# %% [markdown]
# ## 13.4 Unobserved heterogeneity
#
# The Weibull model with gamma-distributed heterogeneity (frailty).

# %%
gw = sp.survreg(fu, data=un, event="spell", dist="weibull", frailty="gamma")
sec13_4_gamma_weibull = gw
print(gw.params)

# %% [markdown]
# ## 13.6 Interval data: willingness to pay for the Kakadu park
#
# The bounds of the willingness to pay (`kakadu`) are an interval (the
# upper bound 999 means no upper bound, a lower bound of 0 no lower
# bound); the log-normal model is an interval regression of the log
# bounds.

# %%
kk = read_data("kakadu")
kk["llo"] = np.log(kk.lower.where(kk.lower != 0))
kk["lhi"] = np.log(kk.upper.where(kk.upper != 999))
xk = ["jobs", "lowrisk", "aboriginal", "finben", "mineparks", "moreparks"] + dummies(kk, "envcon") \
    + ["age", "income"] + dummies(kk, "major")
sec13_6_kak_ln = sp.intreg(kk, "llo", "lhi", x=xk)
print(sec13_6_kak_ln.params)

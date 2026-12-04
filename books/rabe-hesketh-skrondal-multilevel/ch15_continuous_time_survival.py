# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 15 — Continuous-time survival
#
# Rabe-Hesketh & Skrondal (2022), Chapter 15, with StatsPAI: what makes
# marriages fail (`divorce.dta`)? Cox regression, the log-normal
# accelerated failure-time model and the piecewise exponential model, the
# latter both as a survival model and as Poisson regression on split
# episodes with log exposure as offset. Then exercise times to angina in a
# crossover trial of nitrate (`angina8.dta`): Cox models with
# cluster-robust standard errors, occasion strata, a shared gamma frailty
# and subject strata. Stata reference run: [`stata/ch15.do`](stata/ch15.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `stcox X` | `sp.cox("dur ~ X", data=df, event="divorce", ties="breslow")` |
# | `streg X, distribution(lognormal) time` | `sp.survreg(..., dist="lognormal")` |
# | `stsplit` + `streg ibn.interval, dist(exp)` | episodes split by hand + `sp.poisson(..., offset="lexposure")` |
# | `stcox ..., vce(cluster subj)` / `strata()` | `sp.cox(..., cluster="subj")` / `strata=` |
# | `stcox ..., shared(subj)` | `sp.cox_frailty("second + uncen ~ ...", df, cluster="subj", ties="breslow")` |
#
# The piecewise exponential model and the Poisson model on the split data
# have the same likelihood up to a constant, so the `streg` results are
# compared with `sp.poisson`. Not ported: Cox regression as Poisson
# regression on risk-set data (15.4.3) and with a spline baseline (15.4.4),
# interval censoring (`stintreg`), time-varying covariates (15.6), the
# `mepoisson` versions with orthogonal polynomials of time, the
# log-normal shared frailty (`streg ..., shared()`) and `mestreg` (no
# StatsPAI counterpart), and the hazard plots.
#
# Original code for this chapter: [`ch15.do`](original/ch15.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import rh_data
from rhfit import fx, scalars

df = rh_data.load("divorce").astype(float)
hb, sb = df["heblack"] != 0, df["sheblack"] != 0
df["mixrace"] = ((hb & ~sb) | (sb & ~hb)).astype(float)
df["hedropout"] = (df["hiseduc"] < 12).astype(float)
df["hecollege"] = (df["hiseduc"] >= 16).astype(float)
df["heolder"] = (df["agediff"] > 10).astype(float)
df["sheolder"] = (df["agediff"] < -10).astype(float)
X = ["heblack", "mixrace", "hedropout", "hecollege", "heolder", "sheolder"]
rhs = " + ".join(X)

# %% [markdown]
# ## 15.4.2 Cox regression and 15.5.1 the log-normal AFT model

# %%
fit = sp.cox("dur ~ " + rhs, data=df, event="divorce", ties="breslow")
print(fit.summary())
sec15_4_cox = fx(fit, X, const=False)
fit = sp.survreg("dur ~ " + rhs, data=df, event="divorce", dist="lognormal")
print(fit.summary())
sec15_5_lognormal = fx(fit, X)
sec15_5_lognormal_ll = scalars(ll=fit.model_info["ll_log_time"])

# %% [markdown]
# ## 15.4.1 The piecewise exponential model
#
# `stsplit interval, at(1,5,9,15,25)`: one episode per interval a marriage
# reaches, with the divorce in the last one.

# %%
cuts = [0, 1, 5, 9, 15, 25, np.inf]
rows = []
for r in df.itertuples():
    for lo, hi in zip(cuts[:-1], cuts[1:]):
        if lo >= r.dur:
            break
        t = min(hi, r.dur)
        rows.append({"id": r.id, "interval": lo, "t0": lo, "t": t,
                     "fail": r.divorce if t == r.dur else 0.0, **{x: getattr(r, x) for x in X}})
ep = pd.DataFrame(rows)
ep["lexposure"] = np.log(ep["t"] - ep["t0"])
I = []
for lo in cuts[:-1]:
    ep[f"int{lo}"] = (ep["interval"] == lo).astype(float)
    I.append(f"int{lo}")
fit = sp.poisson("fail ~ 0 + " + " + ".join(I), data=ep, offset="lexposure")
sec15_4_pwexp_base = fx(fit, I, const=False)
fit = sp.poisson("fail ~ 0 + " + " + ".join(I + X), data=ep, offset="lexposure")
print(fit.summary())
sec15_4_pwexp = fx(fit, I + X, const=False)
sec15_4_poisson = fx(fit, I + X, const=False)

# %% [markdown]
# ## 15.7–15.10 Angina: Cox models for recurrent times

# %%
a = rh_data.load("angina8").astype(float)
a["treat"] = ((a["regime"] == 1) & (a["occ"] > 1)).astype(float)
for k in (2, 3, 4):
    a[f"occ{k}"] = (a["occ"] == k).astype(float)
A = ["occ2", "occ3", "occ4", "treat"]
fit = sp.cox("second ~ " + " + ".join(A), data=a, event="uncen", ties="breslow", cluster="subj")
print(fit.summary())
sec15_8_cox_cluster = fx(fit, A, const=False)
fit = sp.cox("second ~ treat", data=a, event="uncen", ties="breslow", strata="occ", cluster="subj")
sec15_8_cox_strata = fx(fit, ["treat"], const=False)
fr = sp.cox_frailty("second + uncen ~ " + " + ".join(A), a, cluster="subj", ties="breslow")
print(fr)
from rhfit import Fit  # noqa: E402

sec15_9_frailty = Fit(pd.Series(fr.beta, index=A, dtype=float), pd.Series(fr.se, index=A, dtype=float), 168)
sec15_9_theta = scalars(theta=fr.theta)
fit = sp.cox("second ~ " + " + ".join(A), data=a, event="uncen", ties="breslow", strata="subj")
sec15_10_cox_strata_subj = fx(fit, A, const=False)

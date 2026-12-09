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
# # Chapter 14 — Discrete-time survival
#
# Rabe-Hesketh & Skrondal (2022), Chapter 14, with StatsPAI: time to
# promotion of biochemists (`promotion.dta`), by logistic regression on
# person-year data with time-constant and time-varying covariates, and
# with promotion and a move to another job as competing risks
# (multinomial logit); then child mortality in Brazil (`mortality.dta`) by
# complementary log-log regression on expanded data. Stata reference run:
# [`stata/ch14.do`](stata/ch14.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `expand dur` | `df.loc[df.index.repeat(df.dur)]` |
# | `logit y i.year ...` | `sp.logit("y ~ C(year) + ...")` |
# | `mlogit yy ib6.year ...` | `sp.mlogit(..., base=0)` |
# | `cloglog y ibn.interval ..., noconstant vce(cluster momid)` | `sp.cloglog("y ~ 0 + ...", cluster="momid")` |
#
# | `mecloglog y ... \|\| momid:` | `sp.mecloglog(d, "y", X, "momid", nAGQ=7)` |
#
# Not ported: the survival-curve predictions.
#
# Original code for this chapter: [`ch14.do`](original/ch14.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import rh_data
from rhfit import Fit, f32, fx, mevar, scalars

pr = rh_data.load("promotion").astype(float)


def dummies(d, var, levels, prefix):
    for v in levels:
        d[f"{prefix}{int(v)}"] = (d[var] == v).astype(float)
    return [f"{prefix}{int(v)}" for v in levels]


# %% [markdown]
# ## 14.2 Logistic regression on person-year data

# %%
d = pr.loc[pr.index.repeat(pr["dur"].astype(int))].reset_index(drop=True)
d["year"] = d.groupby("id").cumcount() + 1.0
d["y"] = np.where(d["year"] == d["dur"], d["event"], 0.0)
Y = dummies(d, "year", range(2, 11), "yr")
fit = sp.logit("y ~ " + " + ".join(Y), data=d)
sec14_2_logit_year = fx(fit, Y)
C = ["undgrad", "phdmed", "phdprest"]
fit = sp.logit("y ~ " + " + ".join(Y + C), data=d)
print(fit.summary())
sec14_2_logit_cov = fx(fit, Y + C)


def long(p):
    art = p.melt(id_vars=["id"], value_vars=[f"art{j}" for j in range(1, 11)], var_name="k", value_name="art")
    cit = p.melt(id_vars=["id"], value_vars=[f"cit{j}" for j in range(1, 11)], var_name="k", value_name="cit")
    art["year"] = art["k"].str[3:].astype(float)
    cit["year"] = cit["k"].str[3:].astype(float)
    out = art.drop(columns="k").merge(cit.drop(columns="k"), on=["id", "year"])
    rest = p.drop(columns=[c for c in p.columns if c[:3] in ("art", "cit")])
    return out.merge(rest, on="id").sort_values(["id", "year"]).reset_index(drop=True)


d = long(pr)
d = d[d["year"] <= d["dur"]].copy()
d["y"] = np.where(d["year"] == d["dur"], d["event"], 0.0)
d["prestige"] = np.where(d["year"] >= d["jobtime"], d["prest2"], d["prest1"])
Y = dummies(d, "year", range(2, 11), "yr")
T = Y + C + ["art", "cit", "prestige"]
fit = sp.logit("y ~ " + " + ".join(T), data=d)
print(fit.summary())
sec14_2_logit_tv = fx(fit, T)

# %% [markdown]
# ## 14.2.6 Competing risks: promotion and changing jobs
#
# Year 6 is the base year, as in `ib6.year`; `yy` is 0 (no event), 1
# (promoted) or 2 (moved before promotion).

# %%
p = pr.copy()
# Stata's missing value is larger than any number: dur < jobtime holds when
# the job did not change
p["jobtime"] = p["jobtime"].fillna(np.inf)
p["event1"] = ((p["dur"] < p["jobtime"]) & (p["event"] == 1)).astype(float)
p["event2"] = (p["dur"] >= p["jobtime"]).astype(float)
p.loc[p["event2"] == 1, "dur"] = p["jobtime"]
d = long(p)
d = d[d["year"] <= d["dur"]].copy()
d["yy"] = 0.0
d.loc[(d["year"] == d["dur"]) & (d["event1"] == 1), "yy"] = 1.0
d.loc[(d["year"] == d["dur"]) & (d["event2"] == 1), "yy"] = 2.0
Y = dummies(d, "year", [v for v in sorted(d["year"].unique()) if v != 6], "yr")
T = Y + C + ["art", "cit", "prest1"]
fit = sp.mlogit("yy ~ " + " + ".join(T), data=d, base=0)


def eq(fit, j, terms):
    names = [f"[{j}]{t}" for t in terms] + [f"[{j}]_cons"]
    f = Fit(fit.params[names], fit.std_errors[names], int(fit.diagnostics["n_obs"]))
    f.params.index = f.std_errors.index = terms + ["_cons"]
    return f


sec14_2_mlogit_1 = eq(fit, 1.0, T)
sec14_2_mlogit_2 = eq(fit, 2.0, T)

# %% [markdown]
# ## 14.6 Complementary log-log models: child mortality
#
# Five age intervals (0–1, 1–6, 6–12, 12–24, 24–60 months), one dummy each
# and no constant; the birth interval to the next child acts in intervals
# 4 and 5 only.

# %%
m = rh_data.load("mortality").astype(float)
m["discrete"] = np.digitize(m["time"], [1, 6, 12, 24]) + 1.0
d = m.loc[m.index.repeat(m["discrete"].astype(int))].reset_index(drop=True)
d["interval"] = d.groupby("kidid").cumcount() + 1.0
d["y"] = np.where(d["interval"] == d["discrete"], d["death"], 0.0)
I = dummies(d, "interval", range(1, 6), "int")
fit = sp.cloglog("y ~ 0 + " + " + ".join(I), data=d)
sec14_6_cloglog_base = fx(fit, I, const=False)
d["mage2"] = f32(d["mage"] ** 2)
P = dummies(d, "prevbirth", [1, 2, 3, 4], "prev")
d["comp12"] = ((d["nextbirth"] == 1) & (d["interval"] == 4)).astype(float)
d["comp24e"] = ((d["nextbirth"] == 1) & (d["interval"] == 5)).astype(float)
d["comp24l"] = ((d["nextbirth"] == 2) & (d["interval"] == 5)).astype(float)
T = I + ["mage", "mage2", "border"] + P + ["pdead", "comp12", "comp24e", "comp24l"]
fit = sp.cloglog("y ~ 0 + " + " + ".join(T), data=d, cluster="momid")
print(fit.summary())
sec14_6_cloglog_cov = fx(fit, T, const=False)

# %% [markdown]
# ## 14.7 A random intercept for the mother: `mecloglog`
#
# ```stata
# mecloglog y ibn.interval mage c.mage#c.mage border i.prevbirth i.pdead ///
#    1.nextbirth#4.interval 1.nextbirth#5.interval 2.nextbirth#5.interval, ///
#    noconstant || momid:, eform
# ```
# `sp.mecloglog` always adds a constant, so both sides fit the same model
# with a constant in place of the first interval dummy (`i.interval`). The
# fit uses Stata's default 7-point adaptive quadrature; it takes several
# minutes in StatsPAI (seconds in Stata).

# %%
X = [t for t in T if t != "int1"]
me = sp.mecloglog(d, "y", X, "momid", nAGQ=7)
print(me.summary())
sec14_7_mecloglog = fx(me, X)
sec14_7_mecloglog_var = mevar(me)
sec14_7_mecloglog_ll = scalars(ll=me.log_likelihood)

_sep = ("no one changed jobs in year 1, so the year-1 coefficient of the job-change equation goes to "
        "minus infinity (quasi-separation): Stata stops at -16.1 (SE 590), StatsPAI at -24.7 (SE 44,216); "
        "the other coefficients agree to 1e-4")
_hess = ("StatsPAI problem: the log likelihoods agree (-1782.7021), but at the optimum sp.mecloglog's observed-"
         "information Hessian is not positive definite (RuntimeWarning), so it falls back to the conditional "
         "information: the fixed-effect SEs differ from Stata's by -12% to +3.5% (pdead 0.1573 vs 0.1794, int2 "
         "0.1466 vs 0.1417) and var(_cons) gets no SE; the coefficients agree to 2.5e-3 relative and var(_cons) 0.18782 vs 0.18784 "
         "(the likelihood is flat in the small frailty variance)")
PARITY_NOTES = {"sec14_2_mlogit_1": _sep, "sec14_2_mlogit_2": _sep,
                "sec14_7_mecloglog": _hess, "sec14_7_mecloglog_var": _hess}

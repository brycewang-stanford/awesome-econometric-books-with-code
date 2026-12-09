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
# # Chapter 5 — Subject-specific effects and dynamic models
#
# Rabe-Hesketh & Skrondal (2022), Chapter 5, with StatsPAI: the
# union wage premium in the NLSY panel (`wagepan.dta`) by random and fixed
# effects, the Hausman and Mundlak tests, first differences, random
# coefficients and the Hausman–Taylor estimator; the minimum-wage
# difference in differences (`minwage.dta`); fixed- and random-effects IV
# for crime rates (`crime.dta`); and dynamic models (lagged response,
# Anderson–Hsiao, Arellano–Bond). Stata reference run:
# [`stata/ch05.do`](stata/ch05.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `xtreg ..., re/fe vce(robust)` | `sp.panel(..., method="re"/"fe", cluster="nr")` |
# | `hausman fi ri` | `sp.hausman(fe, re)` |
# | `regress D1.(y x), vce(robust)` | differences by panel + `sp.regress(..., robust="hc1")` |
# | `mixed ... \|\| nr: exper, cov(un) mle` | `sp.mixed(..., x_random=["exper"], method="ml")` |
# | `mixed ..., mle vce(robust)` | `sp.mixed(..., method="ml", vce="robust")` |
# | `xthtaylor ..., endog(union educt)` | `sp.xthtaylor(f, df, id="nr", endog=[...])` |
# | `xtivreg ..., fe` / `ec2sls` | `sp.xtivreg(..., method="fe")` / `method="re", ec2sls=True` |
# | `ivregress 2sls` | `sp.ivreg` |
# | `xtabond ..., twostep noconstant vce(robust)` | `sp.xtabond(..., twostep=True, robust=True)` |
#
# The random-coefficient and random-intercept models of 5.5.1 are compared
# with model-based standard errors (for the likelihood-ratio test) and with
# the book's robust ones. Not ported: the repeated-measures ANOVA of 5.4.2
# and the missing-data simulation of 5.9 (random draws).
#
# Original code for this chapter: [`ch5.do`](original/ch5.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import rh_data
from rhfit import f32, fx, scalars, test_dict, tst, vc


def wagepan():
    d = rh_data.load("wagepan").astype(float)
    d["educt"] = d["educ"] - 12
    d["yeart"] = d["year"] - 1980
    return d.sort_values(["nr", "year"]).reset_index(drop=True)


def lag(d, v, k=1, id="nr", t="year"):
    """Stata's L(k).v on an xtset panel (missing across gaps)."""
    s = d.groupby(id)[v].shift(k)
    gap = d[t] - d.groupby(id)[t].shift(k)
    return s.where(gap == k)


df = wagepan()


def xt(formula, method, d=df, **kw):
    return sp.panel(d, formula, entity="nr", time="year", method=method, **kw)


# %% [markdown]
# ## 5.2–5.3 Random and fixed effects, Hausman, Mundlak, first differences

# %%
X = ["black", "hisp", "union", "married", "exper", "yeart", "educt"]
fit = xt("lwage ~ " + " + ".join(X), "re", cluster="nr")
print(fit.summary())
sec5_2_re_robust = fx(fit, X)
fit = xt("lwage ~ union + married + exper", "fe", cluster="nr")
sec5_3_fe_robust = fx(fit, ["union", "married", "exper"])
# exper is collinear with the year in the fixed-effects model: the copy
# keeps its coefficient out of the Hausman comparison, as in the book
df["exper_copy"] = df["exper"]
ri = xt("lwage ~ black + hisp + union + married + exper_copy + yeart + educt", "re")
fi = xt("lwage ~ union + married + exper", "fe")
h = sp.hausman(fi, ri)
print({k: v for k, v in h.items() if k != "table"})
sec5_3_hausman = tst(h["statistic"], h["df"], h["pvalue"])
df["mn_union"] = f32(df.groupby("nr")["union"].transform("mean"))
df["mn_married"] = f32(df.groupby("nr")["married"].transform("mean"))
M = X + ["mn_union", "mn_married"]
fit = xt("lwage ~ " + " + ".join(M), "re", cluster="nr")
sec5_3_mundlak = fx(fit, M)
sec5_3_mundlak_test = test_dict(sp.test(fit, ["mn_union", "mn_married"]))
for v in ["lwage", "union", "married"]:
    df["D_" + v] = df[v] - lag(df, v)
fit = sp.regress("D_lwage ~ D_union + D_married", data=df, robust="hc1")
sec5_3_fd = fx(fit, ["D_union", "D_married"])

# %% [markdown]
# ## 5.5 Random coefficient for experience; fixed effects in differences

# %%
rc = sp.mixed(df, "lwage", X, "nr", x_random=["exper"], method="ml")
print(rc.summary())
sec5_5_rc = fx(rc, X)
sec5_5_rc_vc = vc(rc)
ri = sp.mixed(df, "lwage", X, "nr", method="ml")
lr = sp.lrtest(ri, rc)
sec5_5_lrtest = scalars(chi2=lr.chi2, df=lr.df)
# the book's vce(robust)
sec5_5_rc_robust = fx(sp.mixed(df, "lwage", X, "nr", x_random=["exper"], method="ml", vce="robust"), X)
sec5_5_ri_robust = fx(sp.mixed(df, "lwage", X, "nr", method="ml", vce="robust"), X)
fd = df.dropna(subset=["D_lwage"])
fit = sp.panel(fd, "D_lwage ~ D_union + D_married", entity="nr", time="year", method="fe", cluster="nr")
sec5_5_fd_fe = fx(fit, ["D_union", "D_married"])

# %% [markdown]
# ## 5.6 Hausman–Taylor

# %%
fit = sp.xthtaylor("lwage ~ black + hisp + union + married + exper + educt", df, id="nr", time="year",
                   endog=["union", "educt"], vce="robust")
print(fit.summary())
sec5_6_ht = fx(fit, ["married", "exper", "union", "black", "hisp", "educt"])

# %% [markdown]
# ## 5.4 Difference in differences: the minimum wage

# %%
mw = rh_data.load("minwage").astype(float)
mw["treated"] = mw["state"] * mw["post"]
# sp.panel refuses a time column that is also a regressor: index the
# periods with a copy of post
mw["period"] = mw["post"]
fit = sp.panel(mw, "fte ~ post + treated", entity="store", time="period", method="fe", cluster="store")
sec5_4_did = fx(fit, ["post", "treated"])

# %% [markdown]
# ## 5.7 Instrumental variables: deterrents and crime

# %%
cr = rh_data.load("crime").astype(float)
YR = ["d82", "d83", "d84", "d85", "d86", "d87"]
EX = ["lprbconv", "lprbpris", "lavgsen", "ldensity"]
fit = sp.panel(cr, "lcrmrte ~ " + " + ".join(["lprbarr"] + EX[:3] + ["lpolpc", "ldensity"] + YR),
               entity="county", time="year", method="fe", cluster="county")
sec5_7_fe = fx(fit, ["lprbarr", "lprbconv", "lprbpris", "lavgsen", "lpolpc", "ldensity"] + YR)
END, Z = ["lprbarr", "lpolpc"], ["ltaxpc", "lmix"]
fit = sp.xtivreg(cr, "lcrmrte", x=EX + YR, endog=END, instruments=Z, id="county", method="fe", vce="robust")
print(fit.summary())
sec5_7_fe2sls = fx(fit, END + EX + YR)
# Baltagi's EC2SLS (`xtivreg ..., ec2sls`) and the Hausman test of the two
# IV estimators are not compared: sp.xtivreg(method="re", ec2sls=True)
# stops with "fewer independent instruments than regressors" because the
# panel means of the year dummies do not vary (Stata drops them from the
# between regression); see the problem report.

# %% [markdown]
# ## 5.8 Dynamic models
#
# The lagged response as a regressor; Anderson–Hsiao (2SLS in first
# differences with `L2.lwage` as the instrument); Arellano–Bond two-step
# GMM with Windmeijer standard errors.

# %%
df = wagepan()
df["L_lwage"] = lag(df, "lwage")
fit = sp.regress("lwage ~ L_lwage + " + " + ".join(X), data=df, robust="hc1")
sec5_8_lag = fx(fit, ["L_lwage"] + X)
for v in ["lwage", "union", "married"]:
    df["D_" + v] = df[v] - lag(df, v)
df["LD_lwage"] = lag(df, "D_lwage")
df["L2_lwage"] = lag(df, "lwage", 2)
# ivregress without `small` uses the large-sample sandwich (no N/(N-k)): HC0
fit = sp.ivreg("D_lwage ~ (LD_lwage ~ L2_lwage) + D_union + D_married", data=df, robust="hc0")
print(fit.summary())
sec5_8_ah = fx(fit, ["LD_lwage", "D_union", "D_married"])
ab = sp.xtabond(df, "lwage", x=["union", "married", "exper"], id="nr", time="year", lags=1,
                twostep=True, robust=True)
print(ab.summary())
t = ab.detail.set_index("variable")
from rhfit import Fit  # noqa: E402

sec5_8_ab = Fit(t["coefficient"], t["se"], int(ab.model_info["n_obs"]))
mi = ab.model_info
sec5_8_abond = scalars(z1=mi["ar1_z"], p1=mi["ar1_p"], z2=mi["ar2_z"], p2=mi["ar2_p"])
# Stata's estat sargan after a two-step fit is the two-step (Hansen) J
# statistic; StatsPAI reports it as hansen_stat (sargan_stat is one-step).
sec5_8_sargan = scalars(chi2=mi["hansen_stat"], df=mi["hansen_df"], p=mi["hansen_p"])

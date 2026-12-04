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
# # Chapter 9 — Model specification and data problems
#
# 陈强《计量经济学及Stata应用》(2nd ed., 2023), Chapter 9: choosing the lag
# length by information criteria, Ramsey's RESET, multicollinearity (VIF),
# an outlier and leverage, the Chow test for a structural break and the
# interpolation of missing values, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch09.do`](stata/ch09.do) (the author's
# `Chapter_09.do`).
#
# | Stata | StatsPAI |
# |---|---|
# | `estat ic` | `sp.estat(fit, "ic")` |
# | `estat ovtest` / `, rhs` | `sp.estat(fit, "ovtest", powers=4)` / `rhs=True` |
# | `estat vif` | `sp.estat(fit, "vif")` |
# | `predict lev, leverage` | `sp.influence_measures(fit)["leverage"]` |
# | Chow test from three SSRs, `test d yd` | `sp.chow_test(...)`, `sp.test(fit, "d yd")` |
# | `newey c y d yd, lag(3)` | `sp.regress(..., robust="newey", hac_lags=3)` |
# | `ipolate y1 year, gen(y2)` | no StatsPAI function: `np.interp` |
#
# Original code for this chapter: [`Chapter_09.do`](original/Chapter_09.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cq_data import read_data
from cqfit import scalars

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)  # Stata's float storage

# %% [markdown]
# ## 9.4 Information criteria for the number of lags of temperature
#
# ```stata
# tsset time
# quietly reg consumption temp price income
# estat ic
# qui reg consumption temp L.temp price income
# estat ic
# qui reg consumption temp L.temp L2.temp price income
# estat ic
# reg consumption temp L.temp L2.temp price income
# reg consumption temp L.temp price income
# ```
#
# Each model uses its own sample (30, 29 and 28 periods), as in the book.

# %%
ice = read_data("icecream").sort_values("time").reset_index(drop=True)
ice["L_temp"] = sp.lag(ice, "temp", 1, time="time")
ice["L2_temp"] = sp.lag(ice, "temp", 2, time="time")
lags = {0: "temp", 1: "temp + L_temp", 2: "temp + L_temp + L2_temp"}
fits = {k: sp.regress(f"consumption ~ {v} + price + income", data=ice) for k, v in lags.items()}
for k, m in fits.items():
    ic = sp.estat(m, "ic", print_results=False)
    globals()[f"sec9_4_ic{k}"] = scalars(N=ic["n"], ll=ic["ll"], df=ic["k"], aic=ic["AIC"], bic=ic["BIC"])
    print(f"{k} lag(s): N = {ic['n']}, AIC = {ic['AIC']:.3f}, BIC = {ic['BIC']:.3f}")
sec9_4_lag2, sec9_4_lag1 = fits[2], fits[1]

# %% [markdown]
# ## 9.5 RESET
#
# ```stata
# qui reg lnw s expr tenure smsa rns
# estat ovtest
# estat ovtest, rhs
# gen expr2 = expr^2
# reg lnw s expr expr2 tenure smsa rns
# estat ovtest, rhs
# ```

# %%
g = read_data("grilic")
sec9_5_ols = sp.regress("lnw ~ s + expr + tenure + smsa + rns", data=g)


def reset(fit, **kw):
    r = sp.estat(fit, "ovtest", powers=4, print_results=False, **kw)
    return r


r = reset(sec9_5_ols)
sec9_5_reset = scalars(F=r["statistic"], df_r=r["df2"])
r = reset(sec9_5_ols, rhs=True)
sec9_5_reset_rhs = scalars(F=r["statistic"], df=r["df1"], df_r=r["df2"])
g["expr2"] = f32(g.expr ** 2)
sec9_5_expr2 = sp.regress("lnw ~ s + expr + expr2 + tenure + smsa + rns", data=g)
r = reset(sec9_5_expr2, rhs=True)
sec9_5_expr2_reset_rhs = scalars(F=r["statistic"], df=r["df1"], df_r=r["df2"])
print(f"RESET: F = {sec9_5_reset.params['F']:.3f}; rhs: F = {sec9_5_reset_rhs.params['F']:.3f}; "
      f"with expr2: {r['statistic_label']} = {r['statistic']:.3f}")

# %% [markdown]
# ## 9.6 Multicollinearity
#
# ```stata
# qui reg lnw s expr tenure smsa rns
# estat vif
# gen s2 = s^2
# reg lnw s s2 expr tenure smsa rns
# estat vif
# reg s2 s
# sum s
# gen sd = (s-r(mean))/r(sd)
# gen sd2 = sd^2
# reg lnw sd sd2 expr tenure smsa rns
# estat vif
# reg sd2 sd
# reg lnw sd expr tenure smsa rns
# dis .2290816/2.231828
# reg lnw s expr tenure smsa rns
# ```
#
# `estat vif` lists the variables from the largest VIF down; the export
# keeps that order. The plot of `1/(1-R²)` is skipped.

# %%
def vif(fit):
    t = sp.estat(fit, "vif", print_results=False)["vif_table"].sort_values("VIF", ascending=False, kind="stable")
    return scalars(**{f"vif_{v}": x for v, x in zip(t["variable"], t["VIF"])})


g = read_data("grilic")
sec9_6_vif = vif(sp.regress("lnw ~ s + expr + tenure + smsa + rns", data=g))
g["s2"] = f32(g.s ** 2)
sec9_6_s2 = sp.regress("lnw ~ s + s2 + expr + tenure + smsa + rns", data=g)
sec9_6_s2_vif = vif(sec9_6_s2)
sec9_6_s2_on_s = sp.regress("s2 ~ s", data=g)
sec9_6_s2_on_s_r2 = sec9_6_s2_on_s.r2
s_mean, s_sd = g.s.mean(), g.s.std()
sec9_6_sum_s = scalars(mean=s_mean, sd=s_sd)
g["sd"] = f32((g.s - s_mean) / s_sd)
g["sd2"] = f32(g.sd ** 2)
sec9_6_sd2 = sp.regress("lnw ~ sd + sd2 + expr + tenure + smsa + rns", data=g)
sec9_6_sd2_vif = vif(sec9_6_sd2)
sec9_6_sd2_on_sd = sp.regress("sd2 ~ sd", data=g)
sec9_6_sd2_on_sd_r2 = sec9_6_sd2_on_sd.r2
sec9_6_sd = sp.regress("lnw ~ sd + expr + tenure + smsa + rns", data=g)
sec9_6_ratio = sec9_6_sd.params["sd"] / s_sd  # the coefficient of s, recovered
sec9_6_ols = sp.regress("lnw ~ s + expr + tenure + smsa + rns", data=g)
print(sec9_6_s2_vif.params.round(2).to_dict(), sec9_6_sd2_vif.params.round(2).to_dict())
print(f"_b[sd] / sd(s) = {sec9_6_ratio:.6f} = _b[s] = {sec9_6_ols.params['s']:.6f}")

# %% [markdown]
# ## 9.7 An outlier and leverage
#
# ```stata
# reg lntc lnq lnpl lnpk lnpf
# replace lnq = lnq*100 if _n==1
# reg lntc lnq lnpl lnpk lnpf
# reg lntc lnq lnpl lnpk lnpf if _n>1
# predict lev, leverage
# sum lev
# dis r(max)/r(mean)
# gsort -lev
# replace lnq=lnq*100 if _n==1
# qui reg lntc lnq lnpl lnpk lnpf
# predict lev1,lev
# ```

# %%
f = "lntc ~ lnq + lnpl + lnpk + lnpf"
ner = read_data("nerlove")
sec9_7_ols = sp.regress(f, data=ner)
bad = ner.copy()
bad.loc[0, "lnq"] = f32(bad.loc[0, "lnq"] * 100)
sec9_7_outlier = sp.regress(f, data=bad)
sec9_7_drop1 = sp.regress(f, data=bad.iloc[1:])


def leverage(fit):
    lev = f32(sp.influence_measures(fit)["leverage"])  # predict stores a float
    return lev, scalars(mean=lev.mean(), max=lev.max(), ratio=lev.max() / lev.mean())


lev, sec9_7_lev = leverage(sec9_7_ols)
top = np.sort(lev)[::-1][:3]
sec9_7_lev_top = scalars(lev1=top[0], lev2=top[1], lev3=top[2])
# gsort -lev comes before replace ... if _n==1: the firm made an outlier here is
# the one with the largest leverage, not the first firm of the file
bad2 = ner.assign(lev=lev).sort_values("lev", ascending=False, kind="stable").reset_index(drop=True)
bad2.loc[0, "lnq"] = f32(bad2.loc[0, "lnq"] * 100)
_, sec9_7_lev1 = leverage(sp.regress(f, data=bad2))
print(sp.regtable(sec9_7_ols, sec9_7_outlier, sec9_7_drop1, model_labels=["OLS", "outlier", "without obs 1"]))
print(f"max/mean leverage: {sec9_7_lev.params['ratio']:.2f}, with the outlier {sec9_7_lev1.params['ratio']:.2f}")

# %% [markdown]
# ## 9.9 The Chow test for a break in 1992
#
# ```stata
# reg c y
# scalar ssr=e(rss)
# reg c y if year<1992
# scalar ssr1=e(rss)
# reg c y if year>=1992
# scalar ssr2=e(rss)
# di ((ssr-ssr1-ssr2)/2)/((ssr1+ssr2)/40)
# gen d=(year>1991)
# gen yd=y*d
# reg c y d yd
# test d yd
# qui reg c y
# estat imtest,white
# tsset year
# estat bgodfrey
# newey c y d yd,lag(3)
# test d yd
# ```
#
# The book's formula divides by 40 degrees of freedom, those of the 44
# years of the first edition's data; the data now hold 36 years (1978-2013),
# so the Chow statistic is the one with 32 = 36 − 4 degrees of freedom,
# which `sp.chow_test` and `test d yd` give. Both are reproduced. The
# time plots and `dis 44^(1/4)` (the rule of thumb for the Newey-West lag,
# again for 44 years) are skipped.

# %%
c = read_data("consumption").sort_values("year").reset_index(drop=True)
sec9_9_pooled = sp.regress("c ~ y", data=c)
sec9_9_before = sp.regress("c ~ y", data=c[c.year < 1992])
sec9_9_after = sp.regress("c ~ y", data=c[c.year >= 1992])
ssr, ssr1, ssr2 = ((m.residuals() ** 2).sum() for m in (sec9_9_pooled, sec9_9_before, sec9_9_after))
sec9_9_ssr = scalars(ssr=ssr, ssr1=ssr1, ssr2=ssr2)
sec9_9_chow = ((ssr - ssr1 - ssr2) / 2) / ((ssr1 + ssr2) / 40)  # the book's formula
chow = sp.chow_test(c, "c", ["y"], break_point=1992, time="year")
sec9_9_chow32 = chow["statistic"]
c["d"] = (c.year > 1991).astype(float)
c["yd"] = f32(c.y * c.d)
sec9_9_dummies = sp.regress("c ~ y + d + yd", data=c)
t = sp.test(sec9_9_dummies, "d yd")
sec9_9_dummies_test = scalars(F=t["statistic"], df=t["df"][0], df_r=t["df"][1])
w = sp.estat(sec9_9_pooled, "white", print_results=False)
sec9_9_white = scalars(chi2=w["statistic"], df=w["df"])
bg = sp.estat(sec9_9_pooled, "bgodfrey", lags=1, print_results=False)
sec9_9_bg = scalars(chi2=bg["statistic"], df=bg["df"])
sec9_9_newey = sp.regress("c ~ y + d + yd", data=c, robust="newey", hac_lags=3)
t = sp.test(sec9_9_newey, "d yd")
sec9_9_newey_test = scalars(F=t["statistic"], df=t["df"][0], df_r=t["df"][1])
print(f"Chow: book formula {sec9_9_chow:.3f}; F({chow['df1']}, {chow['df2']}) = {sec9_9_chow32:.3f}; "
      f"Newey-West Wald F = {sec9_9_newey_test.params['F']:.2f}")

# %% [markdown]
# ## 9.10 Interpolating missing values
#
# ```stata
# gen y1=y
# replace y1=. if year==1980 | year==1990 | year==2000 | year==2010
# ipolate y1 year,gen(y2)
# gen lny1=log(y1)
# ipolate lny1 year,gen(lny3)
# gen y3=exp(lny3)
# ```
#
# StatsPAI has no `ipolate`; `np.interp` interpolates linearly in `year`.
# `ipolate` stores a double, `gen` a float.

# %%
c = read_data("consumption").sort_values("year").reset_index(drop=True)
gap = c.year.isin([1980, 1990, 2000, 2010])
c["y1"] = c.y.where(~gap)
c["y2"] = np.interp(c.year, c.year[~gap], c.y1[~gap])
c["lny1"] = f32(np.log(c.y1))
c["lny3"] = np.interp(c.year, c.year[~gap], c.lny1[~gap])
c["y3"] = f32(np.exp(c.lny3))
print(c.loc[gap, ["year", "y", "y2", "y3"]])
sec9_10_ipolate = scalars(**{f"{v}_{int(yr)}": c.loc[c.year == yr, v].iloc[0]
                             for yr in (1980, 1990, 2000, 2010) for v in ("y2", "y3")})

# %%
PARITY_NOTES = {
    "sec9_5_expr2_reset_rhs": (
        "Stata quirk: with rhs, estat ovtest rescales expr and expr2 to [0, 1], so the square of expr is "
        "expr2 itself; the auxiliary regression lists the powers first and drops expr2, and then tests "
        "the square of expr with the other powers, F(11, 741) = 1.731, whose null hypothesis also "
        "removes expr2 from the model. StatsPAI drops the redundant power and tests the 10 others "
        "against the model as fitted, F(10, 741) = 1.272 (reproduced with numpy)."),
}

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
# # Chapter 5 — Estimating Selection Models
#
# Adams, *Learning Microeconometrics with R*, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `optim(..., fn = f_tobit)` | `sp.tobit(df, formula=..., ll=0)` | `tobit y x, ll(0)` |
# | `optim(..., fn = f_heckman)` | `sp.heckman(..., method="ml")` | `heckman y x, select(s = z)` |
# | `glm(y > 0 ~ x, binomial(link = "probit"))` | `sp.probit` | `probit` |
# | `glm(y ~ x)` (Gaussian: a linear probability model) | `sp.regress` | `regress` |
#
# **The book's Heckman model is not the standard one.** `f_heckman` fixes
# the outcome error's standard deviation at 1 and keeps the correlation in
# (0, 1), and the data are normalised to unit variance to make that
# plausible. StatsPAI and Stata estimate the standard model (σ and ρ free),
# so the numbers here are the standard Heckman ML estimates, not the book's
# restricted ones. For the returns to college the book also passes only the
# college (or only the non-college) rows to `f_heckman`, so no observation
# is censored and the selection equation is not identified; here the
# selection equation uses the whole sample, as Heckman's model requires.
#
# Original code for this chapter:
# [`LMMwR.R`, lines 1081–1349](original/LMMwR.R#L1081-L1349)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from adm_data import read, sim
from admfit import Fit, q7, scalars

rng = np.random.default_rng(50505)


def heck(res, x, z):
    """Outcome and selection equations of an ML Heckman fit, Stata's term names."""
    out = Fit(res.params[x + ["Intercept"]], res.std_errors[x + ["Intercept"]])
    sel_terms = [f"select:{v}" for v in z + ["Intercept"]]
    sel = Fit(res.params[sel_terms].set_axis(z + ["Intercept"]), res.std_errors[sel_terms].set_axis(z + ["Intercept"]))
    aux = scalars(rho_ml=res.params["rho"], sig_ml=res.params["sigma"])
    return out, sel, aux


def r_and(a, b):
    """R's three-valued `a & b`: FALSE if either is FALSE, else NA if either is NA."""
    out = pd.Series(np.where(a.isna() | b.isna(), np.nan, (a == 1) & (b == 1)), index=a.index)
    out[(a == 0) | (b == 0)] = 0.0
    return out


def r_gt(s, v):
    return (s > v).astype(float).where(s.notna())


# %% [markdown]
# ## 5.2 Censored data — simulation and Tobit
#
# R: `ystar = 2 - 3*x + u`, `y = max(ystar, 0)`, `N = 500`. OLS on all
# data, OLS on `x < 0.6`, a probit of `y > 0`, and the Tobit by ML.

# %%
N = 500
d = sim("ch05_tobit", pd.DataFrame({"x": rng.uniform(size=N), "u": rng.normal(size=N)}))
d["y"] = np.maximum(2 - 3 * d.x + d.u, 0)
d["pos"] = (d.y > 0).astype(float)
sec5_2_lm1 = sp.regress("y ~ x", data=d)
sec5_2_lm2 = sp.regress("y ~ x", data=d[d.x < 0.6])
sec5_2_probit = sp.probit("pos ~ x", data=d)
sec5_2_tobit = sp.tobit(d, formula="y ~ x", ll=0)
sec5_2_tobit_sigma = scalars(sig_ml=sec5_2_tobit.model_info["sigma"])
print(sec5_2_tobit.summary())

# %% [markdown]
# ## 5.3 Censoring due to minimum wages — NLSY97
#
# R: the 2010 hourly wage (income over hours), dropping the top 10%
# (R's type-7 90th percentile); log wage set to 0 at or below the federal
# minimum of \$7.25; education, potential experience and its square over
# 100, female and Black. OLS, a probit of a wage above the minimum, and the
# Tobit.

# %%
x = read("NLSY97_min.csv")
hours, inc = x["CVC_HOURS_WK_YR_ALL.10"], x["YINC-1700"]
x["wage"] = (inc / hours).where((hours > 0) & (inc > 0))
x["wage"] = x.wage.where(x.wage < q7(x.wage.dropna(), 0.9))
x["lwage"] = np.where(x.wage > 7.25, np.log(x.wage.where(x.wage > 7.25)), 0.0)
x.loc[x.wage.isna(), "lwage"] = np.nan
ed = x.CV_HGC_EVER_EDT
x["ed"] = ed.where((ed > 0) & (ed < 25))
x["exp"] = 2010 - x["KEY!BDATE_Y"] - x.ed - 6
x["exp2"] = x.exp ** 2 / 100
x["female"] = (x["KEY!SEX"] == 2).astype(float)
x["black"] = (x["KEY!RACE_ETHNICITY"] == 1).astype(float)
x1 = x.dropna(subset=["lwage", "wage", "ed", "exp", "black", "female"]).copy()
x1["pos"] = (x1.lwage > 0).astype(float)

f = "ed + exp + exp2 + female + black"
sec5_3_lm1 = sp.regress(f"lwage ~ {f}", data=x1)
sec5_3_probit = sp.probit(f"pos ~ {f}", data=x1)
sec5_3_tobit = sp.tobit(x1, formula=f"lwage ~ {f}", ll=0)
sec5_3_tobit_sigma = scalars(sig_ml=sec5_3_tobit.model_info["sigma"])
res_tab = pd.DataFrame({"OLS Est": sec5_3_lm1.params.values, "Probit Est": sec5_3_probit.params.values,
                        "Tobit Est": sec5_3_tobit.params.drop("sigma", errors="ignore").values[:6]},
                       index=["intercept", "ed", "exp", "exp sq", "female", "black"])
print(res_tab)

# %% [markdown]
# ## 5.4 Selected data — simulation and the Heckman model
#
# R: `N = 100`; the wage `6 - 3*x + u_2` is seen only when
# `4 - 5*z + u_1 > 0`, with `corr(u_1, u_2) = 0.5`; otherwise `y = 0`.
# OLS on everyone, OLS on `z < 0.6`, the selection probit, and the Heckman
# selection model by ML.

# %%
n = 100
s = sim("ch05_heck", pd.DataFrame(np.column_stack([rng.uniform(size=n), rng.uniform(size=n),
                                                   rng.multivariate_normal([0, 0], [[1, .5], [.5, 1]], n)]),
                                  columns=["x", "z", "u1", "u2"]))
s["sel"] = (4 - 5 * s.z + s.u1 > 0).astype(float)
s["y"] = np.where(s.sel == 1, 6 - 3 * s.x + s.u2, 0.0)
sec5_4_lm1 = sp.regress("y ~ x", data=s)
sec5_4_lm2 = sp.regress("y ~ x", data=s[s.z < 0.6])
sec5_4_probit = sp.probit("sel ~ z", data=s)
s["yo"] = s.y.where(s.sel == 1)
h = sp.heckman(s, y="yo", x=["x"], select="sel", z=["z"], method="ml")
sec5_4_heckman, sec5_4_heckman_select, sec5_4_heckman_aux = heck(h, ["x"], ["z"])
print(h.summary())

# %% [markdown]
# ## 5.5 The gender wage gap — NLSY97, 2007
#
# R: log hourly wage of full-time workers (over 1,750 hours a year), 0 for
# everyone else; age, Black, college degree, South, MSA, married, children.
# R's `&` is three-valued, so `lwage > 0 & fulltime` is FALSE (not NA) when
# either side is FALSE; `r_and` keeps that.

# %%
g = read("NLSY97_gender_book.csv")
hrs = g["CVC_HOURS_WK_YR_ALL.07_XRND"]
g["wage"] = np.where(hrs > 0, g["YINC-1700_2007"] / hrs.where(hrs > 0), 0.0)
g.loc[hrs.isna() | ((hrs > 0) & g["YINC-1700_2007"].isna()), "wage"] = np.nan
g["lwage"] = np.where(g.wage > 1, np.log(g.wage.where(g.wage > 1)), 0.0)
g.loc[g.wage.isna(), "lwage"] = np.nan
g["fulltime"] = r_gt(hrs, 1750)
ft = r_and(r_gt(g.lwage, 0), g.fulltime)
g["lftwage"] = np.where(ft == 1, g.lwage, 0.0)
g.loc[ft.isna(), "lftwage"] = np.nan
g["female"] = (g.KEY_SEX_1997 == 2).astype(float)
g["black"] = (g.KEY_RACE_ETHNICITY_1997 == 1).astype(float)
g["age"] = 2007 - g.KEY_BDATE_Y_1997
g["age2"] = g.age ** 2
g["college"] = (g.CV_HIGHEST_DEGREE_0708_2007 >= 3).astype(float).where(g.CV_HIGHEST_DEGREE_0708_2007.notna())
g["south"] = (g.CV_CENSUS_REGION_2007 == 3).astype(float).where(g.CV_CENSUS_REGION_2007.notna())
g["urban"] = (g["CV_URBAN-RURAL_2007"] == 1).astype(float).where(g["CV_URBAN-RURAL_2007"].notna())
g["msa"] = ((g.CV_MSA_2007 > 1) & (g.CV_MSA_2007 < 5)).astype(float).where(g.CV_MSA_2007.notna())
g["married"] = (g.CV_MARSTAT_COLLAPSED_2007 == 2).astype(float).where(g.CV_MARSTAT_COLLAPSED_2007.notna())
g["children"] = r_gt(g.CV_BIO_CHILD_HH_2007, 0)
g1 = g.dropna(subset=["black", "lftwage", "age", "msa", "urban", "south", "college", "female",
                      "married", "children"]).copy()
g1["works"] = (g1.lftwage > 0).astype(float)
g1_f, g1_m = g1[g1.female == 1], g1[g1.female == 0]

xw = "age + age2 + black + college + south + msa"
sec5_5_lm1 = sp.regress(f"lftwage ~ {xw}", data=g1_m)
sec5_5_lm2 = sp.regress(f"lftwage ~ {xw}", data=g1_f)
sec5_5_lm3 = sp.regress(f"lftwage ~ female + {xw}", data=g1)
print(pd.DataFrame({"men": sec5_5_lm1.params, "women": sec5_5_lm2.params, "all": sec5_5_lm3.params}))

# %% [markdown]
# ### Choosing to work
#
# R: `glm(lftwage > 0 ~ ...)` with the default Gaussian family — linear
# probability models for women.

# %%
sec5_5_glm1 = sp.regress("works ~ college", data=g1_f)
sec5_5_glm2 = sp.regress("works ~ college + south", data=g1_f)
sec5_5_glm3 = sp.regress("works ~ college + south + married + children", data=g1_f)
print(sec5_5_glm3.params)

# %% [markdown]
# ### Heckman estimates of the gender gap
#
# R: the full-time log wage standardised over the whole sample (0 kept for
# non-workers), the wage equation for women with the regressors above and
# the work equation with college, South, married and children.

# %%
g1["lftwage_norm3"] = np.where(g1.lftwage == 0, 0.0, (g1.lftwage - g1.lftwage.mean()) / g1.lftwage.std())
hf = g1[g1.female == 1].copy()
hf["yo"] = hf.lftwage_norm3.where(hf.works == 1)
XW = ["age", "age2", "black", "college", "south", "msa"]
ZW = ["college", "south", "married", "children"]
h = sp.heckman(hf, y="yo", x=XW, select="works", z=ZW, method="ml")
sec5_5_heckman, sec5_5_heckman_select, sec5_5_heckman_aux = heck(h, XW, ZW)
print(h.summary())

# %% [markdown]
# ## 5.6 Back to school returns — NLSM
#
# R: the standardised 1976 log wage; college is more than 12 years of
# schooling. Wage regressions for college and non-college men; probits of
# college on growing up near a four-year college, living with both parents
# at 14, race, urban and region in 1966.

# %%
n1 = read("nls.csv", na_values=".")
n1 = n1[n1.lwage76.notna()].copy()
n1["lwage76_norm"] = (n1.lwage76 - n1.lwage76.mean()) / n1.lwage76.std()
n1["exp"] = n1.age76 - n1.ed76 - 6
n1["exp2"] = n1.exp ** 2 / 100
n1["college"] = (n1.ed76 > 12).astype(float)
n1["nocollege"] = 1 - n1.college

XS = ["exp", "exp2", "black", "reg76r", "smsa76r"]
regs = [f"reg66{k}" for k in range(2, 10)]
ZS = ["nearc4", "momdad14", "black", "smsa66r"] + regs
sec5_6_lm1c = sp.regress("lwage76_norm ~ " + " + ".join(XS), data=n1[n1.college == 1])
sec5_6_lm1nc = sp.regress("lwage76_norm ~ " + " + ".join(XS), data=n1[n1.college == 0])
sec5_6_glm1 = sp.probit("college ~ nearc4", data=n1)
sec5_6_glm2 = sp.probit("college ~ nearc4 + momdad14", data=n1)
sec5_6_glm3 = sp.probit("college ~ nearc4 + momdad14 + black + smsa66r", data=n1)
sec5_6_glm4 = sp.probit("college ~ " + " + ".join(ZS), data=n1)
print(sec5_6_glm4.params)

# %% [markdown]
# ### Heckman estimates of returns to schooling
#
# The wage equation for college men, selected on going to college, and for
# non-college men, selected on not going (the book negates the wage and the
# selection coefficients instead, which flips the signs of β and ρ). The
# average effect of college per year of college (four years) is
# `mean(X (β_college − β_no college))/4`, the book's
# `mean(coll_y - nocoll_y)/4` without its simulated errors.

# %%
n1["yc"] = n1.lwage76_norm.where(n1.college == 1)
n1["ync"] = n1.lwage76_norm.where(n1.college == 0)
hc = sp.heckman(n1, y="yc", x=XS, select="college", z=ZS, method="ml")
hn = sp.heckman(n1, y="ync", x=XS, select="nocollege", z=ZS, method="ml")
sec5_6_heckman_c, sec5_6_heckman_c_select, sec5_6_heckman_c_aux = heck(hc, XS, ZS)
sec5_6_heckman_nc, sec5_6_heckman_nc_select, sec5_6_heckman_nc_aux = heck(hn, XS, ZS)
X1 = np.column_stack([n1[XS].to_numpy(), np.ones(len(n1))])
diff = X1 @ (sec5_6_heckman_c.params.to_numpy() - sec5_6_heckman_nc.params.to_numpy())
sec5_6_effect = scalars(per_year=diff.mean() / 4)
print(pd.DataFrame({"college": sec5_6_heckman_c.params, "no college": sec5_6_heckman_nc.params}))
print(sec5_6_effect.params)

# %%
PARITY_NOTES = {
    k: "Stata settings: heckman with nrtolerance(1e-12) ltolerance(1e-14). rho is weakly identified (se 0.39), and the "
       "default command stops at rho = 0.0707539 instead of 0.0707677, which moves the coefficients by up to 1e-5"
    for k in ("sec5_5_heckman", "sec5_5_heckman_select", "sec5_5_heckman_aux")
}

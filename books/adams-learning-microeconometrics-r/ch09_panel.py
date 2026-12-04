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
# # Chapter 9 — Panel Data
#
# Adams, *Learning Microeconometrics with R*, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch09.do`](stata/ch09.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `lm(diffy ~ diffx)` | `sp.regress` | `regress` |
# | `f_did` (2×2 table of means) | pandas | `summarize` |
# | `f_fe`: `lm(y ~ treat + as.factor(t) + as.factor(c))` | `sp.regress("y ~ treat + C(t) + C(c)")` | `regress y treat i.t i.c` |
#
# R stores a panel as a T × N matrix and `as.vector` stacks it person by
# person; here the panel is a long data frame with `id` and `t`. For the
# two-way fixed-effects fits only the treatment coefficient is compared
# (the book reports only it); the fits with time dummies only are compared
# in full.
#
# Original code for this chapter:
# [`LMMwR.R`, lines 1993–2224](original/LMMwR.R#L1993-L2224)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from adm_data import path, read, sim
from admfit import Fit, scalars

rng = np.random.default_rng(90909)


def keep(fit, terms):
    return Fit(fit.params[terms], fit.std_errors[terms], int(fit.data_info["nobs"]))


def f_did(y1, y2, treat):
    """The book's 2x2 difference-in-differences table, as named numbers."""
    t = np.asarray(treat, bool)
    a = dict(t2=y2[t].mean(), t1=y1[t].mean(), c2=y2[~t].mean(), c1=y1[~t].mean())
    return scalars(**a, dt=a["t2"] - a["t1"], dc=a["c2"] - a["c1"], d2=a["t2"] - a["c2"],
                   d1=a["t1"] - a["c1"], did=(a["t2"] - a["t1"]) - (a["c2"] - a["c1"]))


# %% [markdown]
# ## 9.2 First differences — simulation
#
# R: 1,000 people, two periods; `y = -2 + 3x - 4u + e` with an unobserved
# characteristic `u = (5, 6)` that changes over time; regress the change in
# `y` on the change in `x`.

# %%
N = 1000
fd = sim("ch09_fd", pd.DataFrame({"x1": rng.uniform(size=N), "r2": rng.uniform(size=N),
                                  "e1": rng.normal(size=N), "e2": rng.normal(size=N),
                                  "rt": rng.uniform(size=N)}))
x1, x2 = fd.x1, fd.x1 + fd.r2
y1 = -2 + 3 * x1 - 4 * 5 + fd.e1
y2 = -2 + 3 * x2 - 4 * 6 + fd.e2
sec9_2_lm1 = sp.regress("diffy ~ diffx", data=pd.DataFrame({"diffy": y2 - y1, "diffx": x2 - x1}))
print(sec9_2_lm1.params)

# %% [markdown]
# ## 9.3 Difference in differences — simulation
#
# R: half the people are treated, `x2 = x1 + treat`; the 2×2 table of
# means (rows: period 2, period 1, difference; columns: treated, not
# treated, difference).

# %%
treat = fd.rt < 0.5
x2 = x1 + treat
y2 = -2 + 3 * x2 - 4 * 6 + fd.e2
sec9_3_did1 = f_did(y1.to_numpy(), y2.to_numpy(), treat)
print(sec9_3_did1.params)

# %% [markdown]
# ## 9.4 The New Jersey minimum wage — Card and Krueger (1994)
#
# R: full-time plus part-time employment before and after the increase,
# stores with both counts; New Jersey (`STATE == 1`) is treated.

# %%
ck = read("cardkrueger.csv", na_values=".")
ck = ck.assign(Y1=ck.EMPFT + ck.EMPPT, Y2=ck.EMPFT2 + ck.EMPPT2).dropna(subset=["Y1", "Y2"])
sec9_4_did2 = f_did(ck.Y1.to_numpy(), ck.Y2.to_numpy(), ck.STATE == 1)
print(sec9_4_did2.params)

# %% [markdown]
# ## 9.5 Fixed effects — simulation
#
# R: 100 people, 10 periods, person effects `alpha`, period effects
# `gamma`; the treatment (effect 3) is in period 1 only. `lm1` is the
# two-way fixed-effects regression, `lm2` drops the person dummies, `lm3`
# subtracts each person's mean outcome in periods 2–10 first, and `lm5`
# subtracts each person's mean residual from a regression of periods 2–10
# on period dummies (`lm4`).

# %%
N, T = 100, 10
fe = sim("ch09_fe", pd.DataFrame({"alpha": rng.uniform(size=N), "treat": (rng.uniform(size=N) < 0.5) * 1.0}))
gamma = sim("ch09_fe_gamma", pd.DataFrame({"gamma": rng.uniform(size=T)})).gamma.to_numpy()
eps = sim("ch09_fe_eps", pd.DataFrame(rng.normal(size=(T, N)), columns=[f"e{i}" for i in range(1, N + 1)]))
p = pd.DataFrame({"id": np.repeat(np.arange(1, N + 1), T), "t": np.tile(np.arange(1, T + 1), N)})
p["y"] = (np.repeat(fe.alpha.to_numpy(), T) + gamma[p.t - 1] + eps.to_numpy().T.ravel()
          + 3 * np.repeat(fe.treat.to_numpy(), T) * (p.t == 1))
p["treat"] = np.repeat(fe.treat.to_numpy(), T) * (p.t == 1)

sec9_5_lm1 = keep(sp.regress("y ~ treat + C(t) + C(id)", data=p), ["treat"])
sec9_5_lm2 = sp.regress("y ~ treat + C(t)", data=p)
ahat = p[p.t > 1].groupby("id").y.mean()
p["y2"] = p.y - p.id.map(ahat)
sec9_5_lm3 = sp.regress("y2 ~ treat + C(t)", data=p)
lm4 = sp.regress("y ~ C(t)", data=p[p.t > 1])
sec9_5_lm4 = lm4
pre = p[p.t > 1].copy()
pre["res"] = pre.y - pre.groupby("t").y.transform("mean")
p["y3"] = p.y - p.id.map(pre.groupby("id").res.mean())
sec9_5_lm5 = sp.regress("y3 ~ treat + C(t)", data=p)
print(pd.Series({k: v.params["treat"] for k, v in dict(lm1=sec9_5_lm1, lm2=sec9_5_lm2, lm3=sec9_5_lm3,
                                                        lm5=sec9_5_lm5).items()}))

# %% [markdown]
# ## 9.6 The federal minimum wage increase — NLSY97 panel
#
# R: annual hours `Y` and income `W` for 1997–2014 (negative codes are
# missing). People earning under \$7.26 an hour in 2007, or with zero
# income or hours, are treated by the 2008–2010 federal increases
# (periods 11–18). R's `|` is three-valued: TRUE if any part is TRUE, NA if
# the rest is NA.

# %%
x = read("NLSY97Panel.csv")
x.columns = pd.read_csv(path("NLSY97Panel_names.csv"), header=None)[0].tolist()
years = range(1997, 2015)
Y = np.full((18, len(x)), np.nan)
W = np.full((18, len(x)), np.nan)
for i, yr in enumerate(years):
    h, w = f"CVC_HOURS_WK_YR_ALL_{yr % 100:02d}_XRND", f"YINC_1700_{yr}"
    if h in x:
        Y[i] = x[h].where(x[h] >= 0)
    if w in x:
        W[i] = x[w].where(x[w] >= 0)
with np.errstate(divide="ignore", invalid="ignore"):
    rate_07 = W[10] / Y[10]
parts = [np.where(np.isnan(v), np.nan, c) for v, c in
         ((rate_07, rate_07 < 7.26), (W[10], W[10] == 0), (Y[10], Y[10] == 0))]
parts = np.vstack(parts)
treat07 = np.where((parts == 1).any(0), 1.0, np.where(np.isnan(parts).any(0), np.nan, 0.0))
x["treat"] = treat07
print(np.nansum(treat07), np.isnan(treat07).sum())


def long(Ymat, n):
    """The T x n matrix as R's as.vector stacks it, with the treatment in periods 11-18."""
    T_ = Ymat.shape[0]
    d = pd.DataFrame({"id": np.repeat(np.arange(1, n + 1), T_), "t": np.tile(np.arange(1, T_ + 1), n),
                      "y": Ymat[:, :n].T.ravel()})
    d["treat"] = np.where(d.t >= 11, np.repeat(treat07[:n], T_), 0.0)
    return d


# %% [markdown]
# ### Fixed-effects estimators of the minimum wage
#
# R: `lm1`, the two-way fixed-effects regression on the first 600 people;
# `lm2`, all people, subtracting each person's mean hours in 1997–2006;
# `lm4`, subtracting the mean of the 1997–2006 hours less the coefficients
# of a regression on year dummies (the book subtracts the coefficient
# vector itself: the intercept in 1997 and the year contrasts after).

# %%
d600 = long(Y, 600)
sec9_6_lm1 = keep(sp.regress("y ~ treat + C(t) + C(id)", data=d600), ["treat"])
print(sec9_6_lm1.params, sec9_6_lm1.std_errors)

n = Y.shape[1]
with np.errstate(invalid="ignore"):
    alpha_hat = np.nanmean(Y[:10], axis=0)
d = long(Y - alpha_hat, n)
sec9_6_lm2 = sp.regress("y ~ treat + C(t)", data=d)
lm3 = sp.regress("y ~ C(t)", data=long(Y[:10], n))
coef = lm3.params.to_numpy()  # intercept, then the contrasts of periods 2-10
with np.errstate(invalid="ignore"):
    alpha_hat3 = np.nanmean(Y[:10] - coef[:, None], axis=0)
sec9_6_lm4 = sp.regress("y ~ treat + C(t)", data=long(Y - alpha_hat3, n))
print(pd.DataFrame({"lm2": sec9_6_lm2.params, "lm4": sec9_6_lm4.params}).head(3))

# %% [markdown]
# ### Are workers better off?
#
# R: for the treated, the 2010 income less the 2007 wage times the 2010
# hours plus 270 — the change in income net of the hours lost.

# %%
tr = x[x.treat == 1]
a, b = tr.YINC_1700_2007.mean(), tr.CVC_HOURS_WK_YR_ALL_07_XRND.mean()
c = a / b
sec9_6_better = scalars(wage07=c, gain=tr.YINC_1700_2010.mean() - c * (tr.CVC_HOURS_WK_YR_ALL_10_XRND.mean() + 270))
print(sec9_6_better.params)

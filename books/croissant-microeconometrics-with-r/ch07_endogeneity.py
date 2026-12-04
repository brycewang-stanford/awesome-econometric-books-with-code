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
# # Chapter 7 — Endogeneity
#
# Croissant, *Microeconometrics with R* (2025), Chapter 7, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `lm()` | `sp.regress` | `regress` |
# | `ivreg::ivreg()` and its diagnostics | `sp.ivreg` | `ivregress 2sls`, `estat firststage/endogenous/overid` |
# | two-step GMM by hand | numpy | Mata |
# | `systemfit(method = "3SLS")` | `sp.three_sls` | `reg3` |
# | `plm()` within, `pFtest()`, `phtest()` | `sp.panel(method="fe")`, `.f_test_effects()`, `sp.hausman` | `xtreg, fe`, `hausman` |
#
# Not compared: the Monte Carlo study of §7.2 (10,000 samples; one
# sample is drawn once with NumPy and both programs estimate on it), the
# Vietnam-draft Wald estimates of §7.3.3 (grouped-data arithmetic with
# no estimator), and `fixef()` listings. `poly(experience, 2)` is
# replaced by the raw square (same fit and `educ` coefficient).
#
# Original code for this chapter:
# [`endogeneity.qmd`](original/chapters/endogeneity.qmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mx_data import read_data, sim
from mxfit import Fit, scalars, resid, fitted, vc

# %% [markdown]
# ## 7.1 Sources of endogeneity
#
# Omitted ability in the wage equation (`sibling_educ`), and the
# simultaneity of supply and demand on the loan market: the two
# structural equations by OLS, the two reduced-form equations, and the
# price coefficients recovered by indirect least squares.

# %%
sib = read_data("sibling_educ")
sib["experience"] = sib.experience / 52
sib["exp2"] = sib.experience**2
sib["lwage"] = np.log(sib.wage)
sec7_1_wage = sp.regress("lwage ~ educ + experience + exp2", data=sib)
sec7_1_wage_ability = sp.regress("lwage ~ educ + experience + exp2 + ability", data=sib)
sec7_1_cor = scalars(cor=np.corrcoef(sib.educ, sib.ability)[0, 1])

loan = read_data("loan_market")
loan = pd.DataFrame({"q": np.log(loan.loans), "p": loan.prime_rate, "d": loan.aaa_rate, "s": loan.treas_rate})
sec7_1_ols_d = sp.regress("q ~ p + d", data=loan)
sec7_1_ols_s = sp.regress("q ~ p + s", data=loan)
ols_q = sp.regress("q ~ d + s", data=loan)
ols_p = sp.regress("p ~ d + s", data=loan)
sec7_1_ols_q, sec7_1_ols_p = ols_q, ols_p
sec7_1_ils = scalars(d=ols_q.params["d"] / ols_p.params["d"], s=ols_q.params["s"] / ols_p.params["s"])
sec7_1_ils.params

# %% [markdown]
# ## 7.2 The instrumental variable estimator
#
# One sample of 100 observations: $x$ correlated with the error (0.5) and
# with the instrument $w$ (0.2). OLS, the infeasible IV estimator that
# uses $E(x|w)$, and the IV estimator that uses the fitted values of $x$
# on $w$.

# %%
d = sim("sim_iv")
d["xh"] = fitted(sp.regress("x ~ w", data=d))
sec7_2_sim = scalars(ols=sp.regress("y ~ x", data=d).params["x"],
                     ivo=sp.regress("y ~ Exw", data=d).params["Exw"],
                     iv=sp.regress("y ~ xh", data=d).params["xh"])
sec7_2_sim.params

# %% [markdown]
# Railroads and racial segregation (`tracks_side`): poverty of the black
# population on segregation, the first stage on the railroad division
# index, its $F$ and $R^2$, the second stage on the fitted values, the
# reduced form, the Wald ratio and the IV estimator.

# %%
tr = read_data("tracks_side")
sec7_2_lm_yx = sp.regress("povb ~ segregation", data=tr)
lm_xw = sp.regress("segregation ~ raildiv", data=tr)
sec7_2_lm_xw = lm_xw
sec7_2_first = scalars(cor=np.corrcoef(tr.segregation, tr.raildiv)[0, 1],
                       F=lm_xw.diagnostics["F-statistic"], r2=lm_xw.r2)
tr["hseg"] = fitted(lm_xw)
sec7_2_lm_yhx = sp.regress("povb ~ hseg", data=tr)
lm_yw = sp.regress("povb ~ raildiv", data=tr)
sec7_2_lm_yw = lm_yw
sec7_2_wald = scalars(ratio=lm_yw.params["raildiv"] / lm_xw.params["raildiv"])
sec7_2_iv = sp.ivreg("povb ~ (segregation ~ raildiv)", data=tr)
sec7_2_iv.params

# %% [markdown]
# ## 7.3 Several instruments: the slave trade and African development
#
# Nunn's data (`necountries::slave_trade`), colonizers with fewer than
# three countries lumped into `Other` (reference `uk`). OLS, the first
# stage on the four distances, the second stage by hand, the two-step
# GMM estimator with the book's weighting matrix (built from the
# residuals of that second-stage regression), and 2SLS with its
# diagnostics.

# %%
sl = read_data("necountries::slave_trade")
sl["lgdp"] = np.log(sl.gdp)
sl["lsl"] = np.log(sl.slavesarea)
col = sl.colony.astype(str).where(sl.colony.isin(["uk", "france", "portugal", "belgium"]), "Other")
dums = ["c_france", "c_portugal", "c_belgium", "c_Other"]
for c in ("france", "portugal", "belgium", "Other"):
    sl["c_" + c] = (col == c).astype(float)
cols = " + ".join(dums)
sec7_3_ols = sp.regress(f"lgdp ~ lsl + {cols}", data=sl)
first = sp.regress(f"lsl ~ {cols} + atlantic + indian + redsea + sahara", data=sl)
sec7_3_first = first
sec7_3_first_r2 = scalars(r2=first.r2)
sl["hlsl"] = fitted(first)
second = sp.regress("lgdp ~ hlsl", data=sl)
sec7_3_second = second

W = np.column_stack([np.ones(len(sl)), sl[dums], sl[["redsea", "atlantic", "sahara", "indian"]]])
Z = np.column_stack([np.ones(len(sl)), sl.lsl, sl[dums]])
y = sl.lgdp.to_numpy()
ZPW = Z.T @ W


def gmm(u):
    S = (W * np.abs(u)[:, None]).T @ (W * np.abs(u)[:, None])
    A = ZPW @ np.linalg.solve(S, ZPW.T)
    V = np.linalg.inv(A)
    return V @ (ZPW @ np.linalg.solve(S, W.T @ y)), V


b1, V1 = gmm(resid(second))
_, V2 = gmm(y - Z @ b1)
sec7_3_gmm = scalars(coef=b1[1], sd1=np.sqrt(V1[1, 1]), sd2=np.sqrt(V2[1, 1]))
iv = sp.ivreg(f"lgdp ~ {cols} + (lsl ~ atlantic + indian + redsea + sahara)", data=sl)
sec7_3_iv = iv
dg = iv.diagnostics
sec7_3_iv_diag = scalars(weak=dg["First-stage F (lsl)"], wu_hausman=dg["Hausman F-stat"], sargan=dg["Sargan statistic"])
print(iv.summary())

# %% [markdown]
# ## 7.3.4 Three-stage least squares: the watermelon market
#
# Suits' model (`watermelon`): a crop equation, a supply equation and a
# demand equation, with nine instruments; 1930 and 1951 dropped after
# the lags are built.

# %%
wm = read_data("watermelon").sort_values("year")
wm = wm.assign(yn=wm.y - wm.n, hn=wm.h - wm.n, pw=wm.p - wm.w, lp=wm.p.shift(), lpc=wm.pc.shift(),
               lpv=wm.pv.shift())
wm = wm[~wm.year.isin([1930, 1951])].reset_index(drop=True)
inst = ["w", "n", "yn", "lp", "pf", "d1", "d2", "lpc", "lpv"]
sec7_3_3sls = sp.three_sls({"crop": ("q", ["lp", "lpc", "lpv", "d1", "d2"], []),
                            "supply": ("h", [], ["pw", "q"]),
                            "demand": ("p", ["yn", "pf"], ["hn"])}, data=wm, instruments=inst)
print(sec7_3_3sls.summary())

# %% [markdown]
# ## 7.4 Fixed effects
#
# Twins' earnings: pooled OLS, the least-squares dummy-variable model,
# the within regression by hand and the first-difference regression.

# %%
twins = read_data("twins")
twins["lnearn"] = np.log(twins.earning)
twins["age2"] = twins.age**2 / 100
sec7_4_twins_ols = sp.regress("lnearn ~ educ + age + age2", data=twins)
sec7_4_lsdv = sp.panel(twins, "lnearn ~ educ", entity="family", time="twin", method="fe")
g = twins.groupby("family")
wd = pd.DataFrame({"learning": twins.lnearn - g.lnearn.transform("mean"), "educ": twins.educ - g.educ.transform("mean")})
sec7_4_within = sp.regress("learning ~ educ - 1", data=wd)
tw = twins.sort_values(["family", "twin"])
fd = tw.groupby("family")[["lnearn", "educ"]].diff().dropna()
sec7_4_fd = sp.regress("lnearn ~ educ - 1", data=fd)
sec7_4_fd.params

# %% [markdown]
# Tobin's q: the within estimator, the $F$ test of individual effects and
# the Hausman test against the random-effects model.

# %%
q = read_data("tobinq")
qw = sp.panel(q, "ikn ~ qn", entity="cusip", time="year", method="fe")
qr = sp.panel(q, "ikn ~ qn", entity="cusip", time="year", method="re")
sec7_4_qw = qw
sec7_4_tests = scalars(pFtest=qw.f_test_effects()["statistic"], phtest=sp.hausman(qw, qr)["statistic"])
sec7_4_tests.params

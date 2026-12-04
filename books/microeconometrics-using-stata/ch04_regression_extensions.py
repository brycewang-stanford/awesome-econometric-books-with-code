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
# # Chapter 4 — Linear Regression Extensions
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 4,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch04.do`](stata/ch04.do) runs the authors'
# `mus204regext.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Predictive margins are `sp.margins_at` (with `at={}` for the overall mean
# prediction, `subset=` for `margins if`, `contrast="first"` for the
# difference against the first level); marginal effects are `sp.margins`
# (`method="mem"` for `atmeans`). `sp.margins` has no `eyex()`/`dyex()`:
# elasticities are written out for `sp.nlcom` and `sp.lincom`. The authors'
# `rego` (a Shapley decomposition of R²) has no StatsPAI counterpart and is
# not reproduced.
#
# Original code for this chapter:
# [`mus204regext.do`](original/mus204regext.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mus_data import read_data, sim_csv
from musfit import Fit, average_expr, lc, mg, nl, summ

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)   # Stata's float storage
x = "suppins + phylim + actlim + totchr + age + female + income"
meps = read_data("mus203mepsmedexp")

# %% [markdown]
# ## 4.2 — Prediction in levels and retransformation from logs
#
# The prediction exp(xb) from a log model is biased downwards; the normal
# correction multiplies by exp(s²/2), Duan's smearing estimator by the mean
# of exp(residual).

# %%
pos = meps[meps.totexp > 0].copy()
sec4_2_levels = sp.regress(f"totexp ~ {x}", data=pos, robust="hc1")
lev = sp.regress(f"ltotexp ~ {x}", data=pos, robust="hc1")
lyhat = f32(lev.predict())
s2 = float((np.asarray(lev.residuals()) ** 2).sum() / (lev.nobs - 8))
uhat = f32(lev.residuals())
pred = pd.DataFrame({"totexp": pos.totexp.to_numpy(), "yhatwrong": f32(np.exp(lyhat)),
                     "yhatnormal": f32(np.exp(lyhat) * np.exp(0.5 * s2)),
                     "yhatduan": f32(f32(np.exp(uhat)).mean() * np.exp(lyhat)),
                     "yhatlevels": f32(sec4_2_levels.predict())})
sec4_2_pred = summ(pred, list(pred))
print(pred.mean().round(1))

# %% [markdown]
# ## 4.3 — Treatment effects by prediction; regression adjustment
#
# ```stata
# margins, dydx(suppins)
# regress totexp phylim ... if suppins==0      // and suppins==1, then predict both
# predict yhatstdp, stdp
# predict yhatstdf, stdf
# ```

# %%
m43 = sp.regress(f"totexp ~ {x}", data=pos, robust="hc1")
sec4_3_me = mg(sp.margins(m43, pos, variables=["suppins"]))
xr = "phylim + actlim + totchr + age + female + income"
m0 = sp.regress(f"totexp ~ {xr}", data=pos[pos.suppins == 0])
m1 = sp.regress(f"totexp ~ {xr}", data=pos[pos.suppins == 1])
sec4_3_ra = float((f32(m1.predict(pos)) - f32(m0.predict(pos))).mean())
ols = sp.regress(f"totexp ~ {x}", data=pos)
im = sp.influence_measures(ols)
sec4_3_se = summ(pd.DataFrame({"yhatstdp": f32(im.stdp), "yhatstdf": f32(im.stdf)}), ["yhatstdp", "yhatstdf"])
print(f"effect of supplementary insurance: OLS {m43.params['suppins']:.1f}, regression adjustment {sec4_3_ra:.1f}")

# %% [markdown]
# ## 4.4 — In-sample and out-of-sample prediction (simulated)
#
# y = 1 + x + u for 100 observations (draws from `mus_data.sim_csv`); the
# model is fitted to the first 90 and predicts the last 10. With an omitted
# regressor z, the out-of-sample forecast errors are much larger.

# %%
sim = pd.read_csv(sim_csv("ch04_predict", 100, {"u": "normal", "x": "normal", "z": "normal"}, 10102))
sim["u"], sim["x"] = f32(3 * sim.u), f32(10 + 4 * sim.x)
sim["y"] = f32(1 + sim.x + sim.u)
sim["z"] = f32(10 + 4 * sim.z)
sim["ynew"] = f32(1 + sim.x + sim.z + sim.u)
first, last = sim.iloc[:90], sim.iloc[90:].copy()
last["yhatos"] = f32(sp.regress("y ~ x", data=first).predict(last))
last["yhatis"] = f32(sp.regress("y ~ x", data=sim).predict(last))
last["ferroros"] = f32(last.y - last.yhatos)
last["ynewhatos"] = f32(sp.regress("ynew ~ x", data=first).predict(last))
last["ynewhatis"] = f32(sp.regress("ynew ~ x", data=sim).predict(last))
last["ferrornewos"] = f32(last.ynew - last.ynewhatos)
cols = ["y", "yhatis", "yhatos", "ferroros", "ynew", "ynewhatis", "ynewhatos", "ferrornewos"]
sec4_4_pred = summ(last, cols)
print(last[cols].describe().loc[["mean", "std"]].round(3))

# %% [markdown]
# ## 4.5 — Predictive margins
#
# ```stata
# regress totexp i.suppins i.phylim i.actlim c.totchr c.age##c.age i.female##c.income, vce(robust)
# margins
# margins female
# margins female, atmeans
# margins, at(age=(65(10)85))
# margins, at(age=(65(5)90)) over(female)
# margins female, pwcompare
# ```

# %%
fm = f"totexp ~ {x} + I(age**2) + female:income"
sec4_5 = sp.regress(fm, data=meps, robust="hc1")
print(sec4_5.summary())
sec4_5_mean = mg(sp.margins_at(sec4_5, meps, at={}))
sec4_5_female = mg(sp.margins_at(sec4_5, meps, at={"female": [0, 1]}))
means = {v: [float(meps[v].mean())] for v in ["suppins", "phylim", "actlim", "totchr", "age", "income"]}
sec4_5_female_atmeans = mg(sp.margins_at(sec4_5, meps, at={**means, "female": [0, 1]}))
point = {"suppins": [1], "phylim": [1], "actlim": [1], "totchr": [2], "age": [70], "income": [50]}
sec4_5_female_at = mg(sp.margins_at(sec4_5, meps, at={**point, "female": [0, 1]}))
sec4_5_age = mg(sp.margins_at(sec4_5, meps, at={"age": [65, 75, 85]}))
for f in (0, 1):
    globals()[f"sec4_5_age_f{f}"] = mg(sp.margins_at(sec4_5, meps, at={"age": list(range(65, 91, 5))},
                                                     subset=f"female == {f}"))
sec4_5_income = mg(sp.margins_at(sec4_5, meps, at={"income": [10, 20, 30]}))
pw = sp.margins_at(sec4_5, meps, at={"female": [0, 1]}, contrast="first")
pw = pw.iloc[-1]
sec4_5_pw, sec4_5_pw_se = float(pw.iloc[[i for i, c in enumerate(pw.index) if c in ("contrast", "margin", "estimate")][0]]), float(pw["se"])
print(f"women minus men, predictive margins: {sec4_5_pw:.1f} (se {sec4_5_pw_se:.1f})")

# %% [markdown]
# ## 4.6 — Marginal effects and elasticities
#
# ```stata
# margins, dydx(*)
# margins, dydx(*) atmeans
# margins, dydx(*) at(suppins=1 phylim=1 actlim=1 totchr=2 age=70 female=1 income=20)
# margins, eyex(income)
# margins, dyex(totchr age income) at(...)
# ```

# %%
v7 = ["suppins", "phylim", "actlim", "totchr", "age", "female", "income"]
sec4_6_ame = mg(sp.margins(sec4_5, meps, variables=v7))
b = sec4_5.params
me = pd.DataFrame({"meage": f32(b["age"] + 2 * b["I(age ** 2)"] * meps.age),
                   "mefemale": f32(b["female"] + b["female:income"] * meps.income),
                   "meincome": f32(b["income"] + b["female:income"] * meps.female)})
sec4_6_me = summ(me, list(me))
sec4_6_mem = mg(sp.margins(sec4_5, meps, variables=v7, method="mem"))
at20 = {"suppins": 1, "phylim": 1, "actlim": 1, "totchr": 2, "age": 70, "female": 1, "income": 20}
sec4_6_mer = mg(sp.margins(sec4_5, meps, variables=v7, at=at20))

# elasticities: (dy/dincome) * income / yhat, with yhat a function of the coefficients
def xb_expr(r: dict) -> str:
    g = {k: repr(float(v)) for k, v in r.items()}
    return (f"(_cons + suppins*{g['suppins']} + phylim*{g['phylim']} + actlim*{g['actlim']}"
            f" + totchr*{g['totchr']} + age*{g['age']} + female*{g['female']} + income*{g['income']}"
            f" + _b[I(age ** 2)]*{float(r['age']) ** 2!r} + _b[female:income]*{float(r['female'] * r['income'])!r})")


def eyex_income(r: dict) -> str:
    return f"(income + _b[female:income]*{float(r['female'])!r})*{float(r['income'])!r}/{xb_expr(r)}"


est = meps.dropna(subset=["totexp"] + v7)
rows = est[v7].to_dict("records")
avg = sp.nlcom(sec4_5, average_expr(eyex_income(r) for r in rows))
sec4_6_eyex_avg = nl(avg)
sec4_6_eyex_at = nl(sp.nlcom(sec4_5, eyex_income(at20)))
# atmeans: every covariate at its mean; age^2 and female*income are evaluated at those means
sec4_6_eyex_atmeans = nl(sp.nlcom(sec4_5, eyex_income(est[v7].mean().to_dict())))
sec4_6_dyex_at = nl(sp.lincom(sec4_5, "2*totchr"),
                    sp.lincom(sec4_5, "70*age + 9800*_b[I(age ** 2)]"),
                    sp.lincom(sec4_5, "20*income + 20*_b[female:income]"))
print("elasticity of expenditure with respect to income:",
      round(sec4_6_eyex_avg.params.iloc[0], 4), "(average)", round(sec4_6_eyex_at.params.iloc[0], 4), "(at the point)")

# %% [markdown]
# ## 4.7 — The Oaxaca–Blinder decomposition of the gender gap in physicians' earnings
#
# ```stata
# regress logyearn $xlist1 if female==0, vce(robust)
# suest MALE FEMALE
# oaxaca logyearn $xlist1, by(female) vce(robust)
# ```
# Stata's `oaxaca` default is the threefold decomposition (endowments,
# coefficients, interaction) with stochastic regressors:
# `sp.oaxaca(..., means="stochastic")`, whose `overall` holds those parts.

# %%
mab = read_data("mus204mabeldecomp")
xl = ["yhrs", "expr", "exprsq", "fellow", "pgradoth", "pracsize", "childu5", "visa"]
sec4_7_ttest = sp.ttest(mab, y="logyearn", by="female", unequal=True).statistic
sec4_7_male = sp.regress("logyearn ~ " + " + ".join(xl), data=mab[mab.female == 0], robust="hc1")
sec4_7_female = sp.regress("logyearn ~ " + " + ".join(xl), data=mab[mab.female == 1], robust="hc1")
# sp.suest fits each formula on its own complete rows: an outcome that is
# missing outside a group restricts that equation to the group
mab["y_m"] = mab.logyearn.where(mab.female == 0)
mab["y_f"] = mab.logyearn.where(mab.female == 1)
su = sp.suest(mab, ["y_m ~ " + " + ".join(xl), "y_f ~ " + " + ".join(xl)])
sec4_7_suest = su.test_equal("yhrs")["chi2"]
ox = sp.oaxaca(mab, y="logyearn", group="female", x=xl, means="stochastic")
o = ox.overall
est7 = mab.dropna(subset=["logyearn"] + xl)          # the estimation sample of oaxaca


def group_mean(fit, d):
    """Mean prediction xbar'b and its stochastic-regressor variance xbar'V(b)xbar + b'V(xbar)b."""
    X = d[xl].assign(Intercept=1.0)[[c for c in fit.params.index]]
    xbar, bvec, V = X.mean().to_numpy(), fit.params.to_numpy(), fit.vcov().to_numpy()
    vx = np.cov(X.to_numpy(), rowvar=False, ddof=1) / len(X)
    return float(xbar @ bvec), float(np.sqrt(xbar @ V @ xbar + bvec @ vx @ bvec))


gm = [group_mean(f, est7[est7.female == g]) for g, f in ((0, sec4_7_male), (1, sec4_7_female))]
names = ["group_1", "group_2", "difference", "endowments", "coefficients", "interaction"]
sec4_7_oaxaca = Fit(pd.Series([gm[0][0], gm[1][0], o["gap"], o["endowments"],
                               o["coefficients"], o["interaction"]], index=names),
                    pd.Series([gm[0][1], gm[1][1], o["gap_se"],
                               o["endowments_se"], o["coefficients_se"], o["interaction_se"]], index=names),
                    nobs=len(mab.dropna(subset=["logyearn"] + xl)))
print(ox.summary())

# %% [markdown]
# ## 4.8 — Difference in differences: the NSW program and PSID controls
#
# ```stata
# regress earns dpost dtreat dpostbydtreat, vce(cluster id)
# xtdidregress (earns) (dpostbydtreat), group(id) time(year)
# ```
# `xtdidregress` on a panel is the two-way fixed-effects regression with
# standard errors clustered by panel: `sp.panel(method="fe", cluster="id")`.
# `sp.didregress` is Stata's `didregress` (repeated cross sections; the same
# estimate, a larger standard error here: 911.8 against 644.7); StatsPAI has
# no `xtdidregress`.

# %%
nsw = read_data("mus204nswpsid")
sec4_8_badiff = float((nsw.re78 - nsw.re75)[nsw.treat == 1].mean())
sec4_8_diff = sp.regress("re78 ~ treat", data=nsw, robust="hc1")
nsw["id"] = np.arange(1, len(nsw) + 1, dtype=float)
long = pd.concat([nsw.assign(year=1.0, earns=nsw.re75), nsw.assign(year=2.0, earns=nsw.re78)])
long["dpost"] = (long.year == 2).astype(float)
long["dtreat"] = long.treat
long["dpostbydtreat"] = long.dpost * long.dtreat
sec4_8_did = sp.regress("earns ~ dpost + dtreat + dpostbydtreat", data=long, cluster="id")
xs = "age + educ + nodegree + black + hisp + marr + u74 + u75 + re74 + agesq + educsq + re74sq + re75sq + u74black + u74hisp"
sec4_8_did_x = sp.regress(f"earns ~ dpost + dtreat + dpostbydtreat + {xs}", data=long, cluster="id")
xt = sp.panel(long, "earns ~ dpostbydtreat + C(year)", entity="id", time="year", method="fe", cluster="id")
sec4_8_xtdid, sec4_8_xtdid_se = float(xt.params["dpostbydtreat"]), float(xt.std_errors["dpostbydtreat"])
xd = sp.didregress(long, y="earns", treat="dpostbydtreat", group="id", time="year")
print(f"xtdidregress (FE, cluster id): {sec4_8_xtdid:.1f} ({sec4_8_xtdid_se:.1f}); didregress: {float(xd.estimate):.1f} ({float(xd.se):.1f})")
print(sp.regtable(sec4_8_did, sec4_8_did_x))

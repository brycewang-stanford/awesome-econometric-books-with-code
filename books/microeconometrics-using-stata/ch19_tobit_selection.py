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
# # Chapter 19 — Tobit and Selection Models
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 19,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch19.do`](stata/ch19.do) runs the authors' `mus219tobit.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. Ambulatory
# expenditures (MEPS), then panel attrition among Australian doctors (MABEL).
#
# Left out: `gsem`, `heckmancopula` (community command, not on SSC),
# `xtbalance` / `xtdescribe` and graphs.
#
# Original code for this chapter: [`mus219tobit.do`](original/mus219tobit.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm
from mus_data import read_data
from musfit import Fit, mg, summ

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)
amb = read_data("mus219mepsambexp")
xl = ["age", "female", "educ", "blhisp", "totchr", "ins"]
X = " + ".join(xl)
sec19_3_summ = summ(amb, ["ambexp"] + xl)


def coef(res, terms=xl, prefix="", nobs=None):
    """Coefficients of one equation, regressors then constant."""
    p, s = res.params, res.std_errors
    const = next(c for c in (prefix + "const", prefix + "_cons", prefix + "Intercept") if c in p.index)
    src = [prefix + t for t in terms] + [const]
    names = list(terms) + ["_cons"]
    return Fit(pd.Series(p[src].to_numpy(), index=names), pd.Series(s[src].to_numpy(), index=names), nobs=nobs)


def tcoef(res, terms=xl):
    d = res.detail.set_index("variable")
    src = list(terms) + ["Intercept"]
    names = list(terms) + ["_cons"]
    return Fit(pd.Series(d.coefficient[src].to_numpy(), index=names), pd.Series(d.se[src].to_numpy(), index=names),
               nobs=int(len(amb)))


# %% [markdown]
# ## 19.3 — Tobit for expenditures with many zeros
#
# ```stata
# tobit ambexp $xlist, ll(0) vce(robust)
# margins, dydx(*) predict(e(0,.)) atmeans
# margins, dydx(*) predict(ystar(0,.)) atmeans
# margins, dydx(*) predict(pr(5000,10000)) atmeans
# truncreg ambexp $xlist, ll(0) vce(robust)
# margins, dydx(*) predict(e(0,.)) atmeans
# ```

# %%
tob = sp.tobit(amb, formula=f"ambexp ~ {X}", ll=0, vce="robust")
print(tob.summary())
sec19_3_tobit = tcoef(tob)
sec19_3_sigma = float(tob.model_info["sigma"])
amb["yhatlin"] = tob.params["Intercept"] + sum(tob.params[v] * amb[v] for v in xl)
sec19_3_yhatlin = summ(amb, ["yhatlin"])
fv = sp.tobit(amb, formula="ambexp ~ age + C(female) + educ + C(blhisp) + totchr + C(ins)", ll=0, vce="robust")
sec19_3_me_e = mg(sp.margins(fv, amb, variables=xl, method="mem", predict="e(0,.)"))
sec19_3_me_ystar = mg(sp.margins(fv, amb, variables=xl, method="mem", predict="ystar(0,.)"))
sec19_3_me_pr = mg(sp.margins(fv, amb, variables=xl, method="mem", predict="pr(5000,10000)"))
tr = sp.truncreg(amb[amb.ambexp > 0], y="ambexp", x=xl, ll=0, robust="robust")
sec19_3_truncreg = coef(tr, nobs=int((amb.ambexp > 0).sum()))
pos = amb[amb.ambexp > 0].reset_index(drop=True)
trf = sp.truncreg(pos, formula=f"ambexp ~ {X}", ll=0, robust="robust")
sec19_3_truncreg_me = mg(sp.margins(trf, pos, variables=xl, method="mem", predict="e(0,.)"))
sec19_3_tobit_oim = tcoef(sp.tobit(amb, formula=f"ambexp ~ {X}", ll=0))

# %% [markdown]
# ## 19.4 — Tobit for log expenditures
#
# Zero spenders get ln y = −1e−7, just below the smallest observed log, and
# are censored there.

# %%
gamma = -0.0000001
d = amb.copy()
d["y"] = d.ambexp
d["dy"] = (d.ambexp > 0).astype(float)
d["lny"] = f32(np.where(d.ambexp > 0, np.log(d.ambexp.where(d.ambexp > 0)), gamma))
sec19_4_summ = summ(d, ["y", "lny", "dy"] + xl)
tl = sp.tobit(d, formula=f"lny ~ {X}", ll=gamma, vce="robust")
sec19_4_tobit_log = tcoef(tl)
sec19_4_ols_log = sp.regress(f"lny ~ {X}", data=d, robust="hc1")
sec19_4_tobit_two = tcoef(sp.tobit(d, formula=f"lny ~ {X}", ll=gamma, ul=9.2103404, vce="robust"))
print(pd.DataFrame({"Tobit": sec19_4_tobit_log.params, "OLS": sec19_4_ols_log.params.rename({"Intercept": "_cons"})}))

# %% [markdown]
# ### Normality and homoskedasticity tests built from generalized residuals
#
# N·R² of a regression of 1 on the scores and the extra moment terms.

# %%
xb = tl.params["Intercept"] + sum(tl.params[v] * d[v] for v in xl)
sigma = float(tl.model_info["sigma"])
thr = (gamma - xb) / sigma
lam = norm.pdf(thr) / norm.cdf(thr)
u = (d.lny - xb) / sigma
pos = d.dy == 1
g1 = np.where(pos, u, -lam)
g2 = np.where(pos, u ** 2 - 1, -thr * lam)
g3 = np.where(pos, u ** 3, -(2 + thr ** 2) * lam)
g4 = np.where(pos, u ** 4 - 3, -(3 * thr + thr ** 3) * lam)
z = pd.DataFrame({"one": 1.0, "gres1": g1, "gres2": g2, "gres3": g3, "gres4": g4})
for v in xl:
    z[f"score{v}"] = g1 * d[v].to_numpy()
    z[f"g2{v}"] = g2 * d[v].to_numpy()


def nr2(rhs):
    m = sp.regress("one ~ -1 + " + " + ".join(rhs), data=z)
    return float(len(z) - (np.asarray(m.residuals()) ** 2).sum())


scores = [f"score{v}" for v in xl] + ["gres1", "gres2"]
sec19_4_lm_normal = nr2(["gres3", "gres4"] + scores)
sec19_4_lm_het = nr2([f"g2{v}" for v in xl] + scores)
print(f"normality N R2 = {sec19_4_lm_normal:.2f} (2 df), heteroskedasticity N R2 = {sec19_4_lm_het:.2f} (6 df)")

# %% [markdown]
# ## 19.5 — The two-part model

# %%
sec19_5_probit = sp.probit(f"dy ~ {X}", data=d, robust="robust")
dpos = d[d.dy == 1].copy()
sec19_5_logols = sp.regress(f"lny ~ {X}", data=dpos, robust="hc1")
plain = sp.regress(f"lny ~ {X}", data=dpos)
rss = float((np.asarray(plain.residuals()) ** 2).sum())
n1 = len(dpos)
ll_ols = -n1 / 2 * (np.log(2 * np.pi) + np.log(rss / n1) + 1)
sec19_5_lltwopart = float(sec19_5_probit.model_info["ll"] + ll_ols)
# estat hettest: the Breusch-Pagan score test against the fitted values
fitted = np.asarray(plain.predict(dpos))
sec19_5_hettest = sp.estat(plain, "hettest", version="normal", variables=fitted, print_results=False)["statistic"]
# the book predicts the residuals for every observation, zeros included
d["rlambexp"] = d.lny - (sec19_5_logols.params["Intercept"] + sum(sec19_5_logols.params[v] * d[v] for v in xl))
sk = sp.sktest(d, ["rlambexp"])
print(sk)
sec19_5_sktest = float(sk["chi2"].iloc[0])

# %% [markdown]
# ## 19.6 — The selection model, without and with an exclusion restriction
#
# ```stata
# heckman lny $xlist, select(dy = $xlist) vce(robust)
# heckman lny $xlist, select(dy = $xlist) twostep
# ... select(dy = $xlist income)
# ```

# %%
for tag, extra in [("", []), ("_inc", ["income"])]:
    zl = xl + extra
    ml = sp.heckman(d, y="lny", x=xl, select="dy", z=zl, method="ml", vce="robust")
    tab = Fit(ml.params, ml.std_errors) if hasattr(ml, "std_errors") else None
    t = ml.detail.set_index("variable")
    globals()[f"sec19_6_ml{tag}"] = Fit(t.coefficient[xl + ["Intercept"]].set_axis(xl + ["_cons"]),
                                        t.se[xl + ["Intercept"]].set_axis(xl + ["_cons"]))
    sel = [f"select:{v}" for v in zl + ["Intercept"]]
    globals()[f"sec19_6_ml_sel{tag}"] = Fit(t.coefficient[sel].set_axis(zl + ["_cons"]),
                                            t.se[sel].set_axis(zl + ["_cons"]))
    globals()[f"sec19_6_ml_rho{tag}"] = float(ml.model_info["rho"])
    globals()[f"sec19_6_ml_sigma{tag}"] = float(ml.model_info["sigma"])
    two = sp.heckman(d, y="lny", x=xl, select="dy", z=zl, method="twostep")
    t2 = two.detail.set_index("variable")
    globals()[f"sec19_6_2s{tag}"] = Fit(t2.coefficient[xl + ["Intercept"]].set_axis(xl + ["_cons"]),
                                        t2.se[xl + ["Intercept"]].set_axis(xl + ["_cons"]))
    globals()[f"sec19_6_2s_lambda{tag}"] = float(two.model_info["lambda_coef"])
    print(ml.summary())

# %% [markdown]
# ## 19.7 — Predicting expenditures in levels

# %%
xb = tl.params["Intercept"] + sum(tl.params[v] * d[v] for v in xl)
thr = (gamma - xb) / sigma
d["yhat"] = np.exp(xb + 0.5 * sigma ** 2) * (1 - norm.cdf((gamma - xb - sigma ** 2) / sigma))
d["ytrunchat"] = (d.yhat / (1 - norm.cdf(thr))).where(d.dy == 1)
sec19_7_tobit = summ(d, ["y", "yhat"])
sec19_7_tobit_pos = summ(d, ["ytrunchat"])
d["dyhat"] = np.asarray(sp.probit(f"dy ~ {X}", data=d).predict(d))
s_rmse = np.sqrt(rss / (n1 - len(xl) - 1))
xbpos = plain.params["Intercept"] + sum(plain.params[v] * d[v] for v in xl)
d["yhat2step"] = d.dyhat * np.exp(xbpos + 0.5 * s_rmse ** 2)
sec19_7_twopart = summ(d, ["yhat2step"])
h = sp.heckman(d, y="lny", x=xl, select="dy", z=xl, method="ml", vce="robust")
th = h.detail.set_index("variable").coefficient
x1b1 = th["select:Intercept"] + sum(th[f"select:{v}"] * d[v] for v in xl)
x2b2 = th["Intercept"] + sum(th[v] * d[v] for v in xl)
sig2 = h.model_info["sigma"] ** 2
sig12 = h.model_info["rho"] * h.model_info["sigma"] ** 2
d["probpos"] = norm.cdf(x1b1)
d["yhatheck"] = np.exp(x2b2 + 0.5 * sig2) * (1 - norm.cdf(-x1b1 - sig12))
sec19_7_heck = summ(d, ["probpos", "yhatheck"])

# %% [markdown]
# ## 19.8 — Panel attrition: doctors' earnings over three waves

# %%
mab = read_data("mus219mabelunbalsmall").dropna(subset=["lyearn", "lyhrs", "expr", "exprsq", "hospwork", "selfempl"])
mab = mab.sort_values(["id", "wave"]).reset_index(drop=True)
keys = set(zip(mab.id, mab.wave))
has = lambda i, w: (i, w) in keys
s1 = [w == 1 or (w == 2 and has(i, 1)) or (w == 3 and has(i, 1)) for i, w in zip(mab.id, mab.wave)]
s2 = [w == 2 or (w == 1 and has(i, 2)) or (w == 3 and has(i, 2)) for i, w in zip(mab.id, mab.wave)]
s3 = [w == 3 or (w == 1 and has(i, 3)) or (w == 2 and has(i, 3)) for i, w in zip(mab.id, mab.wave)]
mab["s1"], mab["s2"], mab["s3"] = np.array(s1, float), np.array(s2, float), np.array(s3, float)
mab["balanced"] = ((mab.s1 == 1) & (mab.s2 == 1) & (mab.s3 == 1)).astype(float)
mab["wave2skip"] = np.where(mab.s1 == 1, np.where(mab.s2 == 0, 1.0, 0.0), np.nan)
w3 = mab[(mab.wave == 3) & mab.wave2skip.notna()]
tt = sp.ttest(w3, y="lyearn", by="wave2skip", unequal=True)
sec19_8_ttest = float(tt.statistic)
sec19_8_skip = sp.regress("lyearn ~ wave2skip", data=mab[mab.wave == 3], robust="hc1")
xm = ["lyhrs", "expr", "exprsq", "hospwork"]
fm = "lyearn ~ " + " + ".join(xm)
for tag, dd in [("unbal", mab), ("bal", mab[mab.balanced == 1])]:
    globals()[f"sec19_8_ols_{tag}"] = sp.regress(fm, data=dd, cluster="id")
    globals()[f"sec19_8_re_{tag}"] = sp.panel(dd, fm, entity="id", time="wave", method="re", cluster="id")
    globals()[f"sec19_8_fe_{tag}"] = sp.panel(dd, fm, entity="id", time="wave", method="fe", cluster="id")


def add_lags(df, cols, k=1):
    lagged = df.set_index(["id", "wave"])[cols]
    idx = pd.MultiIndex.from_arrays([df.id, df.wave - k])
    out = lagged.reindex(idx)
    for c in cols:
        df[f"L{k}_{c}" if k > 1 else f"L_{c}"] = out[c].to_numpy()
    return df


mab = add_lags(mab, ["lyearn"] + xm)
for c in ["lyearn"] + xm:
    mab[f"D_{c}"] = mab[c] - mab[f"L_{c}"]
fd = "D_lyearn ~ " + " + ".join(f"D_{c}" for c in xm)


def fdfit(m):
    return coef(m, terms=[f"D_{c}" for c in xm], nobs=int(m.nobs))


sec19_8_fd_unbal = fdfit(sp.regress(fd, data=mab, cluster="id"))
sec19_8_fd_bal = fdfit(sp.regress(fd, data=mab[mab.balanced == 1], cluster="id"))

# %% [markdown]
# ## 19.9 — Inverse probability weighting
#
# The panel is first filled in (`fillin`), so that every doctor has three
# waves and attrition is an observed 0/1 variable.

# %%
raw = read_data("mus219mabelunbalsmall").dropna(subset=["lyearn", "lyhrs", "expr", "exprsq", "hospwork", "selfempl"])
full = pd.MultiIndex.from_product([sorted(raw.id.unique()), [1, 2, 3]], names=["id", "wave"])
p = raw.set_index(["id", "wave"]).reindex(full).reset_index()
p["wave"] = p.wave.astype(float)
p = add_lags(p, ["lyearn", "selfempl"] + xm, 1)
p = add_lags(p, xm, 2)
for c in ["lyearn"] + xm:
    p[f"D_{c}"] = p[c] - p[f"L_{c}"]
seen = p.lyearn.notna()
obs = {(i, w) for i, w, s in zip(p.id, p.wave, seen) if s}
p["s2"] = [float((w == 2 and (i, 2) in obs) or (w == 1 and (i, 2) in obs) or (w == 3 and (i, 2) in obs))
           for i, w in zip(p.id, p.wave)]
p["s3"] = [float((w == 3 and (i, 3) in obs) or (w == 1 and (i, 3) in obs) or (w == 2 and (i, 3) in obs))
           for i, w in zip(p.id, p.wave)]
ipw = [f"L_{c}" for c in xm]
w2 = p[p.wave == 2]
pr2 = sp.probit("s2 ~ " + " + ".join(ipw), data=w2)
sec19_9_probit2 = coef(pr2, terms=ipw, nobs=int(pr2.nobs))


def phat(model, rows, cols):
    b = model.params
    const = b.index[0]
    return pd.Series(norm.cdf(b[const] + sum(b[c] * rows[c] for c in cols)), index=rows.index)


est2 = w2.dropna(subset=ipw)
p["s2prob"] = phat(pr2, est2, ipw)
sec19_9_s2prob = summ(p.dropna(subset=["s2prob"]), ["s2prob"])
p["s2weight"] = (p.s2 / p.s2prob).where(p.wave == 2)
sec19_9_ipw2 = fdfit(sp.regress(fd, data=p[(p.wave == 2) & (p.s2weight > 0)], weights="s2weight", robust="hc1"))
ipw3 = [f"L2_{c}" for c in xm]
w3s = p[(p.wave == 3) & (p.s2 == 1)]
pr3 = sp.probit("s3 ~ " + " + ".join(ipw3), data=w3s)
p["s3prob"] = phat(pr3, w3s.dropna(subset=ipw3), ipw3)
p["s3weight"] = (p.s3 / p.s3prob).where(p.wave == 3)
sec19_9_ipw3 = fdfit(sp.regress(fd, data=p[(p.wave == 3) & (p.s3weight > 0)], weights="s3weight", robust="hc1"))
p["sweight"] = np.where(p.wave == 2, p.s2weight, np.where(p.wave == 3, p.s3weight, np.nan))
sec19_9_ipwboth = fdfit(sp.regress(fd, data=p[p.sweight > 0], weights="sweight", robust="hc1"))
aug = ipw + ["L_selfempl"]
pa = sp.probit("s2 ~ " + " + ".join(aug), data=p[p.wave == 2])
p["s2probaug"] = phat(pa, p[p.wave == 2].dropna(subset=aug), aug)
p["s2relweight"] = p.s2prob / p.s2probaug
sec19_9_ipw2aug = fdfit(sp.regress(fd, data=p[(p.wave == 2) & (p.s2relweight > 0)], weights="s2relweight",
                                   robust="hc1"))
sec19_9_fd_unw = fdfit(sp.regress(fd, data=p[p.wave == 2], robust="hc1"))

# %% [markdown]
# ## 19.10 — Correcting attrition with a selection model

# %%
p["dsel"] = np.where(p.wave == 2, p.s2, np.where(p.wave == 3, p.s3, np.nan))
xd = [f"D_{c}" for c in xm]


def heck(rows, y, sel, **kw):
    q = rows.dropna(subset=[sel] + aug)
    q = q[(q[sel] == 0) | q[["D_lyearn"] + xd].notna().all(axis=1)]
    return q, sp.heckman(q, y=y, x=xd, select=sel, z=aug, method="ml", **kw)


def outcome(m, n):
    t = m.detail.set_index("variable")
    return Fit(t.coefficient[xd + ["Intercept"]].set_axis(xd + ["_cons"]), t.se[xd + ["Intercept"]].set_axis(xd + ["_cons"]),
               nobs=n)


q, m = heck(p, "D_lyearn", "dsel", cluster="id")
sec19_10_heckpool = outcome(m, len(q))
mills = pd.Series(np.nan, index=p.index)
for w, sel in [(2, "s2"), (3, "s3")]:
    q, m = heck(p[p.wave == w], "D_lyearn", sel, vce="robust")
    globals()[f"sec19_10_heck{w}"] = outcome(m, len(q))
    g = m.detail.set_index("variable").coefficient
    rows = p[p.wave == w].dropna(subset=aug)
    zg = g["select:Intercept"] + sum(g[f"select:{v}"] * rows[v] for v in aug)
    mills.loc[rows.index] = norm.pdf(zg) / norm.cdf(zg)
p["millsp"] = mills
p["m2"] = p.millsp * (p.wave == 2)
p["m3"] = p.millsp * (p.wave == 3)
both = p.dropna(subset=["D_lyearn", "millsp"] + xd)
both = both[both.wave.isin([2, 3])]
hb = sp.regress(fd + " + m2 + m3", data=both, cluster="id")
sec19_10_heckboth = coef(hb, terms=xd + ["m2", "m3"], nobs=int(hb.nobs))
sec19_10_heckboth_test = sp.test(hb, "m2 m3")["statistic"]
print(pd.DataFrame({"pooled": sec19_10_heckpool.params, "wave 2": sec19_10_heck2.params,
                    "wave 3": sec19_10_heck3.params}).round(4))

# %%
PARITY_NOTES = {
    "sec19_3_truncreg": "Stata's truncreg continued from its own estimates with tolerance(1e-14) ltolerance(1e-16) "
                        "nonrtolerance; at its default rule age is 28484.408 instead of 28484.255 (28483.352 in "
                        "StatsPAI, where the analytic gradient is 4e-13)",
    "sec19_3_truncreg_me": "Stata's truncreg works with numerical derivatives and does not settle on this flat likelihood: the "
                           "standard error of the fifth effect is 23.0342 at its default rule, 23.0302 with "
                           "tolerance(1e-10) ltolerance(1e-14) nonrtolerance and 23.0420 continued from its own estimates; "
                           "sp.truncreg uses analytic derivatives (23.0367)",
}

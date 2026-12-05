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
# # Chapter 11 — Censored and truncated models
#
# Croissant, *Microeconometrics with R* (2025), Chapter 11, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch11.do`](stata/ch11.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `micsr::tobit1(method = "lm")` | `sp.regress` | `regress` |
# | `tobit1(method = "ml")`, `AER::tobit()`, `censReg()` | `sp.tobit` | `tobit` |
# | `tobit1(method = "twostep")` (Heckman's estimator for a censored sample) | `sp.probit` + `sp.regress`, numpy variance | `probit` + `regress`, Mata |
# | `micsr::cmtest()` (normality, heteroscedasticity; Hessian and OPG forms) | `sp.cmtest` | Mata (no Stata command) |
# | `crch::crch()` (heteroscedastic two-limit tobit) | scipy on the log-likelihood | `intreg, het()` |
# | `tobit1()` with instruments (control function) | `sp.regress` + `sp.tobit` | `regress` + `tobit` |
# | `sampleSelection::selection(method = "2step" / "ml")` | `sp.heckman` | `heckman, twostep` / `heckman` |
#
# Not compared: the simulated illustration of truncation and censoring,
# the trimmed (SCLS) estimator and `endogtest()`. For the control-function tobit, the
# book's standard errors are corrected for the first step; here the
# second-step tobit is compared with its usual standard errors.
#
# Original code for this chapter: [`tobit.qmd`](original/chapters/tobit.qmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import optimize, stats
from mx_data import read_data
from mxfit import Fit, scalars, resid, fitted, vc, dummies, subset

# %% [markdown]
# ## 11.2 Charitable giving
#
# Log donations above \$25 (`charitable`), censored at zero: OLS, the
# two-step estimator and maximum likelihood.

# %%
ch = read_data("charitable")
ch["logdon"] = np.log(ch.donation) - np.log(25)
ch["ldp"], ch["linc"] = np.log(ch.donparents), np.log(ch.income)
xc = ["ldp", "linc"] + dummies(ch, "education") + dummies(ch, "religion") + ["married", "south"]
fc = "logdon ~ " + " + ".join(xc)
sec11_2_ols = sp.regress(fc, data=ch)
ch_ml = sp.tobit(ch, "logdon", xc, ll=0)
sec11_2_ml = ch_ml
sec11_2_ml_sigma = scalars(sig=ch_ml.params["sigma"])

# %% [markdown]
# Conditional moment tests (`cmtest()`) of the ML tobit: normality and
# homoskedasticity in the Hessian and the outer-product forms, then
# skewness and kurtosis one at a time (the book prints them as $z$;
# here as $\chi^2(1)$, the square). Stata has no command for them; the
# do-file computes them in Mata.

# %%
cm = {k: sp.cmtest(ch_ml, test=t, opg=o)["statistic"] for k, t, o in [
    ("norm", "normality", False), ("het", "heterosc", False), ("norm_opg", "normality", True),
    ("het_opg", "heterosc", True), ("skew", "skewness", False), ("kurt", "kurtosis", False)]}
sec11_2_cmtest = scalars(**cm)
sec11_2_cmtest.params

# %% [markdown]
# The two-step estimator: a probit for $y > 0$, then OLS of $y$ on
# $x\Phi(\hat{x\gamma})$ and $\phi(\hat{x\gamma})$ (the latter's coefficient
# estimates $\sigma$), with the book's consistent covariance matrix (the
# probit's variance from the expected information, as `glm()`).

# %%
ch["pos"] = (ch.logdon > 0).astype(float)
pb = sp.probit("pos ~ " + " + ".join(xc), data=ch)
X = np.column_stack([np.ones(len(ch)), ch[xc]])
nm = ["Intercept"] + xc
xg = X @ pb.params[nm].to_numpy()
Z = np.column_stack([X * stats.norm.cdf(xg)[:, None], stats.norm.pdf(xg)])
yv = ch.logdon.to_numpy()
coef = np.linalg.solve(Z.T @ Z, Z.T @ yv)
sig = coef[-1]
mills = stats.norm.pdf(xg) / stats.norm.cdf(xg)
MRP = mills * xg + mills**2
ZZM1 = np.linalg.inv(Z.T @ Z)
A = (Z * (1 - MRP)[:, None]).T @ Z
DXZ = (X * MRP[:, None]).T @ Z
Vp = np.linalg.inv((X * (stats.norm.pdf(xg) ** 2 / (stats.norm.cdf(xg) * stats.norm.cdf(-xg)))[:, None]).T @ X)
V = sig**2 * ZZM1 @ (A + DXZ.T @ Vp @ DXZ) @ ZZM1
sec11_2_twostep = Fit(pd.Series(coef, index=nm + ["sig"]), pd.Series(np.sqrt(np.diag(V)), index=nm + ["sig"]), len(ch))
pos = ch[ch.logdon > 0]
sec11_2_moments = scalars(mu=pos.logdon.mean(), sd=pos.logdon.std())
print(ch_ml.summary())

# %% [markdown]
# Food expenditure in 1980 (`food`), right-censored at the top-coding
# value: a tobit with an upper limit only.

# %%
fo = read_data("food")
fo = fo[fo.year == 1980].copy()
sec11_2_food_share = scalars(n=(fo.food == 17670).sum(), f=(fo.food == 17670).mean())
fo["lfood"], fo["linc"], fo["lhsize"] = np.log(fo.food), np.log(fo.income), np.log(fo.hsize)
food_tobit = sp.tobit(fo, "lfood", ["linc", "lhsize", "midage"], ll=None, ul=np.log(13030))
sec11_2_food = food_tobit
sec11_2_food_sigma = scalars(sig=food_tobit.params["sigma"])

# %% [markdown]
# Share of risky assets (`portfolio`): a two-limit tobit (0 and 1), then
# the heteroscedastic version with $\ln\sigma$ linear in net worth, age
# and sex (`crch`); StatsPAI has no heteroscedastic tobit, so its
# log-likelihood is maximized with scipy.

# %%
pf = read_data("portfolio")
pf["agesq"] = pf.age**2 / 100
xp = dummies(pf, "uncert") + dummies(pf, "expinc") + ["networth", "age", "agesq", "female"]
pf = pf.dropna(subset=["share"] + xp).reset_index(drop=True)
prec_ml = sp.tobit(pf, "share", xp, ll=0, ul=1)
sec11_2_portfolio = prec_ml
sec11_2_portfolio_sigma = scalars(sig=prec_ml.params["sigma"])

Xp = np.column_stack([np.ones(len(pf)), pf[xp]])
Zh = np.column_stack([np.ones(len(pf)), pf[["networth", "age", "agesq", "female"]]])
ys = pf.share.to_numpy()
lo, hi = ys <= 0, ys >= 1
mid = ~lo & ~hi


def negll(t):
    """Minus the log-likelihood and its gradient (two-limit tobit, ln sigma = z'g)."""
    b, g = t[: Xp.shape[1]], t[Xp.shape[1]:]
    mu, s = Xp @ b, np.exp(Zh @ g)
    a_lo, a_hi, e = -mu / s, (mu - 1) / s, ys - mu
    r_lo = np.exp(stats.norm.logpdf(a_lo) - stats.norm.logcdf(a_lo))
    r_hi = np.exp(stats.norm.logpdf(a_hi) - stats.norm.logcdf(a_hi))
    ll = np.where(lo, stats.norm.logcdf(a_lo), 0.0) + np.where(hi, stats.norm.logcdf(a_hi), 0.0) \
        + np.where(mid, stats.norm.logpdf(e / s) - np.log(s), 0.0)
    d_mu = np.where(lo, -r_lo / s, 0.0) + np.where(hi, r_hi / s, 0.0) + np.where(mid, e / s**2, 0.0)
    d_ls = np.where(lo, r_lo * mu / s, 0.0) + np.where(hi, -r_hi * a_hi, 0.0) + np.where(mid, e**2 / s**2 - 1, 0.0)
    return -ll.sum(), -np.r_[Xp.T @ d_mu, Zh.T @ d_ls]


t0 = np.r_[prec_ml.params[["const"] + xp].to_numpy(), np.log(prec_ml.params["sigma"]), np.zeros(4)]
opt = optimize.minimize(negll, t0, jac=True, method="BFGS", options={"gtol": 1e-9, "maxiter": 10000})
nh = ["cst"] + xp + ["s_cst", "s_networth", "s_age", "s_agesq", "s_female"]
sec11_2_portfolio_het = scalars(**dict(zip(nh, opt.x)), lnl=-opt.fun)
sec11_2_portfolio_het.params

# %% [markdown]
# ## 11.3 Endogeneity: trade protection
#
# Non-tariff barriers (`trade_protection`): the control-function tobit
# (first stages on the 24 instruments, then a tobit with their residuals)
# for Grossman and Helpman's model, the model with the third covariate
# and the model with $\beta_2 = \beta_3$; the Wald tests of the
# restrictions.

# %%
tp = read_data("trade_protection")
tp["y"] = tp.ntb / (1 + tp.ntb)
tp["x1"] = tp.vshipped / tp.imports / tp.elast
tp["x2"] = tp.cap * tp.x1
tp["x3"] = tp.labvar
tp["x23"] = tp.x2 + tp.x3
inst = dummies(tp, "sic3") + ["k_serv", "inv", "engsci", "whitecol", "skill", "semskill", "cropland", "pasture",
                              "forest", "coal", "petro", "minerals", "scrconc", "bcrconc", "scrcomp", "bcrcomp",
                              "meps", "kstock", "puni", "geog2", "tenure", "klratio", "bunion"]
for v in ("x1", "x2", "x3", "x23"):
    tp["rho_" + v] = resid(sp.regress(f"{v} ~ " + " + ".join(inst), data=tp))
models = {"GH": ["x1", "x2"], "Short": ["x1", "x23"], "Full": ["x1", "x2", "x3"]}
cf = {k: sp.tobit(tp, "y", xs + ["rho_" + v for v in xs], ll=0) for k, xs in models.items()}
sec11_3_gh, sec11_3_short, sec11_3_full = cf["GH"], cf["Short"], cf["Full"]
# sp.tobit stores no covariance matrix, so sp.test() refuses joint tests: the
# covariance of the coefficients is the inverse of the Hessian of the tobit
# log-likelihood at sp.tobit's estimates (central differences of the score).
def tobit_vcov(res, data, y, xs):
    X = np.column_stack([np.ones(len(data)), data[xs]])
    yy = data[y].to_numpy()
    cen = yy <= 0

    def score(t):
        b, s = t[:-1], np.exp(t[-1])
        xb = X @ b
        c = -xb / s
        r = np.exp(stats.norm.logpdf(c) - stats.norm.logcdf(c))
        e = yy - xb
        gb = np.where(cen, -r / s, e / s**2)[:, None] * X
        gs = np.where(cen, r * xb / s, -1 + e**2 / s**2)
        return np.r_[gb.sum(0), gs.sum()]

    c = "Intercept" if "Intercept" in res.params.index else "const"  # const up to StatsPAI 1.47.0
    t = np.r_[res.params[[c] + xs].to_numpy(), np.log(res.params["sigma"])]
    h = 1e-6 * np.maximum(np.abs(t), 1e-3)
    H = np.column_stack([(score(t + np.eye(len(t))[k] * h[k]) - score(t - np.eye(len(t))[k] * h[k])) / (2 * h[k])
                         for k in range(len(t))])
    V = np.linalg.inv(-(H + H.T) / 2)[:-1, :-1]
    return pd.DataFrame(V, index=[c] + xs, columns=[c] + xs)


def wald(res, V, R, q):
    b = res.params[V.index].to_numpy()
    d = R @ b - q
    return float(d @ np.linalg.solve(R @ V.to_numpy() @ R.T, d))


xf = models["Full"] + ["rho_x1", "rho_x2", "rho_x3"]
Vf = tobit_vcov(cf["Full"], tp, "y", xf)
R1 = np.zeros((2, 7)); R1[0, 3] = R1[1, 6] = 1
R2 = np.zeros((2, 7)); R2[0, [2, 3]] = [1, -1]; R2[1, [5, 6]] = [1, -1]
sec11_3_tests = scalars(full_vs_gh=wald(cf["Full"], Vf, R1, np.zeros(2)),
                        x2_eq_x3=wald(cf["Full"], Vf, R2, np.zeros(2)))
sec11_3_tests.params

# %% [markdown]
# ## 11.4 Sample selection: traffic fines
#
# Whether a driver is fined, and the amount (`traffic_citations`): the
# probit selection equation, the Heckman regression with the inverse Mills
# ratio added by hand, `selection(method = "2step")` and maximum
# likelihood.

# %%
tc = read_data("traffic_citations")
tc["age"] = tc.age / 35
tc["lmph"], tc["lage"], tc["lprval"] = np.log(tc.mph), np.log(tc.age), np.log(tc.prval)
tc["lamount"] = np.log(tc.amount)
eth, res = dummies(tc, "ethn"), dummies(tc, "res")
tc["female_lage"] = tc.female * tc.lage
for v in res + ["lprval", "oloss"]:
    tc["stpol_" + v] = tc.stpol * tc[v]
xo = ["lmph"] + eth + ["female", "lage", "stpol"] + res + ["lprval", "oloss", "female_lage"] \
    + ["stpol_" + v for v in res + ["lprval", "oloss"]]
xs = xo[:10] + ["cdl"] + xo[10:]
probit = sp.probit("fine ~ " + " + ".join(xs), data=tc)
sec11_4_probit = probit
lp = np.column_stack([np.ones(len(tc)), tc[xs]]) @ probit.params[["Intercept"] + xs].to_numpy()
tc["mls"] = stats.norm.pdf(lp) / stats.norm.cdf(lp)
sec11_4_lm = sp.regress("lamount ~ " + " + ".join(xo), data=tc)
sec11_4_heck_hand = sp.regress("lamount ~ " + " + ".join(xo + ["mls"]), data=tc)
tcs = tc.assign(lamount=tc.lamount.where(tc.fine == 1))
sec11_4_heckit = sp.heckman(tcs, "lamount", xo, select="fine", z=xs, method="twostep")
heck_ml = sp.heckman(tcs, "lamount", xo, select="fine", z=xs, method="ml")
sec11_4_ml = subset(heck_ml, ["const"] + xo)  # the outcome equation
print(heck_ml.summary())

# %%
_tob = ("sp.tobit's standard errors come from a finite-difference Hessian whose step ignores the scale of "
        "the regressors (x1 and x2 reach 6,500 and their coefficients are about 0.003): they differ from "
        "Stata's analytic OIM by up to {}. The Hessian computed here with steps scaled to the parameters "
        "reproduces Stata's standard errors and Wald tests exactly; coefficients agree to 1e-7")
PARITY_NOTES = {
    "sec11_3_gh": _tob.format("0.06%"),
    "sec11_3_short": _tob.format("0.12%"),
    "sec11_3_full": _tob.format("0.8%"),
}

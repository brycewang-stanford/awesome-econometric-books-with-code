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
# # Chapter 13 — Nonlinear Regression Methods
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 13,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch13.do`](stata/ch13.do) runs the authors' `mus213nonlin.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. Doctor visits of
# young adults (MEPS 2002), modelled as a count.
#
# `mlexp` is `sp.mle`, `vce(opg)` is `robust="opg"`, `margins, vce(unconditional)`
# is `sp.margins(vce="unconditional")`, and the Pearson, deviance and
# Anscombe residuals of `glm` are `.residuals(type=...)`. Left out: the
# bootstrap.
#
# Original code for this chapter:
# [`mus213nonlin.do`](original/mus213nonlin.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mus_data import read_data
from musfit import Fit, average_expr, lc, mg, nl, summ

meps = read_data("mus210mepsdocvisyoung")
d = meps[meps.year02 == 1].copy()
X = "private + chronic + female + income"
xs = ["private", "chronic", "female", "income"]
f = f"docvis ~ {X}"
sec13_2_summ = summ(d, ["docvis"] + xs)


def named(res, prefix_names, src=None):
    """Coefficients under Stata's equation_name labels, in the given order."""
    p = res.params if src is None else res.params[src]
    s = res.std_errors if src is None else res.std_errors[src]
    return Fit(pd.Series(p.to_numpy(), index=prefix_names), pd.Series(s.to_numpy(), index=prefix_names))


# %% [markdown]
# ## 13.2–13.4 — Poisson regression four ways
#
# ```stata
# poisson docvis private chronic female income, vce(robust)
# mlexp (-exp({xb: private chronic female income _cons}) + docvis*{xb:} - lnfactorial(docvis)), vce(robust)
# nl (docvis = exp({private}*private + ... + {intercept}))
# glm docvis private chronic female income, family(poisson) link(log) vce(robust)
# gmm (docvis - exp({xb:private chronic female income _cons})), ///
#     instruments(firmsize chronic female income) onestep
# ```

# %%
sec13_2_poisson = sp.poisson(f, data=d, robust="robust")
print(sec13_2_poisson.summary())

from scipy.special import gammaln

yv = d.docvis.to_numpy(float)
Xm = np.column_stack([d[v].to_numpy(float) for v in xs] + [np.ones(len(d))])
sec13_3_mlexp = sp.mle(lambda b, data: -np.exp(Xm @ b) + yv * (Xm @ b) - gammaln(yv + 1),
                       start=dict.fromkeys(xs + ["_cons"], 0.0), data=d, vce="robust")


def expmean(b, data):
    return np.exp(data.private * b["private"] + data.chronic * b["chronic"] + data.female * b["female"]
                  + data.income * b["income"] + b["intercept"])


start = dict(private=0.0, chronic=0.0, female=0.0, income=0.0, intercept=0.0)
nls1 = sp.nls(expmean, d, y="docvis", start=start)
nls2 = sp.nls(expmean, d, y="docvis", start=start, vce="robust")
sec13_3_nl = named(nls1, [f"{v}__cons" for v in start])
sec13_3_nl_rob = named(nls2, ["xb_private", "xb_chronic", "xb_female", "xb_income", "intercept__cons"])
sec13_4_glm = sp.glm(f, data=d, family="poisson", robust="robust")

# GMM with firmsize instrumenting private insurance
g = d.dropna(subset=["docvis", "firmsize"] + xs)
Xg = np.column_stack([g[xs].to_numpy(float), np.ones(len(g))])
Zg = np.column_stack([g[["firmsize", "chronic", "female", "income"]].to_numpy(float), np.ones(len(g))])
y = g.docvis.to_numpy(float)
# start from the Poisson fit
b0 = sec13_2_poisson.params[["private", "chronic", "female", "income", "Intercept"]].to_numpy()
gm = sp.gmm(lambda th, _d: Zg * (y - np.exp(Xg @ th))[:, None], b0, method="onestep",
            W=np.linalg.inv(Zg.T @ Zg / len(g)), small=False, param_names=xs + ["_cons"])
print(gm.summary())
sec13_4_gmm = named(gm, [f"xb_{v}" for v in xs + ["_cons"]])

# %% [markdown]
# ### A control function estimated jointly by GMM
#
# First stage for employer or union insurance, the outcome equation with
# the first-stage residual added, and the residual covariance moment — 15
# moments, 15 parameters.

# %%
rx = read_data("mus207mepspresdrugs")
x2 = ["totchr", "age", "female", "blhisp", "linc"]
rx = rx.dropna(subset=["ldrugexp", "hi_empunion", "ssiratio"] + x2)
Z1 = np.column_stack([rx[["ssiratio"] + x2].to_numpy(float), np.ones(len(rx))])
Z2 = np.column_stack([rx[["hi_empunion"] + x2].to_numpy(float), np.ones(len(rx))])
y1, y2 = rx.ldrugexp.to_numpy(float), rx.hi_empunion.to_numpy(float)


def cf_moments(th, _d):
    zpi, xb, gamma = th[:7], th[7:14], th[14]
    v = y2 - Z1 @ zpi
    e = y1 - Z2 @ xb - gamma * v
    return np.column_stack([Z1 * v[:, None], Z2 * e[:, None], v * e])


ols1 = np.linalg.lstsq(Z1, y2, rcond=None)[0]
ols2 = np.linalg.lstsq(Z2, y1, rcond=None)[0]
names = ([f"zpi_{v}" for v in ["ssiratio"] + x2 + ["_cons"]]
         + [f"xb_{v}" for v in ["hi_empunion"] + x2 + ["_cons"]] + ["gamma__cons"])


def cf_jacobian(th, _d):
    zpi, xb, gamma = th[:7], th[7:14], th[14]
    v = y2 - Z1 @ zpi
    e = y1 - Z2 @ xb - gamma * v
    D = np.zeros((15, 15))
    D[:7, :7] = -Z1.T @ Z1
    D[7:14, :7] = gamma * Z2.T @ Z1
    D[7:14, 7:14] = -Z2.T @ Z2
    D[7:14, 14] = -Z2.T @ v
    D[14, :7] = -Z1.T @ e + gamma * Z1.T @ v
    D[14, 7:14] = -Z2.T @ v
    D[14, 14] = -v @ v
    return D / len(y1)


# winitial(unadjusted, independent): block-diagonal (Z'Z/N)^-1 weights
from scipy.linalg import block_diag

n = len(y1)
W = block_diag(np.linalg.inv(Z1.T @ Z1 / n), np.linalg.inv(Z2.T @ Z2 / n), np.eye(1))
cf = sp.gmm(cf_moments, np.r_[ols1, ols2, 0.0], method="onestep", small=False, param_names=names,
            jacobian=cf_jacobian, W=W)
print(cf.summary())
sec13_4_cf = named(cf, names)

# %% [markdown]
# ## 13.5 — Variance estimators
#
# ```stata
# poisson docvis private chronic female income              // observed information
# poisson ..., vce(opg)
# poisson ..., vce(robust)
# poisson ..., vce(cluster age)
# ```

# %%
sec13_5_oim = sp.poisson(f, data=d)
sec13_5_opg = sp.poisson(f, data=d, robust="opg")
sec13_5_robust = sec13_2_poisson
sec13_5_cluster = sp.poisson(f, data=d, cluster="age")
print(pd.DataFrame({"oim": sec13_5_oim.std_errors, "robust": sec13_5_robust.std_errors,
                    "cluster": sec13_5_cluster.std_errors}).round(5))

# %% [markdown]
# ## 13.6 — Predictions

# %%
m = sec13_2_poisson
c = m.predict(d, what="confidence")
d["muhat"] = np.asarray(m.predict(d))
d["muhat2"], d["semuhat2"] = c["yhat"].to_numpy(), c["se"].to_numpy()
sec13_6_pred = summ(d, ["docvis", "muhat", "muhat2", "semuhat2"])
d["resid"] = d.docvis - d.muhat                       # the score residual of a Poisson
sec13_6_resid = summ(d, ["resid"])
y01 = meps[meps.year01 == 1].copy()
y01["muhatyear01"] = np.asarray(m.predict(y01))
sec13_6_year01 = summ(y01, ["docvis", "muhatyear01"])
d["muhatpeq1"] = np.asarray(m.predict(d.assign(private=1)))
sec13_6_peq1 = summ(d, ["muhatpeq1"])
at_values = "Intercept + private*1 + chronic*0 + female*1 + income*10"
sec13_6_nlcom = nl(sp.nlcom(m, f"exp({at_values})"))
idx = sp.lincom(m, at_values)
sec13_6_lincom_eform = lc({"estimate": float(np.exp(idx["estimate"])), "se": float(np.exp(idx["estimate"]) * idx["se"])})

# %% [markdown]
# ## 13.7 — Predictive margins and marginal effects
#
# ```stata
# margins
# margins, at(private=1 chronic=0 female=1 income=10)
# margins private
# margins, dydx(*)
# margins, dydx(*) atmeans
# margins, dydx(*) vce(unconditional)
# ```

# %%
sec13_7_margins = mg(sp.margins_at(m, d, at={}))
sec13_7_at_private = mg(sp.margins_at(m, d, at={"private": 1}))
point = {"private": 1, "chronic": 0, "female": 1, "income": 10}
sec13_7_at_values = mg(sp.margins_at(m, d, at=point))
mp = sp.poisson("docvis ~ C(private) + chronic + female + income", data=d, robust="robust")
sec13_7_margins_private = mg(sp.margins_at(mp, d, at={"private": [0, 1]}))
fv = sp.poisson("docvis ~ C(private) + C(chronic) + C(female) + income", data=d, robust="robust")
sec13_7_ame_fv = mg(sp.margins(fv, d, variables=xs))
sec13_7_ame = mg(sp.margins(m, d, variables=xs))
sec13_7_mem_fv = mg(sp.margins(fv, d, variables=xs, method="mem"))
sec13_7_mer_fv = mg(sp.margins(fv, d, variables=xs, at=point))
sec13_7_ame_fv_unc = mg(sp.margins(fv, d, variables=xs, vce="unconditional"))
print(sp.margins(fv, d, variables=xs))

# %% [markdown]
# ### Finite differences by hand

# %%
mu0 = d.muhat
# income is stored as float in the .dta, so income + 0.01 is rounded to float
income1 = (d.income + 0.01).astype("float32").astype(float)
d["memanual"] = (np.asarray(m.predict(d.assign(income=income1))) - mu0) / 0.01
sec13_7_memanual = summ(d, ["memanual"])
for v in xs:
    delta = d[v].std(ddof=1) / 1000
    d[f"me_{v}"] = (np.asarray(m.predict(d.assign(**{v: d[v].astype(float) + delta}))) - mu0) / delta
sec13_7_mefd = summ(d, [f"me_{v}" for v in xs])

# %% [markdown]
# ### Polynomials and interactions

# %%
poly = sp.poisson("docvis ~ private + chronic + female + income + I(income**2) + I(income**3)",
                  data=d, robust="robust")
b = poly.params
inc = d.income.astype(float)
d["me_income_p"] = np.asarray(poly.predict(d)) * (b["income"] + 2 * b["I(income ** 2)"] * inc
                                                   + 3 * b["I(income ** 3)"] * inc ** 2)
r = summ(d, ["me_income_p"])
sec13_7_poly_me = Fit(r.params.rename(lambda t: t.replace("me_income_p", "me_income")),
                      r.std_errors.rename(lambda t: t.replace("me_income_p", "me_income")))
sec13_7_poly_margins = mg(sp.margins(poly, d, variables=["income"]))

inter = sp.poisson("docvis ~ private + chronic + C(female) + income + C(female):income",
                   data=d, robust="robust")
fem = next(t for t in inter.params.index if t.startswith("C(female)") and ":" not in t)
order = ["private", "chronic", fem, "income", f"{fem}:income", "Intercept"]
sec13_7_inter = Fit(inter.params[order], inter.std_errors[order], nobs=int(inter.nobs))
sec13_7_inter_margins = mg(sp.margins(inter, d, variables=["female", "income"]))

# %% [markdown]
# ### Elasticities at the means
#
# `margins, eyex(income) atmeans` and its relatives, by the delta method.

# %%
means = d[xs].astype(float).mean()
xb = "(Intercept + " + " + ".join(f"{v}*{float(means[v])!r}" for v in xs) + ")"
inc_bar = float(means["income"])
sec13_7_dydx_mean = mg(sp.margins(m, d, variables=["income"], method="mem"))
sec13_7_eyex_mean = nl(sp.nlcom(m, f"income*{inc_bar!r}"))
sec13_7_eydx_mean = nl(sp.nlcom(m, "income"))
sec13_7_dyex_mean = nl(sp.nlcom(m, f"income*{inc_bar!r}*exp({xb})"))

# %% [markdown]
# ## 13.8 — Model diagnostics
#
# ```stata
# estat ic
# qui glm docvis private chronic female income, family(poisson) vce(robust)
# predict upearson, pearson     // also deviance, anscombe
# ```

# %%
sec13_8_pseudor2 = m.model_info["pseudo_r2"]
ic = sp.estat(m, "ic", print_results=False)
sec13_8_aic, sec13_8_bic = ic["AIC"], ic["BIC"]
gl = sp.glm(f, data=d, family="poisson", robust="robust")
d["uraw"] = d.docvis - np.asarray(gl.predict(d))
sec13_8_uraw = summ(d, ["uraw"])
for kind in ("pearson", "deviance", "anscombe"):
    d[f"u{kind}"] = np.asarray(gl.residuals(type=kind))
sec13_8_uother = summ(d, ["upearson", "udeviance", "uanscombe"])

# %%
_ZERO = ("the mean of Poisson score residuals is zero by the first-order conditions: StatsPAI gives "
         "it to 1e-10 or better, Stata about -4e-8; compared on the scale of their standard deviation")
PARITY_NOTES = {"sec13_6_resid": _ZERO, "sec13_8_uraw": _ZERO}
PARITY_ZERO = {"sec13_6_resid": {"mean_resid": "se"}, "sec13_8_uraw": {"mean_uraw": "se"}}

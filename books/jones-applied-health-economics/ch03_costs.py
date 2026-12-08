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
# # Chapters 3 and 12 — Health care costs: regression models and their evaluation
#
# Jones, Rice, Bago d'Uva and Balia, *Applied Health Economics* (2nd ed., 2012),
# Chapters 3 and 12, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Total medical expenditure (`totexp`) of 2,955 people with positive spending
# in the US Medical Expenditure Panel Survey, on age, sex, income, insurance,
# limitations and chronic conditions. Chapter 3 fits the candidate models —
# OLS on costs, on log costs (retransformed with a heteroskedastic smearing
# factor) and on square-root costs, nonlinear least squares and Poisson
# pseudo-ML for an exponential mean, and generalized linear models — and
# Chapter 12 evaluates each one: a link test, a modified Hosmer–Lemeshow test,
# in-sample fit (mean error, RMSE, MAE, R² and a Pearson correlation test),
# and 100-fold cross-validation with the Copas test of the out-of-sample
# predictions. The Stata reference run is [`stata/ch03.do`](stata/ch03.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `reg y $xvars, robust` | `sp.regress(f, d, robust="hc1")` |
# | `nl (y = exp({xb: $xvars one})), vce(robust)` | `sp.nls("y ~ exp({b1}*age + ... + {b0})", d, start=0, vce="robust")` |
# | `poisson y $xvars, vce(robust)` | `sp.poisson(f, d, robust="robust")` |
# | `glm y $xvars, l(power 0.5) f(gamma) vce(robust)` | `sp.glm(f, d, family="gamma", link="sqrt", robust=...)` |
# | `glm ..., l(log) f(gamma)` / `f(gaussian)` / `f(poisson)` | `link="log"`, `family="gaussian"` / `"poisson"` |
# | `test`, `regress y yfv` + `test yfv==1` (Copas) | `sp.test`, `sp.regress` |
# | `xtile idq = dupersid, nq(100)` | Stata's `xtile` rule in pandas (below) |
#
# The folds of the cross-validation are the book's: percentiles of the
# person identifier `dupersid`, so both sides fit the same 100 training
# samples. The numbers agree with Stata 18 except for the gamma GLM with a
# square-root link, which `sp.glm` does not fit (it diverges), and small
# differences that come from Stata's default convergence tolerances (see the
# notes below).
#
# **Not covered.** The generalized gamma regressions (`gengam2`, homo- and
# heteroskedastic), the extended estimating equations (`pglm`) and the
# two-component finite mixture of gamma regressions (`fmm …, mixtureof(gamma)`):
# StatsPAI has no generalized gamma, no EEE and no gamma components in
# `sp.fmm`. The descriptive `tab posexp` and `describe` are left out.
#
# Original code for these chapters: [`AHE_2ed_Ch_3&12.do`](original/AHE_2ed_Ch_3&12.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import f as f_dist
from ahefit import Fit, detail, scalars, summ
from ahe_data import read

PARITY_NOTES = {
    "sec3_5_sqrtgamma": "StatsPAI problem: sp.glm(family='gamma', link='sqrt') diverges (intercept 3e11, "
                        "converged False, no error); Stata glm, link(power 0.5) f(gamma) converges to "
                        "_cons 61.70 (also with information='expected', link='power' or maxiter=1000)",
    "sec12_1_sqrtgamma": "not computed: the sqrt-link gamma GLM does not converge in sp.glm",
    "sec12_2_sqrtgamma": "not computed: the sqrt-link gamma GLM does not converge in sp.glm",
    "sec12_1_ols": "only the mean prediction error differs: it is zero by construction (OLS with a "
                   "constant), 1.5e-12 in Stata and 6.3e-13 here; every other statistic matches to 1e-9",
    "sec12_1_poisson": "only the mean prediction error differs: zero by construction (the Poisson score), "
                       "-1.1e-07 in Stata (its convergence tolerance) and 3.8e-12 here",
    "sec12_1_logpoisson": "only the mean prediction error differs: zero by construction, -3.7e-06 in "
                          "Stata's glm and -6.6e-12 here; everything else agrees to 1e-8",
    "sec12_1_loggamma": "Stata's glm stops at its default tolerance: with ltolerance(1e-14) tolerance(1e-12) "
                        "its _cons moves from 8.374659 to 8.37466, which is sp.glm's 8.3746601; the "
                        "statistics computed from the predictions differ by up to 6e-4 (link chi2)",
    "sec12_2_loggamma": "the same default convergence tolerance of Stata's glm in the 100 cross-validation "
                        "fits; differences up to 3e-5",
    "sec12_1_lognormal": "Stata's glm, f(gaussian) l(log) stops at its default tolerance (_cons 9.0186991; "
                         "9.018719 with ltolerance(1e-14), the same as sp.glm and as Stata's nl); differences "
                         "up to 3e-4",
    "sec12_2_lognormal": "the same default convergence tolerance of Stata's glm in the cross-validation fits "
                         "(differences up to 3e-4; the NLS cross-validation, the same model fitted by nl, "
                         "agrees to 2e-4)",
    "sec12_2_nls": "Stata's nl stops at its default tolerance in some of the 100 cross-validation fits; "
                   "differences up to 2e-4 (copas_F 0.0016545 vs 0.0016548)",
}

d = read("ch3")
xvars = "age female income suppins phylim actlim totchr".split()
rhs = " + ".join(xvars)

# %% [markdown]
# ## Section 3.2 — The data
# Stata: `summ totexp`; `drop if totexp == 0`; `summ totexp, detail`

# %%
sec3_1_summ = summ(d, ["totexp"])
sec3_1_pos = scalars(N=(d["totexp"] > 0).sum())
d = d[d["totexp"] != 0].copy()
sec3_1_detail = scalars(**detail(d, "totexp"))
print(sec3_1_detail.params.round(2).to_string())

d["y"] = d["totexp"].astype(float)
d["lny"] = d["ltotexp"].astype(float)
d["sqrty"] = (d["y"] ** 0.5).astype(np.float32).astype(float)  # gen sqrty = y^0.5 (float)
d = d.dropna(subset=["totexp"] + xvars).reset_index(drop=True)
for v in xvars:
    d[v] = d[v].astype(float)


def xtile(x, nq):
    """Stata's ``xtile``: group k when the k-1-th and k-th ``_pctile`` cut points bracket x
    (a value equal to a cut point falls in the lower group)."""
    x = np.asarray(x, dtype=float)
    s = np.sort(x[~np.isnan(x)])
    n = len(s)
    cuts = []
    for k in range(1, nq):
        p = n * k / nq
        cuts.append((s[int(p) - 1] + s[int(p)]) / 2 if p == int(p) else s[int(np.ceil(p)) - 1])
    return 1 + (x[:, None] > np.array(cuts)[None, :]).sum(axis=1)


V = 100
GLM_VCE = "robust"  # Stata glm vce(robust): the observed-information sandwich, no df factor
d["idq"] = xtile(d["dupersid"], V)

# %% [markdown]
# ### The book's evaluation programs
# `lnkt` (link test: regress the outcome on the prediction and its square, robust; test the
# square), `hoslem` (regress the prediction error on ten dummies for the deciles of the
# prediction, robust, no constant; F test), `evaluate` (MPE, RMSE, MAPE, R² of the outcome on
# the prediction, and the test of the slope of the error on the prediction) and the Copas test
# (regress the outcome on the cross-validated prediction; test slope = 1).


# %%
def lnkt(y, p):
    s = pd.DataFrame({"y": np.asarray(y, float), "p": np.asarray(p, float)})
    s["p2"] = s["p"] ** 2
    t = sp.test(sp.regress("y ~ p + p2", s, robust="hc1"), "p2 = 0")
    return {"link_F": t["statistic"], "link_p": t["pvalue"]}


def hoslem(y, p):
    s = pd.DataFrame({"e": np.asarray(y, float) - np.asarray(p, float), "g": xtile(p, 10)})
    grs = [f"gr{k}" for k in range(1, 11)]
    for k, g in enumerate(grs, 1):
        s[g] = (s["g"] == k).astype(float)
    r = sp.regress("e ~ " + " + ".join(grs) + " - 1", s, robust="hc1")
    F = sp.test(r, [f"{g} = 0" for g in grs])["statistic"]
    return {"hl_F": F, "hl_p": float(f_dist.sf(F, 10, len(s) - 10))}


def evaluate(y, p):
    s = pd.DataFrame({"a": np.asarray(y, float), "p": np.asarray(p, float)})
    s["e"] = s["a"] - s["p"]
    return {"mpe": s["e"].mean(), "rmse": np.sqrt((s["e"] ** 2).mean()), "mape": s["e"].abs().mean(),
            "r2": sp.regress("a ~ p", s).diagnostics["R-squared"],
            "corp": sp.test(sp.regress("e ~ p", s), "p = 0")["pvalue"]}


def copas(yfv):
    s = pd.DataFrame({"y": d["y"].to_numpy(), "yfv": yfv})
    t = sp.test(sp.regress("y ~ yfv", s), "yfv = 1")
    return scalars(copas_F=t["statistic"], copas_p=t["pvalue"], **evaluate(d["y"], yfv))


def xb(r, data):
    """The linear index x'b of a fitted model on ``data``."""
    b = pd.Series(r.params, dtype=float)
    const = next(c for c in ("Intercept", "_cons", "const", "b0") if c in b.index)
    return b[const] + data[xvars].to_numpy(float) @ b[xvars].to_numpy()


def crossval(fit, predict):
    """100-fold cross-validation: ``fit`` on all folds but one, ``predict`` (from the fit and the
    whole sample) the values that are kept for the held-out fold."""
    yfv = np.zeros(len(d))
    for i in range(1, V + 1):
        out = (d["idq"] == i).to_numpy()
        yfv[out] = np.asarray(predict(fit(d[~out])), float)[out]
    return yfv


# %% [markdown]
# ## Section 3.3 — Linear regression on costs, log costs and square-root costs
# The log model is retransformed with a smearing factor that depends on the linear index
# (`reg exp(lny - xb) xb`), and the square-root model adds the fitted squared residual.

# %%
rf = lambda dep: (lambda s: sp.regress(f"{dep} ~ {rhs}", s, robust="hc1"))

r = rf("y")(d)
sec3_3_ols = r
yhat = xb(r, d)
sec12_1_ols = scalars(**lnkt(d["y"], yhat), **hoslem(d["y"], yhat), **evaluate(d["y"], yhat))
sec12_2_ols = copas(crossval(rf("y"), lambda r: xb(r, d)))
r


# %%
def smear_log(r):
    """exp(xb) times the fitted value of regressing exp(lny - xb) on xb (all observations)."""
    s = pd.DataFrame({"xb": xb(r, d)})
    s["e"] = np.exp(d["lny"] - s["xb"])
    return np.exp(s["xb"]) * sp.regress("e ~ xb", s).predict(s)


def smear_sqrt(r):
    """xb squared plus the fitted value of regressing (sqrty - xb)^2 on xb."""
    s = pd.DataFrame({"xb": xb(r, d)})
    s["e"] = (d["sqrty"] - s["xb"]) ** 2
    return s["xb"] ** 2 + sp.regress("e ~ xb", s).predict(s)


r = rf("lny")(d)
sec3_3_log = r
yhatd = smear_log(r)
sec12_1_log = scalars(**lnkt(d["lny"], xb(r, d)), **hoslem(d["y"], yhatd), **evaluate(d["y"], yhatd))
sec12_2_log = copas(crossval(rf("lny"), smear_log))

r = rf("sqrty")(d)
sec3_3_sqrt = r
yhatd = smear_sqrt(r)
sec12_1_sqrt = scalars(**lnkt(d["sqrty"], xb(r, d)), **hoslem(d["y"], yhatd), **evaluate(d["y"], yhatd))
sec12_2_sqrt = copas(crossval(rf("sqrty"), smear_sqrt))
print(sec12_1_log.params.round(4).to_string())

# %% [markdown]
# ## Section 3.4 — Exponential conditional mean: nonlinear least squares and Poisson
# The link test of these models regresses log costs on the predicted level, as the book's
# code does.

# %%
nls_formula = "y ~ exp(" + " + ".join(f"{{{v}}}*{v}" for v in xvars) + " + {_cons})"
nls_start = dict.fromkeys(xvars + ["_cons"], 0.0)  # Stata nl starts at zero
fit_nls = lambda s: sp.nls(nls_formula, s.reset_index(drop=True), start=nls_start, vce="robust")
r = fit_nls(d)
sec3_4_nls = r
yhat = np.exp(xb(r, d))
sec12_1_nls = scalars(**lnkt(d["lny"], yhat), **hoslem(d["y"], yhat), **evaluate(d["y"], yhat))
sec12_2_nls = copas(crossval(fit_nls, lambda r: np.exp(xb(r, d))))
r

# %%
fit_pois = lambda s: sp.poisson(f"y ~ {rhs}", s, robust="robust")
r = fit_pois(d)
sec3_4_poisson = r
yhat = np.exp(xb(r, d))
sec12_1_poisson = scalars(**lnkt(d["lny"], yhat), **hoslem(d["y"], yhat), **evaluate(d["y"], yhat))
sec12_2_poisson = copas(crossval(fit_pois, lambda r: np.exp(xb(r, d))))
r

# %% [markdown]
# ## Section 3.5 — Generalized linear models
# Square-root and log links with gamma, Gaussian and Poisson variance functions, robust standard
# errors. The GLM link test (`lnktglm`) refits the GLM of costs on the linear index and its
# square, with model-based (observed-information) standard errors, and tests the square.

# %%
GLMS = {"sqrtgamma": ("sqrt", "gamma"), "loggamma": ("log", "gamma"),
        "lognormal": ("log", "gaussian"), "logpoisson": ("log", "poisson")}
inv = {"sqrt": lambda e: e ** 2, "log": np.exp}


def lnktglm(xbh, link, family):
    s = pd.DataFrame({"y": d["y"].to_numpy(), "p": np.asarray(xbh, float)})
    s["p2"] = s["p"] ** 2
    t = sp.test(sp.glm("y ~ p + p2", s, family=family, link=link), "p2 = 0")
    return {"link_chi2": t["statistic"], "link_p": t["pvalue"]}


glm_fits = {}
for nm, (link, fam) in GLMS.items():
    fit = lambda s, link=link, fam=fam: sp.glm(f"y ~ {rhs}", s, family=fam, link=link, robust=GLM_VCE)
    r = fit(d)
    glm_fits[nm] = r
    yh = xb(r, d)
    yhat = inv[link](yh)
    globals()[f"sec3_5_{nm}"] = r
    if not r.model_info.get("converged", True):
        # sp.glm does not converge for the gamma GLM with a square-root link (see the
        # StatsPAI problem report); its evaluation is left out rather than computed from a
        # diverged fit.
        print(f"{nm}: sp.glm did not converge; intercept {r.params['Intercept']:.4g}")
        continue
    globals()[f"sec12_1_{nm}"] = scalars(**lnktglm(yh, link, fam), **hoslem(d["y"], yhat),
                                       **evaluate(d["y"], yhat))
    globals()[f"sec12_2_{nm}"] = copas(crossval(fit, lambda r, link=link: inv[link](xb(r, d))))
glm_fits["loggamma"]

# %% [markdown]
# ## Chapter 12 — Comparing the models
# In-sample link and Hosmer–Lemeshow tests and fit, and the 100-fold cross-validated fit with the
# Copas test.

# %%
MODELS = ["ols", "log", "sqrt", "nls", "poisson", "sqrtgamma", "loggamma", "lognormal", "logpoisson"]
pd.DataFrame({m: pd.concat([globals()[f"sec12_1_{m}"].params,
                            globals()[f"sec12_2_{m}"].params.add_prefix("cv_")])
              for m in MODELS if f"sec12_1_{m}" in globals()}).T.round(4)

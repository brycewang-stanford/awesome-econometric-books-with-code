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
# # Chapter 10 — Endogeneity and selection: doctor visits and insurance
#
# Cameron and Trivedi, *Regression Analysis of Count Data* (2nd ed.),
# Chapter 10, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch10.do`](stata/ch10.do) is the Stata reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. Data: doctor
# visits of 3,629 elderly Americans in the 2003 Medical Expenditure Panel
# Survey (Deb and Trivedi 2006), after dropping visits above 70 and people
# with both private insurance and Medicaid.
#
# | Stata | StatsPAI |
# |---|---|
# | `poisson y d x, vce(robust)`; `nbreg ...` | `sp.poisson(f, data=d, robust="robust")`; `sp.nbreg(...)` |
# | `regress d z x, vce(robust)`; `predict r, residuals` | `sp.regress(f, data=d, robust="hc1")`; `.residuals()` |
# | `gmm (y - exp({xb: d x}+{b0})), instruments(z x) onestep \| twostep` | `sp.ivpoisson(d, y, x, endog, instruments, method="onestep" \| "twostep")` |
# | `gmm ((y / exp({xb: d x}+{b0})) - 1), instruments(z x)` | `sp.ivpoisson(..., errors="multiplicative")` |
# | `estat overid` | `model_info["j_stat"]` |
# | `probit d x z`; `nl (y = exp(...)*(...))` | `sp.probit(...)`; `sp.nls(callable, data, y=...)` |
#
# How the book's numbers compare: Table 10.1 reports bootstrap standard
# errors (400 replications) for the two control-function columns; here both
# programs report the default robust standard errors of the second step,
# which ignore the first-step estimation. The two-step GMM runs use a tight
# Stata convergence tolerance (`conv_ptol(1e-10) conv_vtol(1e-12)`): at the
# default Stata stops a few 1e-5 short.
#
# Not covered: the bootstrap standard errors of the control-function
# estimators (different random draws in the two programs), and the
# multinomial treatment-effects model `mtreatreg` of Table 10.2
# (simulated maximum likelihood with a multinomial-logit selection
# equation; StatsPAI has no such estimator).
#
# Original code for this chapter: [`racd10.do`](original/racd10.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm

from racd_data import read
from racdfit import nbfull, relabel, summ

d = read("racd10data").astype(float)
d = d[(d.docvis <= 70) & ~((d.private == 1) & (d.medicaid == 1))].reset_index(drop=True)
XE = ["medicaid", "age", "age2", "educyr", "actlim", "totchr"]
XE2 = ["age", "age2", "educyr", "actlim", "totchr"]

# %% [markdown]
# ## 10.5.1 The data
#
# ```stata
# drop if docvis > 70
# drop if private==1 & medicaid==1
# summarize
# ```

# %%
sec10_5_summ = summ(d, ["docvis", "private"] + XE + ["income", "ssiratio"])
print(pd.Series(sec10_5_summ.params).round(3).head(14))

# %% [markdown]
# ## 10.5.2 One endogenous regressor (Table 10.1)
#
# Exogenous Poisson and NB2 first.
#
# ```stata
# poisson docvis private $XLISTEXOG, vce(robust)
# nbreg docvis private $XLISTEXOG, vce(robust)
# ```

# %%
f = "docvis ~ " + " + ".join(["private"] + XE)
p = sp.poisson(f, data=d, robust="robust")
sec10_5_poisson = p
sec10_5_poisson_ll = p.model_info["ll"]
nb = sp.nbreg(f, data=d, robust="robust")
sec10_5_nb2 = nbfull(nb, "docvis", ["private"] + XE + ["_cons"])
sec10_5_nb2_ll = nb.model_info["ll"]
print(p.summary())

# %% [markdown]
# ### Control function: add the first-stage residual
#
# ```stata
# regress private income ssiratio $XLISTEXOG, vce(robust)
# predict pres, residuals
# poisson docvis private $XLISTEXOG pres, vce(robust)
# nbreg docvis private $XLISTEXOG pres, vce(robust)
# ```
# The book bootstraps the standard errors of the second step; the robust
# standard errors below treat `pres` as data.

# %%
fs = sp.regress("private ~ " + " + ".join(["income", "ssiratio"] + XE), data=d, robust="hc1")
sec10_5_first = fs
d["pres"] = np.asarray(fs.residuals(), dtype=float)
fcf = f + " + pres"
sec10_5_pcf = sp.poisson(fcf, data=d, robust="robust")
sec10_5_nbcf = nbfull(sp.nbreg(fcf, data=d, robust="robust"), "docvis", ["private"] + XE + ["pres", "_cons"])
print(sec10_5_pcf.summary())

# %% [markdown]
# ### GMM with additive and multiplicative errors
#
# ```stata
# gmm (docvis - exp({xb:private $XLISTEXOG}+{b0})), ///
#   instruments(income ssiratio $XLISTEXOG) onestep vce(robust)
# gmm ..., twostep vce(robust)
# estat overid
# gmm ((docvis / exp({xb:private $XLISTEXOG}+{b0})) - 1), ...
# ```
# `sp.ivpoisson` is Stata's `ivpoisson gmm`: the same moments,
# `(y - exp(x'b)) z` and `(y / exp(x'b) - 1) z`, and the same weights.

# %%
GN = [f"xb_{v}" for v in ["private"] + XE] + ["b0__cons"]


def ivp(endog, exog, errors, method):
    m = sp.ivpoisson(d, y="docvis", x=exog, endog=endog, instruments=["income", "ssiratio"],
                     errors=errors, method=method, vce="robust", tol=1e-12)
    cons = next(c for c in m.params.index if c in ("_cons", "const", "Intercept"))
    names = [f"xb_{v}" for v in endog + exog] + ["b0__cons"]
    return m, relabel(m, names, endog + exog + [cons])


ga1, sec10_5_gmm_add1 = ivp(["private"], XE, "additive", "onestep")
ga2, sec10_5_gmm_add2 = ivp(["private"], XE, "additive", "twostep")
sec10_5_gmm_add2_j = ga2.model_info["j_stat"]
gm1, sec10_5_gmm_mult1 = ivp(["private"], XE, "multiplicative", "onestep")
gm2, sec10_5_gmm_mult2 = ivp(["private"], XE, "multiplicative", "twostep")
sec10_5_gmm_mult2_j = gm2.model_info["j_stat"]
print(pd.DataFrame({"add 1S": sec10_5_gmm_add1.params, "mult 1S": sec10_5_gmm_mult1.params,
                    "add 2S": sec10_5_gmm_add2.params, "mult 2S": sec10_5_gmm_mult2.params}).round(4))
print("J (additive, multiplicative):", round(sec10_5_gmm_add2_j, 3), round(sec10_5_gmm_mult2_j, 3))

# %% [markdown]
# ### Aside: Terza's two-step estimator
#
# A probit for `private` (without `medicaid`, which predicts failure
# perfectly), then nonlinear least squares with the selection correction
# `Φ(θ + ẑ'γ) / Φ(ẑ'γ)` for the insured and `(1 − Φ(θ + ẑ'γ)) / (1 − Φ(ẑ'γ))`
# for the others.
#
# ```stata
# probit private $XLISTEXOG2 income ssiratio
# predict hat, xb
# nl (docvis = exp({xb: private $XLISTEXOG2}+{b0})*( private*normal({theta}+hat)/normal(hat) ///
#    + (1-private)*(1-normal({theta}+hat))/(1-normal(hat)) ))
# ```

# %%
pr = sp.probit("private ~ " + " + ".join(XE2 + ["income", "ssiratio"]), data=d)
sec10_5_terza_probit = pr
cons = next(c for c in pr.params.index if c in ("_cons", "const", "Intercept"))
d["hat"] = pr.params[cons] + d[XE2 + ["income", "ssiratio"]].to_numpy() @ pr.params[XE2 + ["income", "ssiratio"]].to_numpy()
XT = ["private"] + XE2


def terza(c, data):
    xb = c["b0"] + sum(c[v] * data[v] for v in XT)
    h = data.hat
    sel = (data.private * norm.cdf(c["theta"] + h) / norm.cdf(h)
           + (1 - data.private) * (1 - norm.cdf(c["theta"] + h)) / (1 - norm.cdf(h)))
    return np.exp(xb) * sel


p0 = sp.poisson("docvis ~ " + " + ".join(XT), data=d)
start = {**{v: float(p0.params[v]) for v in XT}, "b0": float(p0.params["_cons"]), "theta": 0.0}
tz = sp.nls(terza, d, y="docvis", start=start)
sec10_5_terza_nl = relabel(tz, [f"xb_{v}__cons" for v in XT] + ["b0__cons", "theta__cons"], XT + ["b0", "theta"])
print(tz.summary())

# %% [markdown]
# ## 10.5.3 Two endogenous regressors (Table 10.2)
#
# ```stata
# regress private income ssiratio $XLISTEXOG2, vce(robust)
# predict pres1, residuals
# regress medicaid income ssiratio $XLISTEXOG2, vce(robust)
# predict pres2, residuals
# poisson docvis private medicaid $XLISTEXOG2 pres1 pres2, vce(robust)
# gmm (docvis - exp({xb:private medicaid $XLISTEXOG2}+{b0})), ///
#   instruments(income ssiratio $XLISTEXOG2) onestep vce(robust)
# gmm ((docvis / exp({xb:private medicaid $XLISTEXOG2}+{b0})) - 1), ...
# ```

# %%
fz = " + ".join(["income", "ssiratio"] + XE2)
d["pres1"] = np.asarray(sp.regress("private ~ " + fz, data=d, robust="hc1").residuals(), dtype=float)
fm = sp.regress("medicaid ~ " + fz, data=d, robust="hc1")
sec10_5_first_medicaid = fm
d["pres2"] = np.asarray(fm.residuals(), dtype=float)
sec10_5_pcf2 = sp.poisson("docvis ~ " + " + ".join(["private", "medicaid"] + XE2 + ["pres1", "pres2"]),
                          data=d, robust="robust")
_, sec10_5_gmm2_add = ivp(["private", "medicaid"], XE2, "additive", "onestep")
_, sec10_5_gmm2_mult = ivp(["private", "medicaid"], XE2, "multiplicative", "onestep")
print(pd.DataFrame({"Poisson CF": pd.Series(sec10_5_pcf2.params),
                    "GMM add": sec10_5_gmm2_add.params.set_axis(["private", "medicaid"] + XE2 + ["_cons"]),
                    "GMM mult": sec10_5_gmm2_mult.params.set_axis(["private", "medicaid"] + XE2 + ["_cons"])}).round(4))

# %%
PARITY_NOTES = {
    "sec10_5_terza_nl": "StatsPAI difference: sp.nls (Levenberg-Marquardt) stops just short of the "
                        "minimum along the flat age / age2 / constant direction: residual sum of squares "
                        "136191.375505 against Stata's 136191.375495; age 0.28165 against 0.28162, "
                        "constant -9.6174 against -9.6163. StatsPAI main reaches Stata's minimum",
}

# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 10 — Dichotomous or binary responses
#
# Rabe-Hesketh & Skrondal (2022), Chapter 10, with StatsPAI: logit, probit
# and the binomial GLM for women's labour-force participation
# (`womenlf.dta`); then the toenail-infection trial (`toenail.dta`):
# a cluster-robust population-averaged logit, the random-intercept logit by
# adaptive quadrature (30 points) and by the Laplace approximation, the
# latent-response intraclass correlation, conditional logistic regression
# and GEE. Stata reference run: [`stata/ch10.do`](stata/ch10.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `logit` / `probit` / `glm ..., family(binomial)` | `sp.logit` / `sp.probit` / `sp.glm(..., family="binomial")` |
# | `logit ..., vce(cluster patient)` | `sp.logit(..., cluster="patient")` |
# | `xtlogit ..., intpoints(30)` | `sp.panel_logit(df, y, X, id="patient", time="visit", method="re", n_quadrature=30)` |
# | `melogit ..., intpoints(30)` | `sp.melogit(df, y, X, "patient", nAGQ=30)` |
# | `lincom` after `melogit` | `sp.lincom(fit, "treatment + 20*trt_month")` |
# | `melogit ..., intmethod(laplace)` | `sp.melogit(..., nAGQ=1)` |
# | `estat icc` | `sp.icc(fit)` |
# | `clogit ..., group(patient)` | `sp.clogit(..., group="patient")` |
# | `xtgee ..., family(binomial) corr(exchangeable) vce(robust)` | `sp.gee(..., family="binomial", corstr="exchangeable")` |
#
# `nAGQ` is adaptive quadrature centred at the mode and scaled by the
# curvature there, Stata's `intmethod(mcaghermite)`; the book's `melogit`
# uses Stata's default, `mvaghermite` (mean and variance). With 30 points
# the two rules still give slightly different log likelihoods on the
# toenail data (-625.3971 against -625.3856), so the 30-point fit is
# compared with both: the book's command and the same command with
# `intmethod(mcaghermite)`. Against the latter StatsPAI's log likelihood
# is 4e-5 higher, because Stata keeps the adaptive nodes fixed within
# each Newton step. `xtlogit` uses `mvaghermite`, as
# `sp.panel_logit(intmethod="mvaghermite")` does.
#
# Not ported: the median odds ratio
# (arithmetic on the variance), empirical Bayes predictions and predicted
# probabilities (10.11–10.12), and the `gllamm` fits.
#
# Original code for this chapter: [`ch10.do`](original/ch10.do) and
# [`ch10table.do`](original/ch10table.do)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

import rh_data
from rhfit import fx, lc, mevar, scalars

w = rh_data.load("womenlf").astype({"workstat": float, "husbinc": float, "chilpres": float})
w["workstat"] = (w["workstat"] > 0).astype(float)

# %% [markdown]
# ## 10.2 Single-level models

# %%
X = ["husbinc", "chilpres"]
fit = sp.logit("workstat ~ husbinc + chilpres", data=w)
print(fit.summary())
sec10_2_logit = fx(fit, X)
sec10_2_logit_ll = scalars(ll=fit.diagnostics["Log-Likelihood"])
sec10_2_glm = fx(sp.glm("workstat ~ husbinc + chilpres", data=w, family="binomial"), X)
sec10_2_probit = fx(sp.probit("workstat ~ husbinc + chilpres", data=w), X)

# %% [markdown]
# ## 10.5–10.10 The toenail trial

# %%
df = rh_data.load("toenail").astype(float)
df["trt_month"] = (df["treatment"] * df["month"]).astype("float32").astype(float)
T = ["treatment", "month", "trt_month"]
fit = sp.logit("outcome ~ treatment + month + trt_month", data=df, cluster="patient")
sec10_5_logit_cluster = fx(fit, T)
xl = sp.panel_logit(df, "outcome", T, id="patient", time="visit", method="re", n_quadrature=30)
sec10_6_xtlogit = fx(xl, T)
sec10_6_xtlogit_ll = scalars(ll=xl.model_info["log_likelihood"])
m = sp.melogit(df, "outcome", T, "patient", nAGQ=30)
print(m.summary())
sec10_6_melogit = fx(m, T)
sec10_6_melogit_var = mevar(m)
sec10_6_melogit_ll = scalars(ll=m.log_likelihood)
# 10.9.1 the treatment effect at month 20
sec10_9_lincom = lc(sp.lincom(m, "treatment + 20*trt_month"))
icc = sp.icc(m)
print(icc)
sec10_8_icc = scalars(icc=icc.estimate, se=icc.se)
# The same fit against Stata's mode-curvature rule, intmethod(mcaghermite)
sec10_6_melogit_mcag = fx(m, T)
sec10_6_melogit_mcag_var = mevar(m)
sec10_6_melogit_mcag_ll = scalars(ll=m.log_likelihood)
m = sp.melogit(df, "outcome", T, "patient", nAGQ=1)
sec10_10_laplace = fx(m, T)
sec10_10_laplace_var = mevar(m)
sec10_10_laplace_ll = scalars(ll=m.log_likelihood)

# %% [markdown]
# ## 10.13 Conditional logistic regression and GEE

# %%
fit = sp.clogit("outcome ~ month + trt_month", data=df, group="patient")
print(fit.summary())
sec10_13_clogit = fx(fit, ["month", "trt_month"])
fit = sp.gee("outcome ~ treatment + month + trt_month", df, id="patient", family="binomial",
             corstr="exchangeable", time="visit", tol=1e-12, maxiter=1000, dof_correction=False,
             ssc="stata")
print(fit.summary())
sec10_13_gee = fx(fit, T)

_aghq = ("a different quadrature rule, not a different model: sp.melogit's nAGQ=30 is Stata's "
         "intmethod(mcaghermite) (see sec10_6_melogit_mcag); with the book's default mvaghermite Stata's log "
         "likelihood is -625.3856 against StatsPAI's -625.3971, and the estimates and SEs move in the third digit")
_mcag = ("the same quadrature rule; StatsPAI's log likelihood is 4e-5 higher (-625.397094 vs Stata's -625.397133): "
         "Stata keeps the adaptive nodes fixed within each Newton step and stops just short of the maximum "
         "(see the Notes of sp.meglm), so var(_cons) is 16.065 vs 16.055 and the coefficients move by up to "
         "2.8e-3 relative")
PARITY_NOTES = {
    "sec10_5_logit_cluster": "the treatment coefficient is -0.00058; the relative difference 1.4e-4 is 8e-8 in "
                             "absolute terms (optimizer stopping point)",
    "sec10_6_melogit": _aghq,
    "sec10_6_melogit_var": _aghq,
    "sec10_6_melogit_mcag": _mcag,
    "sec10_6_melogit_mcag_var": _mcag,
    "sec10_9_lincom": "lincom after the 30-point melogit fit (see sec10_6_melogit)",
    "sec10_8_icc": "follows from var(_cons) of the 30-point fit (see sec10_6_melogit)",
    "sec10_10_laplace": "same Laplace log likelihood (-627.8089); estimates differ by 4e-5 (flat likelihood, "
                        "optimizer stopping points)",
    "sec10_10_laplace_var": "as sec10_10_laplace",
}

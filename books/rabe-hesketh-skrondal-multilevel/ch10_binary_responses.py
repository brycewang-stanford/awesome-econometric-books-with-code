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
# | `xtlogit` / `melogit ..., intpoints(30)` | `sp.melogit(df, y, X, "patient", nAGQ=30)` |
# | `melogit ..., intmethod(laplace)` | `sp.melogit(..., nAGQ=1)` |
# | `estat icc` | `sp.icc(fit)` |
# | `clogit ..., group(patient)` | `sp.clogit(..., group="patient")` |
# | `xtgee ..., family(binomial) corr(exchangeable) vce(robust)` | `sp.gee(..., family="binomial", corstr="exchangeable")` |
#
# Not ported: `lincom` after `melogit` (10.9.1: `sp.lincom` refuses the
# `MEGLMResult`, which has no `std_errors`), the median odds ratio
# (arithmetic on the variance), empirical Bayes predictions and predicted
# probabilities (10.11–10.12), and the `gllamm` fits.
#
# Original code for this chapter: [`ch10.do`](original/ch10.do) and
# [`ch10table.do`](original/ch10table.do)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

import rh_data
from rhfit import fx, mevar, scalars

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
m = sp.melogit(df, "outcome", T, "patient", nAGQ=30)
print(m.summary())
sec10_6_xtlogit = fx(m, T)
sec10_6_xtlogit_ll = scalars(ll=m.log_likelihood)
sec10_6_melogit = fx(m, T)
sec10_6_melogit_var = mevar(m)
sec10_6_melogit_ll = scalars(ll=m.log_likelihood)
icc = sp.icc(m)
print(icc)
sec10_8_icc = scalars(icc=icc.estimate, se=icc.se)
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
             corstr="exchangeable", time="visit", tol=1e-12, maxiter=1000, dof_correction=False)
print(fit.summary())
sec10_13_gee = fx(fit, T)

_aghq = ("StatsPAI problem: with nAGQ=30 sp.melogit stops at log likelihood -625.3971, below Stata's "
         "-625.3856 (xtlogit and melogit agree), so the estimates differ by up to 2e-3 and the SEs by up to 1e-2; "
         "nAGQ=12 gives -625.76, so the adaptive quadrature itself is inaccurate for this data (var(_cons) = 16)")
PARITY_NOTES = {
    "sec10_5_logit_cluster": "the treatment coefficient is -0.00058; the relative difference 1.4e-4 is 8e-8 in "
                             "absolute terms (optimizer stopping point)",
    "sec10_6_xtlogit": _aghq,
    "sec10_6_melogit": _aghq,
    "sec10_6_melogit_var": _aghq,
    "sec10_8_icc": "follows from var(_cons) of the 30-point fit (see sec10_6_melogit)",
    "sec10_10_laplace": "same Laplace log likelihood (-627.8089); estimates differ by 4e-5 (flat likelihood, "
                        "optimizer stopping points)",
    "sec10_10_laplace_var": "as sec10_10_laplace",
    "sec10_13_clogit": "StatsPAI problem: sp.clogit keeps only groups with exactly one positive outcome (a "
                       "discrete-choice likelihood) and silently drops the other 92 of the 115 informative patients; "
                       "Stata's clogit uses every group with variation (767 observations)",
    "sec10_13_gee": "coefficients identical; sp.gee's robust SEs lack Stata's G/(G-1) factor (G = 294)",
}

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
# # Chapter 6 — Marginal models
#
# Rabe-Hesketh & Skrondal (2022), Chapter 6, with StatsPAI: the covariance
# structure of log wages over eight years (`wagepan.dta`) and models for
# long panels of OECD countries (`garrett.dta`). Ported: the random-
# intercept and random-coefficient structures, GEE with AR(1) and
# exchangeable working correlations, and panel-corrected standard errors
# with and without AR(1) errors. Stata reference run:
# [`stata/ch06.do`](stata/ch06.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `mixed ... \|\| nr:, mle` | `sp.mixed(..., "nr", method="ml")` |
# | `mixed ... \|\| nr: yeart, cov(un) mle` | `sp.mixed(..., x_random=["yeart"], method="ml")` |
# | `xtgee ..., corr(ar 1) vce(robust)` | `sp.gee(f, df, id="nr", corstr="ar1", time="year")` |
# | `xtpcse y x [, correlation(ar1)]` | `sp.xtpcse(df, y, x, id=, time= [, correlation="ar1"])` |
#
# | `mixed ... \|\| nr:, noconstant residuals(unstructured \| exchangeable \| ar 1, t(yeart))` | `sp.mixed(..., noconstant=True, residuals="unstructured" \| "exchangeable" \| "ar1", residuals_time="yeart")` |
# | `mixed ..., residuals(independent, by(g))` | `sp.mixed(..., residuals="independent", residuals_by="g")` |
#
# The marginal models of 6.3–6.4 are compared by their fixed effects and
# log likelihoods. Not ported: the `ma 1`, `banded` and `toeplitz` residual
# structures (6.3.5–6.3.6), which `sp.mixed` does not have; the model
# comparison table of 6.5; and `mixed ..., residuals(ar 1) vce(robust)` in
# 6.6 (`sp.mixed` takes `vce="robust"` only without a residual structure).
#
# Original code for this chapter: [`ch6.do`](original/ch6.do)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

import rh_data
from rhfit import fx, scalars, vc

df = rh_data.load("wagepan").astype(float)
df["educt"] = df["educ"] - 12
df["yeart"] = df["year"] - 1980
X = ["black", "hisp", "union", "married", "exper", "yeart", "educt"]

# %% [markdown]
# ## 6.3 Random-intercept and random-coefficient structures

# %%
fit = sp.mixed(df, "lwage", X, "nr", method="ml")
sec6_3_ri = fx(fit, X)
sec6_3_ri_vc = vc(fit)
sec6_3_ri_ll = scalars(ll=fit.log_likelihood)
fit = sp.mixed(df, "lwage", X, "nr", x_random=["yeart"], method="ml")
print(fit.summary())
sec6_3_rc = fx(fit, X)
sec6_3_rc_vc = vc(fit)
sec6_3_rc_ll = scalars(ll=fit.log_likelihood)

# %% [markdown]
# ## 6.3–6.4 Residual covariance structures
#
# ```stata
# mixed lwage ... || nr:, noconstant residuals(unstructured, t(yeart)) mle
# mixed lwage ... || nr:, noconstant residuals(exchangeable) mle
# mixed lwage ... || nr:, noconstant residuals(ar 1, t(yeart)) mle
# mixed lwage ... || nr:, residuals(ar 1, t(yeart)) mle
# mixed lwage ... || nr: yeart, covariance(unstructured) residuals(independent, by(yeart)) mle
# generate ethnic = black*1 + hisp*2
# mixed lwage ... || nr:, residuals(independent, by(ethnic)) mle
# mixed lwage ... || nr:, noconstant residuals(ar 1, t(yeart) by(ethnic)) mle
# ```

# %%
df["ethnic"] = df["black"] + 2 * df["hisp"]
structures = {
    "sec6_3_un": dict(noconstant=True, residuals="unstructured", residuals_time="yeart"),
    "sec6_3_exch": dict(noconstant=True, residuals="exchangeable"),
    "sec6_3_ar1": dict(noconstant=True, residuals="ar1", residuals_time="yeart"),
    "sec6_4_ri_ar1": dict(residuals="ar1", residuals_time="yeart"),
    "sec6_4_rc_het": dict(x_random=["yeart"], residuals="independent", residuals_by="yeart"),
    "sec6_4_ri_het": dict(residuals="independent", residuals_by="ethnic"),
    "sec6_4_ar1_by": dict(noconstant=True, residuals="ar1", residuals_time="yeart",
                          residuals_by="ethnic"),
}
for name, kw in structures.items():
    fit = sp.mixed(df, "lwage", X, "nr", method="ml", **kw)
    globals()[name] = fx(fit, X)
    globals()[f"{name}_ll"] = scalars(ll=fit.log_likelihood)
    print(f"{name}: log likelihood {fit.log_likelihood:.4f}")

# %% [markdown]
# ## 6.6 Generalized estimating equations

# %%
f = "lwage ~ " + " + ".join(X)
# xtgee stops at a relative change of 1e-6 by default; both sides are run to
# 1e-12. Stata divides the scale and correlation moments by N (no `nmp`):
# dof_correction=False.
fit = sp.gee(f, df, id="nr", corstr="ar1", time="year", tol=1e-12, maxiter=1000,
             dof_correction=False,
             ssc="stata")
print(fit.summary())
sec6_6_gee_ar1 = fx(fit, X)
fit = sp.gee(f, df, id="nr", corstr="exchangeable", time="year", tol=1e-12, maxiter=1000,
             dof_correction=False,
             ssc="stata")
sec6_6_gee_exch = fx(fit, X)

# %% [markdown]
# ## 6.7 Long panels: panel-corrected standard errors

# %%
g = rh_data.load("garrett").astype(float)
g["left_organ"] = (g["leftpow"] * g["organ"]).astype("float32").astype(float)
Z = ["oildep", "demand", "leftpow", "organ", "left_organ"]
fit = sp.xtpcse(g, "gdp", Z, id="country", time="year")
print(fit.summary())
sec6_7_pcse = fx(fit, Z)
fit = sp.xtpcse(g, "gdp", Z, id="country", time="year", correlation="ar1")
sec6_7_pcse_ar1 = fx(fit, Z)
sec6_7_rho = scalars(ar1_rho=fit.model_info["rho"])

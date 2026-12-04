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
# Not ported: `mixed ..., residuals(unstructured | ar 1 | ma 1 | banded |
# toeplitz | independent, by())` (6.3.1, 6.3.4–6.3.6, 6.4): `sp.mixed` has
# no residual covariance structures and no heteroskedastic level-1
# residuals; and therefore the model comparisons of 6.5.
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
# ## 6.6 Generalized estimating equations

# %%
f = "lwage ~ " + " + ".join(X)
# xtgee stops at a relative change of 1e-6 by default; both sides are run to
# 1e-12. Stata divides the scale and correlation moments by N (no `nmp`):
# dof_correction=False.
fit = sp.gee(f, df, id="nr", corstr="ar1", time="year", tol=1e-12, maxiter=1000,
             dof_correction=False)
print(fit.summary())
sec6_6_gee_ar1 = fx(fit, X)
fit = sp.gee(f, df, id="nr", corstr="exchangeable", time="year", tol=1e-12, maxiter=1000,
             dof_correction=False)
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

_gee = ("coefficients identical; the robust standard errors are smaller by the constant factor "
        "sqrt((G-1)/G) = 0.99908 (G = 545): Stata's xtgee vce(robust) multiplies the sandwich by G/(G-1), "
        "sp.gee does not")
PARITY_NOTES = {"sec6_6_gee_ar1": _gee, "sec6_6_gee_exch": _gee}

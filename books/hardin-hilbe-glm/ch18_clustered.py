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
# # Chapter 18 — Clustered data
#
# Hardin and Hilbe, *Generalized Linear Models and Extensions* (4th ed.,
# 2018), Chapter 18, with StatsPAI. Stata reference run:
# [`stata/ch18.do`](stata/ch18.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `glm ..., family(poisson) vce(cluster ship) exposure(service)` | `sp.glm(..., family="poisson", cluster="ship", exposure="service")` |
# | `glm ... i.ship, family(poisson) exposure(service)` | `sp.glm("... + C(ship)", ..., exposure="service")` |
# | `xtpoisson ..., fe exposure(service)` | the Poisson fit with ship dummies (see below) |
# | `xtpoisson ..., re normal exposure(service)` | `sp.mepoisson(d, y, x_fixed, group="ship", offset="lnservice", nAGQ=12)` |
# | `mlogit y x1 x2, baseoutcome(1)` | `sp.mlogit("y ~ x1 + x2", data=d, base=0)` |
# | `glm y x1 x2 x3 x4` | `sp.glm("y ~ x1 + x2 + x3 + x4", data=d)` |
#
# The conditional fixed-effects Poisson estimator (`xtpoisson, fe`) gives
# the same coefficients and standard errors as the Poisson model with a
# dummy for each panel, the point the book makes in Section 18.3. StatsPAI's
# fixed-effects Poisson commands do not stand in here: `sp.fepois` needs
# the optional package pyfixest (not in this repository's requirements)
# and `sp.ppmlhdfe` takes no offset or exposure. The `xtpoisson, fe` row
# is therefore the dummy-variable fit, with the ship coefficients left out.
#
# `sp.mepoisson` reports the random-effect variance; Stata's `xtpoisson,
# re normal` reports its logarithm (`/lnsig2u`), so the variance and its
# standard error are transformed (delta method) before the comparison.
# The simulated data sets are drawn in Python ([`hhsim.py`](hhsim.py)) and
# read by the Stata run from CSV.
#
# **Not covered:** the gamma random-effects Poisson model (`xtpoisson, re`;
# no StatsPAI command); `gllamm` (user-written; the same model as `re
# normal`); the population-averaged Poisson model (`xtpoisson, pa`, a GEE
# with exchangeable correlation: `sp.gee` takes no offset or exposure);
# the multinomial logit with a random effect (`gsem`; no StatsPAI
# command), only the pooled `mlogit` of the same data is compared; the
# SIMEX fit of the measurement-error model (`simex`, user-written and
# simulation-based), only the three regressions the book compares it with.
#
# Original code for this chapter: [`cluster.do`](original/cluster.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp

from glm4_data import read
from hhfit import allp, gfit, order, terms
from hhsim import data

# %% [markdown]
# ## 18.2–18.4 The ships data
#
# Damage incidents to cargo ships by period of operation and of
# construction, with months of service as exposure: the Poisson model with
# standard errors clustered by ship, with ship dummies (unconditional fixed
# effects; the same as the conditional fixed-effects model), and with a
# normal random effect for the ship.

# %%
ships = read("ships").dropna(subset=["accident"])
xs = ["op_75_79", "co_65_69", "co_70_74", "co_75_79"]
f = "accident ~ " + " + ".join(xs)
ex18_2_cluster = gfit(sp.glm(f, data=ships, family="poisson", cluster="ship", exposure="service"))
dum = sp.glm(f + " + C(ship)", data=ships, family="poisson", exposure="service")
ex18_3_dummies = gfit(dum, first=xs)
ex18_3_fe = order(dum, first=xs, drop=[t for t in dum.params.index if t not in xs])
dum.summary()

# %% [markdown]
# The normal random-effects model, by 12-point adaptive quadrature (Stata's
# default for `xtpoisson, re normal`).

# %%
ships["lnservice"] = np.log(ships["service"].astype(float))
re = sp.mepoisson(ships, y="accident", x_fixed=xs, group="ship", offset="lnservice", nAGQ=12)
v, v_se = re.variance_components["var(_cons)"], re.variance_components_se["var(_cons)"]
names = xs + ["_cons"]
ex18_4_re_normal = terms(
    list(re.params[names]) + [np.log(v)],
    list(re.bse[names]) + [v_se / v],
    re.n_obs,
)
ex18_4_re_normal_ll = re.log_likelihood
re.summary()

# %% [markdown]
# ## 18.4 A multinomial outcome with a shared frailty
#
# 500 ids with four replicates each, sharing a gamma(1, 1) frailty; the
# book fits the random-effects model with `gsem` (not covered) and the
# pooled multinomial logit, compared here.

# %%
fr = data("mlogit_frailty")
ml = sp.mlogit("y ~ x1 + x2", data=fr, base=0)
ex18_4_mlogit = allp(ml, [f"[{k}]{v}" for k in (2, 3) for v in ("x1", "x2", "_cons")])
ml.summary()

# %% [markdown]
# ## 18.6 Measurement error
#
# A linear model in which x3 and x4 are observed with error, twice each:
# the fit with the true regressors and the two fits with the error-prone
# copies (attenuated coefficients). The Gaussian log likelihood is not
# compared (StatsPAI's uses the dispersion deviance/(N − k), Stata's
# deviance/N; see Chapter 5).

# %%
me = data("meas_error")
ex18_6_true = gfit(sp.glm("y ~ x1 + x2 + x3 + x4", data=me), ll=False)
ex18_6_rep1 = gfit(sp.glm("y ~ x1 + x2 + a1 + b1", data=me), ll=False)
ex18_6_rep2 = gfit(sp.glm("y ~ x1 + x2 + a2 + b2", data=me), ll=False)
ex18_6_rep1.params

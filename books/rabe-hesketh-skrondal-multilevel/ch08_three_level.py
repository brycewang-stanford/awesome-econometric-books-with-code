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
# # Chapter 8 — Higher-level models with nested random effects
#
# Rabe-Hesketh & Skrondal (2022), Chapter 8, with StatsPAI: three-level
# models. First the peak-expiratory-flow data again, with two methods
# nested in subjects and two occasions per method (`pefr.dta`); then the
# Kenyan school-feeding trial, measurements nested in children nested in
# schools (`kenya.dta`). Stata reference run: [`stata/ch08.do`](stata/ch08.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `mixed w \|\| id: \|\| method:, reml` | `sp.mixed(df, "w", [], ["id", "id_method"], method="reml")` |
# | `estat icc` (three levels) | `fit.variance_components["icc(id)"]`, `["icc(id+...)"]` |
# | `mixed ... \|\| schoolid: \|\| id: relyear, cov(un)` | `sp.mixed(..., ["schoolid", "id"], x_random={"id": ["relyear"]}, cov_type={"id": "unstructured"})` |
# | `mixed ..., reml dfmethod(kroger)` | `sp.mixed(..., method="reml", dfmethod="kroger")`; `fit.df` |
#
# `sp.mixed` takes the levels as a list, outermost first; the inner level
# must be identified across the outer one (here `id*10 + method`).
# The variance components are compared as values. `dfmethod(kroger)` is
# `sp.mixed(..., dfmethod="kroger")`; the random-coefficient models of 8.13
# take `x_random` and `cov_type` as dictionaries by level.
#
# Original code for this chapter: [`ch8.do`](original/ch8.do)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd
import statspai as sp

import rh_data
from rhfit import fx, scalars

w = rh_data.load("pefr").astype(float)
d = pd.wide_to_long(w, ["wp", "wm"], i="id", j="occasion").reset_index()
d = d.assign(i=range(len(d)))
df = pd.wide_to_long(d, ["w"], i="i", j="meth", suffix=r"\w+").reset_index()
df["method"] = (df["meth"] == "m").astype(float)  # Mini Wright = 1, Wright = 0
df["id_method"] = df["id"] * 10 + df["method"]


def vc3(fit, outer, inner):
    v = fit.variance_components
    return scalars(v3=v[f"var(_cons|{outer})"], v2=v[f"var(_cons|{inner})"], ve=v["var(Residual)"])


# %% [markdown]
# ## 8.6 The three-level variance-components model

# %%
fit = sp.mixed(df, "w", [], ["id", "id_method"], method="reml")
print(fit.summary())
sec8_6_three = fx(fit, [])
sec8_6_three_vc = vc3(fit, "id", "id_method")
sec8_6_three_ll = scalars(ll=fit.log_likelihood)
v = fit.variance_components
sec8_6_icc = scalars(id=v["icc(id)"], id_method=v["icc(id+id_method)"])
kr = sp.mixed(df, "w", [], ["id", "id_method"], method="reml", dfmethod="kroger")
sec8_6_kroger = scalars(df=kr.df["_cons"], p=kr.pvalues["_cons"])
two = sp.mixed(df, "w", [], "id", method="reml")
lr = sp.lrtest(two, fit)
print(lr)
sec8_8_lrtest = scalars(chi2=lr.chi2)

# %% [markdown]
# ## 8.9 Method as a fixed effect

# %%
fit = sp.mixed(df, "w", ["method"], ["id", "id_method"], method="reml")
sec8_9_method = fx(fit, ["method"])
sec8_9_method_vc = vc3(fit, "id", "id_method")

# %% [markdown]
# ## 8.12 Kenyan children: growth in Raven's scores by feeding group
#
# Treatment 4 (control) is the base; `ib4.treatment##c.relyear` becomes
# three dummies, their products with `relyear`, and `relyear`.

# %%
k = rh_data.load("kenya").astype(float)
T = []
for j in (1, 2, 3):
    k[f"t{j}"] = (k["treatment"] == j).astype(float)
    T.append(f"t{j}")
for j in (1, 2, 3):
    k[f"t{j}_yr"] = (k[f"t{j}"] * k["relyear"]).astype("float32").astype(float)
X = T + ["relyear"] + [f"t{j}_yr" for j in (1, 2, 3)] + ["age_at_time0", "boy"]
k = k.dropna(subset=["ravens"] + X)
# the likelihood is flat in the school variance (12 schools): the default
# tolerance stops 2e-4 short of Stata's estimate, a tighter one reaches it
m1 = sp.mixed(k, "ravens", X, ["schoolid", "id"], method="reml", tol=1e-13, maxiter=5000)
print(m1.summary())
sec8_12_ri = fx(m1, X)
sec8_12_ri_vc = vc3(m1, "schoolid", "id")
sec8_12_ri_ll = scalars(ll=m1.log_likelihood)
kr = sp.mixed(k, "ravens", X, ["schoolid", "id"], method="reml", dfmethod="kroger", tol=1e-13, maxiter=5000)
sec8_12_kroger = scalars(**{f"df_{v}": kr.df[v] for v in X + ["_cons"]})

# %% [markdown]
# ## 8.13 Three-level random-coefficient models
#
# ```stata
# mixed ravens ib4.treatment##c.relyear age_at_time0 i.boy || schoolid: || ///
#     id: relyear, covariance(unstructured) reml dfmethod(kroger)
# lrtest mod1 mod2
# mixed ravens ib4.treatment##c.relyear age_at_time0 i.boy || ///
#     schoolid: relyear, covariance(unstructured) || id: relyear, covariance(unstructured) reml
# ```
# `dfmethod(kroger)` changes only the degrees of freedom (compared in 8.12),
# so these fits are compared without it.

# %%
m2 = sp.mixed(k, "ravens", X, ["schoolid", "id"], x_random={"id": ["relyear"]},
              cov_type={"id": "unstructured"}, method="reml", tol=1e-13, maxiter=5000)
print(m2.summary())
sec8_13_rc = fx(m2, X)
v = m2.variance_components
sec8_13_rc_vc = scalars(v3=v["var(_cons|schoolid)"], v_slope=v["var(relyear|id)"],
                        v_cons=v["var(_cons|id)"], cov=v["cov(_cons,relyear|id)"],
                        ve=v["var(Residual)"])
sec8_13_rc_ll = scalars(ll=m2.log_likelihood)
lr = sp.lrtest(m1, m2)
sec8_13_lrtest = scalars(chi2=lr.chi2)
m3 = sp.mixed(k, "ravens", X, ["schoolid", "id"],
              x_random={"schoolid": ["relyear"], "id": ["relyear"]},
              cov_type={"schoolid": "unstructured", "id": "unstructured"},
              method="reml", tol=1e-13, maxiter=5000)
print(m3.summary())
sec8_13_rc2 = fx(m3, X)
sec8_13_rc2_ll = scalars(ll=m3.log_likelihood)


PARITY_REF = {"sec8_13_rc_vc": "r"}  # r/ch08.R
PARITY_NOTES = {
    "sec8_13_rc_vc": "compared with R (lme4, run to the maximum): the intercept-slope covariance is close to zero, "
                     "-0.0039240 in StatsPAI and lme4 and -0.0039224 in Stata, whose mixed stops short on this "
                     "flat likelihood, also with tighter tolerances",
}

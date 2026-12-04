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
# # Chapter 11 — Ordinal responses
#
# Rabe-Hesketh & Skrondal (2022), Chapter 11, with StatsPAI: the severity of
# schizophrenia (IMPS item 79, four categories) over six weeks in a
# placebo-controlled trial (`schiz.dta`). The single-level
# proportional-odds model with cluster-robust standard errors, the
# random-intercept model by 7-point adaptive quadrature with its intraclass
# correlation, and a random coefficient for the square root of week.
# Stata reference run: [`stata/ch11.do`](stata/ch11.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `ologit ..., vce(cluster id)` | `sp.ologit(..., cluster="id")` |
# | `meologit ... \|\| id:` | `sp.meologit(df, y, X, "id", nAGQ=7)` |
# | `meologit ... \|\| id: weeksqrt, cov(un) intmethod(laplace)` | `sp.meologit(..., x_random=["weeksqrt"])` |
#
# `sp.meologit` uses adaptive quadrature only for a single random effect,
# so the random-coefficient model (and the random-intercept model it is
# tested against) is fitted by the Laplace approximation on both sides; the
# book uses Stata's default 7-point quadrature there. Not ported: the essay
# grading models of 11.9–11.12 (`gllamm` with `oprobit`/`soprobit` links,
# grader-specific scale and thresholds), which StatsPAI has no estimator
# for, and the predicted probabilities of 11.8.
#
# Original code for this chapter: [`ch11.do`](original/ch11.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp

import rh_data
from rhfit import _terms, f32, fx, lc, mevar, scalars

df = rh_data.load("schiz").astype(float)
df = df[df["imps"] != -9].copy()
i = df["imps"]
df["impso"] = np.select([i <= 2.4, i <= 4.4, i <= 5.4], [1, 2, 3], 4).astype(float)
df["weeksqrt"] = f32(np.sqrt(df["week"]))
df["interact"] = f32(df["weeksqrt"] * df["treatment"])
X = ["weeksqrt", "treatment", "interact"]


def cuts(r):
    if hasattr(r, "thresholds"):
        return _terms(r.thresholds.values, r.thresholds_se.values)
    c = [k for k in r.params.index if k.startswith("/cut")]
    return _terms(r.params[c].values, r.std_errors[c].values)


# %% [markdown]
# ## 11.5 Proportional-odds model

# %%
fit = sp.ologit("impso ~ weeksqrt + treatment + interact", data=df, cluster="id")
print(fit.summary())
sec11_5_ologit = fx(fit, X, const=False)
sec11_5_ologit_cuts = cuts(fit)
sec11_5_lincom = lc(sp.lincom(fit, "weeksqrt + interact"))

# %% [markdown]
# ## 11.6 Random-intercept proportional-odds model

# %%
m = sp.meologit(df, "impso", X, "id", nAGQ=7)
print(m.summary())
sec11_6_meologit = fx(m, X, const=False)
sec11_6_meologit_cuts = cuts(m)
sec11_6_meologit_var = mevar(m)
sec11_6_meologit_ll = scalars(ll=m.log_likelihood)
icc = sp.icc(m)
sec11_6_icc = scalars(icc=icc.estimate, se=icc.se)

# %% [markdown]
# ## 11.7 Random coefficient of `weeksqrt` (Laplace)

# %%
m1 = sp.meologit(df, "impso", X, "id")
sec11_7_ri_laplace_ll = scalars(ll=m1.log_likelihood)
m2 = sp.meologit(df, "impso", X, "id", x_random=["weeksqrt"])
print(m2.summary())
sec11_7_rc = fx(m2, X, const=False)
sec11_7_rc_ll = scalars(ll=m2.log_likelihood)
lr = sp.lrtest(m1, m2)
sec11_7_lrtest = scalars(chi2=lr.chi2, df=lr.df)

_aghq = ("StatsPAI problem: with nAGQ=7 sp.meologit stops at log likelihood -1701.3871, below Stata's "
         "-1701.3811 (7-point mvaghermite), as sp.melogit does in Chapter 10; the near-zero treatment "
         "coefficient (-0.058 vs -0.060) shows the largest relative difference")
PARITY_NOTES = {
    "sec11_6_meologit": _aghq,
    "sec11_6_meologit_cuts": _aghq,
    "sec11_6_meologit_var": "var(_cons) 3.7724 vs 3.7737 (see sec11_6_meologit); sp.meologit gives no standard "
                            "error for it (variance_components_se is empty), so only the estimate is compared",
    "sec11_6_icc": "follows from var(_cons) (see sec11_6_meologit)",
    "sec11_7_rc": "same Laplace log likelihood (-1679.30616 on both sides) and LR statistic, but the surface is "
                  "non-concave near the optimum (Stata needs `difficult` and RI starting values to get there): the "
                  "near-zero treatment coefficient differs by 1.2e-2 relative (0.0382 vs 0.0377) and the "
                  "numerical-Hessian SEs by up to 6.5%",
}

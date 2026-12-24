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
# | `meologit ... \|\| id:` | `sp.meologit(df, y, X, "id", nAGQ=7, intmethod="mvaghermite")` |
# | `meologit ... \|\| id:, intmethod(mcaghermite)` | `sp.meologit(df, y, X, "id", nAGQ=7)` |
# | `meologit ... \|\| id: weeksqrt, cov(un) intmethod(laplace)` | `sp.meologit(..., x_random=["weeksqrt"])` |
# | `meoprobit grade i.grader \|\| essay:, intpoints(8)` | `sp.meoprobit(df, "grade", G, "essay", nAGQ=8)` |
#
# `nAGQ` is the number of adaptive quadrature points. StatsPAI's default
# rule is Stata's `intmethod(mcaghermite)` (mode and curvature); the book's
# `meologit` uses Stata's default `mvaghermite`, which is
# `intmethod="mvaghermite"` here. With 7 points the two rules give slightly
# different fits, so the random-intercept model is fitted and compared with
# both. The random-coefficient model (and the
# random-intercept model it is tested against) is fitted by the Laplace
# approximation on both sides; the book uses Stata's default 7-point
# quadrature there. StatsPAI takes adaptive quadrature with random
# slopes too, but that fit is not compared yet. The essay grading model of
# 11.10 is fitted with `meoprobit`, the alternative the book's do-file
# gives to `gllamm, link(oprobit)`. Not ported: 11.11–11.12 (`gllamm` with
# the `soprobit` link: grader-specific scale and thresholds), which neither
# StatsPAI nor Stata's own commands fit, and the predicted probabilities of
# 11.8.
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
m = sp.meologit(df, "impso", X, "id", nAGQ=7, intmethod="mvaghermite")
print(m.summary())
sec11_6_meologit = fx(m, X, const=False)
sec11_6_meologit_cuts = cuts(m)
sec11_6_meologit_var = mevar(m)
sec11_6_meologit_ll = scalars(ll=m.log_likelihood)
icc = sp.icc(m)
sec11_6_icc = scalars(icc=icc.estimate, se=icc.se)
# The same model with the mode-curvature rule, Stata's intmethod(mcaghermite)
m = sp.meologit(df, "impso", X, "id", nAGQ=7)
sec11_6_meologit_mcag = fx(m, X, const=False)
sec11_6_meologit_mcag_cuts = cuts(m)
sec11_6_meologit_mcag_var = mevar(m)
sec11_6_meologit_mcag_ll = scalars(ll=m.log_likelihood)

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

# %% [markdown]
# ## 11.10 Grader bias in essay grades: random-intercept ordinal probit
#
# ```stata
# use essays, clear
# meoprobit grade i.grader || essay:, intpoints(8)
# ```

# %%
es = rh_data.load("essays").astype(float)
G = []
for j in range(2, 6):
    es[f"grad{j}"] = (es["grader"] == j).astype(float)
    G.append(f"grad{j}")
m = sp.meoprobit(es, "grade", G, "essay", nAGQ=8)
print(m.summary())
sec11_10_meoprobit = fx(m, G, const=False)
sec11_10_meoprobit_cuts = cuts(m)
sec11_10_meoprobit_var = mevar(m)
sec11_10_meoprobit_ll = scalars(ll=m.log_likelihood)

_mcag = ("the same quadrature rule; StatsPAI's log likelihood is 1.1e-5 higher (-1701.387120 vs Stata's "
         "-1701.387132): Stata keeps the adaptive nodes fixed within each Newton step and stops just short of "
         "the maximum, also with tighter tolerances and when restarted from its own estimates (see the Notes of sp.meglm); the near-zero treatment coefficient is -0.05851 vs -0.05938 "
         "(1.5e-2 relative, 0.003 of its SE 0.314), the cut points and var(_cons) (3.7724 vs 3.7736) agree to 1.3e-3")
PARITY_NOTES = {
    "sec11_6_meologit_mcag": _mcag,
    "sec11_6_meologit_mcag_cuts": _mcag,
    "sec11_6_meologit_mcag_var": _mcag,
    "sec11_7_rc": "Stata stops short of the maximum: log likelihood -1679.3061552, StatsPAI -1679.3061527 (unchanged "
                  "with tol=1e-12). The near-zero treatment coefficient is 0.0377 against 0.0382, the SEs are up to "
                  "6.5% apart. Restarted from its estimates with tight tolerances Stata moves to -1679.3061528 and "
                  "0.0383, but does not converge, and its numerical second derivatives become useless (SE 0.76), so "
                  "there is no better reference",
}

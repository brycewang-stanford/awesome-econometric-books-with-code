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
# # Chapter 9 — Crossed random effects
#
# Rabe-Hesketh & Skrondal (2022), Chapter 9, with StatsPAI: models with
# crossed random effects. First Grunfeld's investment data, ten firms
# crossed with twenty years (`grunfeld.dta`); then educational attainment
# of 3,435 Scottish pupils from 148 primary schools crossed with 19
# secondary schools (`fife.dta`), with and without a random interaction of
# primary and secondary school. Stata reference run:
# [`stata/ch09.do`](stata/ch09.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `mixed y x \|\| _all: R.a \|\| b:, reml` | `sp.mixed(df, "y", ["x"], ["a", "b"], crossed=True, method="reml")` |
# | `mixed ... \|\| _all: R.a \|\| b: \|\| a:` (random interaction) | `sp.mixed(..., ["a", "b", "ab"], crossed=True)` with `ab` the combined key |
# | `mixed ..., reml dfmethod(kroger)` | `sp.mixed(..., dfmethod="kroger")`; `fit.df` |
# | `lrtest m1 m2` | `sp.lrtest(m1, m2)` |
#
# `crossed=True` treats every column of `group` as a separate crossed
# factor. With `dfmethod(kroger)` Stata keeps the unadjusted covariance in
# `e(V)` and the Kenward–Roger one in `e(V_df)`: the coefficients are
# compared with the unadjusted standard errors (StatsPAI without
# `dfmethod`), and the adjusted standard errors and degrees of freedom
# separately. Not ported: the predicted random effects (9.3.4, 9.6.4),
# `estat wcorrelation`, the diagnostics of 9.7.5 (`qnorm` plots and the
# `supclust` regions, a user-written command) and the graphs.
#
# Original code for this chapter: [`ch9.do`](original/ch9.do)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

import rh_data
from rhfit import fx, scalars


def vcs(fit, levels):
    v = fit.variance_components
    out = {f"v_{g}": v[f"var(_cons|{g})"] for g in levels}
    out["ve"] = v["var(Residual)"]
    out["ll"] = fit.log_likelihood
    return scalars(**out)


# %% [markdown]
# ## 9.3 Grunfeld: firms crossed with years

# %%
g = rh_data.load("grunfeld")[["I", "F", "C", "fn", "yr"]].astype(float)
fit = sp.mixed(g, "I", ["F", "C"], ["fn", "yr"], crossed=True, method="reml")
print(fit.summary())
sec9_3_crossed = fx(fit, ["F", "C"])
sec9_3_crossed_vc = vcs(fit, ["fn", "yr"])
v = fit.variance_components
sec9_3_icc = scalars(fn=v["var(_cons|fn)"] / (v["var(_cons|fn)"] + v["var(_cons|yr)"] + v["var(Residual)"]))
kr = sp.mixed(g, "I", ["F", "C"], ["fn", "yr"], crossed=True, method="reml", dfmethod="kroger")
print(kr.summary())
sec9_3_kroger = scalars(**{f"df_{t}": kr.df[t] for t in ("F", "C", "_cons")},
                        **{f"se_{t}": kr.std_errors[t] for t in ("F", "C", "_cons")})

# %% [markdown]
# ## 9.6 Fife: primary schools crossed with secondary schools

# %%
fi = rh_data.load("fife").astype(float)
add = sp.mixed(fi, "attain", [], ["sid", "pid"], crossed=True, method="reml")
print(add.summary())
sec9_6_additive = fx(add, [])
sec9_6_additive_vc = vcs(add, ["sid", "pid"])
v = add.variance_components
tot = v["var(_cons|sid)"] + v["var(_cons|pid)"] + v["var(Residual)"]
sec9_6_icc = scalars(sid=v["var(_cons|sid)"] / tot, pid=v["var(_cons|pid)"] / tot,
                     both=(v["var(_cons|sid)"] + v["var(_cons|pid)"]) / tot)

# %% [markdown]
# ## 9.7 Random interaction of primary and secondary school

# %%
fi["comb"] = fi["sid"] * 1000 + fi["pid"]
inter = sp.mixed(fi, "attain", [], ["sid", "pid", "comb"], crossed=True, method="reml")
print(inter.summary())
sec9_7_interaction = fx(inter, [])
sec9_7_interaction_vc = vcs(inter, ["sid", "pid", "comb"])
lr = sp.lrtest(add, inter)
print(lr)
sec9_7_lrtest = scalars(chi2=lr.chi2, df=lr.df)
sec_only = sp.mixed(fi, "attain", [], "sid", method="reml")
lr = sp.lrtest(sec_only, add)
print(lr)
sec9_7_lrtest_secondary = scalars(chi2=lr.chi2, df=lr.df)

PARITY_NOTES = {
    "sec9_3_crossed_vc": "the REML likelihood is flat in the year variance: the log likelihoods agree to 3e-10 "
                         "(StatsPAI's is the higher), var(yr) is 29.1589 vs Stata's 29.1558 (1.0e-4 relative), "
                         "the other components agree to 5e-6",
    "sec9_7_interaction_vc": "a flat REML likelihood: StatsPAI's log likelihood is 7e-8 higher than Stata's "
                             "(-8574.82941845 vs -8574.82941851), and the variances move by up to 1.2e-4 relative "
                             "(var(pid) 0.91453 vs 0.91463, var(sid#pid) 0.233450 vs 0.233421)",
}

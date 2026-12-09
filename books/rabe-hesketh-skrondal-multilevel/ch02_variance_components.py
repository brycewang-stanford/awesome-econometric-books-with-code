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
# # Chapter 2 — Variance-components models
#
# Rabe-Hesketh & Skrondal (2022), Chapter 2, with StatsPAI: two readings of
# peak expiratory flow with the Mini Wright meter on 17 subjects
# (`pefr.dta`). The random-intercept model is fitted by maximum likelihood
# and by REML, with the intraclass correlation, the Breusch–Pagan LM test,
# a fixed effect for occasion with the Breusch–Pagan test, and the OLS / cluster-robust estimates of the
# mean. Stata reference run: [`stata/ch02.do`](stata/ch02.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `xtreg wm, mle` | `sp.panel(df, "wm ~ 1", entity="id", time="occasion", method="mle")` |
# | `mixed wm \|\| id:, mle` / `reml` | `sp.mixed(df, "wm", [], "id", method="ml")` / `method="reml"` |
# | `estat icc` | `sp.icc(fit)` |
# | `xtreg ..., re` + `xttest0` | `sp.panel(..., method="re")` + `.bp_lm_test()["pvalue_one_sided"]` |
# | `regress wm, vce(cluster id)` | `sp.regress("wm ~ 1", data=df, cluster="id")` |
#
# | `mixed ..., reml dfmethod(kroger)` | `sp.mixed(..., method="reml", dfmethod="kroger")` |
# | `lrtest ri .` (against `mixed wm, reml`) | `sp.lrtest(sp.regress("wm ~ 1", ...), ri)` |
#
# Not ported: the empirical Bayes predictions of 2.11, which are listed,
# not estimated.
#
# Original code for this chapter: [`ch2.do`](original/ch2.do)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd
import statspai as sp

import rh_data
from rhfit import fx, scalars, vc

w = rh_data.load("pefr").astype(float)
df = pd.wide_to_long(w, ["wp", "wm"], i="id", j="occasion").reset_index()

# %% [markdown]
# ## 2.5 Estimation: `xtreg, mle` and `mixed`

# %%
fit = sp.panel(df, "wm ~ 1", entity="id", time="occasion", method="mle")
sec2_5_xtreg_mle = fx(fit, [])
fit = sp.mixed(df, "wm", [], "id", method="ml")
print(fit.summary())
sec2_5_mixed_ml = fx(fit, [])
sec2_5_mixed_ml_vc = vc(fit)
sec2_5_mixed_ml_ll = scalars(ll=fit.log_likelihood)
fit = sp.mixed(df, "wm", [], "id", method="reml")
print(fit.summary())
sec2_5_mixed_reml = fx(fit, [])
sec2_5_mixed_reml_vc = vc(fit)
sec2_5_mixed_reml_ll = scalars(ll=fit.log_likelihood)
icc = sp.icc(fit)
print(icc)
sec2_5_icc = scalars(icc=icc.estimate, se=icc.se)

# %% [markdown]
# ## 2.6 Hypothesis tests: Kenward–Roger, likelihood ratio, score and F tests
#
# ```stata
# mixed wm || id:, reml dfmethod(kroger)
# quietly mixed wm || id:, reml
# estimates store ri
# quietly mixed wm, reml
# lrtest ri .
# xtreg wm, re
# xttest0
# xtreg wm, fe
# ```
# The likelihood-ratio test of var(_cons) = 0 has its null on the boundary:
# `mixed` reports it as chibar2(01) (`e(chi2_c)`, `e(p_c)`), as `sp.lrtest`
# does by default; `lrtest ri .` reports the chi2(1) tail, `boundary=False`.

# %%
fit = sp.mixed(df, "wm", [], "id", method="reml", dfmethod="kroger")
print(fit.summary())
sec2_6_kroger = scalars(df=fit.df["_cons"], p=fit.pvalues["_cons"])
ols = sp.regress("wm ~ 1", data=df)
lr = sp.lrtest(ols, fit)
sec2_6_lrtest = scalars(chi2=lr.chi2, p=lr.p_value)
lr = sp.lrtest(ols, fit, boundary=False)
print(lr)
sec2_6_lrtest_chi2 = scalars(chi2=lr.chi2, df=lr.df, p=lr.p_value)
re0 = sp.panel(df, "wm ~ 1", entity="id", time="occasion", method="re")
sec2_6_xtreg_re = fx(re0, [])
lm = re0.bp_lm_test()
sec2_6_xttest0 = scalars(lm=lm["statistic"], df=lm["df"], p=lm["pvalue_one_sided"])
fe0 = sp.panel(df, "wm ~ 1", entity="id", time="occasion", method="fe")
c = fe0.model_info["constant"]
ft = fe0.f_test_effects()
sec2_6_xtreg_fe = scalars(cons=c["estimate"], se=c["se"], sigma_u=fe0.model_info["sigma_u"],
                          F=ft["statistic"], df1=ft["df1"], df2=ft["df2"])

# %% [markdown]
# ## 2.9 Occasion as a fixed effect

# %%
df["occ2"] = (df["occasion"] == 2).astype(float)
fit = sp.mixed(df, "wm", ["occ2"], "id", method="reml")
sec2_9_occ2 = fx(fit, ["occ2"])
sec2_9_occ2_vc = vc(fit)
re = sp.panel(df, "wm ~ occ2", entity="id", time="occasion", method="re")
sec2_9_occ2_re = fx(re, ["occ2"])
# Breusch-Pagan LM test (xttest0) after the model with occ2 (the book's own,
# after the model without occ2, is in 2.6).
lm = re.bp_lm_test()
print(lm)
sec2_9_xttest0 = scalars(lm=lm["statistic"], df=lm["df"], p=lm["pvalue_one_sided"])
fit = sp.panel(df, "wm ~ occ2", entity="id", time="occasion", method="fe")
sec2_9_occ2_fe = fx(fit, ["occ2"])

# %% [markdown]
# ## 2.10.3 Inference for the mean: OLS and cluster-robust

# %%
fit = sp.regress("wm ~ 1", data=df)
sec2_10_ols = fx(fit, [])
fit = sp.regress("wm ~ 1", data=df, cluster="id")
sec2_10_cluster = fx(fit, [])


PARITY_NOTES = {
    "sec2_6_lrtest_chi2": "StatsPAI problem: same LR statistic, but sp.lrtest(ols, mixed, boundary=False) "
                          "counts 2 degrees of freedom (Stata's lrtest 1: only var(_cons) is restricted), "
                          "so its p-value is the chi2(2) tail",
}

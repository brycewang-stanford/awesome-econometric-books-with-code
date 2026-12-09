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
# # Chapter 3 — Random-intercept models with covariates
#
# Rabe-Hesketh & Skrondal (2022), Chapter 3, with StatsPAI: does smoking
# during pregnancy lower birthweight? 8,604 births to 3,978 mothers
# (`smoking.dta`). Random-intercept models by maximum likelihood
# (`xtreg, mle`, `mixed`) and REML, Wald and likelihood-ratio tests, the
# between and within (fixed-effects) estimators, the Hausman test, and the
# within–between (Mundlak) models. Stata reference run:
# [`stata/ch03.do`](stata/ch03.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `xtreg y X, mle` | `sp.panel(df, f, entity="momid", time="t", method="mle")` |
# | `mixed y X \|\| momid:, mle` | `sp.mixed(df, "birwt", X, "momid", method="ml")` |
# | `testparm` after `mixed` | `fit.wald_test([...])` |
# | `lrtest full .` | `sp.lrtest(restricted, full)` |
# | `xtreg ..., be` / `fe` / `re` | `sp.panel(..., method="be"/"fe"/"re")` |
# | `hausman fixed ml` | `sp.hausman(fe, mle)` |
#
# | `mixed ..., mle vce(robust)` | `sp.mixed(..., method="ml", vce="robust")` |
# | `xtreg ..., mle vce(robust)` | `sp.panel(..., method="mle", robust="robust")` |
# | `mixed ..., reml dfmethod(kroger)` | `sp.mixed(..., method="reml", dfmethod="kroger")` |
#
# The book fits `xtreg, mle` with `vce(robust)`; both the model-based and
# the robust standard errors are compared. `margins` after `xtreg, mle` is
# not ported.
#
# Original code for this chapter: [`ch3.do`](original/ch3.do)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

import rh_data
from rhfit import f32, fx, hs, lc, scalars, test_dict, tst, vc, wald

df = rh_data.load("smoking").astype(float)
df["t"] = df.groupby("momid").cumcount()
X = "smoke male mage hsgrad somecoll collgrad married black kessner2 kessner3 novisit pretri2 pretri3".split()


def xt(cols, method="mle", **kw):
    return sp.panel(df, "birwt ~ " + " + ".join(cols), entity="momid", time="t", method=method, **kw)


# %% [markdown]
# ## 3.4 Estimation with `xtreg` and `mixed`

# %%
fit = xt(X)
print(fit.summary())
sec3_4_xtreg_mle = fx(fit, X)
# the book's vce(robust): the panel-score sandwich
sec3_4_xtreg_robust = fx(xt(X, robust="robust"), X)
mx = sp.mixed(df, "birwt", X, "momid", method="ml")
print(mx.summary())
sec3_4_mixed_ml = fx(mx, X)
sec3_4_mixed_ml_vc = vc(mx)
icc = sp.icc(mx)
sec3_4_icc = scalars(icc=icc.estimate, se=icc.se)
# the book's vce(robust)
fit = sp.mixed(df, "birwt", X, "momid", method="ml", vce="robust")
sec3_4_mixed_robust = fx(fit, X)
R = ["hsgrad", "somecoll", "collgrad", "married", "black"]
sec3_5_reduced = fx(xt(R), R)
sec3_5_reduced_robust = fx(xt(R, robust="robust"), R)

# %% [markdown]
# ## 3.6 Hypothesis tests

# %%
fit = sp.mixed(df, "birwt", X, "momid", method="reml", dfmethod="kroger")
sec3_6_kroger = scalars(**{f"df_{v}": fit.df[v] for v in X + ["_cons"]})
fit = sp.mixed(df, "birwt", X, "momid", method="reml")
sec3_6_reml = fx(fit, X)
sec3_6_reml_vc = vc(fit)
sec3_6_testparm = wald(mx, ["kessner2", "kessner3"])
small = sp.mixed(df, "birwt", [x for x in X if x not in ("kessner2", "kessner3")], "momid", method="ml")
lr = sp.lrtest(small, mx)
print(lr)
sec3_6_lrtest = scalars(chi2=lr.chi2, df=lr.df, p=lr.p_value)

# %% [markdown]
# ## 3.7 Between and within effects, Hausman test

# %%
sec3_7_be = fx(xt(X, "be"), X)
W = ["smoke", "male", "mage", "kessner2", "kessner3", "novisit", "pretri2", "pretri3"]
sec3_7_fe_robust = fx(xt(W, "fe", cluster="momid"), W)
fe = xt(X, "fe")
print(fe.summary())
sec3_7_fe = fx(fe, W)
h = sp.hausman(fe, xt(X))
print({k: v for k, v in h.items() if k != "table"})
sec3_7_hausman = tst(h["statistic"], h["df"], h["pvalue"])
h = sp.hausman(fe, xt(X, "re"))
sec3_7_hausman_re = tst(h["statistic"], h["df"], h["pvalue"])

# %% [markdown]
# ## 3.7.6 Different within and between effects (Mundlak)

# %%
df["mn_smok"] = f32(df.groupby("momid")["smoke"].transform("mean"))
df["dev_smok"] = f32(df["smoke"] - df["mn_smok"])
WB = ["dev_smok", "mn_smok"] + X[1:]
fit = xt(WB)
print(fit.summary())
sec3_7_within_between = fx(fit, WB)
sec3_7_within_between_robust = fx(xt(WB, robust="robust"), WB)
sec3_7_lincom = lc(sp.lincom(fit, "mn_smok - dev_smok"))
M = ["mn_smok"]
for v in ["male", "mage", "kessner2", "kessner3", "novisit", "pretri2", "pretri3"]:
    df["mn_" + v] = f32(df.groupby("momid")[v].transform("mean"))
    M.append("mn_" + v)
fit = xt(X + M)
sec3_7_mundlak = fx(fit, X + M)
sec3_7_mundlak_robust = fx(xt(X + M, robust="robust"), X + M)
sec3_7_mundlak_test = test_dict(sp.test(fit, M))

PARITY_NOTES = {
    "sec3_7_be": "estimates identical; N by convention: sp.panel(method='be') reports the number of mothers "
                 "(3,978) as nobs (model_info['n_rows'] has the 8,604 births), Stata's e(N) is the number of births",
}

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
# # Chapter 15 — Multilevel models
#
# Mitchell (2021), Chapter 15, with StatsPAI: students nested in schools,
# fitted by maximum likelihood with `sp.mixed` (Stata's `mixed`), with
# level-1 and level-2 predictors, cross-level interactions and random
# slopes. `sp.mixed` takes a list of columns, not a formula, so dummies
# and products are built first. The joint tests use the result's own
# `wald_test`, and the simple slopes come from the same random-intercept
# model fitted by GLS (`xtreg, re`, `sp.panel(..., method="re")`), in the
# do-file as here. (Since StatsPAI 1.48.0, `sp.lincom`, `sp.test` and
# `sp.margins` also accept `sp.mixed` results.) Stata reference run:
# [`stata/ch15.do`](stata/ch15.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `mixed math gender clsize \|\| schoolid:` | `sp.mixed(df, "math", ["gender", "clsize"], "schoolid", method="ml")` |
# | `mixed ... \|\| schoolid: ses, cov(un)` | `sp.mixed(..., x_random=["ses"], method="ml")` |
# | `estat sd` / variance components | `fit.variance_components`, `fit.variance_components_se` |
# | `testparm` after `mixed` | `fit.wald_test([...])` |
# | `xtreg ..., re` | `sp.panel(df, formula, entity="schoolid", time="stuid", method="re")` |
# | `regress ..., vce(cluster schoolid)` | `sp.regress(..., cluster="schoolid")` |
# | `lincom` after `xtreg` | `sp.lincom` (named `C(schtype)[T.2]`, `ses:C(schtype)[T.2]` in `sp.panel`) |

# %%
import statspai as sp

import ivrm_data
from ivrmfit import lcs, order, scalars, test_dict, vc, wald


def school(name):
    d = ivrm_data.load(f"school_{name}.dta")
    return d.astype({"schoolid": int, "stuid": int})


def re(d, formula):
    return sp.panel(d, formula, entity="schoolid", time="stuid", method="re")


def mixed(d, y, x, **kw):
    return sp.mixed(d, y, x, "schoolid", method="ml", **kw)


# %% [markdown]
# ## 15.2 A level-1 and a level-2 predictor
#
# Math score by gender (level 1) and class size (level 2), with a random
# intercept for schools; then a random slope for gender.

# %%
d = school("math")
fit = mixed(d, "math", ["gender", "clsize"])
sec15_2_mixed = order(fit, ["gender", "clsize"])
sec15_2_mixed_vc = vc(fit)
sec15_2_mixed_ll = scalars(ll=fit.log_likelihood)
fit = mixed(d, "math", ["gender", "clsize"], x_random=["gender"])
sec15_2_slope = order(fit, ["gender", "clsize"])
sec15_2_slope_vc = vc(fit)
fit = re(d, "math ~ gender + clsize")
sec15_2_re = order(fit, ["gender", "clsize"])
fit = sp.regress("math ~ gender + clsize", data=d, cluster="schoolid")
sec15_2_cluster = order(fit, ["gender", "clsize"])

# %% [markdown]
# ## 15.3 A cross-level interaction: SES by school type
#
# `mixed read c.ses##i.schtype || schoolid: ses, cov(un)`, and the slope
# of SES in each type of school from the GLS fit.

# %%
d = school("read").astype({"schtype": int})
for k in (2, 3):
    d[f"st{k}"] = (d["schtype"] == k).astype(float)
    d[f"ses_st{k}"] = d["ses"] * d[f"st{k}"]
X = ["ses", "st2", "st3", "ses_st2", "ses_st3"]
fit = mixed(d, "read", X, x_random=["ses"])
sec15_3_mixed = order(fit, X)
sec15_3_mixed_vc = vc(fit)
sec15_3_mixed_ll = scalars(ll=fit.log_likelihood)
sec15_3_mixed_test = wald(fit, ["ses_st2", "ses_st3"])
fit = re(d, "read ~ ses * C(schtype)")
sec15_3_re = order(fit, ["ses", "C(schtype)[T.2]", "C(schtype)[T.3]", "ses:C(schtype)[T.2]", "ses:C(schtype)[T.3]"])
sec15_3_slopes = lcs(fit, ["ses", "ses + ses:C(schtype)[T.2]", "ses + ses:C(schtype)[T.3]"])
sec15_3_test = test_dict(sp.test(fit, ["ses:C(schtype)[T.2] = 0", "ses:C(schtype)[T.3] = 0"]))

# %% [markdown]
# ## 15.4 Categorical by categorical: gender by school size

# %%
d = school("science").astype({"gender": int, "schsize": int})
for k in (2, 3):
    d[f"sz{k}"] = (d["schsize"] == k).astype(float)
    d[f"g_sz{k}"] = d["gender"] * d[f"sz{k}"]
X = ["gender", "sz2", "sz3", "g_sz2", "g_sz3"]
fit = mixed(d, "science", X)
sec15_4_mixed = order(fit, X)
sec15_4_mixed_vc = vc(fit)
sec15_4_mixed_test = wald(fit, ["g_sz2", "g_sz3"])
fit = re(d, "science ~ C(gender) * C(schsize)")
sec15_4_re = order(fit, ["C(gender)[T.1]", "C(schsize)[T.2]", "C(schsize)[T.3]", "C(gender)[T.1]:C(schsize)[T.2]", "C(gender)[T.1]:C(schsize)[T.3]"])
sec15_4_gender_gap = lcs(fit, ["C(gender)[T.1]", "C(gender)[T.1] + C(gender)[T.1]:C(schsize)[T.2]", "C(gender)[T.1] + C(gender)[T.1]:C(schsize)[T.3]"])
sec15_4_test = test_dict(sp.test(fit, ["C(gender)[T.1]:C(schsize)[T.2] = 0", "C(gender)[T.1]:C(schsize)[T.3] = 0"]))

# %% [markdown]
# ## 15.5 Continuous by continuous: SES by computers per student

# %%
d = school("write")
d["ses_comp"] = d["ses"] * d["stucomp"]
X = ["ses", "stucomp", "ses_comp"]
fit = mixed(d, "write", X, x_random=["ses"])
sec15_5_mixed = order(fit, X)
sec15_5_mixed_vc = vc(fit)
fit = re(d, "write ~ ses * stucomp")
sec15_5_re = order(fit, ["ses", "stucomp", "ses:stucomp"])
sec15_5_slopes = lcs(fit, [f"ses + {c}*ses:stucomp" for c in (2, 6, 10, 14)])

# %%
FLAT = ("compared with R (lme4, run to the maximum): the likelihood is nearly flat in the school-level "
        "variances (var(_cons) has a standard error several times its size) and Stata's mixed stops short, "
        "also with tighter tolerances and up to 20,000 EM iterations: ")
PARITY_REF = {"sec15_2_slope_vc": "r", "sec15_3_mixed_test": "r", "sec15_5_mixed_vc": "r"}  # r/ch15.R
PARITY_OBJECTIVE = {"sec15_3_mixed_vc": "sec15_3_mixed_ll"}
PARITY_NOTES = {
    "sec15_2_slope_vc": FLAT + "its var(gender) is 315.16 and var(_cons) 47.67, against 315.20 and 47.72",
    "sec15_3_mixed_vc": "the likelihood is nearly flat in the school-level variances; the log likelihoods agree to "
                        "1e-4 (-18136.293746 Stata, -18136.293664 StatsPAI). sp.mixed is on the boundary where "
                        "corr(_cons, ses) = 1, with var(_cons) = 3.91 (Stata 4.92, s.e. 74), and reports no "
                        "standard errors there.",
    "sec15_3_mixed_test": FLAT + "its chi2 is 11.817, against 11.819 in lme4 and StatsPAI",
    "sec15_5_mixed_vc": FLAT + "its var(_cons) is 372.35, against 372.58 in lme4 and StatsPAI (standard error 1230)",
}

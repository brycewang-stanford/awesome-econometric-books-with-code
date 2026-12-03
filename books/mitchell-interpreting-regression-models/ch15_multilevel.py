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
# and products are built first. Its result has no coefficient covariance
# matrix, so `sp.lincom`, `sp.test` and `sp.margins` refuse it; the joint
# tests use the result's own `wald_test`, and the simple slopes come from
# the same random-intercept model fitted by GLS (`xtreg, re`,
# `sp.panel(..., method="re")`), which those commands accept. Stata
# reference run: [`stata/ch15.do`](stata/ch15.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `mixed math gender clsize \|\| schoolid:` | `sp.mixed(df, "math", ["gender", "clsize"], "schoolid", method="ml")` |
# | `mixed ... \|\| schoolid: ses, cov(un)` | `sp.mixed(..., x_random=["ses"], method="ml")` |
# | `estat sd` / variance components | `fit.variance_components`, `fit.variance_components_se` |
# | `testparm` after `mixed` | `fit.wald_test([...])` |
# | `xtreg ..., re` | `sp.panel(df, formula, entity="schoolid", time="stuid", method="re")` |
# | `regress ..., vce(cluster schoolid)` | `sp.regress(..., cluster="schoolid")` |
# | `lincom` after `xtreg` | `sp.lincom` (named `schtype[2]`, `ses:schtype[2]` in `sp.panel`) |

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
sec15_3_mixed_test = wald(fit, ["ses_st2", "ses_st3"])
fit = re(d, "read ~ ses * C(schtype)")
sec15_3_re = order(fit, ["ses", "schtype[2]", "schtype[3]", "ses:schtype[2]", "ses:schtype[3]"])
sec15_3_slopes = lcs(fit, ["ses", "ses + ses:schtype[2]", "ses + ses:schtype[3]"])
sec15_3_test = test_dict(sp.test(fit, ["ses:schtype[2] = 0", "ses:schtype[3] = 0"]))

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
sec15_4_re = order(fit, ["gender[1]", "schsize[2]", "schsize[3]", "gender[1]:schsize[2]", "gender[1]:schsize[3]"])
sec15_4_gender_gap = lcs(fit, ["gender[1]", "gender[1] + gender[1]:schsize[2]", "gender[1] + gender[1]:schsize[3]"])
sec15_4_test = test_dict(sp.test(fit, ["gender[1]:schsize[2] = 0", "gender[1]:schsize[3] = 0"]))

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
FLAT = ("the likelihood is nearly flat in the school-level variances (var(_cons) has a "
        "standard error several times its size)")
PARITY_NOTES = {
    "sec15_2_slope_vc": f"{FLAT}; both programs stop at the same log likelihood "
                        "(-17694.335370 Stata, -17694.335369 StatsPAI) with variances 0.01-0.1% apart.",
    "sec15_3_mixed": "sp.mixed stops before the maximum: log likelihood -18136.293975 against Stata's "
                     "-18136.293746 (a StatsPAI problem, see the problem report). Coefficients agree "
                     "to 3e-4 relative, standard errors to 1e-3.",
    "sec15_3_mixed_vc": f"{FLAT}; sp.mixed stops early (see sec15_3_mixed) at var(_cons) = 8.28 "
                        "(Stata 4.92, s.e. 74). With tol=1e-12 it reaches log likelihood -18136.293752 "
                        "and var(_cons) = 5.20.",
    "sec15_3_mixed_test": "follows sec15_3_mixed: chi2 11.811 against 11.817.",
    "sec15_5_mixed_vc": f"{FLAT}; same log likelihood (-18418.816093 Stata, -18418.816091 StatsPAI), "
                        "var(_cons) 372.58 against 372.35 (s.e. 1230).",
}

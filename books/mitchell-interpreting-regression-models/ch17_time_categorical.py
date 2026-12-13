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
# # Chapter 17 — Time as a categorical predictor
#
# Mitchell (2021), Chapter 17, with StatsPAI: sleep measured at three
# months, with a random intercept per person (`sp.mixed`, Stata's
# `mixed ... || id:`), and with an unstructured or AR(1) residual
# covariance instead of the random intercept (`sp.mixed(residuals=...)`,
# Stata's `residuals()`). The means and contrasts come from the same
# random-intercept model fitted by GLS (`xtreg, re`, `sp.panel`). Stata
# reference run: [`stata/ch17.do`](stata/ch17.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `mixed sleep i.month \|\| id:` | `sp.mixed(df, "sleep", ["m2", "m3"], "id", method="ml")` |
# | `mixed sleep i.month \|\| id:, noconstant residuals(un, t(month))` | `sp.mixed(..., noconstant=True, residuals="unstructured", residuals_time="month")` |
# | `xtreg sleep i.month, re` | `sp.panel(df, "sleep ~ C(month)", entity="id", time="t", method="re")` |
# | `margins month`, `contrast ar.month` | `sp.lincom` of the coefficients |
# | `testparm i.month` | `fit.wald_test([...])` (mixed), `sp.test(fit, [...])` (xtreg) |

# %%
import statspai as sp

import ivrm_data
from ivrmfit import lcs, order, scalars, test_dict, vc, wald


def sleep(name):
    d = ivrm_data.load(f"sleep_{name}.dta")
    d = d.astype({c: int for c in ("id", "group", "month") if c in d.columns})
    d["t"] = d["month"]
    for m in (2, 3):
        d[f"m{m}"] = (d["month"] == m).astype(float)
    if "group" in d.columns:
        for g in (2, 3):
            d[f"g{g}"] = (d["group"] == g).astype(float)
            for m in (2, 3):
                d[f"g{g}m{m}"] = d[f"g{g}"] * d[f"m{m}"]
    return d


def re(d, formula):
    return sp.panel(d, formula, entity="id", time="t", method="re")


def mixed(d, x):
    return sp.mixed(d, "sleep", x, "id", method="ml")


# %% [markdown]
# ## 17.2 Three time points

# %%
d = sleep("cat3")
fit = mixed(d, ["m2", "m3"])
sec17_2_mixed = order(fit, ["m2", "m3"])
sec17_2_mixed_vc = vc(fit)
sec17_2_mixed_test = wald(fit, ["m2", "m3"])
fit = re(d, "sleep ~ C(month)")
sec17_2_re = order(fit, ["C(month)[T.2]", "C(month)[T.3]"])
sec17_2_means = lcs(fit, ["Intercept", "Intercept + C(month)[T.2]", "Intercept + C(month)[T.3]"])
sec17_2_ar = lcs(fit, ["C(month)[T.2]", "C(month)[T.3] - C(month)[T.2]"])
sec17_2_test = test_dict(sp.test(fit, ["C(month)[T.2] = 0", "C(month)[T.3] = 0"]))

# %% [markdown]
# The same means with the residual covariance modelled directly:
# unstructured, then first-order autoregressive, over the three months.

# %%
for tag, r in [("un", "unstructured"), ("ar1", "ar1")]:
    fit = sp.mixed(d, "sleep", ["m2", "m3"], "id", method="ml", noconstant=True, residuals=r,
                   residuals_time="month")
    globals()[f"sec17_2_{tag}"] = order(fit, ["m2", "m3"])
    globals()[f"sec17_2_{tag}_ll"] = scalars(ll=fit.log_likelihood)
    print(tag, fit.variance_components)

# %% [markdown]
# ## 17.3 Time by a two-level group

# %%
d = sleep("catcat23")
X = ["g2", "m2", "m3", "g2m2", "g2m3"]
fit = mixed(d, X)
sec17_3_mixed = order(fit, X)
sec17_3_mixed_vc = vc(fit)
sec17_3_mixed_test = wald(fit, ["g2m2", "g2m3"])
fit = re(d, "sleep ~ C(group) * C(month)")
sec17_3_re = order(fit, ["C(group)[T.2]", "C(month)[T.2]", "C(month)[T.3]", "C(group)[T.2]:C(month)[T.2]", "C(group)[T.2]:C(month)[T.3]"])
sec17_3_simple = lcs(fit, ["C(group)[T.2]", "C(group)[T.2] + C(group)[T.2]:C(month)[T.2]", "C(group)[T.2] + C(group)[T.2]:C(month)[T.3]"])
sec17_3_test = test_dict(sp.test(fit, ["C(group)[T.2]:C(month)[T.2] = 0", "C(group)[T.2]:C(month)[T.3] = 0"]))

# %% [markdown]
# ## 17.4 Time by a three-level group

# %%
d = sleep("catcat33")
X = ["g2", "g3", "m2", "m3", "g2m2", "g2m3", "g3m2", "g3m3"]
fit = mixed(d, X)
sec17_4_mixed = order(fit, X)
sec17_4_mixed_vc = vc(fit)
sec17_4_mixed_test = wald(fit, ["g2m2", "g2m3", "g3m2", "g3m3"])
fit = re(d, "sleep ~ C(group) * C(month)")
INT = [f"C(group)[T.{g}]:C(month)[T.{m}]" for g in (2, 3) for m in (2, 3)]
sec17_4_re = order(fit, ["C(group)[T.2]", "C(group)[T.3]", "C(month)[T.2]", "C(month)[T.3]"] + INT)
sec17_4_inter = lcs(fit, INT)
sec17_4_test = test_dict(sp.test(fit, [f"{t} = 0" for t in INT]))
sec17_4_simple_m3 = lcs(fit, [f"C(group)[T.{g}] + C(group)[T.{g}]:C(month)[T.3]" for g in (2, 3)])

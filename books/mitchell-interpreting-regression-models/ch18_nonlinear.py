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
# # Chapter 18 — Nonlinear models
#
# Mitchell (2021), Chapter 18, with StatsPAI: logistic, multinomial
# logistic, ordered logistic and Poisson regression, interpreted on the
# probability (or count) scale with margins. Stata reference run:
# [`stata/ch18.do`](stata/ch18.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `logit vhappy educ i.female age` | `sp.logit("vhappy ~ educ + C(female) + age", data=df)` |
# | `margins, at(educ=(...))` | `sp.margins_at(fit, data=df, at={"educ": [...]})` (probabilities) |
# | `margins, dydx(educ)` | `sp.margins(fit, data=df, variables=["educ"])` |
# | `mlogit haprate ..., base(2)` | `sp.mlogit(..., base=1)`: `base` is the *position* of the base outcome (0, 1, 2), not its value |
# | `margins, predict(outcome(3)) at(...)` | `sp.margins_at(fit, data=df, at={...}, category=3)` |
# | `ologit health ...` | `sp.ologit(...)`; cut points `/cut1`, ... |
# | `poisson children ...` | `sp.poisson(...)` |

# %%
import pandas as pd
import statspai as sp

import ivrm_data
from ivrmfit import Fit, grid, mg, order, slopes

gss = ivrm_data.gss()
E = [8, 12, 16, 20]


def eq(fit, prefix, terms):
    """One equation of a multi-equation model, in Stata's order."""
    b = pd.Series(fit.params, dtype=float)
    se = pd.Series(fit.std_errors, dtype=float)
    names = [prefix + t for t in terms]
    out = [t if t != "_cons" else "_cons" for t in terms]
    return Fit(pd.Series(b[names].to_numpy(), index=out), pd.Series(se[names].to_numpy(), index=out))


# %% [markdown]
# ## 18.2 Logistic regression
#
# Being very happy by education, gender and age: the predicted probability
# at four levels of education, the average marginal effect of education
# and the marginal effect at each level.

# %%
est = gss.dropna(subset=["vhappy", "educ", "age"]).copy()
fit = sp.logit("vhappy ~ educ + C(female) + age", data=est)
sec18_2_logit = order(fit, ["educ", "C(female)[T.1]", "age"])
sec18_2_female = mg(sp.margins_at(fit, data=est, at={"female": [0, 1]}))
sec18_2_margins = mg(sp.margins_at(fit, data=est, at={"educ": E}))
sec18_2_ame = mg(sp.margins(fit, data=est, variables=["educ"]))
sec18_2_slopes = mg(slopes(fit, est, "educ", grid(educ=E)))

# %% [markdown]
# Smoking by a gender-by-education interaction: on the probability scale
# the gender gap changes with education even through the nonlinearity.

# %%
est = gss.dropna(subset=["smoke", "educ", "age"]).copy()
fit = sp.logit("smoke ~ C(female) * educ + age", data=est)
sec18_2_smoke = order(fit, ["C(female)[T.1]", "educ", "C(female)[T.1]:educ", "age"])
sec18_2_smoke_slopes = mg(slopes(fit, est, "educ", grid(female=[0, 1])))
g = slopes(fit, est, "female", grid(educ=E))
sec18_2_smoke_gap = mg(g)
g[["educ", "dy/dx", "se"]]

# %% [markdown]
# ## 18.3 Multinomial logistic regression
#
# General happiness (1 not too happy, 2 pretty happy, 3 very happy) with
# "pretty happy" as the base.

# %%
est = gss.dropna(subset=["haprate", "educ", "age"]).copy()
est["haprate"] = est["haprate"].astype(int)
fit = sp.mlogit("haprate ~ educ + C(female) + age", data=est, base=1)
T = ["educ", "C(female)[T.1]", "age", "_cons"]
sec18_3_eq1 = eq(fit, "[1]", T)
sec18_3_eq3 = eq(fit, "[3]", T)
sec18_3_pr1 = mg(sp.margins_at(fit, data=est, at={"educ": E}, category=1))
sec18_3_pr3 = mg(sp.margins_at(fit, data=est, at={"educ": E}, category=3))
sec18_3_ame = mg(sp.margins(fit, data=est, variables=["educ"]))

# %% [markdown]
# ## 18.4 Ordered logistic regression
#
# Self-rated health (1 poor to 4 excellent).

# %%
est = gss.dropna(subset=["health", "educ", "age"]).copy()
est["health"] = est["health"].astype(int)
fit = sp.ologit("health ~ educ + C(female) + age", data=est)
sec18_4_ologit = eq(fit, "", ["educ", "C(female)[T.1]", "age"])
c = eq(fit, "", ["/cut1", "/cut2", "/cut3"])
sec18_4_cuts = Fit(c.params.set_axis(["m1", "m2", "m3"]), c.std_errors.set_axis(["m1", "m2", "m3"]))
sec18_4_pr4 = mg(sp.margins_at(fit, data=est, at={"educ": E}, category=4))
sec18_4_ame = mg(sp.margins(fit, data=est, variables=["educ"]))

# %% [markdown]
# ## 18.5 Poisson regression
#
# Number of children.

# %%
est = gss.dropna(subset=["children", "educ", "age"]).copy()
fit = sp.poisson("children ~ educ + C(female) + age", data=est)
sec18_5_poisson = order(fit, ["educ", "C(female)[T.1]", "age"])
sec18_5_margins = mg(sp.margins_at(fit, data=est, at={"educ": E}))
sec18_5_ame = mg(sp.margins(fit, data=est, variables=["educ"]))
sec18_5_slopes = mg(slopes(fit, est, "educ", grid(educ=E)))

# ---
# jupyter:
#   jupytext:
#     formats: py:percent,ipynb
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 15 — Regression with transformed variables
#
# Cameron, *Analysis of Economics Data* (2022), Chapter 15, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI): a quadratic in
# age and its marginal effects (average, at the mean, at age 25), an
# interaction of age and education, log-transformed earnings with the
# retransformation of predictions, and standardized coefficients. The Stata
# reference run is [`stata/ch15.do`](stata/ch15.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `regress earnings c.age##c.age education, vce(robust)` | `sp.regress("earnings ~ age + I(age**2) + education", data=d, robust="hc1")` |
# | `margins, dydx(*)` / `atmean` / `at(age=25)` | `sp.margins(m, d)` / `method="mem"` / `at={"age": 25}` |
# | `regress earnings c.education##c.age` | `sp.regress("earnings ~ education + age + education:age", ...)` |
# | `lincom _b[education] + meanage*_b[agebyeduc]` | `sp.lincom(m, "education + 43.31*agebyeduc")` |
# | `predict p`; `exp(e(rmse)^2/2)*exp(p)` | `m.predict(d)`; NumPy |
# | `regress ..., beta` | `sp.estat(m, "beta")` |
#
# The numbers are the book's (Table 15.1: quadratic in age 3,105 and −29.66,
# turning point 52.3 years; average marginal effect of age 535.9).
#
# **Not covered.** Figure 15.1 (shapes of quadratic functions, no data) and
# the other figures.
#
# Original code for this chapter: [`aed_ch15.do`](original/stata/aed_ch15.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from aed_data import read
from aedfit import fitstats, lc, mg, scalars, summ, test_dict

d = read("earnings_complete")

# %% [markdown]
# ## 15.1 The data

# %%
S = ["earnings", "lnearnings", "age", "agesq", "education", "agebyeduc", "lnage", "gender",
     "dself", "dprivate", "dgovt", "hours", "lnhours"]
sec15_1_summ = summ(d, S)

# %% [markdown]
# ## 15.2 Quadratic model (Table 15.1)

# %%
sec15_2_base = sp.regress("earnings ~ age + education", data=d, robust="hc1")
q = sp.regress("earnings ~ age + agesq + education", data=d, robust="hc1")
sec15_2_quad = q
for k in ("base", "quad"):
    globals()[f"sec15_2_{k}_fit"] = fitstats(globals()[f"sec15_2_{k}"])
b_age, b_sq = q.params["age"], q.params["agesq"]
me = b_age + 2 * b_sq * d["age"]
sec15_2_me = scalars(turn=-b_age / (2 * b_sq), ame=me.mean(), me25=b_age + 2 * b_sq * 25,
                     me65=b_age + 2 * b_sq * 65, mem=b_age + 2 * b_sq * d["age"].mean())
sec15_2_test = test_dict(sp.test(q, ["age = 0", "agesq = 0"]))
print(sec15_2_me.params.round(3))

# %% [markdown]
# Marginal effects with the quadratic written in the formula, so that
# `sp.margins` differentiates through it (Stata's `c.age##c.age`).

# %%
qf = sp.regress("earnings ~ age + I(age**2) + education", data=d, robust="hc1")
sec15_2_margins = mg(sp.margins(qf, d))
sec15_2_margins_atmean = mg(sp.margins(qf, d, method="mem"))
sec15_2_margins_at25 = mg(sp.margins(qf, d, at={"age": 25}))
print(sp.margins(qf, d))

# %% [markdown]
# ## 15.3 Interacted regressors (Table 15.2)

# %%
i = sp.regress("earnings ~ age + education + agebyeduc", data=d, robust="hc1")
sec15_3_interact = i
sec15_3_interact_fit = fitstats(i)
sec15_3_test_age = test_dict(sp.test(i, ["age = 0", "agebyeduc = 0"]))
sec15_3_test_educ = test_dict(sp.test(i, ["education = 0", "agebyeduc = 0"]))
c = d[["age", "education", "agebyeduc"]].corr()
sec15_3_corr = scalars(r21=c.iloc[1, 0], r31=c.iloc[2, 0], r32=c.iloc[2, 1])

if_ = sp.regress("earnings ~ education + age + education:age", data=d, robust="hc1")
sec15_3_margins = mg(sp.margins(if_, d))
sec15_3_margins_atmean = mg(sp.margins(if_, d, method="mem"))
sec15_3_margins_at25 = mg(sp.margins(if_, d, at={"age": 25}))

meanage = float(d["age"].mean())
sec15_3_lincom = lc(sp.lincom(i, f"education + {meanage!r}*agebyeduc"))
sec15_3_me_ed = scalars(mean=(i.params["education"] + d["age"] * i.params["agebyeduc"]).mean())
io = sp.regress("earnings ~ age + education + agebyeduc", data=d)
sec15_3_me_ed_ages = scalars(at25=io.params["education"] + 25 * io.params["agebyeduc"],
                             at65=io.params["education"] + 65 * io.params["agebyeduc"])

# %% [markdown]
# ## 15.4–15.6 Log-transformed models and the retransformation bias
#
# The prediction exp(ŷ) of a log model underestimates the level; the book
# multiplies it by exp(s²/2).

# %%
lin = sp.regress("earnings ~ age + education", data=d, robust="hc1")
d["pearnings"] = np.asarray(lin.predict(d), float)
sec15_4_loglin = sp.regress("lnearnings ~ age + education", data=d, robust="hc1")
sec15_4_loglog = sp.regress("lnearnings ~ lnage + education", data=d, robust="hc1")


def retransform(m, tag):
    s = np.sqrt(m.data_info["rss"] / m.df_resid)
    p = np.asarray(m.predict(d), float)
    d["biased"] = np.exp(p)
    d["corrected"] = np.exp(s ** 2 / 2) * d["biased"]
    out = summ(d, ["earnings", "pearnings", "biased", "corrected"])
    c = d[["earnings", "pearnings", "biased", "corrected"]].corr()
    return out, scalars(factor=np.exp(s ** 2 / 2), r_pe=c.loc["earnings", "pearnings"],
                        r_be=c.loc["earnings", "biased"], r_ce=c.loc["earnings", "corrected"])


sec15_6_loglin_pred, sec15_6_loglin_r = retransform(sec15_4_loglin, "loglin")
sec15_6_loglog_pred, sec15_6_loglog_r = retransform(sec15_4_loglog, "loglog")

# %%
X = "gender + age + agesq + education + dself + dgovt + lnhours"
full = sp.regress("earnings ~ " + X, data=d, robust="hc1")
sec15_6_full = full
d["pearnings"] = np.asarray(full.predict(d), float)
sec15_6_full_log = sp.regress("lnearnings ~ " + X, data=d, robust="hc1")
sec15_6_full_pred, sec15_6_full_r = retransform(sec15_6_full_log, "full")
print(sec15_6_full_pred.params.round(1))

# %% [markdown]
# ## 15.7 Standardized coefficients

# %%
beta = sp.estat(full, "beta", print_results=False)["beta"]
sec15_7_beta = scalars(**{k: beta[k] for k in X.split(" + ")})
print(pd.Series(beta).round(4))

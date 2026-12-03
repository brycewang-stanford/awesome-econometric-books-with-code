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
# # Chapter 7 — Categorical predictors
#
# Mitchell (2021), Chapter 7, with StatsPAI: income by four levels of
# education (`educ4`: 1 no high school diploma, 2 high school graduate,
# 3 some college, 4 college graduate), with Stata's contrast operators,
# pairwise comparisons and tests. Stata reference run:
# [`stata/ch07.do`](stata/ch07.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `i.educ4`, `ib4.educ4` | `C(educ4)`, `C(educ4, Treatment(4))` |
# | `margins educ4` | `sp.margins_at(fit, data=df, at={"educ4": [1, 2, 3, 4]})` |
# | `contrast r.educ4`, `ar.educ4`, `gw.educ4` | `sp.contrast(fit, data=df, variable="educ4", method="r" / "ar" / "gw")` |
# | `contrast g.educ4`, `a.`, `h.`, `j.`, `p.`, `{educ4 ...}` | no StatsPAI method: `sp.lincom` of the coefficients with the operator's weights (helper `lcw`) |
# | `pwcompare educ4, mcompare(bonferroni)` | `sp.pwcompare(fit, data=df, variable="educ4", adjust="bonferroni")` |
# | `testparm i.educ4` | `sp.test(fit, [...])` |

# %%
import numpy as np
import statspai as sp

import ivrm_data
from ivrmfit import lcw, mg, order, pw, scalars, test_dict

gss = ivrm_data.gss()
est = gss.dropna(subset=["realrinc", "age", "educ4"]).copy()
est["educ4"] = est["educ4"].astype(int)
L = [1, 2, 3, 4]

# %% [markdown]
# ## 7.2 Dummy coding
#
# `regress realrinc i.educ4 age i.female`, the adjusted means and the same
# model with college graduates as the base.

# %%
fit = sp.regress("realrinc ~ C(educ4) + age + C(female)", data=est)
sec7_2_ols = order(fit, ["C(educ4)[T.2]", "C(educ4)[T.3]", "C(educ4)[T.4]", "age", "C(female)[T.1]"])
m = sp.margins_at(fit, data=est, at={"educ4": L})
sec7_2_margins = mg(m)
fit4 = sp.regress("realrinc ~ C(educ4, Treatment(4)) + age + C(female)", data=est)
sec7_2_base4 = order(fit4, [f"C(educ4, Treatment(4))[T.{j}]" for j in (1, 2, 3)] + ["age", "C(female)[T.1]"])
m

# %% [markdown]
# ## 7.3 Contrast operators
#
# Reference (`r.`), reverse adjacent (`ar.`) and weighted grand-mean
# (`gw.`) contrasts come from `sp.contrast`.

# %%
sec7_3_r = mg(sp.contrast(fit, data=est, variable="educ4", method="r"))
sec7_3_ar = mg(sp.contrast(fit, data=est, variable="educ4", method="ar"))
sec7_3_gw = mg(sp.contrast(fit, data=est, variable="educ4", method="gw"))

# %% [markdown]
# The grand-mean (`g.`), adjacent (`a.`), Helmert (`h.`), reverse Helmert
# (`j.`) and orthogonal polynomial (`p.`) operators and a custom contrast
# are weighted sums of the level means. `sp.contrast` has no such methods,
# so the weights go to `sp.lincom`.

# %%
G = np.eye(4) - 0.25
A = [[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1]]
H = [[1, -1 / 3, -1 / 3, -1 / 3], [0, 1, -0.5, -0.5], [0, 0, 1, -1]]
J = [[-1, 1, 0, 0], [-0.5, -0.5, 1, 0], [-1 / 3, -1 / 3, -1 / 3, 1]]
q, _ = np.linalg.qr(np.vander(np.arange(1.0, 5.0), 4, increasing=True))
# Stata scales the orthonormal linear, quadratic and cubic weights by
# 1/sqrt(k), k = 4 levels (the squared weights sum to 1/k).
P = (q[:, 1:] * np.sign(q[-1, 1:])).T / np.sqrt(4)
sec7_3_g = lcw(fit, "educ4", G, L)
sec7_3_a = lcw(fit, "educ4", A, L)
sec7_3_h = lcw(fit, "educ4", H, L)
sec7_3_j = lcw(fit, "educ4", J, L)
sec7_3_p = lcw(fit, "educ4", P, L)
sec7_3_custom = lcw(fit, "educ4", [[-1, 1, 0, 0], [0, 0, -1, 1], [-0.5, -0.5, 0.5, 0.5]], L)

# %% [markdown]
# ## 7.4 Pairwise comparisons
#
# All six differences, with Bonferroni-adjusted p-values.

# %%
t = sp.pwcompare(fit, data=est, variable="educ4", adjust="bonferroni")
sec7_4_pw = pw(t)
sec7_4_bonferroni = scalars(**{f"p{j}": v for j, v in enumerate(t["pvalue_adj"], 1)})
t

# %% [markdown]
# ## 7.5 Testing the effect of education

# %%
sec7_5_test = test_dict(sp.test(fit, [f"C(educ4)[T.{j}] = 0" for j in (2, 3, 4)]))

# %% [markdown]
# ## 7.6 Ordered categories: pain by dose group
#
# Pain ratings in six dose groups (`pain.dta`), then the same design coded
# by the dose itself (`pain2.dta`: 300, 400, 500, 600, 800, 1000 mg).
# Stata's `q.` operator builds orthogonal polynomials over the level
# sequence (equally spaced) and `p.` over the level values, so for
# `dosage` the two differ.


# %%
def poly(values):
    """Orthogonal polynomial weights of degree 1..k-1, Stata's scale."""
    x = np.asarray(values, float)
    q, _ = np.linalg.qr(np.vander(x - x.mean(), len(x), increasing=True))
    return (q[:, 1:] * np.sign(q[-1, 1:])).T / np.sqrt(len(x))


pain = ivrm_data.load("pain").astype({"dosegrp": int})
fit = sp.regress("pain ~ C(dosegrp)", data=pain)
G6 = [1, 2, 3, 4, 5, 6]
sec7_6_means = mg(sp.margins_at(fit, data=pain, at={"dosegrp": G6}))
sec7_6_ar = mg(sp.contrast(fit, data=pain, variable="dosegrp", method="ar"))
sec7_6_p = lcw(fit, "dosegrp", poly(G6), G6)

pain2 = ivrm_data.load("pain2").astype({"dosage": int})
fit = sp.regress("pain ~ C(dosage)", data=pain2)
D6 = [300, 400, 500, 600, 800, 1000]
sec7_6_dosage_q = lcw(fit, "dosage", poly(range(1, 7)), D6)
sec7_6_dosage_p = lcw(fit, "dosage", poly(D6), D6)

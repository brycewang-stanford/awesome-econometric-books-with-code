# %% [markdown]
# # Chapter 10 — Diagnosing designs
#
# Blair, Coppock and Humphreys, *Research Design in the Social Sciences*
# (2023), Chapter 10. Stata reference: [`stata/ch10.do`](stata/ch10.do).
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `declare_estimator(Y ~ Z)` = `lm_robust`, HC2 | `sp.regress("Y ~ Z", vce="hc2")` | `regress Y Z, vce(hc2)` |
# | `lm_robust(..., se_type = "classical")` | `sp.regress("Y ~ Z")` | `regress Y Z` |
#
# Data are NumPy draws shared with Stata (see Chapter 2). Declaration 10a's
# grid of 21 designs uses 200 simulations per design (the other designs 500).
#
# Original code for this chapter: [`declaration_10.1.R`](original/book/scripts_declarations/declaration_10.1.R) to
# [`declaration_10.4.R`](original/book/scripts_declarations/declaration_10.4.R),
# [`declaration_10a.R`](original/book/scripts_declarations/declaration_10a.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import statspai as sp

import rdss_sim as rs
from rdfit import diagnose, from_regress, scalars

warnings.simplefilter("ignore")
S = 500


def hc2(formula, term="Z"):
    return lambda d: from_regress(sp.regress(formula, data=d, vce="hc2"), term)


# %% [markdown]
# ## Declaration 10.1 — two-arm trial, N = 100, effect 0.2

# %%
sims10_1 = rs.simulate("d10_1", rs.draw_10_1, S)
ex10_1 = sp.regress("Y ~ Z", data=sims10_1[sims10_1.sim == 1], vce="hc2")
ex10_1_diag = diagnose(sims10_1, hc2("Y ~ Z"))
ex10_1_diag

# %% [markdown]
# ## Declaration 10.2 — N = 200, effect drawn from U(0, 0.5)

# %%
sims10_2 = rs.simulate("d10_2", rs.draw_10_1, S, N=200, runif_tau=True)
ex10_2 = sp.regress("Y ~ Z", data=sims10_2[sims10_2.sim == 1], vce="hc2")
ex10_2_diag = diagnose(sims10_2, hc2("Y ~ Z"))
ex10_2_diag

# %% [markdown]
# ## Declaration 10.3 — two outcomes, two estimators, two models

# %%
for tag, (t1, t2) in [("a", (0.2, 0.0)), ("b", (0.0, 0.2))]:
    sk = rs.simulate(f"d10_3{tag}", rs.draw_10_3, S, tau1=t1, tau2=t2)
    globals()[f"ex10_3{tag}_dim1"] = diagnose(sk, hc2("Y1 ~ Z"), inq="inq1")
    globals()[f"ex10_3{tag}_dim2"] = diagnose(sk, hc2("Y2 ~ Z"), inq="inq2")
ex10_3b_dim2

# %% [markdown]
# ## Declaration 10.4 — unadjusted and covariate-adjusted estimators

# %%
sims10_4 = rs.simulate("d10_4", rs.draw_10_4, S)
ex10_4 = sp.regress("Y ~ Z + X", data=sims10_4[sims10_4.sim == 1], vce="hc2")
ex10_4_unadjusted = diagnose(sims10_4, hc2("Y ~ Z"))
ex10_4_adjusted = diagnose(sims10_4, hc2("Y ~ Z + X"))
ex10_4_adjusted

# %% [markdown]
# ## Declaration 10a — coverage of classical and HC2 standard errors (`ex10_5_*`)
#
# `redesign(heteroskedasticity = c(-0.4, 0, 0.4), prob_treated = seq(0.1, 0.9, length.out = 7))`:
# coverage of the 95% interval for each of the 21 designs (`c1` … `c21`,
# heteroskedasticity varying slowest).

# %%
cov_classical, cov_hc2 = {}, {}
k = 0
for h in [-0.4, 0.0, 0.4]:
    for p in np.linspace(0.1, 0.9, 7):
        k += 1
        sk = rs.simulate(f"d10a_{k}", rs.draw_10a, 200, het=h, prob=p)
        cov_classical[f"c{k}"] = diagnose(sk, lambda d: from_regress(sp.regress("Y ~ Z", data=d), "Z")).params["coverage"]
        cov_hc2[f"c{k}"] = diagnose(sk, hc2("Y ~ Z")).params["coverage"]
ex10_5_classical = scalars(**cov_classical)
ex10_5_hc2 = scalars(**cov_hc2)
ex10_5_classical

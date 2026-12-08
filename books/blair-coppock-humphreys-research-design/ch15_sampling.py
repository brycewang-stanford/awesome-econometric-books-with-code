# %% [markdown]
# # Chapter 15 — Observational designs for descriptive inference
#
# Blair, Coppock and Humphreys, *Research Design in the Social Sciences*
# (2023), Chapter 15.
# Stata reference: [`stata/ch15.do`](stata/ch15.do).
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `lm_robust(Y ~ 1)` (HC2) | `sp.regress("Y ~ 1", vce="hc2")` | `regress Y, vce(hc2)` |
# | `lm_robust(Y ~ 1, clusters = locality, se_type = "stata")` | `sp.regress("Y ~ 1", cluster="locality")` | `regress Y, vce(cluster locality)` |
# | `glmer(policy_support ~ HS + (1 \| state), binomial)` (Laplace) | `sp.melogit(..., nAGQ=1)` | `melogit ... \|\| state:, intmethod(laplace)` |
# | `post_stratification_helper()` | predictions from the fixed part, weighted by `PS_weight` within state | `predict`, `collapse [aw = PS_weight]` |
#
# Data are NumPy draws shared with Stata (see Chapter 2). The fixed
# populations of the book (Portola, 2,100 people; Nigeria, 1,000 localities of
# 100) are drawn once with fixed seeds, as the book draws them once with
# `set.seed`.
#
# **Differences from the book.**
# * 15.3: the book redesigns over the share of localities sampled (0.1 to
#   0.9); this port diagnoses the design at 0.5 (100 simulations).
# * 15.4 and 15.5: the population shares and high-school shares come from R's
#   `state.x77` (two columns, embedded in `rdss_sim.py`). The book's
#   post-stratification helper predicts with `re.form = NA`, the fixed part
#   only, so the multilevel model's state intercepts do not enter the
#   estimates; this port does the same. The diagnosis averages the error over
#   the 50 state inquiries (100 simulations); there is no standard error, so
#   no power or coverage.
#
# Original code for this chapter: [`declaration_15.1.R`](original/book/scripts_declarations/declaration_15.1.R) to
# [`declaration_15.6.R`](original/book/scripts_declarations/declaration_15.6.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp

import rdss_sim as rs
from rdfit import Fit, diagnose, from_regress, one, scalars

warnings.simplefilter("ignore")
S = 500


def hc2_mean(y):
    return lambda d: from_regress(sp.regress(f"{y} ~ 1", data=d, vce="hc2"), "Intercept")


# %% [markdown]
# ## Declaration 15.1 — the mean of a 7-point scale from a random sample of 100 Portolans

# %%
portola = rs.portola()
sims15_1 = rs.simulate("d15_1", rs.draw_15_1, S, pop=portola)
ex15_1 = sp.regress("Y ~ 1", data=sims15_1[sims15_1.sim == 1], vce="hc2")
ex15_1_diag = diagnose(sims15_1, hc2_mean("Y"))
ex15_1_diag

# %% [markdown]
# ## Declaration 15.2 — nonresponse that depends on the outcome (`effort = 0`)

# %%
sims15_2 = rs.simulate("d15_2", rs.draw_15_1, S, pop=portola, effort=0.0)
ex15_2 = sp.regress("Y ~ 1", data=sims15_2[sims15_2.sim == 1].dropna(subset=["Y"]), vce="hc2")
ex15_2_diag = diagnose(sims15_2, hc2_mean("Y"), subset=lambda d: d.Y.notna())
ex15_2_response = float(sims15_2.R.mean())
ex15_2_diag

# %% [markdown]
# ## Declaration 15.3 — two-stage cluster sample in Nigeria (half of the localities)

# %%
nigeria = rs.nigeria()
sims15_3 = rs.simulate("d15_3", rs.draw_15_3, 100, pop=nigeria, cluster_prob=0.5)
ex15_3 = sp.regress("Y ~ 1", data=sims15_3[sims15_3.sim == 1], cluster="locality")
ex15_3_diag = diagnose(sims15_3, lambda d: from_regress(sp.regress("Y ~ 1", data=d, cluster="locality"), "Intercept"))
ex15_3_diag

# %% [markdown]
# ## Declarations 15.4 and 15.5 — multilevel regression and post-stratification

# %%
states = rs.states_15_4()
sims15_4 = rs.simulate("d15_4", lambda rng: rs.draw_15_4(rng, states)[
    ["state_id", "HS", "PS_weight", "policy_support", "state_mean"]], 100)


def poststratify(d, pred):
    w = d.PS_weight * pred
    est = w.groupby(d.state_id).sum() / d.PS_weight.groupby(d.state_id).sum()
    return est - d.groupby("state_id").state_mean.first()


def mrp(d):
    fit = sp.melogit(d, "policy_support", ["HS"], "state_id", nAGQ=1)
    eta = fit.params["_cons"] + fit.params["HS"] * d.HS
    return poststratify(d, 1 / (1 + np.exp(-eta)))


def no_pooling(d):
    fit = sp.regress("policy_support ~ HS + C(state_id)", data=d)
    return poststratify(d, pd.Series(np.asarray(fit.fitted_values()), index=d.index))


def full_pooling(d):
    fit = sp.regress("policy_support ~ HS", data=d)
    return poststratify(d, fit.params["Intercept"] + fit.params["HS"] * d.HS)


def ps_diag(fn):
    e = pd.concat([fn(d) for _, d in sims15_4.groupby("sim")])
    return scalars(bias=e.mean(), rmse=np.sqrt((e ** 2).mean()))


d1 = sims15_4[sims15_4.sim == 1]
fit = sp.melogit(d1, "policy_support", ["HS"], "state_id", nAGQ=1)
print(fit.summary())

# %%
ex15_4 = Fit(fit.params, fit.bse, int(fit.n_obs))
ex15_4_partial = ps_diag(mrp)
ex15_5_none = ps_diag(no_pooling)
ex15_5_full = ps_diag(full_pooling)
ex15_4_partial

# %% [markdown]
# ## Declaration 15.6 — four ways to build an index from three noisy measures

# %%
sims15_6 = rs.simulate("d15_6", rs.draw_15_6, S)
idx = ["Y_avg", "Y_avg_adjusted", "Y_avg_rescaled", "Y_first_factor"]
for y in idx:
    globals()[f"ex15_6_{y.lower()}"] = diagnose(sims15_6, hc2_mean(y), subset=lambda d: d.X == 1)
ex15_6_y_first_factor

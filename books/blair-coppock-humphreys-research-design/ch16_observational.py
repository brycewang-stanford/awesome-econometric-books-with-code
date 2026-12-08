# %% [markdown]
# # Chapter 16 — Observational designs for causal inference
#
# Blair, Coppock and Humphreys, *Research Design in the Social Sciences*
# (2023), Chapter 16. Stata reference: [`stata/ch16.do`](stata/ch16.do).
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `difference_in_means(Y ~ D, weights = weights)` (MatchIt exact matching) | `sp.regress("Y ~ D", weights="weights", vce="hc2")` | `regress Y D [aw = weights], vce(hc2)` |
# | `difference_in_means(Y ~ D)` | `sp.difference_in_means` | `dimwelch` (book-local) |
# | `lm_robust(Y ~ D, fixed_effects = ~ units + periods)` (HC2) | `sp.regress("Y ~ D + C(units) + C(periods)", vce="hc2")` | `regress Y D i.units i.periods, vce(hc2)` |
# | `did_multiplegt(mode = "dyn")`, first effect | `sp.did_multiplegt(...)` | `did_multiplegt_dyn Y units periods D, effects(1)` |
# | `iv_robust(Y ~ D \| Z)` (HC2) | `sp.ivreg("Y ~ (D ~ Z)", vce="hc2")` | `ivhc2` (book-local) |
# | `rdrobust(Y, X, c = 0.5)`, row "Bias-Corrected" | `sp.rdrobust(d, "Y", "X", c=0.5)` | `rdrobust Y X, c(0.5)` |
# | `lm_robust(Y ~ X_c * D, subset = abs(X_c) < bw)` (HC2) | `sp.regress(..., vce="hc2")` | `regress ..., vce(hc2)` |
#
# Data are NumPy draws shared with Stata (see Chapter 2).
#
# **Notes.**
# * 16.2: the exact-matching weights are those MatchIt gives for the ATT
#   (treated 1, controls n₁ₛ/n₀ₛ rescaled), computed in `rdss_sim.py`.
#   estimatr's weighted difference in means is the HC2 weighted regression of
#   Y on D, which is what both sides run.
# * 16.5: rdrobust's "Bias-Corrected" row pairs the bias-corrected estimate
#   with the conventional standard error; the diagnosis uses that pair, as the
#   book's does (200 simulations).
# * 16.6: the book redesigns over bandwidths 0.05 to 0.5; this port uses 0.25
#   (on the same 200 data sets as 16.5).
#
# **Not covered:** Declaration 16.1 (process tracing with `CausalQueries`,
# a Bayesian causal-model package with no StatsPAI or Stata counterpart).
#
# Original code for this chapter: [`declaration_16.1a.R`](original/book/scripts_declarations/declaration_16.1a.R) to
# [`declaration_16.6.R`](original/book/scripts_declarations/declaration_16.6.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import statspai as sp
from scipy.stats import norm

import rdss_sim as rs
from rdfit import diagnose, from_causal, from_regress, one, scalars

warnings.simplefilter("ignore")
S = 500

# %% [markdown]
# ## Declaration 16.2 — exact matching on X, then a weighted difference in means

# %%
sims16_2 = rs.simulate("d16_2", rs.draw_16_2, S)
d = sims16_2[sims16_2.sim == 1]
ex16_2_matched = sp.regress("Y ~ D", data=d, weights="weights", vce="hc2")
ex16_2_raw = sp.difference_in_means(d, "Y", "D")
ex16_2_matched_diag = diagnose(sims16_2, lambda d: from_regress(
    sp.regress("Y ~ D", data=d, weights="weights", vce="hc2"), "D"))
ex16_2_raw_diag = diagnose(sims16_2, lambda d: from_causal(sp.difference_in_means(d, "Y", "D")))
ex16_2_matched_diag

# %% [markdown]
# ## Declaration 16.3 — staggered adoption: two-way fixed effects and de Chaisemartin–D'Haultfœuille

# %%
sims16_3 = rs.simulate("d16_3", rs.draw_16_3, S)


def twfe(d):
    return from_regress(sp.regress("Y ~ D + C(units) + C(periods)", data=d, vce="hc2"), "D")


d = sims16_3[sims16_3.sim == 1]
ex16_3_twfe = one(sp.regress("Y ~ D + C(units) + C(periods)", data=d, vce="hc2"), "D")
ex16_3_twfe_att = diagnose(sims16_3, twfe, inq="inq_att")
ex16_3_twfe_sw = diagnose(sims16_3, twfe, inq="inq_sw")
dc = sp.did_multiplegt(d, "Y", "units", "periods", "D")
print(dc.summary())
ex16_3_dcdh = float(dc.estimate)
ex16_3_twfe_att

# %% [markdown]
# ## Declaration 16.4 — instrumental variables (HC2)

# %%
sims16_4 = rs.simulate("d16_4", rs.draw_16_4, S)
ex16_4 = sp.ivreg("Y ~ (D ~ Z)", data=sims16_4[sims16_4.sim == 1], vce="hc2")
print(ex16_4.summary())
ex16_4_diag = diagnose(sims16_4, lambda d: from_regress(sp.ivreg("Y ~ (D ~ Z)", data=d, vce="hc2"), "D"))
ex16_4_diag

# %% [markdown]
# ## Declaration 16.5 — regression discontinuity with rdrobust

# %%
sims16_5 = rs.simulate("d16_5", rs.draw_16_5, 200)


def rd_bc(d):
    r = sp.rdrobust(d, "Y", "X", c=0.5)
    bc, se = float(r.estimate), float(r.model_info["conventional"]["se"])
    return bc, se, 2 * norm.sf(abs(bc / se)), bc - norm.ppf(0.975) * se, bc + norm.ppf(0.975) * se


r = sp.rdrobust(sims16_5[sims16_5.sim == 1], "Y", "X", c=0.5)
ex16_5 = scalars(conventional=r.model_info["conventional"]["estimate"], bias_corrected=r.estimate,
                 se_conventional=r.model_info["conventional"]["se"], se_robust=r.se,
                 h=r.model_info["bandwidth_h"], b=r.model_info["bandwidth_b"])
ex16_5_diag = diagnose(sims16_5, rd_bc)
ex16_5_diag

# %% [markdown]
# ## Declaration 16.6 — local linear regression within a bandwidth of 0.25

# %%
inside = lambda d: d.X_c.abs() < 0.25  # noqa: E731
d = sims16_5[sims16_5.sim == 1]
ex16_6 = sp.regress("Y ~ X_c * D", data=d[inside(d)], vce="hc2")
ex16_6_diag = diagnose(sims16_5, lambda d: from_regress(sp.regress("Y ~ X_c * D", data=d, vce="hc2"), "D"),
                       subset=inside)
ex16_6_diag

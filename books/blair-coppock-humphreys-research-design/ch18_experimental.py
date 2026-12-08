# %% [markdown]
# # Chapter 18 — Experimental designs for causal inference
#
# Blair, Coppock and Humphreys, *Research Design in the Social Sciences*
# (2023), Chapter 18. Stata reference: [`stata/ch18.do`](stata/ch18.do).
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `lm_robust(Y ~ Z ...)` (HC2) | `sp.regress(..., vce="hc2")` | `regress ..., vce(hc2)` |
# | `lm_lin(Y ~ Z, covariates = ~ X)` | `sp.lm_lin(d, "Y", "Z", ["X"])` | `regress Y Z Xc Z×Xc, vce(hc2)` (X centred) |
# | `lm_lin(..., weights = ipw)` | `sp.regress("Y ~ Z * Xc", weights="ipw", vce="hc2")` (see notes) | `regress ... [aw = ipw], vce(hc2)` |
# | `lm_robust(Y ~ Z, clusters = cluster)` (CR2) | `sp.regress(..., cluster=, vce="CR2", dfadjust=True)` | `regress Y Z, vce(hc2 cluster, dfadjust)` |
# | `iv_robust(Y ~ D \| Z)` (HC2) | `sp.ivreg("Y ~ (D ~ Z)", vce="hc2")` | `ivhc2` (book-local) |
# | `lm_robust(Y ~ Z, fixed_effects = ~ periods + units, clusters = units, se_type = "CR2")` | `sp.regress("Y ~ Z + C(periods) + C(units)", cluster="units", vce="CR2", dfadjust=True)` | `regress Y Z i.periods i.units, vce(hc2 units, dfadjust)` |
# | `difference_in_means(Y ~ S, clusters = group)` | `sp.difference_in_means(..., cluster="group")` | `regress Y S, vce(hc2 group)`, t(G − 2) |
# | `difference_in_means(Y ~ Z, blocks = group)` | `sp.difference_in_means(..., blocks="group")` | `dimblock` (book-local) |
#
# Data are NumPy draws shared with Stata (see Chapter 2).
#
# **Notes.**
# * Declaration 18.1 is the two-arm design of Declaration 10.1 (see
#   `ex10_1_diag`).
# * 18.4: `sp.lm_lin` has no `weights` argument, so the weighted Lin
#   estimator is written out with `sp.regress` (treatment interacted with the
#   centred covariate). With inverse-probability weights each block's weights
#   sum to its size, so weighted and unweighted centring coincide here.
# * CR2 standard errors: estimatr refers them to t with Bell–McCaffrey
#   degrees of freedom; in StatsPAI that is `dfadjust=True` (default
#   `G − 1`), in Stata `vce(hc2 clustvar, dfadjust)`.
# * 18.10: with a dummy for every unit and clusters by unit, Stata 18's
#   `regress ..., vce(hc2 units, dfadjust)` reports the CR2 variance matrix as
#   singular and leaves every standard error missing; StatsPAI (like
#   estimatr) returns them. Only the coefficient, and the bias, RMSE and mean
#   estimate of the diagnosis, are compared (`ex18_10`, `ex18_10_diag`); the
#   full StatsPAI diagnosis is `diag18_10`.
# * 18.11: the book redesigns over the number of units and effect sizes;
#   this port uses 100 units and an effect of 0.35.
#
# **Not covered:** Declaration 18.13 (Aronow–Samii estimator of spillovers on
# the Fairfax County precinct map; the `fairfax` geometry is an R `sf`
# object and neither StatsPAI nor Stata has the estimator).
#
# Original code for this chapter: [`declaration_18.1.R`](original/book/scripts_declarations/declaration_18.1.R) to
# [`declaration_18.12.R`](original/book/scripts_declarations/declaration_18.12.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import statspai as sp

import rdss_sim as rs
from rdfit import diagnose, from_causal, from_regress, one, scalars

warnings.simplefilter("ignore")
S = 500


def hc2(formula, term="Z"):
    return lambda d: from_regress(sp.regress(formula, data=d, vce="hc2"), term)


def lin(d):
    return from_causal(sp.lm_lin(d, "Y", "Z", ["X"]))


# %% [markdown]
# ## Declaration 18.2 — Lin's covariate adjustment (N = 100, R² = 0)

# %%
sims18_2 = rs.simulate("d18_2", rs.draw_18_2, S)
ex18_2 = sp.lm_lin(sims18_2[sims18_2.sim == 1], "Y", "Z", ["X"])
ex18_2_diag = diagnose(sims18_2, lin)
ex18_2_diag

# %% [markdown]
# ## Declaration 18.3 — difference in means, OLS with X, Lin

# %%
sims18_3 = rs.simulate("d18_3", rs.draw_18_3, S)
ex18_3_dim = diagnose(sims18_3, hc2("Y ~ Z"))
ex18_3_ols = diagnose(sims18_3, hc2("Y ~ Z + X"))
ex18_3_lin = diagnose(sims18_3, lin)
ex18_3_lin

# %% [markdown]
# ## Declaration 18.4 — Lin with inverse probability weights (block probabilities 0.2 and 0.5)

# %%
sims18_4 = rs.simulate("d18_4", rs.draw_18_4, S)
sims18_4["Xc"] = sims18_4.X - sims18_4.groupby("sim").X.transform("mean")
ex18_4 = one(sp.regress("Y ~ Z * Xc", data=sims18_4[sims18_4.sim == 1], weights="ipw", vce="hc2"), "Z")
ex18_4_diag = diagnose(sims18_4, lambda d: from_regress(
    sp.regress("Y ~ Z * Xc", data=d, weights="ipw", vce="hc2"), "Z"))
ex18_4_diag

# %% [markdown]
# ## Declaration 18.5 — block- and cluster-randomized design, CR2
#
# Ten clusters of five sizes, paired by size; one cluster of each pair treated.

# %%
sims18_5 = rs.simulate("d18_5", rs.draw_18_5, S)
ex18_5 = sp.regress("Y ~ Z", data=sims18_5[sims18_5.sim == 1], cluster="cluster", vce="CR2", dfadjust=True)
print(ex18_5.summary())
ex18_5_diag = diagnose(sims18_5, lambda d: from_regress(
    sp.regress("Y ~ Z", data=d, cluster="cluster", vce="CR2", dfadjust=True), "Z"))
ex18_5_diag

# %% [markdown]
# ## Declaration 18.6 — difference in CATEs (interaction Z × X)

# %%
sims18_6 = rs.simulate("d18_6", rs.draw_18_6, S, pop=rs.fixed_pop_18_6())
ex18_6 = sp.regress("Y ~ Z + X + Z:X", data=sims18_6[sims18_6.sim == 1], vce="hc2")
ex18_6_diag = diagnose(sims18_6, hc2("Y ~ Z + X + Z:X", "Z:X"))
ex18_6_diag

# %% [markdown]
# ## Declaration 18.7 — 2 × 2 factorial: six estimators

# %%
sims18_7 = rs.simulate("d18_7", rs.draw_18_7, S)
sims18_7["inq_5a"], sims18_7["inq_5b"] = 0.2 + 0.1 / 2, 0.1 + 0.1 / 2
ex18_7_e1 = diagnose(sims18_7, hc2("Y ~ Z1", "Z1"), inq="inq_1", subset=lambda d: d.Z2 == 0)
ex18_7_e2 = diagnose(sims18_7, hc2("Y ~ Z1", "Z1"), inq="inq_2", subset=lambda d: d.Z2 == 1)
ex18_7_e3 = diagnose(sims18_7, hc2("Y ~ Z2", "Z2"), inq="inq_3", subset=lambda d: d.Z1 == 0)
ex18_7_e4 = diagnose(sims18_7, hc2("Y ~ Z2", "Z2"), inq="inq_4", subset=lambda d: d.Z1 == 1)
ex18_7_e5a = diagnose(sims18_7, hc2("Y ~ Z1 + Z2", "Z1"), inq="inq_5a")
ex18_7_e5b = diagnose(sims18_7, hc2("Y ~ Z1 + Z2", "Z2"), inq="inq_5b")
ex18_7_e6 = diagnose(sims18_7, hc2("Y ~ Z1 * Z2", "Z1:Z2"), inq="inq_6")
ex18_7_e6

# %% [markdown]
# ## Declaration 18.8 — noncompliance: 2SLS, as treated, per protocol

# %%
sims18_8 = rs.simulate("d18_8", rs.draw_18_8, S)
ex18_8 = sp.ivreg("Y ~ (D ~ Z)", data=sims18_8[sims18_8.sim == 1], vce="hc2")
iv = lambda d: from_regress(sp.ivreg("Y ~ (D ~ Z)", data=d, vce="hc2"), "D")  # noqa: E731
ex18_8_iv_ate = diagnose(sims18_8, iv, inq="inq_ate")
ex18_8_iv_cace = diagnose(sims18_8, iv, inq="inq_cace")
ex18_8_at_cace = diagnose(sims18_8, hc2("Y ~ D", "D"), inq="inq_cace")
ex18_8_pp_cace = diagnose(sims18_8, hc2("Y ~ D", "D"), inq="inq_cace", subset=lambda d: d.D == d.Z)
ex18_8_iv_cace

# %% [markdown]
# ## Declaration 18.9 — encouragement design against a placebo-controlled design (20% compliers)

# %%
sims18_9b = rs.simulate("d18_9b", rs.draw_18_9, S)
ex18_9_encouragement = diagnose(sims18_9b, lambda d: from_regress(sp.ivreg("Y ~ (D ~ Z)", data=d, vce="hc2"), "D"))
sims18_9c = rs.simulate("d18_9c", rs.draw_18_9, S, placebo=True)
ex18_9_placebo = diagnose(sims18_9c, hc2("Y ~ Z"), subset=lambda d: d.X == 1)
ex18_9_placebo

# %% [markdown]
# ## Declaration 18.10 — stepped wedge: TWFE with CR2 by unit, first two periods

# %%
sims18_10 = rs.simulate("d18_10", rs.draw_18_10, S)
F = "Y ~ Z + C(periods) + C(units)"
first2 = lambda d: d.periods < 3  # noqa: E731
d = sims18_10[sims18_10.sim == 1]
fit18_10 = sp.regress(F, data=d[first2(d)], cluster="units", vce="CR2", dfadjust=True)
ex18_10 = float(fit18_10.params["Z"])
diag18_10 = diagnose(sims18_10, lambda d: from_regress(sp.regress(F, data=d, cluster="units", vce="CR2", dfadjust=True), "Z"),
                     subset=first2)
ex18_10_diag = scalars(bias=diag18_10.params["bias"], rmse=diag18_10.params["rmse"],
                       mean_est=diag18_10.params["mean_est"])
diag18_10

# %% [markdown]
# ## Declaration 18.11 — 100 units, half treated, difference in means (HC2)

# %%
sims18_11 = rs.simulate("d18_11", rs.draw_18_11, S)
ex18_11_diag = diagnose(sims18_11, hc2("Y ~ Z"))
ex18_11_diag

# %% [markdown]
# ## Declaration 18.12 — randomized saturation: spillovers and direct effects

# %%
sims18_12 = rs.simulate("d18_12", rs.draw_18_12, S)
d = sims18_12[sims18_12.sim == 1]
ex18_12_s = sp.difference_in_means(d[d.Z == 0], "Y", "S", cluster="group")
ex18_12_z = sp.difference_in_means(d[d.S == 0], "Y", "Z", blocks="group")
print(ex18_12_s.summary())
ex18_12_s_diag = diagnose(sims18_12, lambda d: from_causal(sp.difference_in_means(d, "Y", "S", cluster="group")),
                          inq="inq_s", subset=lambda d: d.Z == 0)
ex18_12_z_diag = diagnose(sims18_12, lambda d: from_causal(sp.difference_in_means(d, "Y", "Z", blocks="group")),
                          inq="inq_z", subset=lambda d: d.S == 0)
ex18_12_z_diag

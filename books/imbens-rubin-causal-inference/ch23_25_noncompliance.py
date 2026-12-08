# %% [markdown]
# # Chapters 23–25 — Noncompliance: intention to treat, LATE, principal strata
#
# Imbens and Rubin (2015), chapters 23 (instrumental-variables analysis of
# randomized experiments with one-sided noncompliance), 24 (two-sided
# noncompliance) and 25 (model-based analysis). The data are the influenza
# vaccine experiment of McDonald, Hui and Tierney (1992): physicians were
# randomly sent a letter encouraging them to vaccinate their patients (`Z`),
# whether the patient was vaccinated (`W`) and hospitalized for a flu-related
# illness (`Y`) were recorded. As in Matsuura's reproduction of chapter 25,
# only women are kept (1,931 patients) and age is rescaled to
# `(age − 65)/10`. Stata reference run: [`stata/ch23.do`](stata/ch23.do).
#
# | Book's method | StatsPAI | Stata |
# |---|---|---|
# | Intention-to-treat effects on receipt and on the outcome (Neyman) | `sp.difference_in_means` | `ttest, by(Z) unequal` |
# | LATE = ITT_Y / ITT_W, with its delta-method variance | `sp.ivreg("Y ~ (W ~ Z)", robust="hc0")` | `ivregress 2sls Y (W = Z), vce(robust)` |
# | LATE with covariates | `sp.ivreg` with covariates | `ivregress 2sls` with covariates |
# | Shares of compliers, never-takers and always-takers under monotonicity | `sp.principal_strat(...).strata_proportions` | from the 2×2 table of `Z` and `W` |
#
# Matsuura's Bayesian principal-stratification model (chapter 25;
# [`model.stan`](original/Imbens_and_Rubin_2015/chap25/model/model.stan))
# reports `tau_late` −0.15 (95% interval −0.36, 0.00), `ITT_W` 0.10 and
# `ITT_Y` −0.01, which the moment-based numbers below can be set against.
#
# **Not covered.** The Bayesian model itself (posterior of the 24 stratum
# parameters): StatsPAI has no Bayesian principal-stratification model (⛔).
# The vitamin A supplementation data (Sommer and Zeger) of chapter 23 are not
# published.
#
# Original code for these chapters:
# [`chap25/`](original/Imbens_and_Rubin_2015/chap25/)
# ([sources and licence](original/README.md)).

# %%
import warnings

import statspai as sp

from ir_data import read
from irfit import est, scalars

warnings.filterwarnings("ignore")

flu = read("flu").rename(columns={"treatment.assigned": "Z", "treatment.received": "W",
                                  "outcome": "Y", "heart.disease": "heart"})
flu = flu[flu["female"] == 1].astype(float).reset_index(drop=True)
flu["age"] = (flu["age"] - 65) / 10
print(len(flu))
print(flu.groupby(["Z", "W"])["Y"].agg(["size", "mean"]))

# %% [markdown]
# ## Intention-to-treat effects

# %%
ex23_1_itt_w = est(sp.difference_in_means(flu, "W", "Z"))
ex23_2_itt_y = est(sp.difference_in_means(flu, "Y", "Z"))
print(ex23_1_itt_w, ex23_2_itt_y, sep="\n")

# %% [markdown]
# ## The local average treatment effect (compliers)
#
# Two-stage least squares with the assignment as the instrument for receipt
# is the ratio of the two ITT effects; heteroskedasticity-robust standard
# errors without a small-sample factor (HC0), which is what Stata's
# `ivregress, vce(robust)` reports.

# %%
ex23_3_late = sp.ivreg("Y ~ (W ~ Z)", flu, robust="hc0")
ex23_4_late_cov = sp.ivreg("Y ~ (W ~ Z) + age + copd + heart", flu, robust="hc0")
print(ex23_3_late.summary())
print(ex23_4_late_cov.summary())

# %% [markdown]
# ## Principal strata shares
#
# With monotonicity (no defiers): always-takers `P(W=1 | Z=0)`, never-takers
# `P(W=0 | Z=1)`, compliers the rest.

# %%
ps = sp.principal_strat(flu, y="Y", treat="Z", strata="W", method="monotonicity",
                        n_boot=20, seed=24)
sh = ps.strata_proportions
print(sh)
ex24_1_shares = scalars(complier=sh["complier"],
                        always=sh["always-taker / always-survivor"],
                        never=sh["never-taker / never-survivor"])

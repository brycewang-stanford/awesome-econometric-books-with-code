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
# # Chapter 10 — Partial Identification and Sensitivity Analysis
#
# Martin Huber, *Causal Analysis* (MIT Press, 2023), Chapter 10, R examples
# 49–51, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch10.do`](stata/ch10.do) is the author's Stata version
# of the examples (with example 49 computed by hand, the author has no Stata
# code for it); [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata reference |
# |---|---|---|
# | `ATEbounds(outcome ~ factor(treat))` (experiment) | `sp.attrition_bounds(..., method="manski")` | means by hand |
# | `leebounds(dat)` (leebounds) | `sp.lee_bounds(..., trimming="leebounds", se_method="analytic")` | `leebounds` |
# | `Match(..., replace = FALSE)`, `hlsens(...)` (Matching, rbounds) | `sp.psmatch2(..., replace=False)`, `sp.rosenbaum_bounds(..., estimates=True)` | `psmatch2, noreplacement`, `rbounds` |
#
# **How the numbers compare with the book's.**
# - Example 49: the bounds are compared; `ATEbounds`' Bonferroni confidence
#   intervals (`bonf.ci`) are not in StatsPAI (see the problem report).
# - Example 50: Lee bounds with `leebounds`' trimming of the observations
#   tied at the trimming quantile (`trimming="leebounds"`); Lee's
#   sample-quantile rule (`trimming="quantile"`) trims whole observations,
#   which moves the lower bound by 0.06.
# - Example 51: the book's R code matches on the ten covariates
#   (`Matching::Match`, inverse-variance metric, without replacement) and
#   computes Hodges–Lehmann bounds; the author's Stata code matches on a
#   probit score without replacement (`psmatch2`) and runs `rbounds` (the
#   Wilcoxon signed-rank bounds and the Hodges–Lehmann estimates). The
#   Stata version is compared; the R version is shown at the end, not
#   compared (Stata has no matching on covariates without replacement, and
#   `Match` breaks ties at random).
#
# Original code for this chapter: R
# [`causal_analysis_R_examples.R`](original/causal_analysis_R_examples.R#L479-L513),
# Stata [`causal_analysis_stata_code.do`](original/causal_analysis_stata_code.do#L493-L520)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from hca_data import read
from hcafit import Fit, est, nums

# %% [markdown]
# ## Example 49 — Worst-case bounds under sample selection
#
# Job Corps again: the effect of random assignment on earnings in year
# four, observed only for those employed in year four (`pworky4 > 0`).
# Without assumptions on who is employed, the missing earnings of each arm
# can lie anywhere in the observed range of earnings (Manski 1989; Horowitz
# and Manski 2000).

# %%
jc = read("JC")
dat = pd.DataFrame({"treat": jc["assignment"], "selection": (jc["pworky4"] > 0).astype(float)})
dat["outcome"] = jc["earny4"].where(dat["selection"] == 1)
wc = sp.attrition_bounds(dat, y="outcome", treatment="treat", observed="selection", method="manski")
ex10_49 = nums(lower=wc["lower_bound"], upper=wc["upper_bound"])
print(f"ATE in [{wc['lower_bound']:.2f}, {wc['upper_bound']:.2f}]")

# %% [markdown]
# ## Example 50 — Lee bounds
#
# If assignment can only raise employment (monotonicity), trimming the
# treated earnings by the excess share employed in the treatment arm, from
# the top and from the bottom, bounds the effect on the always-employed
# (Lee 2009).

# %%
lee = sp.lee_bounds(dat, y="outcome", treat="treat", selection="selection",
                    trimming="leebounds", se_method="analytic")
mi = lee.model_info
ex10_50 = Fit(pd.Series({"lower": mi["lower_bound"], "upper": mi["upper_bound"]}),
              pd.Series({"lower": mi["se_lower"], "upper": mi["se_upper"]}),
              nobs=len(dat))
print(f"bounds [{mi['lower_bound']:.3f}, {mi['upper_bound']:.3f}], "
      f"SEs {mi['se_lower']:.3f} and {mi['se_upper']:.3f}; trimming share {mi['trimming_fraction']:.4f}")

# %% [markdown]
# ## Example 51 — Rosenbaum bounds after matching
#
# The NSW training data (`lalonde`): pair matching on a probit propensity
# score without replacement, then the sensitivity of the signed-rank test
# and of the Hodges–Lehmann estimate to a hidden bias $\Gamma$ between 1
# and 2 in the odds of treatment within the matched pairs.

# %%
ll = read("lalonde")
X = ["age", "educ", "nodegr", "married", "black", "hisp", "re74", "re75", "u74", "u75"]
pm = sp.psmatch2(ll, treat="treat", covariates=X, outcome="re78", replace=False, ps_model="probit")
ex10_51_att = est(pm.att, pm.se)
print(f"ATT {pm.att:.2f} (SE {pm.se:.2f})")
md = pm.matched_data
pairs = md[(md["_treated"] == 1) & (md["_support"] == 1)]
gammas = [1, 1.25, 1.5, 1.75, 2]
rb = sp.rosenbaum_bounds(pairs["re78"].to_numpy(), pairs["_y"].to_numpy(), gamma_grid=gammas,
                         estimates=True)
tab = rb.detail.set_index("Gamma")
print(tab.round(4).to_string())
# rbounds' columns sig+, sig-, t-hat+, t-hat-, CI+, CI-
cols = {"sigp": "p_upper", "sigm": "p_lower", "thatp": "hl_lower", "thatm": "hl_upper",
        "cip": "ci_lower", "cim": "ci_upper"}
ex10_51 = nums(**{f"{k}_{int(round(100 * g))}": tab.loc[g, c] for g in gammas for k, c in cols.items()
                  if (k, g) != ("thatp", 1.5)})
# At Gamma = 1.5 the lower Hodges-Lehmann estimate is zero; rbounds finds it by
# a line search to 1e-6, so it is compared within that accuracy.
ex10_51_hl150 = float(tab.loc[1.5, "hl_lower"])

# %% [markdown]
# The book's R version: pair matching on the ten covariates without
# replacement, with `Match`'s inverse-variance metric (Euclidean distance
# between the standardized covariates), then the Hodges–Lehmann estimate
# under hidden bias (`hlsens`). Not compared.

# %%
llz = ll.copy()
llz[X] = (ll[X] - ll[X].mean()) / ll[X].std()
m51 = sp.match(llz, y="re78", treat="treat", covariates=X, method="nearest", distance="euclidean",
               replace=False, estimand="ATT")
print(f"ATT {m51.estimate:.2f} (SE {m51.se:.2f})")
md51 = m51.model_info["matched_data"]
pairs51 = md51[md51["_treated"] == 1]
hl51 = sp.rosenbaum_bounds(pairs51["re78"].to_numpy(), pairs51["_y"].to_numpy(), gamma_grid=gammas,
                           estimates=True)
print(hl51.detail.set_index("Gamma")[["hl_lower", "hl_upper", "ci_lower", "ci_upper"]].round(2).to_string())

# %% [markdown]
# ## Notes on the comparison

# %%
PARITY_MC = {"ex10_51_hl150": ("grid", 1e-6)}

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
# # Chapter 9 — Regression Discontinuity, Kink and Bunching Designs
#
# Martin Huber, *Causal Analysis* (MIT Press, 2023), Chapter 9, R examples
# 44–48, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch09.do`](stata/ch09.do) is the author's Stata version
# of the examples; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata reference |
# |---|---|---|
# | `rdrobust(y, x)`, `rdplot` (rdrobust) | `sp.rdrobust(...)`, `sp.rdplot(...)` | `rdrobust`, `rdplot` |
# | `DCdensity(runvar)` (rdd; McCrary 2008) | `sp.mccrary_test(...)`; `sp.rddensity(...)` | `rddensity` (the author's Stata code) |
# | `rdrobust(y, x, fuzzy = d)` | `sp.rdrobust(..., fuzzy=)` | `rdrobust, fuzzy()` |
# | `rdrobust(..., fuzzy = d, deriv = 1, p = 1)` (kink) | `sp.rdrobust(..., deriv=1, p=1)` | `rdrobust, fuzzy() deriv(1) p(1)` |
# | `bunchit(z, zstar, binwidth, ...)` (bunching) | `sp.bunching(...)` | — |
#
# **How the numbers compare with the book's.** Each `rdrobust` call is
# compared on its conventional and robust bias-corrected estimates and
# standard errors, the two bandwidths and the effective sample sizes. The
# density test of example 45 is compared with Stata's `rddensity`, which
# the author uses in place of R's `DCdensity`.
#
# **Not covered (shown without a Stata check).**
# - McCrary's (2008) test (`DCdensity`, example 45): `sp.mccrary_test` is
#   shown; Stata's `DCdensity.ado` is not on SSC.
# - Example 48, bunching: no Stata code; `sp.bunching` fits the
#   counterfactual polynomial to the binned counts without `bunchit`'s
#   integration constraint, so its excess mass is close to the book's, not
#   equal.
#
# Original code for this chapter: R
# [`causal_analysis_R_examples.R`](original/causal_analysis_R_examples.R#L436-L478),
# Stata [`causal_analysis_stata_code.do`](original/causal_analysis_stata_code.do#L459-L492)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import pandas as pd
import statspai as sp
from hca_data import read
from hcafit import nums


def rd_nums(r):
    """The numbers of an rdrobust fit, named as stata/ch09.do exports them."""
    mi = r.model_info
    return nums(tau_cl=mi["conventional"]["estimate"], se_cl=mi["conventional"]["se"],
                tau_bc=mi["robust"]["estimate"], se_rb=mi["robust"]["se"],
                h=mi["bandwidth_h"], b=mi["bandwidth_b"],
                N_h_l=mi["n_effective_left"], N_h_r=mi["n_effective_right"])


def show(r):
    print(r.detail.iloc[:, :3].round(4).to_string(index=False))
    print(f"bandwidths h = {r.model_info['bandwidth_h']:.4f}, b = {r.model_info['bandwidth_b']:.4f}; "
          f"effective N {r.model_info['n_effective_left']} | {r.model_info['n_effective_right']}")


# %% [markdown]
# ## Example 44 — Sharp RDD: incumbency in the US Senate
#
# The Democratic vote share in the next election (`vote`) against the
# Democratic margin of victory (`margin`, cutoff 0): local linear
# regressions on either side with the MSE-optimal bandwidth, robust
# bias-corrected inference (Calonico, Cattaneo and Titiunik 2014).

# %%
senate = read("rdrobust_RDsenate")
rd44 = sp.rdrobust(senate, y="vote", x="margin")
ex9_44 = rd_nums(rd44)
show(rd44)
sp.rdplot(senate, y="vote", x="margin", figsize=(7, 4))
plt.show()

# %% [markdown]
# ## Example 45 — Manipulation of the running variable
#
# The local polynomial density test of Cattaneo, Jansson and Ma (2020)
# (`rddensity`, the author's Stata code), and McCrary's (2008) binned test
# (`DCdensity`, the book's R code).

# %%
dens = sp.rddensity(senate.dropna(subset=["margin"]), x="margin")
ex9_45 = nums(T_q=dens.estimate, pv_q=dens.pvalue, h_l=dens.model_info["bandwidth_left"],
              h_r=dens.model_info["bandwidth_right"], N_h_l=dens.model_info["n_eff_left"],
              N_h_r=dens.model_info["n_eff_right"])
print(f"rddensity: T = {dens.estimate:.4f}, p = {dens.pvalue:.4f}")
mcc = sp.mccrary_test(senate.dropna(subset=["margin"]), x="margin")
print(f"McCrary: log difference in densities {mcc.estimate:.4f} (SE {mcc.se:.4f}), p = {mcc.pvalue:.4f}")

# %% [markdown]
# ## Example 46 — Fuzzy RDD: retirement and consumption
#
# Expenditure on non-durables (`cn`) and retirement (`retired`) against the
# years to eligibility for a pension (`elig_year`, cutoff 0), from Battistin
# et al. (2009) as packaged in `RDHonest` (`rcp`). The running variable
# takes few values (mass points), which both programs adjust for.

# %%
rcp = read("rcp")
rd46 = sp.rdrobust(rcp, y="cn", x="elig_year", fuzzy="retired")
ex9_46 = rd_nums(rd46)
show(rd46)

# %% [markdown]
# ## Example 47 — Fuzzy regression kink: grants and municipal personnel
#
# Swiss municipalities (`rkd` in `causalweight`): the kink in the
# equalization grants (`costequalgrants`) at the cutoff of the forcing
# variable, and total personnel (`pers_total`). The fuzzy RKD is the ratio
# of the changes in slope, local linear (`p = 1`, `deriv = 1`).

# %%
rkd = read("rkd")
rd47 = sp.rdrobust(rkd, y="pers_total", x="forcing", fuzzy="costequalgrants", deriv=1, p=1)
ex9_47 = rd_nums(rd47)
show(rd47)

# %% [markdown]
# ## Example 48 — Bunching at a kink
#
# Simulated incomes (`bunching_data$kink_vector`) with a kink at 10,000
# where the marginal tax rate rises from 0 to 0.2: bins of 50, 20 bins on
# each side, a ninth-order polynomial for the counterfactual density
# (`bunchit`'s default), the bin at the kink as the bunching region.

# %%
bunch = read("bunching_data")
b48 = sp.bunching(bunch, running_var="kink_vector", threshold=10000, bin_width=50, n_bins=20,
                  poly_order=9, bunch_region=(9975, 10025), dt=0.2, design="kink",
                  random_state=1)
print(f"normalized excess mass {b48.estimate:.3f} (bootstrap SE {b48.se:.3f}); "
      f"elasticity {b48.model_info['elasticity']:.4f}")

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
# # Chapter 10 — Simulation-assisted estimation (Train's mixed logit by MSL)
#
# Kenneth Train, *Discrete Choice Methods with Simulation* (2nd ed., 2009),
# Chapter 10, through Train's own Matlab code for mixed logit by maximum
# simulated likelihood (`mxlmsl.m`), re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch10.do`](stata/ch10.do).
#
# | Train (Matlab) | StatsPAI | Stata |
# |---|---|---|
# | `IDV` distribution 2 (lognormal, `exp(b + w z)`) | `random_dist={...: "lognormal"}` | `mixlogit ..., ln(3)` (the last three of `rand()`) |
# | `IDV` distribution 1 (normal) | `x_random` (normal by default) | `rand()` |
# | `IDF` (fixed coefficients) | `x_fixed` | the regressors of `mixlogit` |
# | `NDRAWS=100`, `DRAWTYPE=4` (MLHS) | `n_draws=100, halton_burn=15, halton_shift=False` (Halton) | `nrep(100) burn(15)` (Halton) |
# | person-level draws (panel) | `panel_id="person"` | `id(person)` |
# | inverse Hessian standard errors | `robust=False` | default (OIM) |
#
# The data are Train's stated-preference experiments: 100 people, each
# choosing among three vehicles in up to 15 situations (1,484 choice
# situations). As in `mxlmsl.m`, price enters as minus price in tens of
# thousands of dollars and operating cost as minus dollars per month, so
# that their lognormal coefficients are positive.
#
# **How these numbers compare with the book's run.** Train's
# `myrunKT.out` (log likelihood −1306.9376) uses 100 modified Latin
# hypercube draws per person, which no other program reproduces. StatsPAI
# and Stata here use the same 100 Halton draws per person (Stata
# `mixlogit`'s sequence), so they maximise the same simulated likelihood;
# their estimates differ from Train's by simulation error (the means are
# within half a standard error of his).
#
# **The sign of the standard deviations.** In the population the sign of
# `s` in `b + s z` does not matter, but with a fixed set of draws `b + s z`
# and `b − s z` give different simulated likelihoods. `sp.mixlogit` keeps
# every `s` positive. From its default start, Stata's `mixlogit` ends with
# a negative `s` for `electric` at a lower maximum (log likelihood
# −1306.6117 against −1306.3639; Train's own run also has negative `s`
# for price, range and hybrid). Restarted from its own estimates with the
# `s` made positive, `mixlogit` reaches StatsPAI's maximum, and that run is
# the reference. Both sides report `s` positive.
#
# **Not covered:** the hierarchical Bayes estimation of the same model in
# Chapter 12 (Train's `mxlhb.m`): StatsPAI has no hierarchical-Bayes mixed
# logit, and Stata's `bayes:` prefix does not support `mixlogit` or
# `cmmixlogit`. Train's `myrunKT.out` for it is in
# [`original/mxlhb/`](original/mxlhb/myrunKT.out).
#
# Original code for this chapter: [`mxlmsl/`](original/mxlmsl/)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
from dcm_data import read

veh = read("vehicle")
veh["neg_price"] = -veh["neg_price"] / 10000
veh["neg_opcost"] = -veh["neg_opcost"]
veh = veh.sort_values(["person", "situation"], kind="stable").reset_index(drop=True)
print(veh.shape, veh["person"].nunique(), veh["situation"].nunique())

# %% [markdown]
# ## Mixed logit: 3 lognormal, 2 normal and 2 fixed coefficients
#
# Price, operating cost and range have lognormal coefficients; the
# electric and hybrid dummies normal ones; the two performance dummies
# fixed ones. `mixlogit chosen high_perf med_hi_perf, rand(electric hybrid
# neg_price neg_opcost range) ln(3) group(situation) id(person) nrep(100)
# burn(15)`. The random terms are listed in the same order on both sides,
# because the order decides which Halton prime each coefficient gets.

# %%
ex10_1 = sp.mixlogit(
    veh, y="chosen", chid="situation", panel_id="person",
    x_fixed=["high_perf", "med_hi_perf"],
    x_random=["electric", "hybrid", "neg_price", "neg_opcost", "range"],
    random_dist={"neg_price": "lognormal", "neg_opcost": "lognormal", "range": "lognormal"},
    n_draws=100, halton_burn=15, halton_shift=False, robust=False,
)
print(ex10_1.params, ex10_1.std_errors, sep="\n")
ex10_1_ll = ex10_1.model_info["log_likelihood"]
print(ex10_1_ll)

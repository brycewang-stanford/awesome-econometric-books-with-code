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
# # Chapter 7 — Instrumental Variables
#
# Scott Cunningham, *Causal Inference: The Remix* (2026;
# [online](https://mixtape.scunning.com/07-Instrumental_Variables.html)),
# Chapter 7, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch07.do`](stata/ch07.do) runs the book's Stata code;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (Stata) | StatsPAI | Stata reference |
# |---|---|---|
# | `regress y x, robust` | `sp.regress("y ~ x", robust="hc1")` | same |
# | `ivregress 2sls y (x = z), robust` | `sp.iv("y ~ (x ~ z)", robust="hc1", small=False)` | same |
# | `weakivtest` (Montiel Olea–Pflueger effective F) | `sp.effective_f_test(...)` | `weakivtest` |
# | `twostepweakiv 2sls ..., robust` (Anderson–Rubin set) | `sp.anderson_rubin_test(...)["ar_ci"]` | `twostepweakiv` |
# | `jive y (x = z) w, robust` | `sp.jive(..., robust="robust")` | `jive` (st0108) |
#
# **How the numbers compare with the book's.** `twostepweakiv` inverts the
# Anderson–Rubin test on a grid of 100 points and reports the outermost grid
# points inside the set; `sp.anderson_rubin_test` locates the end points
# much more finely. The end points are therefore compared within three of
# Stata's grid steps (🎲), not to 1e-4. The book's two-step tests (K, LC) of
# `twostepweakiv` are not covered: StatsPAI has the K test
# (`sp.weakrobust`) but not Andrews' (2018) two-step size control.
#
# Original code for this chapter:
# [`07-Instrumental_Variables.do`](original/07-Instrumental_Variables.do)
# and [`.R`](original/07-Instrumental_Variables.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from rmx_data import read
from rmxfit import nums

# twostepweakiv's grid: 100 points; the step is (hi - lo) / 99 of the grid it prints
GRID = {"card": (-0.068045, 0.44417), "fulton": (-5.34362, 3.10478)}
PARITY_MC = {}

# %% [markdown]
# ## 7.3 — The Wald estimator and two-stage least squares (`wald_2sls.do`)
#
# Card (1995): growing up near a four-year college as an instrument for
# schooling. With one binary instrument and no controls, four computations
# give the same number: the ratio of two covariances, the ratio of the
# reduced form to the first stage, OLS on the first-stage fitted values, and
# `ivregress`.

# %%
card = read("card.dta")
cov_yz = (card["lwage"] * card["nearc4"]).mean() - card["lwage"].mean() * card["nearc4"].mean()
cov_sz = (card["educ"] * card["nearc4"]).mean() - card["educ"].mean() * card["nearc4"].mean()
sec7_3_rf = sp.regress("lwage ~ nearc4", data=card, robust="hc1")
sec7_3_fs = sp.regress("educ ~ nearc4", data=card, robust="hc1")
card["shat"] = sec7_3_fs.fitted_values()
sec7_3_second = sp.regress("lwage ~ shat", data=card, robust="hc1")
sec7_3_2sls = sp.iv("lwage ~ (educ ~ nearc4)", data=card, robust="hc1", small=False)
sec7_3_wald = nums(wald_iv1=cov_yz / cov_sz,
                   wald_iv2=sec7_3_rf.params["nearc4"] / sec7_3_fs.params["nearc4"],
                   wald_2sls1=sec7_3_second.params["shat"],
                   wald_2sls2=sec7_3_2sls.params["educ"])
print(sec7_3_wald.params)
print(f"2SLS standard error: {sec7_3_2sls.std_errors['educ']:.4f}; "
      f"second stage by hand (wrong): {sec7_3_second.std_errors['shat']:.4f}")

# %% [markdown]
# The point estimates agree; the standard error of the hand-made second stage
# does not, because it uses residuals built from the fitted schooling, not
# from actual schooling.
#
# ## 7.6 — College in the county: is the instrument weak? (`weakiv.do`)
#
# The Montiel Olea–Pflueger effective F, robust to heteroskedasticity, with
# its critical value for a worst-case bias of 10% of OLS; then the
# Anderson–Rubin confidence set, which is valid however weak the instrument.

# %%
eff = sp.effective_f_test(card, endog="educ", instruments=["nearc4"], vcov="HC1")
sec7_6_weakiv = nums(F_eff=eff["F_eff"], c_10=eff["critical_values"]["simplified"][0.1])
ar = sp.anderson_rubin_test(card, y="lwage", endog="educ", instruments=["nearc4"],
                            vcov="HC0", ar_vcov="HC0")
sec7_6_ar_lo, sec7_6_ar_hi = ar["ar_ci"]
step = (GRID["card"][1] - GRID["card"][0]) / 99
PARITY_MC.update({"sec7_6_ar_lo": ("grid", step), "sec7_6_ar_hi": ("grid", step)})
print(f"effective F {eff['F_eff']:.3f} (10% critical value {sec7_6_weakiv.params['c_10']:.3f}); "
      f"AR 95% set [{sec7_6_ar_lo:.4f}, {sec7_6_ar_hi:.4f}]")

# %% [markdown]
# ## 7.7 — Judge fixed effects: pretrial detention and guilty pleas (`judge_fe.do`)
#
# Cases are assigned to bail judges at random, and judges differ in how often
# they detain. Judge dummies instrument detention (`jail3`), with minimum and
# maximum sets of controls: OLS, 2SLS and the jackknife IV estimator (JIVE).
#
# The six court-period dummies `t1`–`t6` sum to one, so one is collinear with
# the constant, and one judge dummy is collinear as well. Stata's `regress`
# drops `t1`; StatsPAI drops the last collinear column in the formula, so `t1`
# is listed last. `ivregress` and `jive` drop `t6` and `judge_pre_8`, and so
# do `sp.iv` and `sp.jive` (listed in `model_info["omitted"]`).

# %%
judge = read("judge_fe.dta")
judge_pre = [f"judge_pre_{i}" for i in range(1, 9)]
demo = ["black", "age", "male", "white"]
off = ["fel", "mis", "sum", "F1", "F2", "F3", "F", "M1", "M2", "M3", "M"]
prior = ["priorCases", "priorWI5", "prior_felChar", "prior_guilt", "onePrior", "threePriors"]
control2 = ["day", "day2", "day3", "bailDate", "t1", "t2", "t3", "t4", "t5", "t6"]
case = ["possess", "robbery", "DUI1st", "drugSell", "aggAss"]
x_min, x_max = control2, case + demo + prior + off + control2


def plus(xs):
    return " + ".join(xs)


def last(xs, *names):
    return [x for x in xs if x not in names] + list(names)


sec7_7_ols_min = sp.regress(f"guilt ~ jail3 + {plus(last(x_min, 't1'))}", data=judge, robust="hc1")
sec7_7_ols_max = sp.regress(f"guilt ~ jail3 + {plus(last(x_max, 't1'))}", data=judge, robust="hc1")
sec7_7_2sls_min = sp.iv(f"guilt ~ {plus(x_min)} + (jail3 ~ {plus(judge_pre)})", data=judge,
                        robust="hc1", small=False)
sec7_7_2sls_max = sp.iv(f"guilt ~ {plus(x_max)} + (jail3 ~ {plus(judge_pre)})", data=judge,
                        robust="hc1", small=False)
sec7_7_jive_min = sp.jive(judge, y="guilt", x_endog=["jail3"], x_exog=x_min, z=judge_pre,
                          robust="robust")
sec7_7_jive_max = sp.jive(judge, y="guilt", x_endog=["jail3"], x_exog=x_max, z=judge_pre,
                          robust="robust")
print(sp.regtable(sec7_7_ols_min, sec7_7_ols_max, sec7_7_2sls_min, sec7_7_2sls_max,
                  sec7_7_jive_min, sec7_7_jive_max, keep=["jail3"],
                  model_labels=["OLS", "OLS", "2SLS", "2SLS", "JIVE", "JIVE"]))

# %% [markdown]
# ## 7.7 — The elasticity of demand: Fulton fish market (`fish.do`)
#
# Graddy's data on whiting sold at the Fulton fish market: log quantity on
# log price with day-of-week dummies. Stormy weather at sea shifts supply,
# not demand, and instruments the price.

# %%
fish = read("Fulton.dta")
days = "Mon + Tue + Wed + Thu"
sec7_7_fish_ols = sp.regress(f"q ~ p + {days}", data=fish, robust="hc1")
sec7_7_fish_2sls = sp.iv(f"q ~ {days} + (p ~ Stormy)", data=fish, robust="hc1", small=False)
eff_f = sp.effective_f_test(fish, endog="p", instruments=["Stormy"], exog=["Mon", "Tue", "Wed", "Thu"],
                            vcov="HC1")
sec7_7_fish_weakiv = nums(F_eff=eff_f["F_eff"], c_10=eff_f["critical_values"]["simplified"][0.1])
ar_f = sp.anderson_rubin_test(fish, y="q", endog="p", instruments=["Stormy"],
                              exog=["Mon", "Tue", "Wed", "Thu"], vcov="HC0", ar_vcov="HC0")
sec7_7_fish_ar_lo, sec7_7_fish_ar_hi = ar_f["ar_ci"]
step = (GRID["fulton"][1] - GRID["fulton"][0]) / 99
PARITY_MC.update({"sec7_7_fish_ar_lo": ("grid", step), "sec7_7_fish_ar_hi": ("grid", step)})
print(sp.regtable(sec7_7_fish_ols, sec7_7_fish_2sls, keep=["p"], model_labels=["OLS", "2SLS"]))
print(f"effective F {eff_f['F_eff']:.3f}; AR 95% set [{sec7_7_fish_ar_lo:.3f}, {sec7_7_fish_ar_hi:.3f}]")

# %%
PARITY_NOTES = {
    "sec7_7_ols_min": "t1 listed last so StatsPAI drops the same collinear dummy as Stata",
    "sec7_7_ols_max": "t1 listed last so StatsPAI drops the same collinear dummy as Stata",
    "sec7_6_ar_lo": "Stata's twostepweakiv reports the outermost of 100 grid points inside the AR set",
    "sec7_6_ar_hi": "Stata's twostepweakiv reports the outermost of 100 grid points inside the AR set",
    "sec7_7_fish_ar_lo": "Stata's twostepweakiv reports the outermost of 100 grid points inside the AR set",
    "sec7_7_fish_ar_hi": "Stata's twostepweakiv reports the outermost of 100 grid points inside the AR set",
}

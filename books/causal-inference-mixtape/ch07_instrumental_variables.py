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
# Scott Cunningham, *Causal Inference: The Mixtape* (2021), Chapter 7, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch07.do`](stata/ch07.do) runs the book's Stata code;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Original code for this chapter: [`bail.do`](original/Do/bail.do),
# [`card.do`](original/Do/card.do) and
# [`judge_fe.do`](original/Do/judge_fe.do)
# ([sources and licence](original/README.md)). The R and Python versions have
# the same names in [`R/`](original/R/) and [`python/`](original/python/).

# %%
import numpy as np
import statspai as sp
from mixtape_data import read_data

# %% [markdown]
# ## 7.1 — Card (1995): college proximity as an instrument for schooling
#
# Stata (`card.do`):
# ```stata
# reg lwage educ exper black south married smsa
# ivregress 2sls lwage (educ=nearc4) exper black south married smsa, first
# reg educ nearc4 exper black south married smsa
# test nearc4
# ```

# %%
card = read_data("card.dta")
controls = "exper + black + south + married + smsa"

ex7_1_ols = sp.regress(f"lwage ~ educ + {controls}", data=card)
# small=False: ivregress's default large-sample variance (divisor N, z tests)
ex7_1_2sls = sp.iv(f"lwage ~ {controls} + (educ ~ nearc4)", data=card, small=False)
ex7_1_first = sp.regress(f"educ ~ nearc4 + {controls}", data=card)
ex7_1_first_f = sp.test(ex7_1_first, "nearc4 = 0")
print(sp.regtable(ex7_1_ols, ex7_1_2sls, ex7_1_first, model_labels=["OLS", "2SLS", "First stage"]))
print(f"first-stage F on nearc4: {ex7_1_first_f['statistic']:.2f}")

# %% [markdown]
# The 2SLS return to a year of schooling (12.4%) is almost twice the OLS one
# (7.1%). With one instrument and a first-stage F around 16, the instrument is
# not weak by the usual rule of thumb; `sp.estat(..., "firststage")` reports
# the full first-stage diagnostics.

# %%
print(sp.estat(ex7_1_2sls, "firststage", print_results=False))

# %% [markdown]
# ## 7.2 — Judge fixed effects: pretrial detention and guilty pleas
#
# Cases are assigned to bail judges at random, and judges differ in how often
# they detain. Judge dummies are then instruments for detention (`jail3`).
#
# Stata (`judge_fe.do`, `bail.do`):
# ```stata
# reg guilt jail3 $control2, robust
# reg guilt jail3 possess robbery DUI1st drugSell aggAss $demo $prior $off $control2, robust
# ivregress 2sls guilt (jail3= $judge_pre) $control2, robust
# ivregress 2sls guilt (jail3= $judge_pre) possess ... $control2, robust
# jive guilt (jail3= $judge_pre) $control2, robust
# jive guilt (jail3= $judge_pre) possess ... $control2, robust
# ```

# %%
judge = read_data("judge_fe.dta")
judge_pre = [f"judge_pre_{i}" for i in range(1, 9)]
demo = ["black", "age", "male", "white"]
off = ["fel", "mis", "sum", "F1", "F2", "F3", "F", "M1", "M2", "M3", "M"]
prior = ["priorCases", "priorWI5", "prior_felChar", "prior_guilt", "onePrior", "threePriors"]
control2 = ["day", "day2", "day3", "bailDate", "t1", "t2", "t3", "t4", "t5", "t6"]
case = ["possess", "robbery", "DUI1st", "drugSell", "aggAss"]
x_min = control2
x_max = case + demo + prior + off + control2


def plus(xs):
    return " + ".join(xs)


# %% [markdown]
# The six court-period dummies `t1`–`t6` sum to one, so one of them is
# collinear with the constant, and one judge dummy is collinear as well. Both
# programs drop a collinear regressor, but not always the same one: Stata's
# `regress` drops `t1` (and `judge_pre_2` in the first stage), while StatsPAI
# drops the last collinear column in the formula. Listing those dummies last
# makes StatsPAI drop the same ones, which leaves every estimate unchanged and
# lines the coefficients up with Stata's.

# %%
def last(xs, *names):
    return [x for x in xs if x not in names] + list(names)


ex7_2_ols_min = sp.regress(f"guilt ~ jail3 + {plus(last(x_min, 't1'))}", data=judge, robust="hc1")
ex7_2_ols_max = sp.regress(f"guilt ~ jail3 + {plus(last(x_max, 't1'))}", data=judge, robust="hc1")

ex7_2_first_min = sp.regress(f"jail3 ~ {plus(last(judge_pre + x_min, 'judge_pre_2', 't1'))}",
                             data=judge, robust="hc1")
# Stata's -test- silently skips the restriction on an omitted dummy; sp.test
# refuses it, so the test names the identified ones.
identified = [z for z in judge_pre if np.isfinite(ex7_2_first_min.params.get(z, np.nan))]
ex7_2_first_min_f = sp.test(ex7_2_first_min, [f"{z} = 0" for z in identified])

# ivregress drops t6 and judge_pre_8, the last collinear columns, as StatsPAI does.
ex7_2_2sls_min = sp.iv(f"guilt ~ {plus(x_min)} + (jail3 ~ {plus(judge_pre)})", data=judge,
                       robust="hc1", small=False)
ex7_2_2sls_max = sp.iv(f"guilt ~ {plus(x_max)} + (jail3 ~ {plus(judge_pre)})", data=judge,
                       robust="hc1", small=False)

# %% [markdown]
# `sp.jive` does not drop collinear regressors. Given the full lists it returns
# a JIVE estimate that differs from Stata's (0.160 instead of 0.162 with the
# minimum controls) and meaningless coefficients on the collinear dummies, with
# no warning. Dropping the two collinear columns that `jive` itself drops
# (`t6` and `judge_pre_8`) reproduces Stata's UJIVE1 exactly.

# %%
jive_naive = sp.jive(judge, y="guilt", x_endog=["jail3"], x_exog=x_min, z=judge_pre, robust="hc1")
print(f"sp.jive on the full lists: {jive_naive.params['jail3']:.4f} (Stata: 0.1624)")

z_ok = [z for z in judge_pre if z != "judge_pre_8"]
ex7_2_jive_min = sp.jive(judge, y="guilt", x_endog=["jail3"], x_exog=[x for x in x_min if x != "t6"],
                         z=z_ok, robust="hc1")
ex7_2_jive_max = sp.jive(judge, y="guilt", x_endog=["jail3"], x_exog=[x for x in x_max if x != "t6"],
                         z=z_ok, robust="hc1")

print(sp.regtable(ex7_2_ols_min, ex7_2_ols_max, ex7_2_2sls_min, ex7_2_2sls_max,
                  ex7_2_jive_min, ex7_2_jive_max, keep=["jail3"],
                  model_labels=["OLS", "OLS", "2SLS", "2SLS", "JIVE", "JIVE"]))
print(f"first-stage F on the judge dummies (minimum controls): {ex7_2_first_min_f['statistic']:.2f}")

# %% [markdown]
# Detention raises the probability of a guilty plea; with eight instruments the
# jackknife (JIVE) estimator removes the finite-sample bias of 2SLS towards OLS.

# %%
PARITY_NOTES = {
    "ex7_2_jive_min": "t6 and judge_pre_8 dropped by hand: sp.jive keeps collinear columns "
                      "(full lists give 0.1599 vs Stata 0.1624)",
    "ex7_2_jive_max": "t6 and judge_pre_8 dropped by hand (sp.jive keeps collinear columns)",
    "ex7_2_ols_min": "t1 listed last so StatsPAI drops the same collinear dummy as Stata",
    "ex7_2_ols_max": "t1 listed last so StatsPAI drops the same collinear dummy as Stata",
    "ex7_2_first_min": "judge_pre_2 and t1 listed last (Stata's choice of collinear dummies)",
}

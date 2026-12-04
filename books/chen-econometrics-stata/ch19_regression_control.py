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
# # Chapter 19 — Regression control method
#
# 陈强《计量经济学及Stata应用》(2nd ed., 2023), Chapter 19 (回归控制法): the
# effect of Hong Kong's political (1997q3) and economic (2004q1) integration
# with mainland China on its quarterly GDP growth, after Hsiao, Ching and Wan
# (2012), with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch19.do`](stata/ch19.do).
#
# Stata's `rcm` (Yan and Chen) is `sp.synth(..., method="rcm")`: the treated
# unit's outcome is regressed on the control units' outcomes over the
# pre-treatment quarters, the controls chosen by best subset and the corrected
# AIC, and the fitted equation predicts the counterfactual afterwards.
# `time` is a Stata quarterly date (1993q1 = 132).
#
# Original code for this chapter: [`Chapter_19.do`](original/Chapter_19.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cq_data import read_data
from cqfit import Fit, scalars

growth = read_data("growth")
names = {1: "Australia", 2: "Austria", 3: "Canada", 4: "China", 5: "Denmark", 6: "Finland",
         7: "France", 8: "Germany", 9: "HongKong", 10: "Indonesia", 11: "Italy", 12: "Japan",
         13: "Korea", 14: "Malaysia", 15: "Mexico", 16: "Netherlands", 17: "NewZealand",
         18: "Norway", 19: "Philippines", 20: "Singapore", 21: "Switzerland", 22: "Taiwan",
         23: "Thailand", 24: "UnitedKingdom", 25: "UnitedStates"}


def coefs(res) -> Fit:
    """The pre-treatment regression of an rcm fit (controls in the order of the
    donor pool, then the constant), N = number of periods used, as Stata's e(N)."""
    c = res.model_info["coefficients"]
    c = c.rename(index=lambda u: u if u == "_cons" else f"gdp·{names[int(float(u))]}")
    order = [u for u in c.index if u != "_cons"] + ["_cons"]
    return Fit(c.loc[order, "coef"], c.loc[order, "se"], res.n_obs)


def stats(res) -> Fit:
    mi = res.model_info
    k = len(mi["selected"])
    return scalars(att=res.estimate, r2=mi["pre_r2"], rmse=mi["pre_rmse"],
                   aicc=mi["selection_table"].loc[k, "aicc"], K=k)


def path(res) -> Fit:
    """Predicted outcome and effect in every post-treatment quarter."""
    post = res.detail[res.detail["post"]].reset_index(drop=True)
    vals = {}
    for t, r in post.iterrows():
        vals[f"pred{t + 1}"], vals[f"eff{t + 1}"] = r["predicted"], r["effect"]
    return scalars(**vals)


# %% [markdown]
# ## 19.2 — Political integration (1997q3)
#
# ```stata
# xtset region time
# display tq(1997q3)          // 150
# display tq(2003q4)          // 175
# rcm gdp, trunit(9) trperiod(150) counit(4 10 12 13 14 19 20 22 23 25) postperiod(150/175)
# ```
# The donor pool is the ten Asian economies and the United States.

# %%
pol = sp.synth(growth, outcome="gdp", unit="region", time="time", treated_unit=9,
               treatment_time=150, method="rcm", donors=[4, 10, 12, 13, 14, 19, 20, 22, 23, 25],
               post_periods=list(range(150, 176)), placebo=False)
sec19_2_reg = coefs(pol)
sec19_2_fit = stats(pol)
sec19_2_pred = path(pol)
sec19_2_aicc = scalars(**{f"aicc{k}": v for k, v in pol.model_info["selection_table"]["aicc"].items()})
print(pol.model_info["selection_table"].round(4))
print(sec19_2_reg.params.round(4))
print(f"ATT 1997q3-2003q4: {pol.estimate:.4f}")

# %% [markdown]
# ## 19.3 — Economic integration (CEPA, 2004q1) and placebo tests
#
# ```stata
# display tq(2002q1)          // 168
# rcm gdp, trunit(9) trperiod(176) placebo(unit cut(2) period(168))
# ```
# All 24 other economies are candidate controls. `placebo(unit cut(2))`
# treats each control in turn as if it had been treated (in-space placebo)
# and computes the period-by-period p-values without the pretend units
# whose pre-treatment MSPE is more than twice Hong Kong's; `period(168)`
# pretends the treatment began in 2002q1 (in-time placebo).

# %%
eco = sp.synth(growth, outcome="gdp", unit="region", time="time", treated_unit=9,
               treatment_time=176, method="rcm", placebo=True, placebo_cutoff=2, placebo_time=168)
mi = eco.model_info
sec19_3_reg = coefs(eco)
sec19_3_fit = stats(eco)
sec19_3_pred = path(eco)
tab = mi["placebo_table"]
sec19_3_mspe = scalars(**{f"{k}{j}": v for j, (_, r) in enumerate(tab.iterrows(), start=1)
                          for k, v in (("pre", r.pre_mspe), ("post", r.post_mspe), ("ratio", r.ratio),
                                       ("rel", r.pre_mspe_relative))})
sec19_3_pvalue = scalars(all=eco.pvalue, cut2=mi["placebo_pvalue_cutoff"])
post = eco.detail[eco.detail["post"]].reset_index(drop=True)
sec19_3_pointwise = scalars(**{f"{k}{t + 1}": r[c] for t, r in post.iterrows()
                               for k, c in (("two", "p_two_sided"), ("right", "p_right"),
                                            ("left", "p_left"))})
sec19_3_placebo_time = scalars(**{f"eff{t + 1}": e for t, e in enumerate(mi["placebo_time"]["effect"])})
print(sec19_3_reg.params.round(4))
print(tab.rename(index=lambda u: names[int(u)]).round(5))
print(f"ATT 2004q1-2008q1: {eco.estimate:.4f}; placebo p-value {eco.pvalue:.2f}, "
      f"{mi['placebo_pvalue_cutoff']:.2f} without units with pre MSPE > 2x Hong Kong's "
      f"({[names[int(u)] for u in mi['placebo_excluded']]})")
print(post[["time", "effect", "p_two_sided", "p_right", "p_left"]].round(4))
print("In-time placebo (2002q1):", mi["placebo_time"]["effect"].round(4).tolist())

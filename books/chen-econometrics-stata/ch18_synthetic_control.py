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
# # Chapter 18 — Synthetic control method
#
# 陈强《计量经济学及Stata应用》(2nd ed., 2023), Chapter 18 (合成控制法):
# California's tobacco control programme (Proposition 99, 1989) and
# cigarette sales, after Abadie, Diamond and Hainmueller (2010), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch18.do`](stata/ch18.do).
#
# `synth y x1 x2 y(1988) ..., trunit(3) trperiod(1989) xperiod(1980(1)1988) nested`
# is `sp.synth(..., special_predictors=[...], v_method="nested")`; each
# predictor is a `(variable, period, "mean")` triple, and a predictor without
# a period is averaged over `xperiod()`. `synth2` (Yan and Chen) adds the
# placebo tests and the leave-one-out check: `placebo=True,
# placebo_cutoff=c`, `placebo_time=t` and `loo=True`.
#
# **The search for V.** `nested` looks for the predictor weights V whose donor
# weights W(V) fit the pre-treatment outcomes best. That loss has many local
# minima. **The book's command** (`nested sigf(6)`) stops at one with a pre-1989
# RMSPE of 1.7963 and an average effect of −18.60 packs (Utah .345, Nevada .241,
# Montana .191, Colorado .152, Connecticut .060, Idaho .009). The default
# search of `sp.synth` is of the same kind and stops at 1.7562, −18.95 packs.
# **The global minimum** is 1.7540, −18.98 packs (Utah .335, Nevada .236,
# Montana .202, Colorado .160, Connecticut .068). `v_search="global"` looks for
# it, and this chapter uses it, because only the minimum can be compared between
# programs.
#
# * Main fit: Stata finds the same minimum with `synth`'s own solver, many
#   random starting points and no rounding of W
#   ([`stata/ch18.do`](stata/ch18.do), [`synthv.ado`](stata/synthv.ado)).
# * Placebo states, leave-one-out and the predictors up to 1984: R's `MSCMT`
#   (Becker and Klößner 2018), a global optimizer ([`r/ch18.R`](r/ch18.R)).
# * The book's commands as they are, with their results:
#   [`stata/ch18_original.do`](stata/ch18_original.do),
#   [`ch18_original.csv`](parity/stata_results/ch18_original.csv).
#
# Original code for this chapter: [`Chapter_18.do`](original/Chapter_18.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cq_data import read_data
from cqfit import scalars

smoking = read_data("synth_smoking")
wide = smoking.pivot(index="year", columns="state", values="cigsale")


def predictors(xperiod, lags):
    p = [(v, xperiod, "mean") for v in ("lnincome", "age15to24", "retprice", "beer")]
    return p + [("cigsale", y, "mean") for y in lags]


args = dict(outcome="cigsale", unit="state", time="year", treated_unit=3, v_method="nested")
glob = dict(args, v_search="global")

# %% [markdown]
# ## 18.x — Synthetic California
#
# ```stata
# sysuse synth_smoking, clear
# xtset state year
# synth cigsale lnincome age15to24 retprice beer cigsale(1988) cigsale(1980) cigsale(1975), ///
#     trunit(3) trperiod(1989) xperiod(1980(1)1988) figure nested sigf(6)
# sum cigsale if state==3 & year<1989
# ```
# Beer consumption is missing before 1984, so its predictor is the 1984–1988
# mean, as in Stata. V is normalized to sum to one, as in `e(V_matrix)`. Many V
# give the same donor weights, so V itself is not unique.

# %%
fit = sp.synth(smoking, treatment_time=1989, special_predictors=predictors(slice(1980, 1988),
               (1988, 1980, 1975)), placebo=False, **glob)
mi = fit.model_info
w = mi["weights"].set_index("unit")["weight"]
sec18_1_rmspe = float(mi["pre_treatment_rmse"])
donors = sorted(set(smoking.state) - {3})          # model_info["weights"] lists the positive ones
sec18_1_w = scalars(**{f"w{int(u)}": w.get(u, 0.0) for u in donors})
v = mi["v_weights"]["v_weight"].to_numpy(float)
sec18_1_v = scalars(**{f"v{j}": x for j, x in enumerate(v / v.sum(), start=1)})
sec18_1_bal = scalars(**{f"synth{j}": x for j, x in enumerate(mi["predictor_balance"]["synthetic"], start=1)})
gaps = mi["gap_table"].set_index("time")["gap"]
sec18_1_gap = scalars(**{f"g{int(t)}": g for t, g in gaps.items()})
s = sp.sumstats(smoking[(smoking.state == 3) & (smoking.year < 1989)], vars=["cigsale"], output="numeric",
                stats=["n", "mean", "sd", "min", "max"]).loc["cigsale"]
sec18_1_sum = scalars(mean=s["Mean"], sd=s["Std. Dev."], min=s["Min"], max=s["Max"], N=s["N"])
print(w[w > 1e-4].sort_values(ascending=False).round(3))
print(mi["predictor_balance"].round(4))
print(f"pre-1989 RMSPE {sec18_1_rmspe:.4f}; average effect 1989-2000 {fit.estimate:.2f} packs")

# %% [markdown]
# The result of the book's command beside the default search of `sp.synth`, a
# local one like Stata's, and the global minimum. The default search stops near
# the global minimum rather than at the book's point.

# %%
local_fit = sp.synth(smoking, treatment_time=1989, special_predictors=predictors(slice(1980, 1988),
                     (1988, 1980, 1975)), placebo=False, **args)
w_local = local_fit.model_info["weights"].set_index("unit")["weight"]
print(pd.DataFrame({"book (Stata)": {34: .345, 21: .241, 19: .191, 4: .152, 5: .060, 8: .009},
                    "default search": w_local, "global minimum": w}).fillna(0).round(3))
print(f"pre-1989 RMSPE 1.7963, {local_fit.model_info['pre_treatment_rmse']:.4f}, {sec18_1_rmspe:.4f}; "
      f"average effect -18.60, {local_fit.estimate:.2f}, {fit.estimate:.2f}")

# %% [markdown]
# ## 18.x — `synth2`: in-space placebo test and leave-one-out
#
# ```stata
# synth2 cigsale lnincome age15to24 retprice beer cigsale(1988) cigsale(1980) cigsale(1975), ///
#     trunit(3) trperiod(1989) xperiod(1980(1)1988) nested sigf(6) placebo(unit cut(2)) loo
# ```
# Every control state is treated in turn as if it had passed Proposition 99;
# the p-value of each year's effect is the share of states (California
# included) with an effect at least as extreme, leaving out states whose
# pre-1989 MSPE exceeds twice California's. `loo` drops each donor with a
# positive weight in turn and reports the range of the effects.

# %%
s2 = sp.synth(smoking, treatment_time=1989, special_predictors=predictors(slice(1980, 1988),
              (1988, 1980, 1975)), placebo=True, placebo_cutoff=2, loo=True, **glob)
mi2 = s2.model_info
sec18_2_fit = scalars(att=s2.estimate, rmse=mi2["pre_treatment_rmse"], r2=mi2["pre_r2"])
tab = mi2["placebo_table"]
sec18_2_mspe = scalars(**{f"r{i}c{j}": r[c] for i, (_, r) in enumerate(tab.iterrows(), start=1)
                          for j, c in enumerate(("pre_mspe", "post_mspe", "ratio", "pre_mspe_relative"),
                                                start=1)})
eff = mi2["placebo_effects"]
sec18_2_pval = scalars(**{f"r{i}c{j}": r[c] for i, (_, r) in enumerate(eff.iterrows(), start=1)
                          for j, c in enumerate(("effect", "p_two_sided", "p_right", "p_left"), start=1)})
loo = mi2["loo"][mi2["loo"]["post"]].reset_index(drop=True)
sec18_2_loo = scalars(**{f"{k}{i + 1}": r[c] for i, r in loo.iterrows()
                         for k, c in (("min", "effect_min"), ("max", "effect_max"))})
print(eff.round(3))
print(f"placebo p-value {s2.pvalue:.3f}, {mi2['placebo_pvalue_cutoff']:.3f} without "
      f"{len(mi2['placebo_excluded'])} states with pre MSPE > 2x California's")

# %% [markdown]
# ## 18.x — `synth2`: in-time placebo test
#
# ```stata
# synth2 cigsale lnincome age15to24 retprice beer cigsale(1980) cigsale(1975), trunit(3) ///
#     trperiod(1989) xperiod(1980(1)1984) nested sigf(6) placebo(period(1985))
# ```
# The predictors now use data up to 1984 only, so that the fit can be
# repeated as if the programme had started in 1985: a sizeable "effect"
# before 1989 would discredit the design. For the placebo effect the reference is
# the book's command, whose search has one clear optimum here. `synth` builds
# the synthetic outcome from the donor weights rounded to three decimals, so for
# the comparison the placebo effect is computed from rounded weights too (it
# moves by 0.01 packs).

# %%
s3 = sp.synth(smoking, treatment_time=1989, special_predictors=predictors(slice(1980, 1984), (1980, 1975)),
              placebo=False, placebo_time=1985, **glob)
mi3 = s3.model_info
sec18_3_fit = scalars(att=s3.estimate, rmse=mi3["pre_treatment_rmse"], r2=mi3["pre_r2"])
w3 = mi3["weights"].set_index("unit")["weight"]
w3 = w3[w3 >= 0.0005].sort_values(ascending=False)
sec18_3_w = scalars(**{f"w{int(u)}": x for u, x in w3.items()})
fake = sp.synth(smoking, treatment_time=1985, special_predictors=predictors(slice(1980, 1984), (1980, 1975)),
                placebo=False, **args)
w85 = fake.model_info["weights"].set_index("unit")["weight"].round(3)
eff85 = (wide[3] - wide[w85.index].mul(w85, axis=1).sum(axis=1)).loc[1985:]
sec18_3_placebo_time = scalars(**{f"eff{i + 1}": e for i, e in enumerate(eff85)})
print(w3)
print(mi3["placebo_time"].round(3))

# %% [markdown]
# ## 18.x — `synth2`: mixed placebo test
#
# ```stata
# synth2 cigsale lnincome age15to24 retprice beer cigsale(1980) cigsale(1975), trunit(3) ///
#     trperiod(1985) xperiod(1980(1)1984) postperiod(1985(1)1988) nested placebo(unit cut(10)) sigf(6)
# ```
# A fake treatment in 1985, evaluated over 1985–1988 only, with the
# in-space placebo test on top. In the Stata 18 reference run this command
# stops with "convergence not achieved" (r(430)) in the placebo fit for Utah
# (synth 0.0.8, synth2 2.1.0), so there are no Stata numbers to compare with;
# the StatsPAI results are kept under names that `tools/compare.py` skips.

# %%
s4 = sp.synth(smoking, treatment_time=1985, special_predictors=predictors(slice(1980, 1984), (1980, 1975)),
              post_periods=[1985, 1986, 1987, 1988], placebo=True, placebo_cutoff=10, **args)
mi4 = s4.model_info
mixed_fit = scalars(att=s4.estimate, rmse=mi4["pre_treatment_rmse"], r2=mi4["pre_r2"])
tab = mi4["placebo_table"]
mixed_mspe = scalars(**{f"r{i}c{j}": r[c] for i, (_, r) in enumerate(tab.iterrows(), start=1)
                          for j, c in enumerate(("pre_mspe", "post_mspe", "ratio", "pre_mspe_relative"),
                                                start=1)})
eff = mi4["placebo_effects"]
mixed_pval = scalars(**{f"r{i}c{j}": r[c] for i, (_, r) in enumerate(eff.iterrows(), start=1)
                          for j, c in enumerate(("effect", "p_two_sided", "p_right", "p_left"), start=1)})
print(eff.round(3))
print(f"fake 1985 effect {s4.estimate:.2f}; placebo p-value {s4.pvalue:.3f}")

# %%
PARITY_REF = {k: "r" for k in ("sec18_2_mspe", "sec18_2_pval", "sec18_2_loo", "sec18_3_fit", "sec18_3_w")}
_main = ('`v_search="global"`; Stata: the same loss minimized from many random starts, W not rounded (synthv.ado). '
         "The book's command stops at a local minimum: ")
_refit = ('`v_search="global"`; reference: R MSCMT, a global optimizer. The book\'s command stops at local minima: ')
PARITY_OBJECTIVE = {"sec18_1_v": "sec18_1_rmspe"}
# Zero at the minimum: the weights of the donors outside the synthetic California (1e-9 or less in Stata's
# interior-point solver, 0 in sp.synth; the weights sum to 1), and the gap of 1975, a predictor year that is
# matched exactly (5e-6 packs; the scale is the pre-1989 RMSPE).
PARITY_ZERO = {"sec18_1_w": {f"w{int(u)}": 1 for u in donors if int(u) not in (4, 5, 19, 21, 34)},
               "sec18_1_gap": {"g1975": 1.754}}
PARITY_NOTES = {
    "sec18_1_rmspe": _main + "RMSPE 1.7963; the default search of sp.synth stops at 1.7562",
    "sec18_1_w": _main + "Utah .345, Nevada .241, Montana .191, Colorado .152, Connecticut .060, Idaho .009. "
                 "The 33 zero weights are compared on the scale of the sum of the weights, 1",
    "sec18_1_v": _main + "another V. Many V give the same W, so V is not unique",
    "sec18_1_bal": _main + "RMSPE 1.7963, other donor weights",
    "sec18_1_gap": _main + "RMSPE 1.7963, average effect -18.60 instead of -18.98. "
                   "The gap of 1975, a matched year, is zero (5e-6) and is compared on the scale of the RMSPE",
    "sec18_2_fit": _main + "average effect -18.60, RMSPE 1.7963, R2 .9723",
    "sec18_2_mspe": _refit + "California's pre-1989 MSPE is 3.227 there and 3.077 here",
    "sec18_2_pval": _refit + "two-sided p-values .053 in ten years, .158 in 1991 and .105 in 1992; at the minimum .048 "
                    "in eight years and .095 in 1990, 1991, 1998 and 1999",
    "sec18_2_loo": _refit + "effect in 2000 between -27.8 and -23.6",
    "sec18_3_fit": _refit + "RMSPE 2.2310, average effect -17.94",
    "sec18_3_w": _refit + "Utah .332, Nevada .281, Connecticut .200, Colorado .080, New Mexico .076, Idaho .031",
}

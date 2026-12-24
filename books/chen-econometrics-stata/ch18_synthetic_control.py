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
# **Why the numbers differ from Stata.** `nested` searches over the
# predictor weights V for the ones whose donor weights W fit the
# pre-treatment outcomes best. The search has many local optima. Stata's
# optimizer stops at a point with a pre-1989 RMSPE of 1.796 (Utah .345,
# Nevada .241, Montana .191, Colorado .152, Connecticut .060, Idaho .009);
# StatsPAI finds V with an RMSPE of 1.756 (Utah .336, Nevada .236, Montana
# .200, Colorado .160, Connecticut .068), close to the weights Abadie, Diamond
# and Hainmueller (2010, Table 2) publish. Neither is the global optimum: with
# 40 random starts (`n_random_starts=40`; the default is 4) `sp.synth` reaches
# 1.734. Stata comes no closer with `allopt` (1.796), when its search starts
# again from its own V (1.794 after three restarts), or from the best of 3,000 random V (1.771).
# So the weights, the synthetic path and everything built on them (placebo
# fits included) differ, while the data, the predictors and the definitions
# agree. Where the search has one clear optimum, the two programs meet: the
# in-time placebo below is identical.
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
# mean, as in Stata. `synth` reports the donor weights rounded to three
# decimals, and `e(V_matrix)` is V normalized to sum to one.

# %%
fit = sp.synth(smoking, treatment_time=1989, special_predictors=predictors(slice(1980, 1988),
               (1988, 1980, 1975)), placebo=False, **args)
mi = fit.model_info
w = mi["weights"].set_index("unit")["weight"]
sec18_1_rmspe = float(mi["pre_treatment_rmse"])
donors = sorted(set(smoking.state) - {3})          # model_info["weights"] lists the positive ones
sec18_1_w = scalars(**{f"w{int(u)}": round(w.get(u, 0.0), 3) for u in donors})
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
              (1988, 1980, 1975)), placebo=True, placebo_cutoff=2, loo=True, **args)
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
# before 1989 would discredit the design. `synth` builds the synthetic outcome
# from the donor weights rounded to three decimals, so for the comparison the
# placebo effect is computed from rounded weights too (it moves by 0.01 packs).

# %%
s3 = sp.synth(smoking, treatment_time=1989, special_predictors=predictors(slice(1980, 1984), (1980, 1975)),
              placebo=False, placebo_time=1985, **args)
mi3 = s3.model_info
sec18_3_fit = scalars(att=s3.estimate, rmse=mi3["pre_treatment_rmse"], r2=mi3["pre_r2"])
w3 = mi3["weights"].set_index("unit")["weight"].round(3)
w3 = w3[w3 > 0].sort_values(ascending=False)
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
_opt = ("the nested V search has many local optima and the two programs stop at different ones (main fit: "
        "pre-1989 RMSPE 1.796 in Stata, 1.756 in StatsPAI), so the donor weights and everything built on them "
        "differ")
PARITY_NOTES = {k: _opt for k in (
    "sec18_1_rmspe", "sec18_1_w", "sec18_1_v", "sec18_1_bal", "sec18_1_gap", "sec18_2_fit", "sec18_2_mspe",
    "sec18_2_pval", "sec18_2_loo", "sec18_3_fit", "sec18_3_w")}
PARITY_NOTES["sec18_1_v"] = (_opt + "; besides, V weights predictors on different scales (Stata divides each "
                             "predictor by its standard deviation, StatsPAI rescales it to unit range), so V is "
                             "not comparable even at the same solution")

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
# # Wolfers (2006): unilateral divorce laws, a binary staggered design
#
# de Chaisemartin and D'Haultfœuille, *Causal Inference with
# Differences-in-Differences* (Princeton University Press, 2026), the
# authors' solution file `Solutions/Wolfers 2006/solution.do` (SSC package
# `cc_xd_didtextbook`), with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch06.do`](stata/ch06.do).
#
# Between 1969 and 1985, 29 US states let either spouse file for divorce
# without the other's consent (`udl`). The panel has 51 states from 1956 to
# 1988, weighted by state population. The application runs the static and
# event-study TWFE regressions and decomposes them into weighted sums of
# ATTs (`twowayfeweights`), then the four heterogeneity-robust event-study
# estimators the book compares: Sun and Abraham, Callaway and Sant'Anna,
# de Chaisemartin and D'Haultfœuille, and Borusyak, Jaravel and Spiess.
#
# The do-file carries no chapter number; this script is numbered 6 because
# binary staggered designs come after the two-period and classical designs
# (Chapters 3–5) and before general designs (Chapter 8).
#
# Original code for this chapter:
# [`Wolfers 2006/solution.do`](original/cc_xd_didtextbook/Solutions/Wolfers%202006/solution.do)
# and [`did_book/chapters/ch06.qmd`](original/did_book/chapters/ch06.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

from dd_data import read
from ddfit import averages, coef, dcdh, placebo_condition, scalars, table, twfw

wolfers = read("wolfers")
print(wolfers.shape)

# %% [markdown]
# ## 1. Static TWFE regression
#
# ```stata
# reg div_rate udl i.state i.year [w=stpop], vce(cluster state)
# ```

# %%
twfe = sp.regress("div_rate ~ udl + C(state) + C(year)", data=wolfers, weights="stpop", cluster="state")
ex6_1_twfe = coef(twfe, ["udl"])
print(twfe.params["udl"], twfe.std_errors["udl"])

# %% [markdown]
# ## 2. Decomposing the static TWFE regression
#
# The TWFE coefficient is a weighted sum of 522 state-year ATTs; 32 get a
# negative weight. The weights are strongly negatively correlated with the
# number of years a state has been treated, so the coefficient is biased if
# the effect changes with exposure.
#
# ```stata
# twowayfeweights div_rate state year udl, type(feTR) test_random_weights(exposurelength) weight(stpop)
# ```

# %%
w2 = sp.twowayfeweights(wolfers, "div_rate", "state", "year", "udl", type="feTR",
                        test_random_weights=["exposurelength"], weights="stpop")
ex6_2_weights = twfw(w2)
print(ex6_2_weights.params)

# %% [markdown]
# ## 3. Testing randomized treatment timing
#
# Before 1969, do the divorce rates of early, late and never adopters
# differ? (The 1956 cohort, treated throughout, is left out.)
#
# ```stata
# reg div_rate i.early_late_never if cohort!=1956&year<=1968 [w=stpop], vce(cluster state)
# ```

# %%
pre = wolfers[(wolfers["cohort"] != 1956) & (wolfers["year"] <= 1968)]
ex6_3_timing = sp.regress("div_rate ~ C(early_late_never)", data=pre, weights="stpop", cluster="state")
print(ex6_3_timing.params)

# %% [markdown]
# ## 4. Event-study TWFE regression
#
# `rel_time1` … `rel_time16` are the years since the law (1 = the year it
# passed), `rel_timeminus1` … `rel_timeminus9` the years before, the year
# before the law being the reference.
#
# ```stata
# reg div_rate rel_time* i.state i.year [w=stpop], vce(cluster state)
# test rel_timeminus1 ... rel_timeminus9
# ```

# %%
post_vars = [f"rel_time{k}" for k in range(1, 17)]
pre_vars = [f"rel_timeminus{k}" for k in range(1, 10)]
es_twfe = sp.regress("div_rate ~ " + " + ".join(post_vars + pre_vars) + " + C(state) + C(year)",
                     data=wolfers, weights="stpop", cluster="state")
ex6_4_es = coef(es_twfe, post_vars + pre_vars)
pretest = sp.test(es_twfe, [f"{v} = 0" for v in pre_vars])
ex6_4_pretest = scalars(F=pretest["statistic"], p=pretest["pvalue"])
print(pretest)

# %% [markdown]
# ## 5. Decomposing the first event-study coefficient
#
# The coefficient on `rel_time1` (the year of the law) is a weighted sum of
# its own ATTs and of the ATTs of the 15 other relative times, whose weights
# sum to zero but are not zero.
#
# ```stata
# twowayfeweights div_rate state year rel_time1, type(feTR) test_random_weights(year) weight(stpop) ///
#     other_treatments(rel_time2-rel_time16) controls(rel_timeminus1-rel_timeminus9)
# ```

# %%
w5 = sp.twowayfeweights(wolfers, "div_rate", "state", "year", "rel_time1", type="feTR",
                        test_random_weights=["year"], weights="stpop",
                        other_treatments=post_vars[1:], covariates=pre_vars)
ex6_5_weights = twfw(w5)
print(w5.model_info["beta"], w5.model_info["random_weights"])

# %% [markdown]
# ## 6. Sun and Abraham
#
# Relative times from −14 to 12 around the law, the end points binned
# ("−14 or earlier", "12 or later"), the never-treated states as controls,
# and the 1956 cohort dropped.
#
# ```stata
# replace rel_timeminus13=(year<=cohort-1-13) ... replace rel_time13=(year>=cohort-1+13)
# drop if cohort==1956
# eventstudyinteract div_rate rel_time* [aweight=stpop], absorb(i.state i.year) ///
#     cohort(cohort) control_cohort(controlgroup) vce(cluster state)
# ```

# %%
sa_data = wolfers[wolfers["cohort"] != 1956].copy()
sa_data["first_year"] = sa_data["cohort"].where(sa_data["cohort"] != 0)
sa = sp.sun_abraham(sa_data, y="div_rate", g="first_year", t="year", i="state",
                    event_window=(-14, 12), window_rule="bin", control_cohort="controlgroup",
                    weights="stpop", cluster="state")
sa_es = sa.model_info["event_study"]
# eventstudyinteract's order: rel_time1..13 (event times 0..12), then rel_timeminus1..13 (-2..-14)
sa_keys = list(range(0, 13)) + list(range(-2, -15, -1))
ex6_6_sa = table(sa_es, "relative_time", sa_keys,
                 names=[f"rel_time{k}" for k in range(1, 14)] + [f"rel_timeminus{k}" for k in range(1, 14)],
                 nobs=int(sa_data["div_rate"].notna().sum()))
print(sa_es.round(4).to_string())

# %% [markdown]
# ## 7. Callaway and Sant'Anna
#
# Not-yet-treated states as controls, event-time aggregation.
#
# ```stata
# csdid div_rate [weight=stpop], ivar(state) time(year) gvar(cohort) notyet agg(event)
# ```
#
# StatsPAI does not run the book's command. `stpop` changes every year, and
# `csdid` passes the yearly weight to `drdid` for each 2×2 comparison, which
# rescales it over the base-period rows, so each ATT(g, t) is weighted by the
# states' populations in its own base year. StatsPAI 1.48.0 has that rule,
# `sp.callaway_santanna(weights_period="base")`, but only for a balanced
# panel with a weight in every state-year; here 52 state-years have no
# divorce rate (and no `stpop`), so it refuses, and the book's `ex6_7_cs` is
# not computed here (see the problem report).
#
# The same estimator with each state's 1968 population (`stpop1968`, in the
# data set), a weight that is constant within state, is computed by both
# programs (`ex6_7_cs_1968`). `parity="stata"` gives `csdid`'s conventions:
# a varying base period and pair-balanced 2×2 comparisons on the unbalanced
# panel (52 state-years have no divorce rate).

# %%
cs = sp.callaway_santanna(wolfers, y="div_rate", g="cohort", t="year", i="state",
                          weights="stpop1968", control_group="notyettreated", estimator="reg",
                          parity="stata")
cs_es = sp.aggte(cs, type="dynamic")
es = cs_es.detail
V = np.asarray(cs_es.model_info["vcov"])
pre_avg, pre_se, post_avg, post_se = averages(es, V)
times = es["relative_time"].astype(int).tolist()
names = ["Pre_avg", "Post_avg"] + [f"Tm{-t}" if t < 0 else f"Tp{t}" for t in times]
from ddfit import Fit  # noqa: E402
ex6_7_cs_1968 = Fit(pd.Series([pre_avg, post_avg] + es["att"].tolist(), index=names),
                    pd.Series([pre_se, post_se] + es["se"].tolist(), index=names))
print(es.round(4).to_string())

# %% [markdown]
# ## 8. de Chaisemartin and D'Haultfœuille
#
# Thirteen effects and thirteen placebos, then the condition number of the
# placebos' covariance and the sup-t test that all thirteen placebos are
# zero.
#
# StatsPAI's `dynamic=` counts horizons after the first, so Stata's
# `effects(13)` is `dynamic=12` (documented in `sp.did_multiplegt_dyn`).
#
# ```stata
# did_multiplegt_dyn div_rate state year udl, effects(13) placebo(13) weight(stpop)
# matrix symeigen X v=didmgt_Var_Placebo
# di v[1,1]/v[1,13]
# sotable, pnames(Placebo_1 ... Placebo_13) normal
# ```

# %%
dyn = sp.did_multiplegt_dyn(wolfers, "div_rate", group="state", time="year", treatment="udl",
                            dynamic=12, placebo=13, weights="stpop")
ex6_8_dcdh = dcdh(dyn, effects=13, placebos=13)
mi = dyn.model_info
ex6_8_tests = scalars(p_joint_effects=mi["joint_effects_test"]["pvalue"],
                      p_joint_placebo=mi["joint_placebo_test"]["pvalue"])
ex6_8_condition = scalars(cond=placebo_condition(dyn))
bands = sp.uniform_bands(dyn, which="pre", n_draws=1_000_000, seed=1)
ex6_8_supt_p = bands.attrs["supt_pvalue"]
ex6_8_supt_crit = bands.attrs["crit_uniform"]
print(dyn.detail[["horizon", "delta_l", "se", "n_switchers"]].round(4).to_string())
print("condition number", ex6_8_condition.params["cond"], " sup-t p", ex6_8_supt_p, " crit", ex6_8_supt_crit)

# %% [markdown]
# ## 9. Borusyak, Jaravel and Spiess
#
# Effects 0 to 12 years after the law and 13 pre-trend coefficients.
# The joint pre-trend test: `did_imputation` reports an F statistic, the Wald
# χ²(13) divided by 13, with 48 (states minus one) denominator degrees of
# freedom; StatsPAI's `pretrend_test` reports both (`f_statistic`,
# `f_pvalue`).
#
# ```stata
# did_imputation div_rate state year cohort [aweight=stpop], horizons(0/12) autosample minn(0) pre(13)
# ```

# %%
bjs_data = wolfers.copy()
bjs_data["first_year"] = bjs_data["cohort"].where(bjs_data["cohort"] != 0)
bjs = sp.did_imputation(bjs_data, y="div_rate", group="state", time="year", first_treat="first_year",
                        horizon=list(range(13)), autosample=True, min_n=0, pretrends=13, weights="stpop")
bjs_es = bjs.detail
ex6_9_bjs = table(bjs_es, "relative_time", list(range(13)) + list(range(-1, -14, -1)),
                  names=[f"tau{k}" for k in range(13)] + [f"pre{k}" for k in range(1, 14)],
                  # did_imputation's e(N): untreated observations plus treated ones at horizons 0-12
                  nobs=int(bjs_es.loc[bjs_es["relative_time"] >= 0, "n_obs"].sum() + bjs.model_info["n_control_obs"]))
pt = bjs.model_info["pretrend_test"]
ex6_9_pretest = scalars(F=pt["f_statistic"], p=pt["f_pvalue"])
print(bjs_es.round(4).to_string())

# %% [markdown]
# ## The four event studies

# %%
fig, ax = plt.subplots(figsize=(8, 4.5))
for lab, t, b in [
    ("Sun–Abraham", sa_es["relative_time"], sa_es["att"]),
    ("dCDH", dyn.detail["twfe_relative_time"], dyn.detail["delta_l"]),
    ("BJS", bjs_es["relative_time"], bjs_es["att"]),
]:
    ax.plot(t, b, marker="o", ms=3, label=lab)
ax.axhline(0, color="grey", lw=0.8)
ax.set_xlabel("Years relative to the law")
ax.set_ylabel("Effect on divorces per 1,000")
ax.legend()
plt.show()

# %%
PARITY_NOTES = {
    "ex6_7_cs": "not computed: the book weights csdid by the yearly population stpop (each 2x2 weighted "
    "by its base year); sp.callaway_santanna(weights_period='base') has that rule but needs a balanced panel "
    "with a weight in every state-year, and 52 state-years have no divorce rate. ex6_7_cs_1968 runs both "
    "programs with the 1968 population",
    "ex6_8_supt_crit": "sup-t critical value simulated on both sides (sotable: Genz-Bretz draws; "
    "sp.uniform_bands: 1,000,000 Gaussian draws)",
    "ex6_8_supt_p": "sup-t p-value simulated on both sides",
    "ex6_8_tests": "the effects' joint p-value is 6.7e-12: in that tail a relative difference of "
    "about 3e-6 in the chi2(13) statistic (effects and standard errors match to 1e-4) moves p by 2e-4",
}
PARITY_MC = {"ex6_8_supt_p": 2000}

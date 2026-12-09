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
# # Chapter 13 — G-computation
#
# Barrett, D'Agostino McGowan and Gerke, *Causal Inference in R*, Chapter 13
# (a draft chapter), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch13.do`](stata/ch13.do).
#
# The parametric g-formula: fit an outcome model, predict every day's wait
# as if it had (and had not) had Extra Magic Mornings, and average. With
# `marginaleffects::avg_comparisons()` (here `sp.avg_comparisons`) the same
# with delta-method standard errors, for the ATE, ATT and ATU; a binary
# outcome on the difference, ratio and odds-ratio scales; a continuous
# exposure; and a simulation where g-computation fails if the model is
# wrong.
#
# Original code for this chapter:
# [`13-g-comp.qmd`](original/chapters/13-g-comp.qmd)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from cir_data import sim_path
from cirfit import comp, ns_knots, rcs, scalars, seven_dwarfs

warnings.filterwarnings("ignore")
PARITY_NOTES = {}
d = seven_dwarfs(9)
t = "park_extra_magic_morning"
rhs = "park_extra_magic_morning + regular + value + park_close + park_temperature_high"

# %% [markdown]
# ## Clone, predict, average
#
# For the ATT and ATU, `newdata` holds only exposed (or only unexposed)
# days. The contrast is spelled out as `variables={t: [0, 1]}`. (StatsPAI
# 1.47.0 read the bare variable name from `newdata`, saw a single value and
# compared 2 with 1 for the exposed days; from 1.48.0 it decides from the
# model's data, as R does, and the bare name gives the same numbers.)
#
# ```stata
# regress wait_minutes_posted_avg i.park_extra_magic_morning regular value park_close park_temperature_high
# margins park_extra_magic_morning
# margins, dydx(park_extra_magic_morning)
# margins if park_extra_magic_morning == 1, dydx(park_extra_magic_morning)
# margins if park_extra_magic_morning == 0, dydx(park_extra_magic_morning)
# ```

# %%
ex13_1 = sp.regress(f"wait_minutes_posted_avg ~ {rhs}", data=d)
p1 = np.asarray(ex13_1.predict(d.assign(**{t: 1})), float)
p0 = np.asarray(ex13_1.predict(d.assign(**{t: 0})), float)
ex13_2 = scalars(mean_exposed=p1.mean(), mean_unexposed=p0.mean(), difference=(p1 - p0).mean())
print(ex13_2.params.to_dict())
ex13_3 = comp(sp.avg_comparisons(ex13_1, variables=t),
              sp.avg_comparisons(ex13_1, variables={t: [0, 1]}, newdata=d[d[t] == 1]),
              sp.avg_comparisons(ex13_1, variables={t: [0, 1]}, newdata=d[d[t] == 0]))
print(ex13_3.params.to_dict(), ex13_3.std_errors.to_dict())

# %% [markdown]
# ## Effect modification by ticket season
#
# With an exposure × season interaction the ATE, ATT and ATU differ.
#
# ```stata
# regress wait_minutes_posted_avg i.park_extra_magic_morning##(c.regular c.value) park_close park_temperature_high
# margins [if ...], dydx(park_extra_magic_morning)
# ```

# %%
mi = sp.regress(f"wait_minutes_posted_avg ~ {rhs} + park_extra_magic_morning:regular + park_extra_magic_morning:value",
                data=d)
ex13_4 = comp(sp.avg_comparisons(mi, variables=t),
              sp.avg_comparisons(mi, variables={t: [0, 1]}, newdata=d[d[t] == 1]),
              sp.avg_comparisons(mi, variables={t: [0, 1]}, newdata=d[d[t] == 0]))
print(ex13_4.params.to_dict())

# %% [markdown]
# ## A binary outcome: average posted wait over 60 minutes
#
# Logistic outcome model; the average predicted probabilities with and
# without Extra Magic Mornings, and their risk difference, risk ratio
# (`comparison = "lnratioavg"`) and odds ratio (`"lnoravg"`), the RD for the
# exposed and the unexposed, and the baseline probability
# (`avg_predictions`). `comparison="lnratioavg"` and `"lnoravg"` give the
# log risk ratio and log odds ratio with delta-method standard errors.
#
# ```stata
# logit wait_over_60 i.park_extra_magic_morning regular value park_close park_temperature_high
# margins park_extra_magic_morning, post
# nlcom (lnrr: ln(_b[1.park_extra_magic_morning]/_b[0.park_extra_magic_morning])) ///
#       (lnor: ln(_b[1.park_extra_magic_morning]/(1 - _b[1.park_extra_magic_morning])) - ///
#              ln(_b[0.park_extra_magic_morning]/(1 - _b[0.park_extra_magic_morning])))
# ```

# %%
d["wait_over_60"] = (d["wait_minutes_posted_avg"] > 60).astype(float)
ex13_5 = sp.logit(f"wait_over_60 ~ {rhs}", data=d)
q1 = np.asarray(ex13_5.predict(d.assign(**{t: 1})), float).mean()
q0 = np.asarray(ex13_5.predict(d.assign(**{t: 0})), float).mean()
ex13_6 = scalars(p_exposed=q1, p_unexposed=q0, rd=q1 - q0, rr=q1 / q0, odds_ratio=(q1 / (1 - q1)) / (q0 / (1 - q0)))
print(ex13_6.params.to_dict())
ex13_7 = comp(sp.avg_comparisons(ex13_5, variables=t),
              sp.avg_comparisons(ex13_5, variables={t: [0, 1]}, newdata=d[d[t] == 1]),
              sp.avg_comparisons(ex13_5, variables={t: [0, 1]}, newdata=d[d[t] == 0]),
              sp.avg_predictions(ex13_5, variables={t: [0]}))
ex13_8 = comp(sp.avg_comparisons(ex13_5, variables=t, comparison="lnratioavg"))
ex13_8_lnor = comp(sp.avg_comparisons(ex13_5, variables=t, comparison="lnoravg"))
print("RR", np.exp(ex13_8.params.iloc[0]), "OR", np.exp(ex13_8_lnor.params.iloc[0]))

# %% [markdown]
# ## A continuous exposure: the posted wait at 8 AM
#
# The actual wait at 9 AM on a natural spline of the posted wait at 8 (3 df)
# and the confounders; the average prediction with every posted wait set to
# 60 and to 30 minutes, and their difference with its standard error. The
# spline is the linear term plus a restricted cubic spline at `ns`'s knots;
# the difference is a linear combination of its coefficients.
#
# ```stata
# mkspline h = wait_minutes_posted_avg, cubic knots(<min> <q1/3> <q2/3> <max>)
# regress wait_minutes_actual_avg h1 h2 h3 park_extra_magic_morning regular value park_close park_temperature_high
# lincom 30*h1 + (h2[60] - h2[30])*h2 + (h3[60] - h3[30])*h3
# ```

# %%
eight = seven_dwarfs(8).drop(columns="wait_minutes_actual_avg")
nine = seven_dwarfs(9)[["park_date", "wait_minutes_actual_avg"]]
wt = eight.merge(nine, on="park_date", how="left").dropna(subset=["wait_minutes_actual_avg"]).reset_index(drop=True)
knots = ns_knots(wt["wait_minutes_posted_avg"], 3)
H = rcs(wt["wait_minutes_posted_avg"], knots)
wt["h2"], wt["h3"] = H[:, 0], H[:, 1]
fw = sp.regress("wait_minutes_actual_avg ~ wait_minutes_posted_avg + h2 + h3 + park_extra_magic_morning + regular"
                " + value + park_close + park_temperature_high", data=wt)
at = {v: rcs([v], knots)[0] for v in (60.0, 30.0)}
X = wt.assign(Intercept=1.0)
pred = {}
for v, h in at.items():
    Xv = X.assign(wait_minutes_posted_avg=v, h2=h[0], h3=h[1])
    pred[v] = Xv[fw.params.index].to_numpy(float) @ fw.params.to_numpy()
g = at[60.0] - at[30.0]
lc = fw.lincom(f"30*wait_minutes_posted_avg + {float(g[0])!r}*h2 + {float(g[1])!r}*h3")
ex13_9 = scalars(mean_high=pred[60.0].mean(), mean_low=pred[30.0].mean(), difference=(pred[60.0] - pred[30.0]).mean(),
                 se=lc["se"])
print(ex13_9.params.to_dict())

# %% [markdown]
# ## When the outcome model is wrong
#
# A confounder `z` that nearly determines the exposure and a cubic outcome:
# inverse probability weighting struggles with the extreme scores; the
# g-formula with the correct cubic model recovers the effect of 2, the one
# with a linear `z` does not. NumPy draws; the do-file reads the same data.
#
# ```stata
# logit x z
# regress y x z c.z#c.z#c.z
# regress y x z
# ```

# %%
rng = np.random.default_rng(1)
n = 500
z = rng.standard_normal(n)
x = rng.binomial(1, 1 / (1 + np.exp(-10 * z)))
sim = pd.DataFrame({"z": z, "x": x, "y": 2 * x - 2 * z - 0.5 * z ** 3 + rng.standard_normal(n)})
sim.to_csv(sim_path("ch13_poor"), index=False, float_format="%.17g")
ps = np.asarray(sp.logit("x ~ z", data=sim).predict(sim), float)
w = np.asarray(sp.ps_weights(ps, sim["x"], "ATE"))
xx, yy = sim["x"].to_numpy(), sim["y"].to_numpy()
ipw_ate = (yy * xx * w).sum() / (xx * w).sum() - (yy * (1 - xx) * w).sum() / ((1 - xx) * w).sum()
sim["z3"] = sim["z"] ** 3
correct = sp.regress("y ~ x + z + z3", data=sim)
wrong = sp.regress("y ~ x + z", data=sim)
ex13_10 = scalars(ipw=ipw_ate, correct=correct.params["x"], wrong=wrong.params["x"])
print(ex13_10.params.to_dict())

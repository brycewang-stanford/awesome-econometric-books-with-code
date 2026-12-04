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
# # Chapter 15 — Missingness and measurement
#
# Barrett, D'Agostino McGowan and Gerke, *Causal Inference in R*, Chapter 15
# (a draft chapter), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch15.do`](stata/ch15.do).
#
# Mismeasured exposures and confounders, missing data under five DAGs, and
# three ways to handle the many missing actual waits in the touringplans
# data: regression calibration, regression imputation and multiple
# imputation. The simulations are drawn with NumPy (the book's design) and
# written to the cache for the do-file. The chapter's DAGs are drawn in the
# book only.
#
# Original code for this chapter:
# [`15-missingness-and-measurement.qmd`](original/chapters/15-missingness-and-measurement.qmd)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from cir_data import sim_path
from cirfit import scalars, seven_dwarfs

warnings.filterwarnings("ignore")
PARITY_NOTES = {}

# %% [markdown]
# ## Measurement error
#
# A measured exposure that is almost all noise; a categorical exposure whose
# levels c and d are recorded at random; a confounder that is recorded with
# large error for half of the days, which creates a spurious interaction.
#
# ```stata
# correlate x x_measured
# regress y x_measured
# regress y i.x_measured
# regress outcome c.exposure##c.confounder
# ```

# %%
rng = np.random.default_rng(15)
n = 1000
x = rng.standard_normal(n)
y = x + rng.standard_normal(n)
u = rng.standard_normal(n)
me1 = pd.DataFrame({"y": y, "x": x, "x_measured": 0.01 * x + u})
me1.to_csv(sim_path("ch15_me1"), index=False, float_format="%.17g")
ex15_1 = sp.regress("y ~ x_measured", data=me1)
print("cor", np.corrcoef(me1["x"], me1["x_measured"])[0, 1], ex15_1.params.to_dict())
ex15_1c = scalars(cor=np.corrcoef(me1["x"], me1["x_measured"])[0, 1])

lev = np.array(list("abcde"))
xc = rng.choice(lev, n)
yc = (np.searchsorted(lev, xc) + 1) + rng.standard_normal(n)
xm = np.where(np.isin(xc, ["c", "d"]), rng.choice(["c", "d"], n), xc)
me2 = pd.DataFrame({"y": yc, "x_measured": xm})
for k in "bcde":
    me2[k] = (me2["x_measured"] == k).astype(float)
me2.to_csv(sim_path("ch15_me2"), index=False, float_format="%.17g")
ex15_2 = sp.regress("y ~ b + c + d + e", data=me2)
print(ex15_2.params.to_dict())

rng1 = np.random.default_rng(1)
n = 10_000
confounder = rng1.standard_normal(n)
exposure = confounder + rng1.standard_normal(n)
outcome = exposure + confounder + rng1.standard_normal(n)
conf_mis = np.where(outcome > 0, confounder, confounder + 10 * rng1.standard_normal(n))
me3 = pd.DataFrame({"outcome": outcome, "exposure": exposure, "confounder": confounder, "conf_mis": conf_mis})
me3.to_csv(sim_path("ch15_me3"), index=False, float_format="%.17g")
ex15_3 = sp.regress("outcome ~ exposure * confounder", data=me3)
ex15_4 = sp.regress("outcome ~ exposure * conf_mis", data=me3)
print(ex15_3.params.iloc[-1], ex15_4.params.iloc[-1])

# %% [markdown]
# ## Missing data under five DAGs
#
# 365 days of posted waits and actual waits (5/6 of the posted wait plus
# noise). Missingness that is random (DAG 1), depends on the posted wait
# (DAGs 2 and 4) or on the actual wait (DAGs 3 and 5), in the actual wait
# (DAGs 1–3) or the posted wait (DAGs 4–5). For each: the mean actual and
# posted wait with t intervals, and the slope of actual on posted (hours)
# with its interval, on the complete cases.
#
# ```stata
# ci means actual
# ci means posted
# regress actual posted_60
# ```

# %%
rng2 = np.random.default_rng(123)
posted = rng2.normal(30, 5, 365)
actual = 50 / 60 * posted + rng2.normal(0, 2, 365)
posted_60 = posted / 60
m1 = rng2.binomial(1, 0.3, 365)
m2 = np.where(posted_60 > 0.5, rng2.binomial(1, 0.95, 365), 0)
m3 = np.where(actual > 22, rng2.binomial(1, 0.99, 365), 0)
mdag = pd.DataFrame({"posted": posted, "actual": actual, "m1": m1, "m2": m2, "m3": m3})
mdag.to_csv(sim_path("ch15_missing"), index=False, float_format="%.17g")


def fit_stats(miss=None, missing_for="actual"):
    a, p = mdag["actual"].copy(), mdag["posted"].copy() / 60
    if miss is not None:
        (a if missing_for == "actual" else p)[mdag[miss] == 1] = np.nan
    f = pd.DataFrame({"actual": a, "posted_60": p, "posted": p * 60})
    out = {}
    for name, col in (("actual", "actual"), ("posted", "posted")):
        tt = sp.ttest(f.dropna(subset=[col]), col)
        out.update({f"{name}_est": tt.estimate, f"{name}_lo": tt.ci[0], f"{name}_hi": tt.ci[1]})
    m = sp.regress("actual ~ posted_60", data=f.dropna())
    ci = m.conf_int().loc["posted_60"]
    out.update({"coef_est": m.params["posted_60"], "coef_lo": ci.iloc[0], "coef_hi": ci.iloc[1]})
    return scalars(**out)


ex15_5 = fit_stats()
ex15_6 = fit_stats("m1")
ex15_7 = fit_stats("m2")
ex15_8 = fit_stats("m3")
ex15_9 = fit_stats("m2", "posted")
ex15_10 = fit_stats("m3", "posted")
print(pd.DataFrame({k: v.params for k, v in zip(["none", "1", "2", "3", "4", "5"],
                                                 [ex15_5, ex15_6, ex15_7, ex15_8, ex15_9, ex15_10])}).round(2))

# %% [markdown]
# ## Regression calibration and regression imputation
#
# Most actual waits are missing. A calibration model of the actual wait on
# the posted wait × hour and the confounders, fitted on all hours, predicts a
# calibrated wait for every day at 9 AM; the effect of Extra Magic Mornings is
# then estimated with ATE weights (`fit_ipw_effect`). Regression imputation
# keeps the observed actual waits and fills in the rest with the
# predictions.
#
# ```stata
# regress wait_minutes_actual_avg wait_minutes_posted_avg wait_hour park_extra_magic_morning ///
#     park_temperature_high park_close regular value pxh
# logit park_extra_magic_morning park_temperature_high park_close regular value
# regress <outcome> park_extra_magic_morning [aweight = w_ate]
# ```

# %%
sd = seven_dwarfs(None)
sd["pxh"] = sd["wait_minutes_posted_avg"] * sd["wait_hour"]
ex15_11 = sp.regress("wait_minutes_actual_avg ~ wait_minutes_posted_avg + wait_hour + park_extra_magic_morning"
                     " + park_temperature_high + park_close + regular + value + pxh", data=sd)
sd["calib"] = np.asarray(ex15_11.predict(sd), float)
sd["impute"] = sd["wait_minutes_actual_avg"].fillna(sd["calib"])
d9 = sd[sd["wait_hour"] == 9].reset_index(drop=True)


def fit_ipw_effect(data, outcome):
    ps = sp.logit("park_extra_magic_morning ~ park_temperature_high + park_close + regular + value", data=data)
    w = np.asarray(sp.ps_weights(np.asarray(ps.predict(data), float), data["park_extra_magic_morning"], "ATE"))
    return sp.regress(f"{outcome} ~ park_extra_magic_morning", data=data.assign(w_ate=w),
                      weights="w_ate").params["park_extra_magic_morning"]


ex15_12 = scalars(calibrated=fit_ipw_effect(d9, "calib"), imputed=fit_ipw_effect(d9, "impute"))
print(ex15_12.params.round(2).to_dict())

# %% [markdown]
# ## Multiple imputation
#
# `mice(m = 10, method = "pmm", seed = 1)`, the IPW effect with its
# M-estimation standard error (`propensity::ipw`, here `sp.ipw`) in each
# imputed data set, and Rubin's rules. Imputations are random draws that no
# two programs share, so this is shown, not compared (the book: about 4.5
# minutes, se about 4).

# %%
cols = ["wait_minutes_actual_avg", "wait_minutes_posted_avg", "wait_hour", "park_temperature_high", "park_close",
        "regular", "value", "park_extra_magic_morning"]
mi = sp.mice(sd[cols], m=10, method="pmm", seed=1)
fits = []
for k in range(10):
    dk = mi.complete(k) if hasattr(mi, "complete") else mi.datasets[k]
    dk = dk[dk["wait_hour"] == 9]
    r = sp.ipw(dk, "wait_minutes_actual_avg", "park_extra_magic_morning",
               ["park_temperature_high", "park_close", "regular", "value"], estimand="ATE", se_method="sandwich")
    fits.append((r.estimate, r.se))
fits = np.array(fits)
u_bar, b = (fits[:, 1] ** 2).mean(), fits[:, 0].var(ddof=1)
print(f"MI estimate {fits[:, 0].mean():.2f}, se {np.sqrt(u_bar + (1 + 1 / 10) * b):.2f}")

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
# # Chapter 14 — Random utility models
#
# Croissant, *Microeconometrics with R* (2025), Chapter 14, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch14.do`](stata/ch14.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `mlogit(y ~ x \| z \| w)` (multinomial / conditional logit) | `sp.clogit` on long data, with alternative-specific constants and interactions built by hand | `clogit, group()` |
# | `mlogit(..., nests = ...)` (nested logit) | `sp.nlogit` | `nlogit` |
#
# Not compared: the heteroscedastic logit (`heterosc = TRUE`) and the
# score tests that go with it (no StatsPAI or official Stata
# estimator), and the mixed logit models of §14.4, which are simulated
# (Halton draws in R, different draws in `sp.mixlogit` and `cmmixlogit`,
# so no exact parity is possible). `sp.nlogit` reports the number of
# choice situations as its sample size, the Stata side writes `e(N_case)`.
#
# Original code for this chapter: [`rum.qmd`](original/chapters/rum.qmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mx_data import read_data
from mxfit import Fit, scalars

# %% [markdown]
# ## 14.2 Multinomial logit: mode choice between Toronto and Montreal
#
# Choice situations where the four modes are available; as in the book
# (`alt.subset = c("car", "train", "air")`), bus is dropped together
# with the trips where it was chosen. `cost` and `freq` have a generic
# coefficient, `income` one coefficient per mode (car is the
# reference) and `time = ivt + ovt` one coefficient for every mode.

# %%
tm = read_data("toronto_montreal")
tm = tm[tm.noalt == 4].copy()
tm["alt"] = tm.alt.astype(str)
bus_cases = tm.loc[(tm.alt == "bus") & (tm.choice == 1), "case"]
mc = tm[(tm.alt != "bus") & ~tm.case.isin(bus_cases)].copy()
mc["time"] = mc.ivt + mc.ovt
for a in ("train", "air"):
    mc[f"asc_{a}"] = (mc.alt == a).astype(float)
    for z in ("income", "urban"):
        mc[f"{z}_{a}"] = mc[z] * mc[f"asc_{a}"]
for a in ("car", "train", "air"):
    mc[f"time_{a}"] = mc.time * (mc.alt == a)

x1 = ["asc_train", "asc_air", "cost", "freq", "income_train", "income_air",
      "time_car", "time_train", "time_air"]
sec14_2_ml1 = sp.clogit(data=mc, y="choice", x=x1, group="case")
print(sec14_2_ml1.params)

# %% [markdown]
# Fitted probabilities, the value of time (in currency units per hour)
# and the consumer surplus of a 20 % cut in train travel time, from the
# log-sum (inclusive value) before and after.

# %%
b = sec14_2_ml1.params


def logsum_prob(d):
    v = d[x1].to_numpy() @ b[x1].to_numpy()
    ev = pd.Series(np.exp(v), index=d.index)
    tot = ev.groupby(d.case).transform("sum")
    return ev / tot, np.log(ev.groupby(d.case).sum())


p_old, iv_old = logsum_prob(mc)
nmc = mc.copy()
nmc["time_train"] = 0.8 * nmc.time_train
p_new, iv_new = logsum_prob(nmc)
surplus = -(iv_new - iv_old) / b["cost"]
loglik = np.log(p_old[mc.choice == 1]).sum()
sec14_2_fitted = scalars(
    loglik=loglik,
    p_car=p_old[mc.alt == "car"].mean(), p_train=p_old[mc.alt == "train"].mean(),
    p_air=p_old[mc.alt == "air"].mean(),
    pnew_car=p_new[mc.alt == "car"].mean(), pnew_train=p_new[mc.alt == "train"].mean(),
    pnew_air=p_new[mc.alt == "air"].mean(),
    surplus_mean=surplus.mean(),
    vot_car=60 * b["time_car"] / b["cost"], vot_train=60 * b["time_train"] / b["cost"],
    vot_air=60 * b["time_air"] / b["cost"])
print(sec14_2_fitted.params)

# %% [markdown]
# The multinomial logit with in-vehicle and out-of-vehicle time and
# two individual characteristics (`ml.MC`).

# %%
x2 = ["asc_train", "asc_air", "freq", "cost", "ivt", "ovt",
      "urban_train", "urban_air", "income_train", "income_air"]
sec14_2_ml = sp.clogit(data=mc, y="choice", x=x2, group="case")
print(sec14_2_ml.params)

# %% [markdown]
# ## 14.3 Nested logit: telephone services
#
# Five services in two nests, *measured* (budget, standard) and *flat*
# (local, metro, extended); `budget` is the reference alternative. The
# conditional logit with `log(cost)`, the nested logit with one
# dissimilarity parameter per nest and with a common one, and the tests
# of the nesting structure.

# %%
tel = read_data("telephone")
tel["service"] = tel.service.astype(str)
tel["lcost"] = np.log(tel.cost)
alts = ["extended", "local", "metro", "standard"]
for a in alts:
    tel[f"asc_{a}"] = (tel.service == a).astype(float)
sec14_3_ml_tel = sp.clogit(data=tel, y="choice", x=[f"asc_{a}" for a in alts] + ["lcost"],
                           group="household")
print(sec14_3_ml_tel.params)

nests = {"measured": ["budget", "standard"], "flat": ["local", "metro", "extended"]}
sec14_3_nl_tel = sp.nlogit(tel, y="choice", x="cost", chid="household", alt="service",
                           nests=nests, base="budget")
print(sec14_3_nl_tel.params)
sec14_3_nl_tel_u = sp.nlogit(tel, y="choice", x="cost", chid="household", alt="service",
                             nests=nests, base="budget", common_lambda=True)
print(sec14_3_nl_tel_u.params)

# %% [markdown]
# Likelihood-ratio tests: separate vs common dissimilarity parameter,
# and common parameter vs the conditional logit with `cost` (λ = 1);
# the Wald test of λ = 1.

# %%
ml_cost = sp.clogit(data=tel, y="choice", x=[f"asc_{a}" for a in alts] + ["cost"], group="household")
ll = {k: r.model_info.get("log_likelihood", r.model_info.get("loglik", np.nan))
      for k, r in {"nl": sec14_3_nl_tel, "nlu": sec14_3_nl_tel_u}.items()}
lam = sec14_3_nl_tel_u.params.filter(like="lambda").iloc[0]
lam_se = sec14_3_nl_tel_u.std_errors.filter(like="lambda").iloc[0]
sec14_3_tests = scalars(
    ll_nl=ll["nl"], ll_nlu=ll["nlu"], ll_cl=ml_cost.model_info["log_likelihood"] if "log_likelihood" in ml_cost.model_info else ml_cost.model_info["loglik"],
    lr_common=2 * (ll["nl"] - ll["nlu"]),
    lr_iia=sec14_3_nl_tel_u.model_info["lr_iia_chi2"],
    wald_iv=((lam - 1) / lam_se) ** 2)
print(sec14_3_tests.params)

# %% [markdown]
# ## 14.4 Dutch railways: conditional logit and willingness to pay
#
# Two trips (A, B) per choice situation; as in the book (`opposite`),
# price, time, changes and comfort enter with a minus sign, so that the
# coefficients are positive. No constants. The marginal willingness to
# pay is the ratio of each coefficient to the price coefficient.

# %%
dr = read_data("dutch_railways")
dr["choice"] = dr.choice.astype(str)
long = pd.wide_to_long(dr, ["price", "time", "change", "comfort"], i="choiceid", j="alt",
                       sep="_", suffix=r"\w").reset_index()
long["chosen"] = (long.choice == long.alt).astype(float)
xr = ["price", "time", "change", "comfort"]
long[xr] = -long[xr]
sec14_4_train_ml = sp.clogit(data=long, y="chosen", x=xr, group="choiceid")
print(sec14_4_train_ml.params)
bt = sec14_4_train_ml.params
sec14_4_wtp = scalars(**{v: bt[v] / bt["price"] for v in xr[1:]})
print(sec14_4_wtp.params)

# %%
_TIGHT = "Stata run with tolerance(1e-10) ltolerance(1e-14) nrtolerance(1e-12); at its default rule "
PARITY_NOTES = {
    "sec14_3_nl_tel": _TIGHT + "lambda stops 1.1e-5 away and its standard error 5e-5 (relative)",
    "sec14_3_nl_tel_u": _TIGHT + "the constant of extended is 1.20081 instead of 1.20070",
    "sec14_3_tests": _TIGHT + "lambda is 0.461892 instead of 0.461881 and the Wald statistic 23.5704 instead of 23.5736",
}

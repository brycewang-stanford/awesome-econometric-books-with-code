# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 15 — Unordered-response family
#
# Hardin and Hilbe, *Generalized Linear Models and Extensions* (4th ed.,
# 2018), Chapter 15, with StatsPAI. Stata reference run:
# [`stata/ch15.do`](stata/ch15.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `mlogit y x1 x2` | `sp.mlogit("y ~ x1 + x2", data=d, base=0)` |
# | `mlogit ..., base(4)` | `sp.mlogit(..., base=3)` (`base` is the position among the sorted outcomes, from 0) |
# | `clogit y x1 x2, group(g)` | `sp.clogit("y ~ x1 + x2", data=d, group="g")` |
# | `hausman partial all, alleqs constant` | `sp.hausman(partial, full, constant=True)` |
# | `ologit y x1 x2` | `sp.ologit("y ~ x1 + x2", data=d)` |
# | `lrtest mlogit, force` | `2 * (ll_mlogit - ll_ologit)` (`sp.lrtest` has no `force`) |
# | `mprobit y x1 x2, base(1)` | `sp.mprobit(long, y="chosen", case_vars=["x1", "x2"], chid="case", alt="alt", base=1, correlation="independent", stddev="homoskedastic")` |
#
# `sp.mprobit` takes the data in long form (one row per case and
# alternative), as Stata's `cmmprobit` does; with independent,
# homoskedastic errors it is Stata's `mprobit`.
#
# StatsPAI 1.48.0's `sp.mlogit` fits a two-outcome model too (the logit
# model, Section 15.1.2). `sp.mprobit` needs
# three or more alternatives (with two, Stata's `mprobit` is the probit
# model with the coefficients multiplied by √2, the standard deviation of
# the difference of two standard normal errors; `probitparam` gives the
# probit coefficients themselves).
#
# **Not covered:** the plots of predicted probabilities against length of
# stay; `mlogtest` and the other user-written IIA and combination tests
# (`mlogtest` is not distributed with Stata); the relative-risk-ratio
# display (`rrr` changes the display only: the coefficients are compared).
#
# Original code for this chapter: [`unordered.do`](original/unordered.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from glm4_data import read
from hhfit import allp, gfit, order, scalars, terms

# %% [markdown]
# ## 15.1.2 Relation to logistic regression
#
# Death within 48 hours of a heart attack: with two outcomes the
# multinomial logit model is the logit model (Stata's `mlogit` and `glm,
# family(binomial)` give the same coefficients).

# %%
heart = read("heart")
f = "death ~ anterior + hcabg + kk2 + kk3 + age2 + age3 + age4"
ex15_1_2_mlogit = allp(sp.mlogit(f, data=heart), [f"[1]{v}" for v in f.split(" ~ ")[1].split(" + ")] + ["[1]_cons"])
ex15_1_2_glm = gfit(sp.glm(f, data=heart, family="binomial"))
ex15_1_2_mlogit.params

# %% [markdown]
# ## 15.1.3–15.1.4 Relation to conditional logistic regression
#
# Greene's travel-mode data: four rows per traveller (air, train, bus,
# car). The conditional logit model with alternative-specific constants
# and interactions is the multinomial logit model of the chosen mode on
# the traveller's income and party size.

# %%
tm = read("tbl19-2")
n = len(tm)
tm["cc"] = np.arange(n) % 4 + 1
tm["g"] = np.arange(n) // 4 + 1
for name, code in {"air": 1, "train": 2, "bus": 3}.items():
    tm[name] = (tm["cc"] == code).astype(int)
# generate without double: float
tm["airinc"] = (tm["air"] * tm["hinc"]).astype(np.float32).astype(float)
tm["choice"] = tm["cc"] * tm["mode"]
for name in ("air", "train", "bus"):
    tm["h" + name] = tm["hinc"] * tm[name]
    tm["ps" + name] = tm["psize"] * tm[name]

terms_cl = ["hair", "psair", "air", "htrain", "pstrain", "train", "hbus", "psbus", "bus"]
ex15_1_3_clogit = order(sp.clogit("mode ~ " + " + ".join(terms_cl), data=tm, group="g"), first=terms_cl)
chosen = tm[tm["choice"] > 0]
full = sp.mlogit("choice ~ hinc + psize", data=chosen, base=3)
eq = ["[{}]hinc", "[{}]psize", "[{}]_cons"]
ex15_1_3_mlogit = allp(full, [e.format(f"{k}.0") for k in (1, 2, 3) for e in eq])
cl2 = sp.clogit("mode ~ air + bus + train + gc + ttme + airinc", data=tm, group="g")
ex15_1_4_clogit = order(cl2, first=["air", "bus", "train", "gc", "ttme", "airinc"])
full.summary()

# %% [markdown]
# ## 15.1.6 Assessing the IIA
#
# The Hausman test of the independence of irrelevant alternatives: the
# model refitted without the train alternative against the full model
# (constants included, all equations).

# %%
partial = sp.mlogit("choice ~ hinc + psize", data=tm[(tm["choice"] != 0) & (tm["choice"] != 2)], base=2)
ex15_1_6_partial = allp(partial, [e.format(f"{k}.0") for k in (1, 3) for e in eq])
# StatsPAI 1.48.0 refuses constant=True here: its check looks for a term named
# exactly `_cons` and misses the equation constants `[1.0]_cons`, ... The test
# is then left empty and shows as a difference. StatsPAI's main branch
# (unreleased) recognises them again.
try:
    hm = sp.hausman(partial, full, constant=True)
    ex15_1_6_hausman = scalars(chi2=hm["statistic"], df=hm["df"])
    print(hm["interpretation"])
except sp.exceptions.MethodIncompatibility as e:
    print(e)
    ex15_1_6_hausman = scalars(chi2=np.nan, df=np.nan)
PARITY_NOTES = {"ex15_1_6_hausman": "StatsPAI 1.48.0 problem: sp.hausman(constant=True) does not recognise the "
                                    "equation constants [k]_cons of an mlogit fit and raises MethodIncompatibility, "
                                    "so there is no number; Stata (hausman, alleqs constant) gives chi2 .2583050, "
                                    "df 6, as StatsPAI 1.47.0 did. Fixed on StatsPAI main (unreleased)"}

# %% [markdown]
# ## 15.1.8–15.1.9 Medical admissions
#
# Type of admission (elective, urgent, emergency) in the Medicare data:
# the multinomial logit on race with outcome 1 and outcome 2 as the base,
# then with the length of stay, its information criteria, the ordered
# logit model and the likelihood-ratio test of the ordered model.

# %%
medpar = read("medpar")
medpar["admit"] = medpar["type1"] + 2 * medpar["type2"] + 3 * medpar["type3"]
m8 = sp.mlogit("admit ~ white", data=medpar, base=0)
ex15_1_8 = allp(m8, [f"[{k}]{v}" for k in (2, 3) for v in ("white", "_cons")])
m8b = sp.mlogit("admit ~ white", data=medpar, base=1)
ex15_1_8_base2 = allp(m8b, [f"[{k}]{v}" for k in (1, 3) for v in ("white", "_cons")])
m9 = sp.mlogit("admit ~ white + los", data=medpar, base=0)
ex15_1_9 = allp(m9, [f"[{k}]{v}" for k in (2, 3) for v in ("white", "los", "_cons")])
mi = m9.model_info
ex15_1_9_ic = scalars(ll=mi["log_likelihood"], aic=mi["aic"], bic=mi["bic"])
ol = sp.ologit("admit ~ white + los", data=medpar)
ex15_1_9_ologit = allp(ol, ["white", "los", "/cut1", "/cut2"])
# sp.lrtest refuses two different estimators (Stata needs `force` here):
# the statistic by hand from the two log likelihoods
ex15_1_9_lr = 2 * (m9.model_info["log_likelihood"] - ol.model_info["log_likelihood"])
m9.summary()

# %% [markdown]
# ## 15.2 The multinomial probit model
#
# `sp.mprobit` on the data in long form: one row per admission and
# alternative, `chosen` = 1 for the type of admission.

# %%
medpar["case"] = np.arange(len(medpar))
long = medpar[["case", "admit", "white", "los"]].loc[medpar.index.repeat(3)].reset_index(drop=True)
long["alt"] = np.tile([1, 2, 3], len(medpar))
long["chosen"] = (long["alt"] == long["admit"]).astype(int)
mp = sp.mprobit(long, y="chosen", case_vars=["white", "los"], chid="case", alt="alt", base=1,
                correlation="independent", stddev="homoskedastic")
ex15_2_1_mprobit = allp(mp, [f"{k}:{v}" for k in (2, 3) for v in ("white", "los", "_cons")], nobs=len(medpar))
mp.summary()

# %% [markdown]
# Elective admission or not: the probit model; with two outcomes the
# multinomial probit coefficients are the probit coefficients times √2
# (`sp.mprobit` asks for `sp.probit` here), and with `probitparam` they
# are the probit coefficients.

# %%
medpar["admitbin"] = (medpar["admit"] == 1).astype(int)
pr = sp.probit("admitbin ~ white + los", data=medpar)
ex15_2_2_probit = order(pr)
pp = order(pr, first=["white", "los", "Intercept"])
ex15_2_2_mprobit = terms(np.sqrt(2) * pp.params, np.sqrt(2) * pp.std_errors, pp.nobs)
ex15_2_2_probitparam = terms(pp.params, pp.std_errors, pp.nobs)
ex15_2_2_mprobit.params

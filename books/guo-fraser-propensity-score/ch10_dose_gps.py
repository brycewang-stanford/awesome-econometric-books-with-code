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
# # Chapter 10 — Propensity score analysis with multiple doses
#
# Guo and Fraser, *Propensity Score Analysis* (2nd ed., 2015), Section 10.6,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch10.do`](stata/ch10.do).
#
# | Book (Stata) | StatsPAI | Stata 18 reference |
# |---|---|---|
# | `mlogit kadc_ds x, baseoutcome(2)` + `predict prob0 prob1 prob2` | `sp.mlogit(..., base=2)`, `.predicted_probs` | same |
# | `regress y x d0 d1 [pweight=dose_w], robust cluster(pcg_id)` | `sp.regress(..., weights="dose_w", weights_as="sampling", cluster="pcg_id")` | same |
# | `ttest x, by(g)` (program `unadjust`) | `sp.ttest` | `ttest` |
#
# **Not covered.** The Hirano–Imbens generalized propensity score of
# Sections 10.5 and 10.6.2 (Bia and Mattei's `gpscore` and `doseresponse`,
# Stata Journal st0150): the treatment is transformed (`t_transf(lnskew0)`),
# the GPS balance is tested by blocks with Bayes factors, and the
# dose–response function is a quadratic in the dose and the GPS with
# bootstrapped standard errors. `sp.dose_response(method="gps")` estimates
# a different specification and has none of these options, so the book's
# numbers cannot be reproduced with StatsPAI (see the notes on StatsPAI).
#
# Original code for this chapter:
# [`10-5`](original/stata/PSA-Chapter10-text-Section-10-5.docx),
# [`10-6-1`](original/stata/PSA-Chapter10-text-Section-10-6-1.docx),
# [`10-6-2`](original/stata/PSA-Chapter10-text-Section-10-6-2.docx); R version
# [`13_Section10.6.1.Rmd`](original/r/13_Section10.6.1.Rmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from psa_data import read
from gffit import Fit, scalars, merge, ttest_fit, renamed

# %% [markdown]
# ## 10.6.1 — Doses of caregivers' substance-abuse treatment (`k_adc`)
#
# ```stata
# use chpt10
# gen kadc_ds=0
# replace kadc_ds=1 if k_adc >0 & k_adc < 34
# replace kadc_ds=2 if k_adc >= 34
# mlogit kadc_ds pcg_adc age97 mratio96 pcged97 black, baseoutcome(2)
# predict prob0 prob1 prob2
# sum prob0 prob1 prob2
# ```

# %%
d = read("ch10/chpt10")
d["kadc_ds"] = np.select([d.k_adc >= 34, d.k_adc > 0], [2, 1], 0)
ml = sp.mlogit("kadc_ds ~ pcg_adc + age97 + mratio96 + pcged97 + black", data=d, base=2)
sec10_6_1_mlogit = renamed(ml, fn=lambda k: k.replace("[", "").replace("]", ":"))
P = np.asarray(ml.predicted_probs() if callable(ml.predicted_probs) else ml.predicted_probs)
d[["prob0", "prob1", "prob2"]] = P
print(sec10_6_1_mlogit)

# %% [markdown]
# The inverse of the generalized propensity score of the dose received is
# the weight; `sum prob0 prob1 prob2` and `sum dose_w`:

# %%
d["dose_w"] = 1 / d[["prob0", "prob1", "prob2"]].to_numpy()[np.arange(len(d)), d["kadc_ds"]]
sec10_6_1_w = scalars(prob0=d.prob0.mean(), prob1=d.prob1.mean(), prob2=d.prob2.mean(),
                      w_mean=d.dose_w.mean(), w_sd=d.dose_w.std(), w_min=d.dose_w.min(), w_max=d.dose_w.max())
print(sec10_6_1_w)

# %% [markdown]
# Outcome regressions with dummies for doses 0 and 1, without and with the
# weights:
#
# ```stata
# regress lwss97 male black age97 pcged97 mratio96 pcg_adc kadc_ds0 kadc_ds1, robust cluster(pcg_id)
# regress lwss97 male black age97 pcged97 mratio96 pcg_adc kadc_ds0 kadc_ds1 [pweight=dose_w], robust cluster(pcg_id)
# ```

# %%
d["kadc_ds0"] = (d.kadc_ds == 0).astype(int)
d["kadc_ds1"] = (d.kadc_ds == 1).astype(int)
f = "lwss97 ~ male + black + age97 + pcged97 + mratio96 + pcg_adc + kadc_ds0 + kadc_ds1"
sec10_6_1_ols = sp.regress(f, data=d, cluster="pcg_id")
sec10_6_1_ols_w = sp.regress(f, data=d, cluster="pcg_id", weights="dose_w", weights_as="sampling")
print(pd.DataFrame({"unweighted": sec10_6_1_ols.params, "weighted": sec10_6_1_ols_w.params}).round(4))

# %% [markdown]
# ## 10.6.2 — Unadjusted covariate differences across the three dose groups
#
# Among the children whose caregivers received some treatment (`k_adc > 0`),
# the doses are cut at 25 and 60; each covariate is compared between each
# group and the rest (program `unadjust`: `ttest x, by(g)`).

# %%
e = d[d.k_adc != 0].copy()
e["g1"] = (e.k_adc <= 25).astype(int)
e["g2"] = ((e.k_adc > 25) & (e.k_adc <= 60)).astype(int)
e["g3"] = (e.k_adc > 60).astype(int)
sec10_6_2_ttest = merge(*[ttest_fit(sp.ttest(e, v, by=g), f"_{v}_{g}")
                          for v in ("pcg_adc", "age97", "male", "black", "mratio96", "pcged97")
                          for g in ("g1", "g2", "g3")])
print(sec10_6_2_ttest)

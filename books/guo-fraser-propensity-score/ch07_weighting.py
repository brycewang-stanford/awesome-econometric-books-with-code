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
# # Chapter 7 — Propensity score weighting
#
# Guo and Fraser, *Propensity Score Analysis* (2nd ed., 2015), Section 7.3,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# | Book (Stata) | StatsPAI | Stata 18 reference |
# |---|---|---|
# | `regress y x d [pweight=w], robust cluster(pcg_id)` | `sp.regress(..., weights="w", weights_as="sampling", cluster="pcg_id")` | same |
# | `logistic x d [pweight=w], coef robust cluster(pcg_id)` | `sp.logit(..., weights="w", weights_as="sampling", cluster="pcg_id")` | `logit x d [pw=w], vce(cluster pcg_id)` |
# | `logistic aodserv x…, coef` + `predict ps3` | `sp.logit(...)`, fitted probabilities | `logit` + `predict` |
# | `stset durm [pweight=w], failure(rrpt==1)` + `stcox …` | `sp.cox(data, "durm", "rrpt", x, ties="breslow", weights="w", weights_as="sampling")` | same |
# | `tab x aodserv, chi2` | `sp.tab` (Pearson χ²) | `tab, chi2` |
#
# ATE weights are 1/p for the treated and 1/(1 − p) for the others; ATT
# weights are 1 and p/(1 − p). Stata's `stcox` uses Breslow's method for
# ties by default, as the book does; it is set explicitly in StatsPAI. Stata
# multiplies the robust variance of `stcox` by N/(N − 1); StatsPAI's default
# follows R's `coxph` (no factor), so `ssc="stata"` is passed.
#
# **Not covered.** Section 7.3.3 fits a structural equation model in
# Mplus with sampling weights (`WEIGHT IS ate_w`, `ESTIMATOR=MLR`):
# `sp.path_analysis` takes no weights, so it has no StatsPAI counterpart.
#
# Original code for this chapter:
# [`7-3-1`](original/stata/PSA-Chapter7-Section-7-3-1.docx),
# [`7-3-2`](original/stata/PSA-Chapter7-Section-7-3-2.docx),
# [`7-3-3`](original/stata/PSA-Chapter7-Section-7-3-3.doc); R versions
# [`09_Section7.3.1.Rmd`](original/r/09_Section7.3.1.Rmd),
# [`10_Section7.3.2.Rmd`](original/r/10_Section7.3.2.Rmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from psa_data import read
from gffit import Fit, chi2_fit, coefs

def weights(d, ps, treat):
    d["ate_w"] = np.where(d[treat] == 1, 1 / d[ps], 1 / (1 - d[ps]))
    d["att_w"] = np.where(d[treat] == 1, 1.0, d[ps] / (1 - d[ps]))
    return d

# %% [markdown]
# ## 7.3.1 — Weighted regression of the children's academic achievement (`lwss97`)
#
# The boosted propensity score `ps` (from `chpt5_2ps`) is merged onto the
# data by `kid`.
#
# ```stata
# use chpt5_2ps
# merge kid using chpt5_2_original
# gen ate_w=1/(1-ps) if kuse==0
# replace ate_w=1/ps if kuse==1
# gen att_w=ps/(1-ps) if kuse==0
# replace att_w=1 if kuse==1
# regress lwss97 male black age97 pcged97 mratio96 kuse [pweight=ate_w], robust cluster(pcg_id)
# ```

# %%
d = read("ch7/chpt5_2ps").merge(read("ch7/chpt5_2_original").drop(columns=["kuse", "ps"]), on="kid")
d = weights(d, "ps", "kuse")
w = dict(weights_as="sampling", cluster="pcg_id")
sec7_3_1_psw_ate = sp.regress("lwss97 ~ male + black + age97 + pcged97 + mratio96 + kuse", data=d, weights="ate_w", **w)
sec7_3_1_psw_att = sp.regress("lwss97 ~ male + black + age97 + pcged97 + mratio96 + kuse", data=d, weights="att_w", **w)
print(sec7_3_1_psw_ate.params["kuse"], sec7_3_1_psw_att.params["kuse"])

# %% [markdown]
# Balance after weighting: the coefficient of `kuse` in a weighted logit (for
# the binary covariates) or regression (for the continuous ones).
#
# ```stata
# logistic male kuse [pweight=ate_w], coef robust cluster(pcg_id)
# regress age97 kuse [pweight=ate_w], robust cluster(pcg_id)
# ```

# %%
fits = {}
for wt in ("ate_w", "att_w"):
    for v in ("male", "black"):
        fits[f"{v}_{wt[:3]}"] = sp.logit(f"{v} ~ kuse", data=d, weights=wt, **w)
    for v in ("age97", "pcged97", "mratio96"):
        fits[f"{v}_{wt[:3]}"] = sp.regress(f"{v} ~ kuse", data=d, weights=wt, **w)
sec7_3_1_bal = coefs(fits, "kuse")
print(sec7_3_1_bal)

# %% [markdown]
# ## 7.3.2 — Weighted Cox model of re-reports of child maltreatment
#
# ```stata
# use survival
# logistic aodserv married high bahigh poverty2-poverty5 employ open black hispanic natam ///
#     chdage1-chdage3 cgrage1-cgrage3 CRA47A mental arrest PSH17A sexual provide supervis ///
#     other ra cidi cgneed, coef
# predict ps3
# stset durm, failure(rrpt==1)
# stcox aodserv married high bahigh poverty2-poverty5 employ open black hispanic natam ///
#     chdage1-chdage3 CRA47A, robust
# stset durm [pweight=ate_w], failure(rrpt==1)
# stcox ...
# ```

# %%
s = read("ch7/survival")
PS = ("married high bahigh poverty2 poverty3 poverty4 poverty5 employ open black hispanic natam "
      "chdage1 chdage2 chdage3 cgrage1 cgrage2 cgrage3 CRA47A mental arrest PSH17A sexual provide "
      "supervis other ra cidi cgneed").split()
sec7_3_2_logit = sp.logit(f"aodserv ~ {' + '.join(PS)}", data=s)
s["ps3"] = np.asarray(sec7_3_2_logit.fitted_values())
s = weights(s, "ps3", "aodserv")
COX = ("aodserv married high bahigh poverty2 poverty3 poverty4 poverty5 employ open black hispanic "
       "natam chdage1 chdage2 chdage3 CRA47A").split()
cx = dict(data=s, duration="durm", event="rrpt", x=COX, ties="breslow", hazard_ratio=False, ssc="stata")
sec7_3_2_cox_unw = sp.cox(robust="robust", **cx)
sec7_3_2_cox_ate = sp.cox(weights="ate_w", weights_as="sampling", **cx)
sec7_3_2_cox_att = sp.cox(weights="att_w", weights_as="sampling", **cx)
print(pd.DataFrame({"unweighted": sec7_3_2_cox_unw.params, "ATE": sec7_3_2_cox_ate.params,
                    "ATT": sec7_3_2_cox_att.params}).round(4))

# %% [markdown]
# Balance checks: χ² tests on the original sample (program `balance1`), and
# weighted logits of each covariate on `aodserv` (programs `balance_2`,
# `balance_3`; `logistic x aodserv [pweight=w]`, robust standard errors).

# %%
sec7_3_2_chi2 = chi2_fit(s, "married educ pov employ open race chdage cgage CRA47A mental arrest PSH17A maltx ra cidi cgneed".split(), "aodserv")
bal = {}
for wt in ("ate_w", "att_w"):
    for v in PS:
        bal[f"{v}_{wt[:3]}"] = sp.logit(f"{v} ~ aodserv", data=s, weights=wt, weights_as="sampling", robust="robust")
sec7_3_2_bal = coefs(bal, "aodserv")
print(sec7_3_2_chi2, sec7_3_2_bal, sep="\n\n")

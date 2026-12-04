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
# # Chapter 14 — Advanced panel data methods
#
# Heiss and Brunner, *Using Python for Introductory Econometrics* (2nd ed.),
# Chapter 14, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch14.do`](stata/ch14.do).
#
# The book's `linearmodels` estimators map onto one StatsPAI function:
# `PanelOLS(... + EntityEffects)` is `sp.panel(method="fe")` (Stata
# `xtreg, fe`), `RandomEffects` is `method="re"` (`xtreg, re`), `PooledOLS`
# is `method="pooled"` and `FirstDifferenceOLS` is `method="fd"`.
#
# Original code for this chapter: [`14/`](original/14/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from hp_data import data
from hpfit import scalars

# %% [markdown]
# ## 14.1 Fixed effects estimation
#
# ### `Example-14-1.py` — effect of job training on firm scrap rates
#
# The within transformation by hand (each variable minus its firm mean,
# over the years where it is observed, as `groupby().mean()` does), then the
# fixed effects estimator. The manual regression on demeaned data gets the
# coefficients right but not the standard errors, whose degrees of freedom
# ignore the 54 firm means.
#
# Stata: `egen` firm means, `regress lscrap_w d88_w d89_w grant_w grant_1_w, noconstant`;
# `xtset fcode year`, `xtreg lscrap d88 d89 grant grant_1, fe`.

# %%
jtrain = data("jtrain")
for v in ["lscrap", "d88", "d89", "grant", "grant_1"]:
    jtrain[f"{v}_w"] = jtrain[v] - jtrain.groupby("fcode")[v].transform("mean")
ex14_1_manual = sp.regress("lscrap_w ~ 0 + d88_w + d89_w + grant_w + grant_1_w", data=jtrain)
ex14_1 = sp.panel(jtrain, "lscrap ~ d88 + d89 + grant + grant_1", entity="fcode", time="year",
                  method="fe")
print(sp.regtable(ex14_1_manual, ex14_1, model_labels=["demeaned by hand", "sp.panel fe"]))

# %% [markdown]
# ### `Example-14-2.py` — has the return to education changed over time?
#
# `educ` is constant within a person and drops out with the fixed effects;
# its interactions with the year dummies stay.
#
# Stata: `xtset nr year`, `xtreg lwage married union i.year##c.educ, fe`.

# %%
wagepan = data("wagepan")
ex14_2 = sp.panel(wagepan, "lwage ~ married + union + C(year)*educ", entity="nr", time="year",
                  method="fe")
print(pd.DataFrame({"b": ex14_2.params, "se": ex14_2.std_errors}).round(4))

# %% [markdown]
# ## 14.2 Random effects models
#
# ### `Example-14-4-1.py` — which variables vary within persons and over time?
#
# Stata: `xtsum`, `xtdescribe`.

# %%
N = wagepan.shape[0]
T = wagepan["year"].nunique()
n = wagepan["nr"].nunique()
sec14_1_dims = scalars(N=N, T=T, n=n)
noVar_nr = (wagepan.groupby("nr").var() == 0).all(axis=0)
noVar_t = (wagepan.groupby("year").var() == 0).all(axis=0)
print(sec14_1_dims.params)
print("constant within persons:", list(noVar_nr[noVar_nr].index))
print("constant within years:", list(noVar_t[noVar_t].index))

# %% [markdown]
# ### `Example-14-4-2.py` — a wage equation using panel data
#
# Pooled OLS, random effects and fixed effects; θ of the random effects
# transformation.
#
# Stata: `regress ...`, `xtreg ..., re theta`, `xtreg ..., fe`.

# %%
rhs_re = "educ + black + hisp + exper + I(exper**2) + married + union + C(year)"
rhs_fe = "I(exper**2) + married + union + C(year)"
ex14_4_ols = sp.panel(wagepan, "lwage ~ " + rhs_re, entity="nr", time="year", method="pooled")
ex14_4_re = sp.panel(wagepan, "lwage ~ " + rhs_re, entity="nr", time="year", method="re")
ex14_4_fe = sp.panel(wagepan, "lwage ~ " + rhs_fe, entity="nr", time="year", method="fe")
print(sp.regtable(ex14_4_ols, ex14_4_re, ex14_4_fe, model_labels=["OLS", "RE", "FE"]))
ex14_4_theta = float(ex14_4_re.model_info["theta"])
print(f"theta: {ex14_4_theta}")

# %% [markdown]
# ### `Example-HausmTest.py` — Hausman test of RE against FE
#
# The book computes the statistic by hand from the common coefficients;
# `sp.hausman(fe, re)` is Stata's `hausman fe re`.

# %%
sec14_2_hausman = sp.hausman(ex14_4_fe, ex14_4_re)
sec14_2_hausman_pval = sec14_2_hausman["pvalue"]
print(sec14_2_hausman["statistic"], sec14_2_hausman_pval, sec14_2_hausman["df"])

# %% [markdown]
# ## 14.3 Dummy variable regression and correlated random effects
#
# ### `Example-Dummy-CRE-1.py` — four estimators with the same time-varying coefficients
#
# Within (FE), the dummy variable regression (one dummy per person), and
# the correlated random effects model (RE with the person means of
# `married` and `union`) give the same coefficients on `married`, `union`
# and the year–education interactions; plain RE does not.
#
# Stata: `xtreg ..., fe`, `regress ... i.nr`, `xtreg ... married_b union_b, re`, `xtreg ..., re`.

# %%
wagepan["married_b"] = wagepan.groupby("nr")["married"].transform("mean")
wagepan["union_b"] = wagepan.groupby("nr")["union"].transform("mean")
sec14_3_we = ex14_2
dum_reg = sp.regress("lwage ~ married + union + C(year)*educ + C(nr)", data=wagepan)
sec14_3_cre = sp.panel(wagepan, "lwage ~ married + union + C(year)*educ + married_b + union_b",
                       entity="nr", time="year", method="re")
sec14_3_re = sp.panel(wagepan, "lwage ~ married + union + C(year)*educ", entity="nr", time="year",
                      method="re")
keep = ["married", "union"]


def coefs(m):
    i82 = next(c for c in m.params.index if c.endswith("1982]:educ"))
    return [m.params[k] for k in keep] + [m.params[i82]]


print(pd.DataFrame({"Within": coefs(sec14_3_we), "Dummies": coefs(dum_reg), "CRE": coefs(sec14_3_cre),
                    "RE": coefs(sec14_3_re)}, index=keep + ["1982 x educ"]))
sec14_3_dum_coef = scalars(married=dum_reg.params["married"], union=dum_reg.params["union"])

# %% [markdown]
# ### `Example-CRE-test-RE.py` — testing RE against CRE
#
# A Wald test that the coefficients of the person means are zero (the
# regression-based Hausman test).
#
# Stata: `xtreg ... married_b union_b, re`, `test married_b union_b`.

# %%
sec14_4_cre_wald = sp.test(sec14_3_cre, ["married_b = 0", "union_b = 0"])
sec14_4_cre_wald_pval = sec14_4_cre_wald["pvalue"]
print(sec14_4_cre_wald)

# %% [markdown]
# ### `Example-CRE-2.py` — CRE with time-constant regressors
#
# Unlike FE, CRE estimates the coefficients of `educ`, `black` and `hisp`.
#
# Stata: `xtreg lwage married union educ black hisp married_b union_b, re`.

# %%
sec14_5_cre2 = sp.panel(wagepan, "lwage ~ married + union + educ + black + hisp + married_b + union_b",
                        entity="nr", time="year", method="re")
print(sec14_5_cre2.summary())

# %% [markdown]
# ## 14.4 Robust (clustered) standard errors
#
# ### `Example-13-9-ClSE.py` — first differences with clustered standard errors
#
# Standard errors clustered by county. The book shows `linearmodels`'
# clustered errors without and with its degrees-of-freedom correction
# (n − 1)/(n − k); Stata's `vce(cluster)` also multiplies by G/(G − 1).
# `sp.panel(..., cluster="county")` follows Stata (both corrections).
#
# Stata: `regress D.(...), noconstant vce(cluster county)`.

# %%
crime4 = data("crime4")
# `trend` is a copy of `year`: with `year` itself as a regressor the clustered fit fails
# in StatsPAI 1.47.0 (duplicate column `year`, the time index and a regressor).
crime4["trend"] = crime4["year"]
f13_9 = ("np.log(crmrte) ~ trend + d83 + d84 + d85 + d86 + d87 + lprbarr + lprbconv + lprbpris + "
         "lavgsen + lpolpc")
ex13_9_default = sp.panel(crime4, f13_9, entity="county", time="year", method="fd")
ex13_9_cluster = sp.panel(crime4, f13_9, entity="county", time="year", method="fd", cluster="county")
print(sp.regtable(ex13_9_default, ex13_9_cluster, model_labels=["default", "clustered"]))

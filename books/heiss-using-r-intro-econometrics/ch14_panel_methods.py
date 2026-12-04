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
# Heiss and Brunner, *Using R for Introductory Econometrics* (2nd ed.),
# Chapter 14, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch14.do`](stata/ch14.do).
#
# The book's `plm` estimators map onto one StatsPAI function:
# `plm(..., model="within")` is `sp.panel(method="fe")` (Stata `xtreg, fe`),
# `model="random"` (Swamy–Arora, `plm`'s default) is `method="re"`
# (`xtreg, re`), `model="pooling"` is `method="pooled"` and `model="fd"` is
# `method="fd", constant=True`. `Between(x)` is the person mean of `x`.
#
# Original code for this chapter:
# [`URfIE-downloads/14/`](original/URfIE-downloads/14/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from hr_data import data
from hrfit import Fit, scalars

# %% [markdown]
# ## 14.1 Fixed effects estimation
#
# ### `Example-14-2.R` — has the return to education changed over time?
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
# ### `Example-14-4-1.R` — which variables vary within persons and over time?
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
# ### `Example-14-4-2.R` — a wage equation using panel data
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
# ### `Example-HausmTest.R` — Hausman test of RE against FE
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
# ### `Example-Dummy-CRE-1.R`, `Example-Dummy-CRE-2.R` — four estimators with the same time-varying coefficients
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
# ### `Example-CRE-test-RE.R` — testing RE against CRE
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
# ### `Example-CRE2.R` — CRE with time-constant regressors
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
# ### `Example-13-9-ClSE.R` — first differences with clustered standard errors
#
# `coeftest(reg, vcovHC)` on a `plm` fit clusters by county (Arellano) with
# no small-sample factor; `vcovHC(reg, type="sss")` multiplies it by
# G/(G − 1) · (N − 1)/(N − K), as Stata's `vce(cluster)` does.
# `sp.panel(..., cluster="county")` gives the latter. StatsPAI has no
# option for the unadjusted one, so it is the clustered variance divided by
# that factor (the do-file does the same to Stata's).
#
# Stata: `regress D.(...), vce(cluster county)`, rescaled for the first version.

# %%
crime4 = data("crime4")
f13_9 = ("np.log(crmrte) ~ d83 + d84 + d85 + d86 + d87 + lprbarr + lprbconv + lprbpris + lavgsen + "
         "lpolpc")
ex13_9_default = sp.panel(crime4, f13_9, entity="county", time="year", method="fd", constant=True)
ex13_9_cluster_sss = sp.panel(crime4, f13_9, entity="county", time="year", method="fd",
                              constant=True, cluster="county")
N, K, G = int(ex13_9_cluster_sss.nobs), len(ex13_9_cluster_sss.params), crime4["county"].nunique()
ex13_9_cluster_hc0 = Fit(ex13_9_cluster_sss.params,
                         ex13_9_cluster_sss.std_errors * np.sqrt((G - 1) / G * (N - K) / (N - 1)), N)
print(pd.DataFrame({"b": ex13_9_default.params, "se": ex13_9_default.std_errors,
                    "se vcovHC": ex13_9_cluster_hc0.std_errors,
                    "se sss": ex13_9_cluster_sss.std_errors}).round(4))

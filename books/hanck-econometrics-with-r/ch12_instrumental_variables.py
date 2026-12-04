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
# # Chapter 12 — Instrumental Variables Regression
#
# Hanck, Arnold, Gerber and Schmelzer, *Introduction to Econometrics with R*
# ([online book](https://www.econometrics-with-r.org/12-ivr.html)), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch12.do`](stata/ch12.do).
#
# | R (`AER::ivreg`) | StatsPAI | Stata |
# |---|---|---|
# | `ivreg(y ~ x + w \| w + z)` | `sp.ivreg("y ~ w + (x ~ z)", data=df)` | `ivregress 2sls y w (x = z), small` |
# | `coeftest(m, vcov = vcovHC, type = "HC1")` | `robust="hc1"` | `vce(robust) small` |
#
# `vcovHC(type = "HC1")` scales the sandwich by $n/(n-k)$, which is what
# Stata's `small` option adds to `vce(robust)`.
#
# Original code for this chapter: [`12-ch12.Rmd`](original/12-ch12.Rmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from hk_data import aer
from hkfit import scalars, stata_order

# %% [markdown]
# ## 12.1 The IV estimator with a single regressor and a single instrument
#
# R: `data("CigarettesSW")`; the real price per pack, the real sales tax
# (general sales tax minus the cigarette-specific tax, deflated);
# `cor(salestax, price)`.

# %%
cig = aer("CigarettesSW")
print(sp.sumstats(cig, vars=["cpi", "population", "packs", "income", "tax", "price", "taxs"]))
cig["rprice"] = cig.price / cig.cpi
cig["salestax"] = (cig.taxs - cig.tax) / cig.cpi
cig["rincome"] = cig.income / cig.population / cig.cpi
cig["cigtax"] = cig.tax / cig.cpi
cig["lpacks"], cig["lrprice"], cig["lrincome"] = np.log(cig.packs), np.log(cig.rprice), np.log(cig.rincome)
sec12_1_cor = sp.pwcorr(cig, vars=["salestax", "price"], output="dataframe").loc["salestax", "price"]
c1995 = cig[cig.year == 1995].reset_index(drop=True)
c1985 = cig[cig.year == 1985].reset_index(drop=True)

# %% [markdown]
# R: the first stage `lm(log(rprice) ~ salestax)` with HC1 standard errors
# and its $R^2$; the second stage by hand, `lm(log(packs) ~ lcigp_pred)`,
# with `vcovHC()`'s default HC3 (these standard errors are not valid
# 2SLS standard errors — the book's point); then `ivreg()`. `sp.ivreg`
# lists the exogenous regressors before the instrumented one;
# `stata_order` puts them in Stata's order for the comparison.

# %%
sec12_1_s1 = sp.regress("lrprice ~ salestax", data=c1995, robust="hc1")
sec12_1_s1_r2 = sec12_1_s1.r2
c1995["lcigp_pred"] = sec12_1_s1.fitted_values()
sec12_1_s2 = sp.regress("lpacks ~ lcigp_pred", data=c1995, robust="hc3")
iv1 = sp.ivreg("lpacks ~ (lrprice ~ salestax)", data=c1995, robust="hc1")
print(sp.regtable(sec12_1_s1, sec12_1_s2, iv1, model_names=["first stage", "second stage", "ivreg"]))
sec12_1_iv = stata_order(iv1, ["lrprice"])

# %% [markdown]
# ## 12.2 The general IV regression model
#
# R: add real income per capita as an exogenous regressor; then use both
# the sales tax and the cigarette tax as instruments.

# %%
iv2 = sp.ivreg("lpacks ~ lrincome + (lrprice ~ salestax)", data=c1995, robust="hc1")
iv3 = sp.ivreg("lpacks ~ lrincome + (lrprice ~ salestax + cigtax)", data=c1995, robust="hc1")
print(sp.regtable(iv2, iv3))
sec12_2_iv2, sec12_2_iv3 = stata_order(iv2, ["lrprice"]), stata_order(iv3, ["lrprice"])

# %% [markdown]
# ## 12.4 Application to the demand for cigarettes
#
# R: the long differences 1985–1995 (ten-year changes) of the log
# quantity, log real price and log real income, and of both taxes; three
# IV regressions with one, the other, and both instruments.

# %%
diff = pd.DataFrame({
    "packsdiff": np.log(c1995.packs) - np.log(c1985.packs),
    "pricediff": np.log(c1995.price / c1995.cpi) - np.log(c1985.price / c1985.cpi),
    "incomediff": np.log(c1995.income / c1995.population / c1995.cpi)
                  - np.log(c1985.income / c1985.population / c1985.cpi),
    "salestaxdiff": (c1995.taxs - c1995.tax) / c1995.cpi - (c1985.taxs - c1985.tax) / c1985.cpi,
    "cigtaxdiff": c1995.tax / c1995.cpi - c1985.tax / c1985.cpi,
})
d1 = sp.ivreg("packsdiff ~ incomediff + (pricediff ~ salestaxdiff)", data=diff, robust="hc1")
d2 = sp.ivreg("packsdiff ~ incomediff + (pricediff ~ cigtaxdiff)", data=diff, robust="hc1")
d3 = sp.ivreg("packsdiff ~ incomediff + (pricediff ~ salestaxdiff + cigtaxdiff)", data=diff,
                         robust="hc1")
print(sp.regtable(d1, d2, d3, model_names=["IV: salestax", "IV: cigtax", "IVs: salestax, cigtax"]))
sec12_4_diff1, sec12_4_diff2, sec12_4_diff3 = (stata_order(d, ["pricediff"]) for d in (d1, d2, d3))

# %% [markdown]
# ### Instrument relevance
#
# R: the first-stage regressions and robust $F$-tests that the
# instruments are zero.

# %%
sec12_4_rel1 = sp.regress("pricediff ~ salestaxdiff + incomediff", data=diff, robust="hc1")
sec12_4_rel2 = sp.regress("pricediff ~ cigtaxdiff + incomediff", data=diff, robust="hc1")
sec12_4_rel3 = sp.regress("pricediff ~ incomediff + salestaxdiff + cigtaxdiff", data=diff, robust="hc1")
sec12_4_F1 = sp.test(sec12_4_rel1, "salestaxdiff = 0")
sec12_4_F2 = sp.test(sec12_4_rel2, "cigtaxdiff = 0")
sec12_4_F3 = sp.test(sec12_4_rel3, "salestaxdiff = 0, cigtaxdiff = 0")
for k in (1, 2, 3):
    t = globals()[f"sec12_4_F{k}"]
    print(f"model ({k}): F = {t['statistic']:.3f}")

# %% [markdown]
# ### The overidentifying restrictions test
#
# R: regress the residuals of model (3) on all exogenous variables, $J =
# m F$ with the homoskedasticity-only $F$ (`test = "Chisq"`), and its
# $p$-value from $\chi^2_{m-k} = \chi^2_1$. Stata computes the same
# statistic by hand, and `estat overid` reports Sargan's version,
# $n R^2$ of the same regression — also shown here.

# %%
diff["u_iv"] = diff.packsdiff - d3.predict(diff)
or_fit = sp.regress("u_iv ~ incomediff + salestaxdiff + cigtaxdiff", data=diff)
t = sp.test(or_fit, "salestaxdiff = 0, cigtaxdiff = 0")
J = 2 * t["statistic"]
sec12_4_J = scalars(J=J, p=stats.chi2.sf(J, 1), sargan=len(diff) * or_fit.r2)
print(sec12_4_J.params)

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
# # Chapter 17 — Limited dependent variable models and sample selection corrections
#
# Heiss and Brunner, *Using R for Introductory Econometrics* (2nd ed.),
# Chapter 17, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch17.do`](stata/ch17.do).
#
# The book's R functions and their StatsPAI counterparts:
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `glm(..., family=binomial(link=logit))` / `probit` | `sp.logit`, `sp.probit` | `logit`, `probit` |
# | `mfx::logitmfx(..., atmean=FALSE)` | `sp.margins` | `margins, dydx(*)` |
# | `censReg`, `survreg(Surv(..., type="left"))` | `sp.tobit(..., ll=0)` | `tobit, ll(0)` |
# | `censReg::margEff` | `sp.margins(..., predict="ystar(0,.)", method="mem")` | `margins, dydx(*) predict(ystar(0,.)) atmeans` |
# | `glm(..., family=poisson)` / `quasipoisson` | `sp.poisson`, `sp.glm(..., scale="x2")` | `poisson`, `glm, scale(x2)` |
# | `survreg(Surv(..., type="right"))` | `sp.intreg` | `intreg` |
# | `sampleSelection::selection(..., method="2step")` | `sp.heckman` | `heckman, twostep` |
#
# Original code for this chapter:
# [`URfIE-downloads/17/`](original/URfIE-downloads/17/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from hr_data import data
from hrfit import Fit, scalars, vector


# %%
def without(res, *drop):
    """The coefficients of a fit without its ancillary terms (sigma, the
    inverse Mills ratio), which Stata stores in a separate equation."""
    keep = [k for k in res.params.index if k not in drop]
    return Fit(res.params[keep], res.std_errors[keep], int(res.nobs))


def term(res, name, label):
    """One ancillary term of a fit, with its standard error, under a label
    that `tools/compare.py` does not set aside as auxiliary."""
    return Fit(pd.Series({label: res.params[name]}), pd.Series({label: res.std_errors[name]}),
               int(res.nobs))


def margins_fit(tab, n):
    return Fit(pd.Series(tab["dy/dx"].to_numpy(), index=tab["variable"]),
               pd.Series(tab["se"].to_numpy(), index=tab["variable"]), n)


# %% [markdown]
# ## 17.1 Binary responses
#
# ### `Example-17-1-1.R` — linear probability model of married women's labor force participation
#
# `coeftest(linprob, vcov=hccm)`: HC3 standard errors.
#
# Stata: `regress inlf nwifeinc educ exper expersq age kidslt6 kidsge6, vce(hc3)`.

# %%
mroz = data("mroz")
f17 = "nwifeinc + educ + exper + I(exper**2) + age + kidslt6 + kidsge6"
ex17_1_1 = sp.regress("inlf ~ " + f17, data=mroz, robust="hc3")
print(ex17_1_1.summary())

# %% [markdown]
# ### `Example-17-1-2.R` — predictions of the LPM for two extreme women
#
# The first prediction is below zero, the second above one.
#
# Stata: two new rows, `predict`.

# %%
X_new = pd.DataFrame({"nwifeinc": [100, 0], "educ": [5, 17], "exper": [0, 30], "age": [20, 52],
                      "kidslt6": [2, 0], "kidsge6": [0, 0]})
ex17_1_2 = vector("pr", ex17_1_1.predict(X_new))
print(ex17_1_2.params)

# %% [markdown]
# ### `Example-17-1-3.R`, `Example-17-1-4.R` — logit and probit
#
# The book prints the log likelihood and McFadden's pseudo R² (one minus
# the ratio of the deviances); both are in `model_info`.
#
# Stata: `logit inlf ...`, `probit inlf ...`; `e(ll)`, `e(r2_p)`.

# %%
ex17_1_3 = sp.logit("inlf ~ " + f17, data=mroz)
ex17_1_4 = sp.probit("inlf ~ " + f17, data=mroz)
print(sp.regtable(ex17_1_3, ex17_1_4, model_labels=["logit", "probit"]))
ex17_1_3_fit = scalars(llf=ex17_1_3.model_info["ll"], prsquared=ex17_1_3.model_info["pseudo_r2"])
ex17_1_4_fit = scalars(llf=ex17_1_4.model_info["ll"], prsquared=ex17_1_4.model_info["pseudo_r2"])
print(pd.DataFrame({"logit": ex17_1_3_fit.params, "probit": ex17_1_4_fit.params}))

# %% [markdown]
# ### `Example-17-1-5.R` — likelihood ratio tests
#
# The overall LR test of the probit (`lrtest(probitres)`, the difference of
# the deviances), and the test of `exper`, its square and `age`. In the
# book's code the restricted model of the second test is a **logit**
# (`family=binomial(link=logit)`) while the full model is the probit, so
# `lrtest(restr, probitres)` compares two different models; the numbers
# below follow the code. (With a restricted probit, as in Wooldridge,
# the statistic is printed for comparison.)
#
# Stata: `e(chi2)` after `probit`; 2 × (`e(ll)` of the probit − `e(ll)` of the restricted logit).

# %%
llr1 = 2 * (ex17_1_4.model_info["ll"] - ex17_1_4.model_info["ll_null"])
ex17_1_5_llr = scalars(llr=llr1, pval=ex17_1_4.model_info["lr_pvalue"])
restr = sp.logit("inlf ~ nwifeinc + educ + kidslt6 + kidsge6", data=mroz)
llr2 = 2 * (ex17_1_4.model_info["ll"] - restr.model_info["ll"])
ex17_1_5_lr = scalars(llr=llr2, pval=1 - stats.chi2.cdf(llr2, 3))
print(f"LR (all slopes) = {llr1:.4f}; LR (restricted logit vs probit) = {llr2:.4f}")
restr_probit = sp.probit("inlf ~ nwifeinc + educ + kidslt6 + kidsge6", data=mroz)
print("with a restricted probit:", sp.lrtest(restr_probit, ex17_1_4))

# %% [markdown]
# ### `Example-17-1-6.R` — predictions of LPM, logit and probit
#
# Stata: `predict ..., xb` after `regress`; `predict ..., pr` after `logit` and `probit`.

# %%
ex17_1_6_lin = ex17_1_2
ex17_1_6_logit = vector("pr", ex17_1_3.predict(X_new))
ex17_1_6_probit = vector("pr", ex17_1_4.predict(X_new))
print(pd.DataFrame({"LPM": ex17_1_6_lin.params, "logit": ex17_1_6_logit.params,
                    "probit": ex17_1_6_probit.params}))

# %% [markdown]
# ### `Example-17-1-7.R` — average partial effects by hand
#
# Each coefficient times the average density at the linear index.
#
# Stata: `predict xb, xb`, the average of the density.

# %%
ex17_1_7_lin = ex17_1_1
names = list(ex17_1_3.params.index)
Xm = np.column_stack([np.ones(len(mroz))] + [mroz.eval(n.replace("I(exper ** 2)", "exper**2"))
                                             for n in names[1:]])
factor_logit = np.mean(stats.logistic.pdf(Xm @ ex17_1_3.params.to_numpy()))
factor_probit = np.mean(stats.norm.pdf(Xm @ ex17_1_4.params.to_numpy()))
ex17_1_7_logit_manual = scalars(**(ex17_1_3.params * factor_logit))
ex17_1_7_probit_manual = scalars(**(ex17_1_4.params * factor_probit))
print(pd.DataFrame({"LPM": ex17_1_1.params, "logit": ex17_1_7_logit_manual.params,
                    "probit": ex17_1_7_probit_manual.params}).round(4))

# %% [markdown]
# ### `Example-17-1-8.R` — average partial effects with standard errors
#
# `mfx::logitmfx(..., atmean=FALSE)` averages the partial effects over the
# sample and differentiates each column of the model matrix on its own, so
# `I(exper^2)` is treated as a variable of its own. With `expersq` as a
# column of the data, `sp.margins` does the same (with `I(exper**2)` in the
# formula it would differentiate through the square instead, as Stata's
# `c.exper##c.exper`).
#
# Stata: `logit inlf nwifeinc educ exper expersq age kidslt6 kidsge6`, `margins, dydx(*)`.

# %%
mroz["expersq"] = mroz["exper"] ** 2
f17_sq = "nwifeinc + educ + exper + expersq + age + kidslt6 + kidsge6"
logit_sq = sp.logit("inlf ~ " + f17_sq, data=mroz)
ex17_1_8 = margins_fit(sp.margins(logit_sq, data=mroz), len(mroz))
print(pd.DataFrame({"APE": ex17_1_8.params, "se": ex17_1_8.std_errors}).round(4))

# %% [markdown]
# ## 17.2 Count data: the Poisson regression model
#
# ### `Example-17-3-1.R`, `Example-17-3-2.R` — number of arrests
#
# OLS, Poisson, and quasi-Poisson (`family=quasipoisson`: the Poisson
# variance scaled by the Pearson χ² dispersion).
#
# Stata: `regress narr86 ...`, `poisson narr86 ...`, `glm narr86 ..., family(poisson) scale(x2)`.

# %%
crime1 = data("crime1")
f17_3 = "narr86 ~ pcnv + avgsen + tottime + ptime86 + qemp86 + inc86 + black + hispan + born60"
ex17_3_lin = sp.regress(f17_3, data=crime1)
ex17_3_poisson = sp.poisson(f17_3, data=crime1)
ex17_3_qpoisson = sp.glm(f17_3, data=crime1, family="poisson", scale="x2")
print(sp.regtable(ex17_3_lin, ex17_3_poisson, ex17_3_qpoisson,
                  model_labels=["OLS", "Poisson", "quasi-Poisson"]))

# %% [markdown]
# ## 17.3 Corner solution responses: the Tobit model
#
# ### `Example-17-2.R`, `Example-17-2-survreg.R` — married women's annual labor supply
#
# The Tobit model with censoring at zero hours, by `censReg` and by
# `survreg` (the same estimates; `censReg` reports log σ, `survreg` the
# log of its "scale" σ). `sp.tobit` reports σ. Then `margEff`: the partial
# effects on E(y) at the means of the regressors, again with `I(exper^2)`
# as a variable of its own.
#
# Stata: `tobit hours nwifeinc educ exper expersq age kidslt6 kidsge6, ll(0)`;
# σ is the square root of `var(e.hours)`; `margins, dydx(*) predict(ystar(0,.)) atmeans`.

# %%
tob = sp.tobit(mroz, formula="hours ~ " + f17_sq, ll=0)
print(tob.summary())
ex17_2 = without(tob, "sigma")
ex17_2_sigma = term(tob, "sigma", "sigma_hat")
ex17_2_margeff = margins_fit(sp.margins(tob, data=mroz, predict="ystar(0,.)", method="mem"),
                             len(mroz))
print(pd.DataFrame({"margEff": ex17_2_margeff.params, "se": ex17_2_margeff.std_errors}).round(4))

# %% [markdown]
# ## 17.4 Censored and truncated regression models
#
# ### `Example-17-4.R` — duration of recidivism
#
# The log duration until re-arrest is right-censored for those not
# arrested again during the follow-up. The book's
# `survreg(Surv(log(durat), uncensored, type="right") ~ ...)` is interval
# regression with an open upper bound (`NaN`) for the censored.
#
# Stata: `generate ub = cond(cens, ., ldurat)`, `intreg ldurat ub workprg ... age`.

# %%
recid = data("recid")
recid["ldurat"] = np.log(recid["durat"])
recid["ub"] = np.where(recid["cens"] != 0, np.nan, recid["ldurat"])
x17_4 = ["workprg", "priors", "tserved", "felon", "alcohol", "drugs", "black", "married", "educ", "age"]
cens = sp.intreg(recid, y_lower="ldurat", y_upper="ub", x=x17_4)
print(cens.summary())
ex17_4 = without(cens, "sigma")
ex17_4_sigma = term(cens, "sigma", "sigma_hat")

# %% [markdown]
# ## 17.5 Sample selection corrections
#
# ### `Example-17-5.R` — wage offer equation for married women (Heckit)
#
# `selection(..., method="2step")`: the probit of participation, then OLS of
# log wage on the regressors and the inverse Mills ratio for the women who
# work, with standard errors corrected for the estimated ratio.
#
# Stata: `heckman lwage educ exper expersq, select(inlf = educ exper expersq nwifeinc age kidslt6 kidsge6) twostep`.

# %%
heck = sp.heckman(mroz, y="lwage", x=["educ", "exper", "expersq"], select="inlf",
                  z=["educ", "exper", "expersq", "nwifeinc", "age", "kidslt6", "kidsge6"])
print(heck.summary())
ex17_5_heckman = without(heck, "lambda (IMR)")
ex17_5_heckman_lambda = term(heck, "lambda (IMR)", "lambda_hat")

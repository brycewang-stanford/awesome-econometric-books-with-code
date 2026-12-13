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
# # Chapter 5 — Models of Microeconometrics
#
# Kleiber and Zeileis, *Applied Econometrics with R* (2008), Chapter 5, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). R code:
# `demo("Ch-Microeconometrics", package = "AER")`; Stata reference:
# [`stata/ch05.do`](stata/ch05.do).
#
# Binary choice (probit and logit), count data (Poisson, negative binomial,
# zero-inflated and hurdle models), censored data (tobit) and multinomial
# and ordered responses.
#
# Original code for this chapter:
# [`Ch-Microeconometrics.R`](original/demo/Ch-Microeconometrics.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from kz_data import load
from kzfit import Fit, scalars

# %% [markdown]
# ## 5.2 Binary dependent variables
#
# Labour force participation of 872 Swiss women (`SwissLabor`).
# R: `glm(participation ~ . + I(age^2), family = binomial(link = "probit"))`.

# %%
swiss = load("SwissLabor")
swiss["part"] = (swiss["participation"] == "yes").astype(float)
swiss["foreignyes"] = (swiss["foreign"] == "yes").astype(float)
swiss["age2"] = swiss["age"] ** 2
f_probit = "part ~ income + age + education + youngkids + oldkids + foreignyes + age2"
# Stata: probit part income age education youngkids oldkids foreignyes age2
swiss_probit = sp.probit(f_probit, data=swiss)
sec5_2_probit = swiss_probit
print(swiss_probit.summary())

# %% [markdown]
# The two logits behind the book's spine plots of participation against
# education and against age.

# %%
sec5_2_logit_edu = sp.logit("part ~ education + I(education**2)", data=swiss)
sec5_2_logit_age = sp.logit("part ~ age + age2", data=swiss)

# %% [markdown]
# **Effects.** The average of the normal density at the fitted index
# times the coefficients, and the effects at the means of the regressors
# for a Swiss and for a foreign woman.

# %%
xb = np.asarray(swiss_probit.predict(what="link"))
fav = stats.norm.pdf(xb).mean()
print(fav * swiss_probit.params)
# Stata: predict xb, xb; mean of normalden(xb) times _b
sec5_2_fav = fav

means = swiss[["income", "age", "education", "youngkids", "oldkids"]].mean()
av = pd.DataFrame([means, means])
av["foreignyes"] = [0.0, 1.0]
av["age2"] = av["age"] ** 2
dens = stats.norm.pdf(np.asarray(swiss_probit.predict(data=av, what="link")))
print(pd.DataFrame({"swiss": dens[0] * swiss_probit.params, "foreign": dens[1] * swiss_probit.params}).drop(
    "foreignyes"))
sec5_2_av = scalars(swiss=dens[0], foreign=dens[1])

# %% [markdown]
# **Goodness of fit.** McFadden's pseudo-R², the confusion matrix at a
# cut-off of 0.5, the deviance and Pearson's statistic.

# %%
# Stata: e(r2_p)
sec5_2_r2_mcfadden = swiss_probit.diagnostics["Pseudo R-squared"]
p_hat = np.asarray(swiss_probit.predict())
pred = (p_hat > 0.5).astype(float)
y = swiss["part"].to_numpy()
tab = pd.crosstab(pd.Series(y, name="true"), pd.Series(pred, name="pred"))
print(tab)
sec5_2_confusion = scalars(n00=tab.loc[0, 0], n01=tab.loc[0, 1], n10=tab.loc[1, 0], n11=tab.loc[1, 1])
sec5_2_deviance = -2 * swiss_probit.diagnostics["Log-Likelihood"]
sec5_2_pearson = float(np.sum((y - p_hat) ** 2 / (p_hat * (1 - p_hat))))
print(sec5_2_r2_mcfadden, sec5_2_deviance, sec5_2_pearson)

# %% [markdown]
# **(Quasi-)complete separation.** Murder rates in 44 US states, 1950: every
# southern state executed. R's `glm` reports a huge, ever-growing
# coefficient for `southern`; Stata's `logit` drops the variable and the
# 15 southern states, which it predicts perfectly, and so does `sp.logit`
# (`perfect_prediction="drop"`, the default).

# %%
murder = load("MurderRates")
murder["executed"] = (murder["executions"] > 0).astype(float)
murder["southernyes"] = (murder["southern"] == "yes").astype(float)
print(pd.crosstab(murder["executed"], murder["southernyes"]))
# Stata: logit executed time income noncauc lfp southernyes
sec5_2_murder = sp.logit("executed ~ time + income + noncauc + lfp + southernyes", data=murder)
print(sec5_2_murder.summary())

# %% [markdown]
# ## 5.3 Regression models for count data
#
# Recreational boating trips to Lake Somerville, Texas (`RecreationDemand`).

# %%
rd = load("RecreationDemand")
rd["skiyes"] = (rd["ski"] == "yes").astype(float)
rd["userfeeyes"] = (rd["userfee"] == "yes").astype(float)
X = ["quality", "skiyes", "income", "userfeeyes", "costC", "costS", "costH"]
f_rd = "trips ~ " + " + ".join(X)
# Stata: poisson trips quality skiyes income userfeeyes costC costS costH
rd_pois = sp.poisson(f_rd, data=rd)
sec5_3_pois = rd_pois
sec5_3_pois_ll = rd_pois.diagnostics["Log-Likelihood"]
print(rd_pois.summary())

# %% [markdown]
# `dispersiontest()`: the Cameron–Trivedi test, `sp.dispersiontest`
# (R AER's). The default (`trafo = NULL`) is the auxiliary regression of
# `((y - mu)^2 - y) / mu` on a constant; `trafo = 2` regresses it on `mu`
# without a constant. Stata has no command for it: the same auxiliary
# regressions with `regress`. `sp.poisson` also reports the second.

# %%
mu = np.asarray(rd_pois.predict())
# Stata: regress z ; regress z mu, noconstant   (z = ((trips - mu)^2 - trips) / mu)
ct1 = sp.dispersiontest(rd_pois)
ct2 = sp.dispersiontest(rd_pois, trafo=2)
sec5_3_disp1 = scalars(dispersion=ct1["estimate"], z=ct1["statistic"])
sec5_3_disp2 = scalars(a=ct2["estimate"], z=ct2["statistic"])
print(sec5_3_disp1.params.to_dict(), sec5_3_disp2.params.to_dict())
print(rd_pois.diagnostics["Overdispersion test (C-T)"], rd_pois.diagnostics["Overdispersion alpha (C-T)"])

# %%
# R: glm.nb(trips ~ ., data = RecreationDemand); Stata: nbreg trips ...
rd_nb = sp.nbreg(f_rd, data=rd)
sec5_3_nb = rd_nb
sec5_3_nb_ll = rd_nb.diagnostics["Log-Likelihood"]
print(rd_nb.summary())

# %% [markdown]
# **Sandwich standard errors.** `sandwich(rd_pois)` has no small-sample
# factor; Stata's `vce(robust)` multiplies by n/(n - 1), and so does
# `sp.poisson(robust="robust")`; `robust="hc0"` is the book's. The outer
# product of gradients (`vcovOPG`) is `sp.poisson(robust="opg")`, Stata's
# `vce(opg)`.

# %%
# Stata: poisson ..., vce(robust)
sec5_3_pois_robust = sp.poisson(f_rd, data=rd, robust="robust")
sec5_3_pois_hc0 = sp.poisson(f_rd, data=rd, robust="hc0")
# Stata: poisson ..., vce(opg)
sec5_3_pois_opg = sp.poisson(f_rd, data=rd, robust="opg")
print(pd.DataFrame({"ML": rd_pois.std_errors, "sandwich": sec5_3_pois_hc0.std_errors,
                    "OPG": sec5_3_pois_opg.std_errors}).round(3).T)

# %%
# Observed and expected frequencies of 0, ..., 9 trips under the Poisson fit
obs = rd["trips"].value_counts().sort_index().reindex(range(10), fill_value=0)
exp_ = [stats.poisson.pmf(x, mu).sum() for x in range(10)]
print(pd.DataFrame({"obs": obs.to_numpy(), "exp": np.round(exp_)}, index=range(10)).T)
sec5_3_expected = scalars(**{f"e{x}": e for x, e in enumerate(exp_)})

# %% [markdown]
# **Zero-inflated negative binomial**, the inflation equation with
# `quality` and `income` (R: `zeroinfl(trips ~ . | quality + income,
# dist = "negbin")`; Stata: `zinb ..., inflate(quality income)`).

# %%
rd_zinb = sp.zinb(data=rd, y="trips", x=X, inflate=["quality", "income"])
print(rd_zinb.summary())
zp = rd_zinb.params
zs = rd_zinb.std_errors
order = X + ["Intercept", "inflate:quality", "inflate:income", "inflate:Intercept", "ln_alpha"]
sec5_3_zinb = Fit(zp[order].rename({"Intercept": "cons"}), zs[order].rename({"Intercept": "cons"}), nobs=len(rd))
sec5_3_zinb_ll = rd_zinb.diagnostics["Log-Likelihood"]

# %% [markdown]
# **Hurdle model.** The book's hurdle has a logit for zero versus positive
# with `quality` and `income`, and a zero-truncated negative binomial for
# the positive counts with all regressors (R: `hurdle(trips ~ . | quality +
# income, dist = "negbin")`; StatsPAI: `sp.hurdle(zero=["quality",
# "income"])`). Stata has no hurdle count command, but the likelihood
# separates: the zero hurdle is `logit`, the count part `tnbreg, ll(0)` on
# the positive counts. The logit is also fitted on its own with `sp.logit`.

# %%
rd["positive"] = (rd["trips"] > 0).astype(float)
# Stata: logit positive quality income
sec5_3_hurdle_zero = sp.logit("positive ~ quality + income", data=rd)
print(sec5_3_hurdle_zero.params)

# R: hurdle(trips ~ . | quality + income, dist = "negbin")
rd_hurdle_book = sp.hurdle(data=rd, y="trips", x=X, zero=["quality", "income"], count_model="negbin")
print(rd_hurdle_book.summary())
hb, hbs = rd_hurdle_book.params, rd_hurdle_book.std_errors
zer = ["hurdle:quality", "hurdle:income", "hurdle:Intercept"]
# Stata: logit positive quality income
sec5_3_hurdle_book_zero = Fit(hb[zer].rename(lambda v: v.replace("hurdle:", "").replace("Intercept", "_cons")),
                              hbs[zer].rename(lambda v: v.replace("hurdle:", "").replace("Intercept", "_cons")),
                              nobs=len(rd))
cnt = [f"count:{v}" for v in X] + ["count:Intercept", "ln_alpha"]
# Stata: tnbreg trips quality ... if trips > 0, ll(0)
sec5_3_hurdle_book_count = Fit(hb[cnt].rename({"count:Intercept": "cons"}), hbs[cnt].rename({"count:Intercept": "cons"}),
                               nobs=int((rd["trips"] > 0).sum()))

# %% [markdown]
# The same model with all regressors in both parts (`sp.hurdle` without
# `zero=`).

# %%
rd_hurdle = sp.hurdle(data=rd, y="trips", x=X, count_model="negbin")
print(rd_hurdle.summary())

# %% [markdown]
# Every visitor who paid a user fee made at least one trip, so `userfeeyes`
# separates zero from positive in the hurdle part: its coefficient runs off
# (R's `hurdle` and `sp.hurdle` alike) and Stata's `logit` drops it. Only
# the count part, which the zero part does not affect, is compared.

# %%
hp, hs = rd_hurdle.params, rd_hurdle.std_errors
# Stata: tnbreg trips quality ... if trips > 0, ll(0)
sec5_3_hurdle_count = Fit(hp[cnt].rename({"count:Intercept": "cons"}), hs[cnt].rename({"count:Intercept": "cons"}),
                          nobs=int((rd["trips"] > 0).sum()))

# %% [markdown]
# ## 5.4 Censored dependent variables
#
# Fair's affairs data. R: `tobit(affairs ~ age + yearsmarried +
# religiousness + occupation + rating)`, left-censored at zero; then also
# right-censored at 4.

# %%
Affairs = load("Affairs")
xa = ["age", "yearsmarried", "religiousness", "occupation", "rating"]
# Stata: tobit affairs age yearsmarried religiousness occupation rating, ll(0)
aff_tob = sp.tobit(Affairs, y="affairs", x=xa, ll=0)
sec5_4_tobit = aff_tob
print(aff_tob.summary())
# Stata: tobit ..., ll(0) ul(4)
sec5_4_tobit2 = sp.tobit(Affairs, y="affairs", x=xa, ll=0, ul=4)
print(sec5_4_tobit2.params)

# %% [markdown]
# `linearHypothesis(aff_tob, c("age = 0", "occupation = 0"), vcov =
# sandwich)`: the Wald test with the sandwich covariance. `sandwich()` has
# no small-sample factor; Stata's `tobit, vce(robust)` multiplies by
# n/(n - 1), and so does `sp.tobit(vce="robust")`, so the Wald χ² below
# is the book's times n/(n − 1). Stata's `test` after `tobit` reports
# F = χ²/2.

# %%
# Stata: tobit ..., ll(0) vce(robust)
aff_tob_rob = sp.tobit(Affairs, y="affairs", x=xa, ll=0, vce="robust")
sec5_4_tobit_robust = aff_tob_rob
print(aff_tob_rob.std_errors)
# R: linearHypothesis(aff_tob, c("age = 0", "occupation = 0"), vcov = sandwich)
# Stata: test age occupation
lh = sp.test(aff_tob_rob, ["age = 0", "occupation = 0"])
sec5_4_tobit_lh = scalars(chi2=lh["statistic"])
print(lh)

# %% [markdown]
# ## 5.5 Extensions: multinomial and ordered responses
#
# Job category (custodial, admin, manage) of the male employees of a US
# bank (`BankWages`), on education and minority status.

# %%
bank = load("BankWages")
edcat = pd.cut(bank["education"], [0, 8, 12, 13, 15, 18, 21], labels=["8", "12", "13", "14-15", "16-18", "19-21"])
print(pd.crosstab(edcat, bank["job"], normalize="index").round(3))

males = bank[bank["gender"] == "male"].copy()
males["jobn"] = males["job"].cat.codes.astype(float)          # 0 custodial, 1 admin, 2 manage
males["minorityyes"] = (males["minority"] == "yes").astype(float)
# Stata: mlogit jobn education minorityyes, baseoutcome(0)
bank_mnl = sp.mlogit("jobn ~ education + minorityyes", data=males, base=0)
print(bank_mnl.summary())
mp, ms = bank_mnl.params, bank_mnl.std_errors
mn = ["[1.0]education", "[1.0]minorityyes", "[1.0]_cons", "[2.0]education", "[2.0]minorityyes", "[2.0]_cons"]
sec5_5_mnl = Fit(mp[mn].set_axis([f"t{j}" for j in range(6)]), ms[mn].set_axis([f"t{j}" for j in range(6)]),
                 nobs=bank_mnl.diagnostics["n_obs"])

# %%
# R: polr(job ~ education + minority, Hess = TRUE); Stata: ologit jobn education minorityyes
bank_polr = sp.ologit("jobn ~ education + minorityyes", data=males)
print(bank_polr.summary())
op, os_ = bank_polr.params, bank_polr.std_errors
on = ["education", "minorityyes", "/cut1", "/cut2"]
sec5_5_polr = Fit(op[on].set_axis(["education", "minorityyes", "cut1", "cut2"]),
                  os_[on].set_axis(["education", "minorityyes", "cut1", "cut2"]),
                  nobs=bank_polr.diagnostics["n_obs"])
# R: AIC(bank_mnl); AIC(bank_polr)
sec5_5_aic = scalars(mnl=bank_mnl.diagnostics["AIC"], polr=bank_polr.diagnostics["AIC"])
print(sec5_5_aic.params.to_dict())

# %%
PARITY_NOTES = {
    "sec5_3_zinb": "a flat ridge of the inflation equation: both programs report convergence and the log "
                   "likelihoods agree to 1e-11 (StatsPAI's -721.9513913063 is 8e-9 above Stata's), but "
                   "inflate_quality is -8.39682 vs Stata's -8.39632 (6e-5) and its standard error 4.1057 vs "
                   "4.1031 (6e-4)",
}

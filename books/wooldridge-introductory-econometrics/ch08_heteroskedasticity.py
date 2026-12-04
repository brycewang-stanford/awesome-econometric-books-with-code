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
# # Chapter 8 — Heteroskedasticity
#
# Wooldridge, *Introductory Econometrics: A Modern Approach* (7th ed.), Chapter 8,
# re-estimated with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Each example lists the Stata command it replaces; the do-file
# [`stata/ch08.do`](stata/ch08.do) runs the same examples, and
# [`parity/PARITY.md`](parity/PARITY.md) compares the two number by number.
#
# Heteroskedasticity-robust standard errors follow Stata's `robust` option,
# which is HC1 (`robust="hc1"` in StatsPAI). Weights passed to `sp.regress`
# are analytic weights, the same as Stata's `[aw=]`.
#
# Original code for this chapter:
# [`../heiss-using-python-intro-econometrics/original/08/`](../heiss-using-python-intro-econometrics/original/08/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
import wooldridge as woo

# %% [markdown]
# ## Example 8.1 — Log wage equation with heteroskedasticity-robust standard errors
#
# Stata: `regress lwage marrmale marrfem singfem educ exper expersq tenure tenursq`,
# then the same with `, robust`.

# %%
wage1 = woo.data("wage1")
wage1["marrmale"] = wage1["married"] * (1 - wage1["female"])
wage1["marrfem"] = wage1["married"] * wage1["female"]
wage1["singfem"] = (1 - wage1["married"]) * wage1["female"]

f8_1 = "np.log(wage) ~ marrmale + marrfem + singfem + educ + exper + expersq + tenure + tenursq"
ex8_1 = sp.regress(f8_1, data=wage1)
ex8_1_robust = sp.regress(f8_1, data=wage1, robust="hc1")
print(sp.regtable(ex8_1, ex8_1_robust, model_labels=["Usual SE", "Robust SE"]))

# %% [markdown]
# The coefficients are identical; only the standard errors change, and here
# the robust ones are close to the usual ones.
#
# ## Example 8.2 — Heteroskedasticity-robust F statistic
#
# Spring-semester students in `gpa3`. Do `black` and `white` matter jointly?
#
# Stata: `regress cumgpa sat hsperc tothrs female black white if spring == 1, robust`
# followed by `test black white`.

# %%
gpa3 = woo.data("gpa3").query("spring == 1")
f8_2 = "cumgpa ~ sat + hsperc + tothrs + female + black + white"
ex8_2 = sp.regress(f8_2, data=gpa3)
ex8_2_robust = sp.regress(f8_2, data=gpa3, robust="hc1")
print(sp.regtable(ex8_2, ex8_2_robust, model_labels=["Usual SE", "Robust SE"]))

ex8_2_f_usual = sp.test(ex8_2, ["black = 0", "white = 0"])
ex8_2_f_robust = sp.test(ex8_2_robust, ["black = 0", "white = 0"])
print(f"usual F  = {ex8_2_f_usual['statistic']:.3f} (p = {ex8_2_f_usual['pvalue']:.3f})")
print(f"robust F = {ex8_2_f_robust['statistic']:.3f} (p = {ex8_2_f_robust['pvalue']:.3f})")

# %% [markdown]
# Neither test rejects: race has no joint effect on cumulative GPA once the
# other factors are controlled for.
#
# ## Example 8.3 — Heteroskedasticity-robust LM statistic
#
# Are `avgsen` and `avgsen²` jointly significant in the arrest equation?
# The robust LM statistic takes four regressions (Wooldridge, Section 8.2):
#
# 1. estimate the restricted model and keep its residuals $\tilde u$;
# 2. regress each excluded variable on the included ones and keep the residuals $\tilde r_j$;
# 3. regress 1 on $\tilde u \tilde r_1, \tilde u \tilde r_2$ without a constant;
# 4. $LM = n - SSR$ of that last regression, $\chi^2_2$ under $H_0$.

# %%
crime1 = woo.data("crime1")
crime1["avgsensq"] = crime1["avgsen"] ** 2
included = "pcnv + ptime86 + qemp86 + inc86 + black + hispan"

# The unrestricted model, with usual and robust standard errors
# Stata: `regress narr86 pcnv avgsen avgsensq ptime86 qemp86 inc86 black hispan[, vce(robust)]`
full = "narr86 ~ pcnv + avgsen + avgsensq + ptime86 + qemp86 + inc86 + black + hispan"
ex8_3_full = sp.regress(full, data=crime1)
ex8_3_full_robust = sp.regress(full, data=crime1, robust="hc1")
print(sp.regtable(ex8_3_full, ex8_3_full_robust, model_labels=["usual SE", "robust SE"]))

# %%
restricted = sp.regress(f"narr86 ~ {included}", data=crime1)
crime1["utilde"] = restricted.residuals()

# usual LM: N R-squared of the residuals on all regressors
aux = sp.regress(f"utilde ~ {included} + avgsen + avgsensq", data=crime1)
ex8_3_lm_usual = aux.nobs * aux.r2

# robust LM
crime1["r1"] = sp.regress(f"avgsen ~ {included}", data=crime1).residuals()
crime1["r2"] = sp.regress(f"avgsensq ~ {included}", data=crime1).residuals()
crime1["ur1"] = crime1["utilde"] * crime1["r1"]
crime1["ur2"] = crime1["utilde"] * crime1["r2"]
crime1["one"] = 1.0
lm_aux = sp.regress("one ~ 0 + ur1 + ur2", data=crime1)
ex8_3_lm_robust = lm_aux.nobs - float(np.sum(lm_aux.residuals() ** 2))
print(f"usual LM  = {ex8_3_lm_usual:.3f}")
print(f"robust LM = {ex8_3_lm_robust:.3f}")

# %% [markdown]
# ## Example 8.4 — Heteroskedasticity in housing price equations
#
# The Breusch-Pagan test regresses the squared OLS residuals on the regressors.
# Wooldridge reports the F statistic and the LM ($n R^2$, Koenker) form;
# `sp.estat(..., "hettest")` gives the LM form by default and the F form with
# `version="fstat"`.
#
# Stata: `regress price lotsize sqrft bdrms` then `estat hettest, rhs iid`
# (LM) and `estat hettest, rhs fstat` (F). Stata's plain `estat hettest` is a
# different test: the original normal-errors version on the fitted values.

# %%
hprice1 = woo.data("hprice1")
ex8_4 = sp.regress("price ~ lotsize + sqrft + bdrms", data=hprice1)
print(ex8_4.summary())

ex8_4_bp_lm = sp.estat(ex8_4, "hettest", print_results=False)
ex8_4_bp_f = sp.estat(ex8_4, "hettest", version="fstat", print_results=False)
print(f"BP LM = {ex8_4_bp_lm['statistic']:.2f} (p = {ex8_4_bp_lm['pvalue']:.4f})")
print(f"BP F  = {ex8_4_bp_f['statistic']:.2f} (p = {ex8_4_bp_f['pvalue']:.4f})")

# %% [markdown]
# Strong evidence of heteroskedasticity in the level model. In logs it goes away:
#
# Stata: `regress lprice llotsize lsqrft bdrms` then `estat hettest, rhs iid`

# %%
ex8_4_log = sp.regress("np.log(price) ~ np.log(lotsize) + np.log(sqrft) + bdrms", data=hprice1)
ex8_4_log_bp_lm = sp.estat(ex8_4_log, "hettest", print_results=False)
print(f"BP LM (log model) = {ex8_4_log_bp_lm['statistic']:.2f} (p = {ex8_4_log_bp_lm['pvalue']:.4f})")

# %% [markdown]
# ## Example 8.5 — Special form of the White test in the log housing price equation
#
# Regress $\hat u^2$ on $\hat y$ and $\hat y^2$: two restrictions whatever the
# number of regressors.
#
# Stata: `predict lyhat`, `generate lyhatsq = lyhat^2`, `estat hettest lyhat lyhatsq, iid`

# %%
ex8_5_white = sp.estat(ex8_4_log, "white", variables="fitted", print_results=False)
print(f"White (special form) LM = {ex8_5_white['statistic']:.2f} (p = {ex8_5_white['pvalue']:.3f})")

# %% [markdown]
# ## Example 8.6 — Financial wealth equation (weighted least squares)
#
# Single-person households in `401ksubs`. The variance of `nettfa` is assumed
# proportional to income, so the WLS weights are $1/inc$.
#
# Stata: `regress nettfa inc [aw = 1/inc] if fsize == 1`

# %%
k401 = woo.data("401ksubs").query("fsize == 1").copy()
k401["w"] = 1 / k401["inc"]

ex8_6_ols1 = sp.regress("nettfa ~ inc", data=k401, robust="hc1")
ex8_6_wls1 = sp.regress("nettfa ~ inc", data=k401, weights="w")
f8_6 = "nettfa ~ inc + I((age - 25) ** 2) + male + e401k"
ex8_6_ols2 = sp.regress(f8_6, data=k401, robust="hc1")
ex8_6_wls2 = sp.regress(f8_6, data=k401, weights="w")
print(sp.regtable(ex8_6_ols1, ex8_6_wls1, ex8_6_ols2, ex8_6_wls2,
                  model_labels=["OLS", "WLS", "OLS", "WLS"]))

# %% [markdown]
# Table 8.1 reports robust standard errors for OLS and usual ones for WLS.
# If the variance function is wrong, WLS still needs robust standard errors
# (Table 8.2):
#
# Stata: `regress nettfa inc age25sq male e401k [aw = 1/inc] if fsize == 1, robust`

# %%
ex8_6_wls2_robust = sp.regress(f8_6, data=k401, weights="w", robust="hc1")
print(sp.regtable(ex8_6_wls2, ex8_6_wls2_robust, model_labels=["WLS, usual SE", "WLS, robust SE"]))

# %% [markdown]
# ## Example 8.7 — Demand for cigarettes (feasible GLS)
#
# Stata: `regress cigs lincome lcigpric educ age agesq restaurn`, then
# `estat hettest, rhs iid`.

# %%
smoke = woo.data("smoke")
f8_7 = "cigs ~ lincome + lcigpric + educ + age + agesq + restaurn"
ex8_7_ols = sp.regress(f8_7, data=smoke)
print(ex8_7_ols.summary())
ex8_7_bp_lm = sp.estat(ex8_7_ols, "hettest", print_results=False)
print(f"BP LM = {ex8_7_bp_lm['statistic']:.2f} (p = {ex8_7_bp_lm['pvalue']:.2e})")

# %% [markdown]
# FGLS: regress $\log(\hat u^2)$ on the regressors, take $\hat h = \exp(\hat g)$,
# and run WLS with weights $1/\hat h$.
#
# Stata: `predict u, resid`, `gen logu2 = log(u^2)`, `regress logu2 lincome ...`,
# `predict g`, `gen h = exp(g)`, `regress cigs lincome ... [aw = 1/h]`

# %%
smoke["logu2"] = np.log(ex8_7_ols.residuals() ** 2)
var_fn = sp.regress("logu2 ~ lincome + lcigpric + educ + age + agesq + restaurn", data=smoke)
smoke["w"] = 1 / np.exp(var_fn.fitted_values())
ex8_7_fgls = sp.regress(f8_7, data=smoke, weights="w")
print(sp.regtable(ex8_7_ols, ex8_7_fgls, model_labels=["OLS", "FGLS"]))

# %% [markdown]
# FGLS makes the income effect significant and the restaurant-smoking
# restriction effect more precise.
#
# ## Example 8.8 — Labor force participation of married women (LPM)
#
# The linear probability model is heteroskedastic by construction, so robust
# standard errors are the natural choice.
#
# Stata: `regress inlf nwifeinc educ exper expersq age kidslt6 kidsge6, robust`

# %%
mroz = woo.data("mroz")
f8_8 = "inlf ~ nwifeinc + educ + exper + expersq + age + kidslt6 + kidsge6"
ex8_8 = sp.regress(f8_8, data=mroz)
ex8_8_robust = sp.regress(f8_8, data=mroz, robust="hc1")
print(sp.regtable(ex8_8, ex8_8_robust, model_labels=["Usual SE", "Robust SE"]))

# %% [markdown]
# ## Example 8.9 — Determinants of personal computer ownership (WLS for the LPM)
#
# The LPM variance is $p(x)(1-p(x))$. All fitted values fall inside (0, 1),
# so $\hat h = \hat y (1 - \hat y)$ can be used as the variance function.
#
# Stata: `gen parcoll = (fathcoll == 1 | mothcoll == 1)`,
# `regress PC hsGPA ACT parcoll`, `predict yhat`, `gen h = yhat*(1-yhat)`,
# `regress PC hsGPA ACT parcoll [aw = 1/h]`

# %%
gpa1 = woo.data("gpa1")
gpa1["parcoll"] = ((gpa1["fathcoll"] == 1) | (gpa1["mothcoll"] == 1)).astype(int)
ex8_9_ols = sp.regress("PC ~ hsGPA + ACT + parcoll", data=gpa1)
yhat = ex8_9_ols.fitted_values()
print(f"fitted values range: [{yhat.min():.3f}, {yhat.max():.3f}]")
gpa1["w"] = 1 / (yhat * (1 - yhat))
ex8_9_wls = sp.regress("PC ~ hsGPA + ACT + parcoll", data=gpa1, weights="w")
print(sp.regtable(ex8_9_ols, ex8_9_wls, model_labels=["OLS", "WLS"]))

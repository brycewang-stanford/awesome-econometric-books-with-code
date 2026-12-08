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
# Heiss and Brunner, *Using Julia for Introductory Econometrics*,
# Chapter 17, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch17.do`](stata/ch17.do).
#
# The book fits logit, probit and Poisson with GLM.jl (`glm(..., Binomial(),
# LogitLink())`), writes the Tobit and censored regression log likelihoods
# itself and maximizes them with Optim.jl's Newton method, and computes the
# Heckman correction in two OLS/probit steps. StatsPAI has the estimators: `sp.logit`, `sp.probit`,
# `sp.tobit`, `sp.poisson`, `sp.glm`, `sp.intreg` (censored regression, as
# Stata `intreg`), `sp.truncreg` and `sp.heckman`.
#
# Original code for this chapter: [`17/`](original/JlSource/17/)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from hj_data import data, save_draws
from hjfit import Fit, scalars, vector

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
# ### `Example-17-1-1.jl` — linear probability model of married women's labor force participation
#
# White's heteroskedasticity-robust (HC0) standard errors, the book's
# `calc-white-se.jl` of Chapter 8, as the LPM's errors are heteroskedastic
# by construction.
#
# Stata: `regress inlf nwifeinc educ exper expersq age kidslt6 kidsge6, vce(robust)`,
# rescaled to HC0.

# %%
mroz = data("mroz")
f17 = "nwifeinc + educ + exper + I(exper**2) + age + kidslt6 + kidsge6"
ex17_1_1 = sp.regress("inlf ~ " + f17, data=mroz, robust="hc0")
print(ex17_1_1.summary())

# %% [markdown]
# ### `Example-17-1-2.jl` — predictions of the LPM for two extreme women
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
# ### `Example-17-1-3.jl`, `Example-17-1-4.jl` — logit and probit
#
# The log likelihood and McFadden's pseudo R² are in `model_info`.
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
# ### `Example-17-1-5.jl` — likelihood ratio tests after probit
#
# The overall LR test, and the LR test that `exper`, its square and `age`
# have no effect (the book: twice the difference of the log likelihoods,
# from the deviances of GLM.jl).
#
# Stata: `e(chi2)` after `probit`; `lrtest full restricted`.

# %%
llr1_manual = 2 * (ex17_1_4.model_info["ll"] - ex17_1_4.model_info["ll_null"])
ex17_1_5_llr = scalars(llr=llr1_manual, pval=ex17_1_4.model_info["lr_pvalue"])
probit_restr = sp.probit("inlf ~ nwifeinc + educ + kidslt6 + kidsge6", data=mroz)
llr2_manual = 2 * (ex17_1_4.model_info["ll"] - probit_restr.model_info["ll"])
pval2_manual = 1 - stats.chi2.cdf(llr2_manual, 3)
ex17_1_5_lr = scalars(llr=llr2_manual, pval=pval2_manual)
print(f"LR (all slopes) = {llr1_manual:.4f}; LR (exper, exper^2, age) = {llr2_manual:.4f} "
      f"(p = {pval2_manual:.3g})")
print(sp.lrtest(probit_restr, ex17_1_4))

# %% [markdown]
# ### `Example-17-1-6.jl` — predictions of LPM, logit and probit
#
# Stata: `predict ..., xb` after `regress`; `predict ..., pr` after `logit` and `probit`.

# %%
ex17_1_6_lin = ex17_1_2
ex17_1_6_logit = vector("pr", ex17_1_3.predict(X_new))
ex17_1_6_probit = vector("pr", ex17_1_4.predict(X_new))
print(pd.DataFrame({"LPM": ex17_1_6_lin.params, "logit": ex17_1_6_logit.params,
                    "probit": ex17_1_6_probit.params}))

# %% [markdown]
# ### `Example-17-1-7.jl` — average partial effects
#
# By hand, as in the book: each coefficient times the average density at
# the linear index. StatsPAI also computes them with standard errors,
# `sp.margins` (Stata `margins, dydx(*)`). `sp.margins` differentiates
# through `I(exper**2)`, so its `exper` effect includes the square term, as
# Stata's `c.exper##c.exper` does; the book's calculation treats `exper` and
# its square as two separate variables, and its `exper` effect is the
# by-hand one below.
#
# Stata: `predict xb, xb`, the average of the density, `margins, dydx(*)`.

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

ape_logit = sp.margins(ex17_1_3, data=mroz)
ape_probit = sp.margins(ex17_1_4, data=mroz)
ex17_1_7_logit = margins_fit(ape_logit, len(mroz))
ex17_1_7_probit = margins_fit(ape_probit, len(mroz))
print(pd.DataFrame({"logit": ex17_1_7_logit.params, "probit": ex17_1_7_probit.params}).round(4))

# %% [markdown]
# ### `Binary-Predictions.jl`, `Binary-Margeff.jl` — LPM, logit and probit on simulated data
#
# One draw of 100 observations: the fitted response probabilities and the
# partial effects of the three models. The draws use the book's seed with
# NumPy's generator and are saved, and the Stata run fits the same logit
# and probit.
#
# Stata: `logit y x`, `probit y x` on the saved draws.

# %%
np.random.seed(12345)
y = stats.binom.rvs(1, 0.5, size=100)
x = stats.norm.rvs(0, 1, size=100) + 2 * y
save_draws("ch17_binary", y, x)
sim_data = pd.DataFrame({"y": y, "x": x})
sim_lin = sp.regress("y ~ x", data=sim_data)
sec17_1_sim_logit = sp.logit("y ~ x", data=sim_data)
sec17_1_sim_probit = sp.probit("y ~ x", data=sim_data)

X_grid = pd.DataFrame({"x": np.linspace(min(x), max(x), 50)})
xb_logit = sec17_1_sim_logit.params["Intercept"] + sec17_1_sim_logit.params["x"] * x
xb_probit = sec17_1_sim_probit.params["Intercept"] + sec17_1_sim_probit.params["x"] * x
fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
ax[0].plot(x, y, color="grey", marker="o", linestyle="")
ax[0].plot(X_grid["x"], sim_lin.predict(X_grid), color="black", linestyle="-.", label="linear")
ax[0].plot(X_grid["x"], sec17_1_sim_logit.predict(X_grid), color="black", linewidth=0.5,
           label="logit")
ax[0].plot(X_grid["x"], sec17_1_sim_probit.predict(X_grid), color="black", linestyle="--",
           label="probit")
ax[0].set_xlabel("x"); ax[0].set_ylabel("y"); ax[0].legend()
ax[1].plot(x, np.repeat(sim_lin.params["x"], 100), color="black", marker="o", linestyle="",
           label="linear")
ax[1].plot(x, sec17_1_sim_logit.params["x"] * stats.logistic.pdf(xb_logit), color="black",
           marker="+", linestyle="", label="logit")
ax[1].plot(x, sec17_1_sim_probit.params["x"] * stats.norm.pdf(xb_probit), color="black",
           marker="*", linestyle="", label="probit")
ax[1].set_xlabel("x"); ax[1].set_ylabel("partial effects"); ax[1].legend()
plt.show()

# %% [markdown]
# ## 17.2 Count data: the Poisson regression model
#
# ### `Example-17-3.jl` — number of arrests
#
# OLS, Poisson, and quasi-Poisson (Poisson with the variance scaled by the
# Pearson χ² dispersion, the book's `glm(...).fit(scale="X2")`).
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
# ### `Tobit-CondMean.jl`, `Tobit-CondMean-Simulation.jl` — E(y*) and E(y) in the Tobit model
#
# Simulated data censored at zero, with the true conditional means, and the
# OLS and Tobit fits. The draws are saved; the Stata run fits the same
# Tobit.
#
# Stata: `tobit y x, ll(0)` on the saved draws.

# %%
np.random.seed(12345)
x = np.sort(stats.norm.rvs(0, 1, size=100) + 4)
xb = -4 + 1 * x
y_star = xb + stats.norm.rvs(0, 1, size=100)
save_draws("ch17_tobit", x, y_star)
y = np.copy(y_star)
y[y_star < 0] = 0
tobit_sim = pd.DataFrame({"x": x, "y": y, "y_star": y_star})
Ey = stats.norm.cdf(xb / 1) * xb + 1 * stats.norm.pdf(xb / 1)
sim_ols = sp.regress("y ~ x", data=tobit_sim)
sim_tobit = sp.tobit(tobit_sim, formula="y ~ x", ll=0)
sec17_3_sim_tobit = without(sim_tobit, "sigma")
yhat_tobit = sim_tobit.params.iloc[0] + sim_tobit.params["x"] * x  # the constant comes first

fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
for a in ax:
    a.axhline(y=0, linewidth=0.5, linestyle="-", color="grey")
    a.plot(x, y_star, color="black", marker="x", linestyle="", label="y*")
    a.plot(x, y, color="black", marker="+", linestyle="", label="y")
    a.set_xlabel("x"); a.set_ylabel("y")
ax[0].plot(x, xb, color="black", linestyle="-", label="E(y*)")
ax[0].plot(x, Ey, color="black", linestyle="--", label="E(y)")
ax[1].plot(x, sim_ols.fitted_values(), color="black", linestyle="-", label="OLS fit")
ax[1].plot(x, yhat_tobit, color="black", linestyle="--", label="Tobit fit")
ax[0].legend(); ax[1].legend()
plt.show()

# %% [markdown]
# ### `Example-17-2.jl` — married women's annual labor supply
#
# The Tobit model with censoring at zero hours. The book maximizes the
# likelihood itself, with log σ as the last parameter; `sp.tobit` reports σ.
#
# Stata: `tobit hours nwifeinc educ exper expersq age kidslt6 kidsge6, ll(0)`;
# σ is the square root of `var(e.hours)`.

# %%
tob = sp.tobit(mroz, formula="hours ~ " + f17, ll=0)
print(tob.summary())
ex17_2 = without(tob, "sigma")
ex17_2_sigma = term(tob, "sigma", "sigma_hat")

# %% [markdown]
# ## 17.4 Censored and truncated regression models
#
# ### `Example-17-4.jl` — duration of recidivism
#
# The log duration until re-arrest is right-censored for those not
# arrested again during the follow-up. Censored regression is interval
# regression with an open upper bound (`NaN`) for the censored.
#
# Stata: `generate ub = cond(cens, ., ldurat)`, `intreg ldurat ub workprg ... age`.

# %%
recid = data("recid")
recid["ub"] = np.where(recid["cens"] != 0, np.nan, recid["ldurat"])
x17_4 = ["workprg", "priors", "tserved", "felon", "alcohol", "drugs", "black", "married", "educ", "age"]
cens = sp.intreg(recid, y_lower="ldurat", y_upper="ub", x=x17_4)
print(cens.summary())
ex17_4 = without(cens, "sigma")
ex17_4_sigma = term(cens, "sigma", "sigma_hat")

# %% [markdown]
# ### `TruncReg-Simulation.jl` — truncated regression
#
# The same simulated data, now truncated: observations with y ≤ 0 are not
# in the sample. OLS on the truncated sample is biased; the book's figure
# draws the OLS line of the complete data for comparison (the book's
# `TruncReg-Simulation.jl` estimates no truncated regression model). Here
# `sp.truncreg` also estimates the truncated regression model on the
# observed sample.
#
# Stata: `truncreg y x if y > 0, ll(0)` on the saved draws.

# %%
compl = pd.DataFrame({"x": x, "y": y_star})
sample = compl.loc[y_star > 0]
trunc_ols = sp.regress("y ~ x", data=sample)
compl_ols = sp.regress("y ~ x", data=compl)
trunc = sp.truncreg(sample, formula="y ~ x", ll=0)
print(trunc.summary())
sec17_4_sim_truncreg = without(trunc, *[k for k in trunc.params.index if "sigma" in k])

plt.axhline(y=0, linewidth=0.5, linestyle="-", color="grey")
plt.plot(compl["x"], compl["y"], color="black", marker="o", fillstyle="none", linestyle="",
         label="all data")
plt.plot(sample["x"], sample["y"], color="black", marker="o", linestyle="", label="sample data")
plt.plot(sample["x"], trunc_ols.fitted_values(), color="black", linestyle="--", label="OLS fit")
plt.plot(compl["x"], compl_ols.fitted_values(), color="black", linestyle="-",
         label="OLS on all data")
plt.plot(compl["x"], trunc.params.iloc[0] + trunc.params.iloc[1] * compl["x"], color="black",
         linestyle=":", label="truncated regression")
plt.ylabel("y"); plt.xlabel("x"); plt.legend()
plt.show()

# %% [markdown]
# ## 17.5 Sample selection corrections
#
# ### `Example-17-5.jl` — wage offer equation for married women (Heckit)
#
# By hand, as in the book: the probit of participation, the inverse Mills
# ratio at its linear index, and OLS of log wage on the regressors and
# the ratio for the women who work (whose standard errors ignore the
# estimated ratio). `sp.heckman(method="twostep")` gives the same
# coefficients with the corrected standard errors of Stata's
# `heckman ..., twostep`.
#
# Stata: `probit inlf educ exper expersq nwifeinc age kidslt6 kidsge6`,
# `predict xb, xb`, `generate imr = normalden(xb)/normal(xb)`,
# `regress lwage educ exper expersq imr if inlf`;
# `heckman lwage educ exper expersq, select(inlf = educ exper expersq nwifeinc age kidslt6 kidsge6) twostep`.

# %%
sel = sp.probit("inlf ~ educ + exper + I(exper**2) + nwifeinc + age + kidslt6 + kidsge6", data=mroz)
names = list(sel.params.index)
Xs = np.column_stack([np.ones(len(mroz))] + [mroz.eval(n.replace("I(exper ** 2)", "exper**2"))
                                             for n in names[1:]])
pred_inlf = Xs @ sel.params.to_numpy()
mroz["inv_mills"] = stats.norm.pdf(pred_inlf) / stats.norm.cdf(pred_inlf)
ex17_5 = sp.regress("lwage ~ educ + exper + I(exper**2) + inv_mills", data=mroz[mroz["inlf"] == 1])
print(ex17_5.summary())

mroz["expersq"] = mroz["exper"] ** 2
heck = sp.heckman(mroz, y="lwage", x=["educ", "exper", "expersq"], select="inlf",
                  z=["educ", "exper", "expersq", "nwifeinc", "age", "kidslt6", "kidsge6"])
print(heck.summary())
ex17_5_heckman = without(heck, "lambda (IMR)")
ex17_5_heckman_lambda = term(heck, "lambda (IMR)", "lambda_hat")

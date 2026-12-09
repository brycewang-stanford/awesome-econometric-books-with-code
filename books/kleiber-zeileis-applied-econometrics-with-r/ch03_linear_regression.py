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
# # Chapter 3 — Linear Regression
#
# Kleiber and Zeileis, *Applied Econometrics with R* (2008), Chapter 3, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). R code:
# `demo("Ch-LinearRegression", package = "AER")`; Stata reference:
# [`stata/ch03.do`](stata/ch03.do).
#
# Simple and multiple regression, partially linear models with
# regression splines, factors and interactions, weighted least squares,
# dynamic time-series regression, panel models (pooled, fixed and random
# effects, Arellano–Bond GMM) and seemingly unrelated regressions.
#
# Original code for this chapter:
# [`Ch-LinearRegression.R`](original/demo/Ch-LinearRegression.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from kz_data import load
from kzfit import Fit, scalars

# %% [markdown]
# ## 3.1 Simple linear regression
#
# R: `jour_lm <- lm(log(subs) ~ log(citeprice), data = journals)`

# %%
journals = load("Journals")[["subs", "price"]].copy()
journals["citeprice"] = load("Journals")["price"] / load("Journals")["citations"]
journals["lsubs"] = np.log(journals["subs"])
journals["lciteprice"] = np.log(journals["citeprice"])
print(journals[["subs", "price", "citeprice"]].describe())

# Stata: regress lsubs lciteprice
jour_lm = sp.regress("lsubs ~ lciteprice", data=journals)
sec3_1_jour_lm = jour_lm
print(jour_lm.summary())

# %% [markdown]
# `anova(jour_lm)` — the F statistic of the single regressor — and
# `confint(jour_lm)`.

# %%
# Stata: test lciteprice
sec3_1_anova = sp.test(jour_lm, "lciteprice = 0")
print(sec3_1_anova)
ci = jour_lm.conf_int()
print(ci)
sec3_1_confint = scalars(lo_cons=ci.iloc[0, 0], hi_cons=ci.iloc[0, 1],
                         lo_lcp=ci.iloc[1, 0], hi_lcp=ci.iloc[1, 1])

# %% [markdown]
# Prediction at `citeprice = 2.11`: confidence and prediction intervals.

# %%
new = pd.DataFrame({"lciteprice": [np.log(2.11)]})
p_conf = jour_lm.predict(newdata=new, what="confidence")
p_pred = jour_lm.predict(newdata=new, what="prediction")
print(p_conf, p_pred, sep="\n")
# Stata: predict, xb / stdp / stdf
sec3_1_pred = scalars(fit=p_conf["yhat"][0], se_conf=p_conf["se"][0], lwr_conf=p_conf["lower"][0],
                      upr_conf=p_conf["upper"][0], se_pred=p_pred["se"][0],
                      lwr_pred=p_pred["lower"][0], upr_pred=p_pred["upper"][0])

# %%
lcp_grid = np.arange(-6, 4.0001, 0.25)
band = jour_lm.predict(newdata=pd.DataFrame({"lciteprice": lcp_grid}), what="prediction")
fig, ax = plt.subplots()
ax.scatter(journals["lciteprice"], journals["lsubs"], s=8)
ax.plot(lcp_grid, band["yhat"], "k-")
ax.plot(lcp_grid, band["lower"], "k--")
ax.plot(lcp_grid, band["upper"], "k--")
ax.set_xlabel("log(citeprice)")
ax.set_ylabel("log(subs)")
plt.show()

# %%
# R: linearHypothesis(jour_lm, "log(citeprice) = -0.5")
# Stata: test lciteprice = -0.5
sec3_1_linhyp = sp.test(jour_lm, "lciteprice = -0.5")
print(sec3_1_linhyp)

# %% [markdown]
# ## 3.2 Multiple linear regression
#
# Wage equation for the 1988 CPS (28,155 men).

# %%
CPS1988 = load("CPS1988")
CPS1988["lwage"] = np.log(CPS1988["wage"])
CPS1988["exper2"] = CPS1988["experience"] ** 2
CPS1988["afam"] = (CPS1988["ethnicity"] == "afam").astype(float)

# Stata: regress lwage experience exper2 education afam
cps_lm = sp.regress("lwage ~ experience + exper2 + education + afam", data=CPS1988)
sec3_2_cps_lm = cps_lm
print(cps_lm.summary())

# %%
# R: cps_noeth <- lm(log(wage) ~ experience + I(experience^2) + education)
cps_noeth = sp.regress("lwage ~ experience + exper2 + education", data=CPS1988)
sec3_2_noeth = cps_noeth
# R: anova(cps_noeth, cps_lm); waldtest(cps_lm, . ~ . - ethnicity)
# Stata: test afam
sec3_2_anova_eth = sp.test(cps_lm, "afam = 0")
print(sec3_2_anova_eth)

# %% [markdown]
# `anova(cps_lm)` is the sequential (type I) analysis of variance: each
# term's F statistic is its reduction of the residual sum of squares, given
# the terms before it, over the full model's residual mean square.

# %%
def ssr(fit):
    return float(np.sum(np.asarray(fit.residuals()) ** 2))


terms = ["experience", "exper2", "education", "afam"]
fits = [sp.regress("lwage ~ 1", data=CPS1988)] + [
    sp.regress("lwage ~ " + " + ".join(terms[: j + 1]), data=CPS1988) for j in range(len(terms))]
mse = ssr(cps_lm) / cps_lm.df_resid
seq_f = {t: (ssr(fits[j]) - ssr(fits[j + 1])) / mse for j, t in enumerate(terms)}
print(pd.Series(seq_f))
sec3_2_anova_seq = scalars(**seq_f)

# %% [markdown]
# ## 3.3 Partially linear models
#
# R: `lm(log(wage) ~ bs(experience, df = 5) + education + ethnicity)`.
# The cubic B-spline basis has knots at the type-7 quantiles of
# `experience`; patsy's `bs()`, which `sp.regress` formulas accept, builds
# the same basis as R's `splines::bs`. The Stata run builds it with the
# de Boor recursion in Mata ([`stata/kzbs.ado`](stata/kzbs.ado)).

# %%
# Stata: kzbs experience, df(5) generate(bs); regress lwage bs1-bs5 education afam
cps_plm = sp.regress("lwage ~ bs(experience, df=5) + education + afam", data=CPS1988)
sec3_3_cps_plm = cps_plm
print(cps_plm.summary())

# %%
# R: sapply(cps_bs, AIC, k = log(nrow(CPS1988))) for df = 3, ..., 10
# BIC with R's parameter count (the coefficients plus the error variance)
n = len(CPS1988)
bic = {}
for df in range(3, 11):
    f = sp.regress(f"lwage ~ bs(experience, df={df}) + education + afam", data=CPS1988)
    ll = f.diagnostics["Log-Likelihood"]
    bic[f"df{df}"] = -2 * ll + np.log(n) * (len(f.params) + 1)
print(pd.Series(bic))
sec3_3_bic = scalars(**bic)

# %%
cps = pd.DataFrame({"experience": np.arange(-2, 61),
                    "education": CPS1988.loc[CPS1988["ethnicity"] == "cauc", "education"].mean(),
                    "afam": 0.0})
cps["exper2"] = cps["experience"] ** 2
cps["yhat1"] = cps_lm.predict(newdata=cps)
cps["yhat2"] = cps_plm.predict(newdata=cps)
sec3_3_pred = scalars(**{f"quad_x{int(e)}": v for e, v in zip(cps["experience"], cps["yhat1"])},
                      **{f"spline_x{int(e)}": v for e, v in zip(cps["experience"], cps["yhat2"])})

fig, ax = plt.subplots()
ax.scatter(CPS1988["experience"], CPS1988["lwage"], s=1, alpha=0.02, color="grey")
ax.plot(cps["experience"], cps["yhat1"], "k--", label="quadratic")
ax.plot(cps["experience"], cps["yhat2"], "k-", label="spline")
ax.legend(loc="upper left")
ax.set_xlabel("experience")
ax.set_ylabel("log(wage)")
plt.show()

# %% [markdown]
# ## 3.4 Factors, interactions and weights
#
# Interaction of education and ethnicity.

# %%
# R: lm(log(wage) ~ experience + I(experience^2) + education * ethnicity)
# Stata: regress lwage experience exper2 education afam c.education#c.afam
sec3_4_cps_int = sp.regress("lwage ~ experience + exper2 + education + afam + education:afam",
                            data=CPS1988)
print(sec3_4_cps_int.summary())

# %% [markdown]
# Separate regressions for each level, `ethnicity / (experience +
# I(experience^2) + education) - 1`, and the F test of the restriction
# to common slopes (`anova(cps_sep, cps_lm)`).

# %%
d = CPS1988
sep = pd.DataFrame({"lwage": d["lwage"], "cauc": 1 - d["afam"], "afam": d["afam"]})
for v in ["experience", "exper2", "education"]:
    sep[f"cauc_{v}"] = sep["cauc"] * d[v]
    sep[f"afam_{v}"] = sep["afam"] * d[v]
# Stata: regress lwage cauc afam cauc_experience afam_experience ..., noconstant
cps_sep = sp.regress("lwage ~ 0 + cauc + afam + cauc_experience + afam_experience + cauc_exper2"
                     " + afam_exper2 + cauc_education + afam_education", data=sep)
sec3_4_cps_sep = cps_sep
print(cps_sep.params.to_numpy().reshape(-1, 2).T)
# Stata: test (cauc_experience = afam_experience) (cauc_exper2 = afam_exper2) (cauc_education = afam_education)
sec3_4_anova_sep = sp.test(cps_sep, ["cauc_experience = afam_experience", "cauc_exper2 = afam_exper2",
                                     "cauc_education = afam_education"])
print(sec3_4_anova_sep)

# %% [markdown]
# Changing the reference category: region with `south` as the base.

# %%
for r in ["northeast", "midwest", "west"]:
    CPS1988[r] = (CPS1988["region"] == r).astype(float)
# Stata: regress lwage afam education experience exper2 northeast midwest west
sec3_4_cps_region = sp.regress("lwage ~ afam + education + experience + exper2 + northeast + midwest + west",
                               data=CPS1988)
print(sec3_4_cps_region.params)

# %% [markdown]
# Weighted least squares with weights `1/citeprice^2` and `1/citeprice`,
# and feasible GLS from the auxiliary regression of the log squared
# residuals.

# %%
journals["w1"] = 1 / journals["citeprice"] ** 2
journals["w2"] = 1 / journals["citeprice"]
# Stata: regress lsubs lciteprice [aweight = w1]
sec3_4_wls1 = sp.regress("lsubs ~ lciteprice", data=journals, weights="w1")
sec3_4_wls2 = sp.regress("lsubs ~ lciteprice", data=journals, weights="w2")
print(sec3_4_wls1.params, sec3_4_wls2.params, sep="\n")

# %%
journals["lres2"] = np.log(np.asarray(jour_lm.residuals()) ** 2)
# Stata: regress lres2 lciteprice
auxreg = sp.regress("lres2 ~ lciteprice", data=journals)
sec3_4_auxreg = auxreg
journals["wf"] = 1 / np.exp(np.asarray(auxreg.predict()))
sec3_4_fgls1 = sp.regress("lsubs ~ lciteprice", data=journals, weights="wf")
print(sec3_4_fgls1.params)

# %%
# Iterated FGLS: weights 1/citeprice^gamma2, gamma2 from the auxiliary regression
gamma2i = auxreg.params["lciteprice"]
gamma2 = 0.0
while abs((gamma2i - gamma2) / gamma2 if gamma2 else np.inf) > 1e-7:
    gamma2 = gamma2i
    journals["wi"] = 1 / journals["citeprice"] ** gamma2
    fglsi = sp.regress("lsubs ~ lciteprice", data=journals, weights="wi")
    journals["lres2i"] = np.log(np.asarray(fglsi.residuals()) ** 2)
    gamma2i = sp.regress("lres2i ~ lciteprice", data=journals).params["lciteprice"]
journals["wi"] = 1 / journals["citeprice"] ** gamma2
sec3_4_fgls2 = sp.regress("lsubs ~ lciteprice", data=journals, weights="wi")
sec3_4_gamma2 = gamma2
print(gamma2, sec3_4_fgls2.params.to_dict())

# %% [markdown]
# ## 3.5 Linear regression with time series data
#
# Consumption functions for the US, 1950–2000 (`USMacroG`), fitted with
# `dynlm`: a distributed lag model and an autoregressive distributed lag
# model.

# %%
usm = load("USMacroG")
usm["L_dpi"] = usm["dpi"].shift(1)
usm["L_consumption"] = usm["consumption"].shift(1)

# R: dynlm(consumption ~ dpi + L(dpi)); Stata: regress consumption dpi L.dpi
cons_lm1 = sp.regress("consumption ~ dpi + L_dpi", data=usm)
cons_lm2 = sp.regress("consumption ~ dpi + L_consumption", data=usm)
sec3_5_cons_lm1, sec3_5_cons_lm2 = cons_lm1, cons_lm2
print(cons_lm1.summary())
print(cons_lm2.summary())

# %%
fig, axes = plt.subplots(2, 1, figsize=(7, 5), sharex=True)
s = usm.dropna(subset=["L_dpi"])
axes[0].plot(s["time"], s["consumption"], "k-", label="observed")
axes[0].plot(s["time"], np.asarray(cons_lm1.fitted_values()), "k--", label="cons_lm1")
axes[0].plot(s["time"], np.asarray(cons_lm2.fitted_values()), "k:", label="cons_lm2")
axes[0].legend()
axes[1].plot(s["time"], np.asarray(cons_lm1.residuals()), "k--")
axes[1].plot(s["time"], np.asarray(cons_lm2.residuals()), "k:")
axes[1].axhline(0, color="grey")
plt.show()

# %% [markdown]
# The encompassing model and the comparison of the two non-nested models:
# `anova(cons_lm1, cons_lmE, cons_lm2)` and `encomptest(cons_lm1, cons_lm2)`
# test the term each model leaves out, inside the encompassing model.

# %%
# Stata: regress consumption dpi L.dpi L.consumption
cons_lmE = sp.regress("consumption ~ dpi + L_dpi + L_consumption", data=usm)
sec3_5_cons_lmE = cons_lmE
# Stata: test L.consumption ; test L.dpi
sec3_5_encomp_m1 = sp.test(cons_lmE, "L_consumption = 0")
sec3_5_encomp_m2 = sp.test(cons_lmE, "L_dpi = 0")
print(sec3_5_encomp_m1["statistic"], sec3_5_encomp_m2["statistic"])

# %% [markdown]
# ## 3.6 Linear regression with panel data
#
# Grunfeld's investment data for General Electric, General Motors and IBM,
# 1935–1954.

# %%
Grunfeld = load("Grunfeld")
gr = Grunfeld[Grunfeld["firm"].isin(["General Electric", "General Motors", "IBM"])].copy()
gr["firm"] = gr["firm"].astype(str)

# Stata: regress invest value capital
gr_pool = sp.regress("invest ~ value + capital", data=gr)
sec3_6_pool = gr_pool
# Stata: xtreg invest value capital, fe
gr_fe = sp.panel(gr, "invest ~ value + capital", entity="firm", time="year", method="fe")
sec3_6_fe = gr_fe
print(gr_fe.summary())

# %%
# R: pFtest(gr_fe, gr_pool); Stata: e(F_f) after xtreg, fe
sec3_6_pFtest = gr_fe.f_test_effects()
print(sec3_6_pFtest)

# %% [markdown]
# **Random effects.** The book uses the Wallace–Hussain variance
# components (`random.method = "walhus"`): with three firms and two
# regressors the between regression behind Swamy–Arora, the default of
# both `sp.panel(method="re")` and Stata's `xtreg, re`, has no degrees of
# freedom left, and both refuse. StatsPAI 1.48.0 has plm's components:
# `sp.panel(method="re", random_method="walhus")`. Stata has no
# Wallace–Hussain option, so the do-file computes the components from the
# pooled OLS residuals, as `plm` does, and fits the quasi-demeaned
# regression with `regress`.

# %%
N, T = gr["firm"].nunique(), gr["year"].nunique()
e = pd.Series(np.asarray(gr_pool.residuals()), index=gr.index)
# Stata: the components from the pooled residuals, then
#        regress s_invest s_value s_capital c_theta, noconstant
gr_re = sp.panel(gr, "invest ~ value + capital", entity="firm", time="year", method="re",
                 random_method="walhus")
print(gr_re.summary())
re_terms = ["value", "capital", "Intercept"]
sec3_6_re = Fit(gr_re.params[re_terms].rename({"Intercept": "c_theta"}),
                gr_re.std_errors[re_terms].rename({"Intercept": "c_theta"}), nobs=len(gr))
sec3_6_re_theta = float(gr_re.model_info["theta"])
print("sigma_u", gr_re.model_info["sigma_u"], "sigma_e", gr_re.model_info["sigma_e"], "theta", sec3_6_re_theta)

# %%
# R: plmtest(gr_pool) (Honda) and type = "bp"; Stata: xttest0's formula on the pooled residuals
bp = gr_fe.bp_lm_test()
honda = np.sqrt(N * T / (2 * (T - 1))) * (float((e.groupby(gr["firm"]).sum() ** 2).sum()) / float((e ** 2).sum()) - 1)
sec3_6_bplm = bp
sec3_6_honda = honda
print(bp["statistic"], honda)

# %%
# R: phtest(gr_re, gr_fe): the slopes, |(b_fe - b_re)' (V_fe - V_re)^-1 (b_fe - b_re)|.
# V_fe - V_re is not positive definite here; R reports the absolute value.
k = ["value", "capital"]
db = gr_fe.params[k].to_numpy() - gr_re.params[k].to_numpy()
dV = gr_fe.vcov().loc[k, k].to_numpy() - gr_re.vcov().loc[k, k].to_numpy()
sec3_6_hausman = abs(float(db @ np.linalg.solve(dV, db)))
print("Hausman chi2(2) =", sec3_6_hausman)

# %% [markdown]
# **Dynamic panel: Arellano and Bond (1991).** Employment equation for 140
# UK firms, two-step difference GMM with time effects and Windmeijer
# standard errors. R: `pgmm(log(emp) ~ lag(log(emp), 1:2) + lag(log(wage),
# 0:1) + log(capital) + lag(log(output), 0:1) | lag(log(emp), 2:99),
# effect = "twoways", model = "twosteps")`.

# %%
EmplUK = load("EmplUK")
for v in ["emp", "wage", "capital", "output"]:
    EmplUK[f"l{v}"] = np.log(EmplUK[v])
# Stata: xtabond2 lemp L(1/2).lemp L(0/1).lwage lcapital L(0/1).loutput yr*,
#        gmm(lemp, lag(2 .)) iv(L(0/1).lwage lcapital L(0/1).loutput yr*) noleveleq twostep robust
empl_ab = sp.xtabond(EmplUK, y="lemp", x=["l(0/1).lwage", "lcapital", "l(0/1).loutput"],
                     id="firm", time="year", lags=2, twostep=True, robust=True, time_dummies=True)
print(empl_ab.detail)
main = empl_ab.detail.iloc[:7].set_index("variable")
sec3_6_empl_ab = Fit(main["coefficient"], main["se"], nobs=empl_ab.model_info["n_obs"])
# pgmm's "Sargan test" is Hansen's J of the two-step fit (chisq(25) = 30.11)
print("Hansen", empl_ab.model_info["hansen_stat"], "AR(1)", empl_ab.model_info["ar1_z"],
      "AR(2)", empl_ab.model_info["ar2_z"])
sec3_6_ab_tests = scalars(hansen=empl_ab.model_info["hansen_stat"], ar1=empl_ab.model_info["ar1_z"],
                          ar2=empl_ab.model_info["ar2_z"])

# %% [markdown]
# ## 3.7 Systems of linear equations
#
# SUR for Chrysler and IBM. `systemfit` estimates the error covariance with
# the degrees-of-freedom correction `sqrt((T - k_i)(T - k_j))`, Stata's
# `sureg, dfk` and `sp.sureg(dfk=True)`; Stata's and StatsPAI's default
# divides by T. Both are compared.

# %%
gr2 = Grunfeld[Grunfeld["firm"].isin(["Chrysler", "IBM"])]
w = gr2.pivot(index="year", columns="firm", values=["invest", "value", "capital"])
w.columns = [f"{a}_{str(b)[:3].lower()}" for a, b in w.columns]
w = w.reset_index()
# Stata: sureg (invest_chr value_chr capital_chr) (invest_ibm value_ibm capital_ibm)
gr_sur = sp.sureg({"Chrysler": ("invest_chr", ["value_chr", "capital_chr"]),
                   "IBM": ("invest_ibm", ["value_ibm", "capital_ibm"])}, data=w)
print(gr_sur.summary())
sur = pd.DataFrame({"b": gr_sur.params, "se": gr_sur.std_errors})
# StatsPAI 1.48.0 names the constants eq:Intercept (eq:_cons before)
sur.index = [i.replace(":Intercept", ":_cons") for i in sur.index]
order = ["Chrysler:value_chr", "Chrysler:capital_chr", "IBM:value_ibm", "IBM:capital_ibm",
         "Chrysler:_cons", "IBM:_cons"]
sec3_7_sur = Fit(sur.loc[order, "b"], sur.loc[order, "se"])

# %%
# R: systemfit(..., method = "SUR") (the book's numbers)
# Stata: sureg (invest_chr value_chr capital_chr) (invest_ibm value_ibm capital_ibm), dfk
gr_sur_dfk = sp.sureg({"Chrysler": ("invest_chr", ["value_chr", "capital_chr"]),
                       "IBM": ("invest_ibm", ["value_ibm", "capital_ibm"])}, data=w, dfk=True)
sur_dfk = pd.DataFrame({"b": gr_sur_dfk.params, "se": gr_sur_dfk.std_errors})
sur_dfk.index = [i.replace(":Intercept", ":_cons") for i in sur_dfk.index]
sec3_7_sur_dfk = Fit(sur_dfk.loc[order, "b"], sur_dfk.loc[order, "se"])
print(sec3_7_sur_dfk.params)

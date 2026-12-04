# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 3 — Estimation, testing, and fit
#
# Long and Freese, *Regression Models for Categorical Dependent Variables
# Using Stata*, 3rd edition (2014), `rm3ch3-esttestfit.do`, redone with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The Stata
# reference run is [`stata/ch03.do`](stata/ch03.do); the comparison is in
# [`parity/PARITY.md`](parity/PARITY.md).
#
# Results are named `sec3_<section>_<what>`. Factor variables (`i.agecat`)
# are entered as `C(agecat)`; StatsPAI's formula parser lists them before the
# continuous regressors, so `ordered()` puts the coefficients back in
# Stata's order for the term-by-term comparison.
#
# Original code for this chapter:
# [`rm3ch3-esttestfit.do`](original/rm3ch3-esttestfit.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import lf_data
from lffit import Fit, fitstat_binary, lr, order, ordered, scalars, test_dict, vec

binlfp = lf_data.load("binlfp4")

# %% [markdown]
# ## 3.1 Maximum likelihood estimation
#
# Stata: `logit lfp k5 k618 agecat wc hc lwg inc` (here `agecat` enters as
# a number), then two smaller models, the second on women whose husbands
# attended college.

# %%
sec3_1_agecat = sp.logit("lfp ~ k5 + k618 + agecat + wc + hc + lwg + inc", data=binlfp)
sec3_1_age = sp.logit("lfp ~ k5 + k618 + age + wc + lwg", data=binlfp)
hc1 = binlfp[binlfp["hc"] == 1]
sec3_1_hc1 = sp.logit("lfp ~ k5 + k618 + age + wc + lwg", data=hc1)
print(sec3_1_hc1.summary())

# %% [markdown]
# `level(90)`: 90% confidence intervals (Stata: `logit ..., level(90)`).

# %%
m90 = sp.logit("lfp ~ k5 + k618 + age + wc + lwg", data=hc1, alpha=0.10)
ci = m90.conf_int()
sec3_1_level90 = scalars(lo_k5=ci.loc["k5"].iloc[0], hi_k5=ci.loc["k5"].iloc[1],
                         lo_cons=ci.loc["Intercept"].iloc[0], hi_cons=ci.loc["Intercept"].iloc[1])
ci

# %% [markdown]
# ## 3.1.5 Variable lists
#
# Indicator variables made by hand, then factor-variable notation with the
# first and the last category as base (`ib3.agecat` is
# `C(agecat, Treatment(3))`), and `c.`/`i.` prefixes on every variable.

# %%
binlfp["age3039"] = (binlfp["agecat"] == 1).astype(float)
binlfp["age4049"] = (binlfp["agecat"] == 2).astype(float)
binlfp["age50plus"] = (binlfp["agecat"] == 3).astype(float)
sec3_1_dummies = sp.logit("lfp ~ k5 + k618 + age4049 + age50plus + wc + hc + lwg + inc", data=binlfp)
f = sp.logit("lfp ~ k5 + k618 + C(agecat) + wc + hc + lwg + inc", data=binlfp)
sec3_1_factor = ordered(f, "k5", "k618", "C(agecat)", "wc", "hc", "lwg", "inc")
f3 = sp.logit("lfp ~ k5 + k618 + C(agecat, Treatment(3)) + wc + hc + lwg + inc", data=binlfp)
sec3_1_base3 = ordered(f3, "k5", "k618", "C(agecat, Treatment(3))", "wc", "hc", "lwg", "inc")
fc = sp.logit("lfp ~ k5 + k618 + C(agecat) + C(wc) + C(hc) + lwg + inc", data=binlfp)
sec3_1_cnotation = ordered(fc, "k5", "k618", "C(agecat)", "C(wc)", "C(hc)", "lwg", "inc")
pd.DataFrame({"by hand": sec3_1_dummies.params.values,
              "i.agecat": sec3_1_factor.params.values}, index=sec3_1_factor.params.index)

# %% [markdown]
# Interactions: a product made by hand, `i.wc##c.k5` (`C(wc) * k5`),
# `c.age##c.age` (`age + I(age**2)`), a cubic in age, `wc` interacted with
# every other regressor, and `i.agecat` beside a quadratic in age.

# %%
binlfp["wcXk5"] = binlfp["wc"] * binlfp["k5"]
sec3_1_wcXk5 = sp.logit("lfp ~ wc + k5 + wcXk5 + k618 + age + hc + lwg + inc", data=binlfp)
m = sp.logit("lfp ~ C(wc) * k5 + k618 + age + hc + lwg + inc", data=binlfp)
sec3_1_wc_k5 = ordered(m, "C(wc)[T.1]", "k5", "C(wc)[T.1]:k5", "k618", "age", "hc", "lwg", "inc")
sec3_1_agesq = sp.logit("lfp ~ age + I(age**2) + k5 + k618 + wc + hc + lwg + inc", data=binlfp)
m = sp.logit("lfp ~ k5 + k618 + age + I(age**2) + I(age**3) + wc + hc + lwg + inc", data=binlfp)
sec3_1_agecube = m
m = sp.logit("lfp ~ C(wc) * (k5 + k618 + age + C(hc) + lwg + inc)", data=binlfp)
sec3_1_wc_all = ordered(m, "C(wc)[T.1]", "k5", "k618", "age", "C(hc)[T.1]", "lwg", "inc",
                        "C(wc)[T.1]:k5", "C(wc)[T.1]:k618", "C(wc)[T.1]:age",
                        "C(wc)[T.1]:C(hc)[T.1]", "C(wc)[T.1]:lwg", "C(wc)[T.1]:inc")
m = sp.logit("lfp ~ C(agecat) + age + I(age**2)", data=binlfp)
sec3_1_agecat_agesq = m
print(sec3_1_wc_all.params.round(3))

# %% [markdown]
# `summarize i.agecat c.inc##c.inc`: the means and standard deviations of
# the indicators and of income and its square.

# %%
a2 = (binlfp["agecat"] == 2).astype(float)
a3 = (binlfp["agecat"] == 3).astype(float)
inc = binlfp["inc"].astype(float)
sec3_1_summarize = scalars(m2=a2.mean(), s2=a2.std(), m3=a3.mean(), s3=a3.std(),
                           minc=inc.mean(), sinc=inc.std(), mincsq=(inc**2).mean(), sincsq=(inc**2).std())

# %% [markdown]
# ## 3.1.6 The estimation sample
#
# With missing data the two models are fitted on different samples; Stata's
# `mark`/`markout` restricts both to the cases complete on every variable.

# %%
miss = lf_data.load("binlfp4-missing")
X = ["k5", "k618", "C(agecat)", "C(wc)", "C(hc)", "lwg", "inc"]
m = sp.logit("lfp ~ " + " + ".join(X), data=miss)
sec3_1_miss_full = ordered(m, *X)
m = sp.logit("lfp ~ k5 + C(agecat) + C(wc) + C(hc) + lwg + inc", data=miss)
sec3_1_miss_nok618 = ordered(m, "k5", "C(agecat)", "C(wc)", "C(hc)", "lwg", "inc")
nomiss = miss[["lfp", "k5", "k618", "agecat", "wc", "hc", "lwg", "inc"]].notna().all(axis=1)
sec3_1_nomiss = float(nomiss.sum())
m = sp.logit("lfp ~ " + " + ".join(X), data=miss[nomiss])
sec3_1_nomiss_full = ordered(m, *X)
m = sp.logit("lfp ~ k5 + C(agecat) + C(wc) + C(hc) + lwg + inc", data=miss[nomiss])
sec3_1_nomiss_nok618 = ordered(m, "k5", "C(agecat)", "C(wc)", "C(hc)", "lwg", "inc")
print(sec3_1_miss_full.nobs, sec3_1_miss_nok618.nobs, sec3_1_nomiss)

# %% [markdown]
# Patterns of missing data (`egen rowmiss`, `misstable`), and a logit of
# whether income is missing.

# %%
kid = lf_data.load("gsskidvalue4")
mv = ["age", "anykids", "black", "degree", "female", "kidvalue", "othrrace", "year", "income91", "income"]
nmiss = kid[mv].isna().sum(axis=1)
sec3_1_rowmiss = scalars(**{f"n{j}": (nmiss == j).sum() for j in range(4)})
kid["m_income"] = kid["income"].isna().astype(float)
sec3_1_m_income = float(kid["m_income"].sum())
sec3_1_missing_logit = sp.logit("m_income ~ female + black + othrrace + age", data=kid)
m = sp.logit("m_income ~ female + black + othrrace + age + C(degree)", data=kid)
sec3_1_missing_degree = ordered(m, "female", "black", "othrrace", "age", "C(degree)")
nmiss.value_counts().sort_index()

# %% [markdown]
# ## 3.1.7 Weights and survey data
#
# `svyset secu [pweight=kwgtr], strata(stratum)` is `sp.svydesign(...)`.
# `sp.svydesign` refuses zero weights (1,513 of the 18,467 respondents have
# `kwgtr = 0`), so the design is declared on the respondents with a positive
# weight; they are the ones Stata's estimates use. A point-estimate-only
# survey (no PSUs) is each respondent its own PSU.

# %%
hrs = lf_data.load("svyhrs4")
hrs = hrs.dropna(subset=["arthritis", "male", "ed3cat", "age"])
pos = hrs[hrs["kwgtr"] > 0].copy()
pos["one"] = np.arange(len(pos))
Xs = ["male", "C(ed3cat)", "age"]
X3 = ["male", "C(ed3cat, Treatment(3))", "age"]
m = sp.logit("arthritis ~ " + " + ".join(Xs), data=pos,
             design=sp.svydesign(pos, weights="kwgtr", strata="stratum", cluster="secu"))
sec3_1_svy = ordered(m, *Xs)
m = sp.logit("arthritis ~ " + " + ".join(X3), data=pos,
             design=sp.svydesign(pos, weights="kwgtr", cluster="one"))
sec3_1_svy_wt = ordered(m, *X3)
m = sp.logit("arthritis ~ " + " + ".join(X3), data=pos, weights="kwgtr", weights_as="sampling", robust="robust")
sec3_1_pw = ordered(m, *X3)
hrs["w1"] = 1.0
m = sp.logit("arthritis ~ " + " + ".join(X3), data=hrs, design=sp.svydesign(hrs, weights="w1", cluster="secu"))
sec3_1_svy_cl = ordered(m, *X3)
m = sp.logit("arthritis ~ " + " + ".join(X3), data=hrs, cluster="secu")
sec3_1_cluster = ordered(m, *X3)
m = sp.logit("arthritis ~ " + " + ".join(X3), data=pos,
             design=sp.svydesign(pos, weights="kwgtr", cluster="secu"))
sec3_1_svy_clwt = ordered(m, *X3)
m = sp.logit("arthritis ~ " + " + ".join(X3), data=pos, weights="kwgtr", weights_as="sampling", cluster="secu")
sec3_1_pw_cluster = ordered(m, *X3)
pd.DataFrame({k: v.std_errors.values for k, v in {
    "svy": sec3_1_svy_clwt, "logit pw cluster": sec3_1_pw_cluster,
    "svy, cluster only": sec3_1_svy_cl, "logit cluster": sec3_1_cluster}.items()},
    index=sec3_1_pw_cluster.params.index)

# %% [markdown]
# ## 3.1.11 Stored estimates
#
# `logit lfp k5 if wc==1` and `estat summarize` of its estimation sample.

# %%
wc1 = binlfp[binlfp["wc"] == 1]
sec3_1_wc1 = sp.logit("lfp ~ k5", data=wc1)
sec3_1_wc1_summ = scalars(m_lfp=wc1["lfp"].mean(), s_lfp=wc1["lfp"].std(),
                          m_k5=wc1["k5"].mean(), s_k5=wc1["k5"].std())

# %% [markdown]
# ## 3.1.12 Logit and probit side by side

# %%
Xt = ["k5", "C(agecat)", "C(wc)"]
sec3_1_table_logit = ordered(sp.logit("lfp ~ " + " + ".join(Xt), data=binlfp), *Xt)
sec3_1_table_probit = ordered(sp.probit("lfp ~ " + " + ".join(Xt), data=binlfp), *Xt)
pd.DataFrame({"logit": sec3_1_table_logit.params, "probit": sec3_1_table_probit.params,
              "ratio": sec3_1_table_logit.params / sec3_1_table_probit.params}).round(3)

# %% [markdown]
# ## 3.2 Hypothesis tests
#
# Wald tests with `sp.test` (Stata `test`, `testparm`; Stata's
# factor-variable names such as `2.agecat` are accepted).

# %%
base = sp.logit("lfp ~ " + " + ".join(X), data=binlfp)
sec3_2_base = ordered(base, *X)
sec3_2_k5 = test_dict(sp.test(base, "k5"))
sec3_2_k5_k618 = test_dict(sp.test(base, "k5 k618"))
sec3_2_all = test_dict(sp.test(base, "k5 k618 2.agecat 3.agecat 1.wc 1.hc lwg inc"))
sec3_2_agecat = test_dict(sp.test(base, "2.agecat 3.agecat"))
sec3_2_testparm = test_dict(sp.test(base, "i.agecat"))
sec3_2_k5_eq_k618 = test_dict(sp.test(base, "k5 = k618"))
sec3_2_agecat_eq = test_dict(sp.test(base, "2.agecat = 3.agecat"))
sec3_2_accumulate = test_dict(sp.test(base, ["k5 = k618", "1.wc = 1.hc"]))
sec3_2_accumulate.params

# %% [markdown]
# Likelihood-ratio tests: `sp.lrtest(restricted, full)`, as Stata's
# `lrtest full restricted`.

# %%
nokids = sp.logit("lfp ~ C(agecat) + C(wc) + C(hc) + lwg + inc", data=binlfp)
sec3_2_lr_kids = lr(sp.lrtest(nokids, base))
null = sp.logit("lfp ~ 1", data=binlfp)
sec3_2_lr_null = lr(sp.lrtest(null, base))
sec3_2_lr_kids.params

# %% [markdown]
# ## 3.3 Measures of fit
#
# SPost's `fitstat` (pseudo-R²s, count R², AIC, BIC, BIC'), computed from
# the StatsPAI fits: their log likelihoods and linear predictions.

# %%
y = binlfp["lfp"].to_numpy(float)
xb = base.predict(data=binlfp, pred_type="link")
sec3_3_fit_base = fitstat_binary(base, y, xb)
binlfp["kids"] = binlfp["k5"] + binlfp["k618"]
Xk = ["kids", "C(agecat)", "C(wc)", "C(hc)", "lwg", "inc"]
kids = sp.logit("lfp ~ " + " + ".join(Xk), data=binlfp)
sec3_3_kids = ordered(kids, *Xk)
sec3_3_fit_kids = fitstat_binary(kids, y, kids.predict(data=binlfp, pred_type="link"))
pd.DataFrame({"base": sec3_3_fit_base.params, "kids": sec3_3_fit_kids.params}).round(4)

# %% [markdown]
# `estat classification`.

# %%
c = sp.estat(base, "classification", print_results=False)
sec3_3_classification = scalars(sens=c["sensitivity"], spec=c["specificity"], ppv=c["ppv"],
                                npv=c["npv"], correct=c["correctly_classified"])
c["table"]

# %% [markdown]
# ## 3.4 `estat` after estimation
#
# `estat summarize` (means and standard deviations of the estimation
# sample, indicators of the factor levels included), `estat ic` and
# `estat vce`.

# %%
summ = pd.DataFrame({"lfp": binlfp["lfp"], "k5": binlfp["k5"], "k618": binlfp["k618"],
                     "2.agecat": a2, "3.agecat": a3, "1.wc": binlfp["wc"], "1.hc": binlfp["hc"],
                     "lwg": binlfp["lwg"], "inc": binlfp["inc"]}).astype(float)
sec3_4_summ_mean = vec(summ.mean())
sec3_4_summ_sd = vec(summ.std())
ic = sp.estat(base, "ic", print_results=False)
sec3_4_ic = scalars(ll=ic["ll"], df=ic["k"], aic=ic["AIC"], bic=ic["BIC"])
V = base.vcov()
sec3_4_vce = scalars(k5_k5=V.loc["k5", "k5"], k618_k5=V.loc["k618", "k5"], inc_inc=V.loc["inc", "inc"],
                     cons_inc=V.loc["Intercept", "inc"], cons_cons=V.loc["Intercept", "Intercept"])
summ.describe().T

# %%
PARITY_NOTES = {
    "sec3_1_svy": "N only (coefficients and SEs identical): sp.svydesign refuses zero weights, so the design is declared on the 16,862 respondents with kwgtr > 0, the rows that carry Stata's estimates; Stata's svy keeps every zero-weight row in e(sample), even 34 with missing values, and reports e(N) = 18,375",
    "sec3_1_svy_wt": "N only (coefficients and SEs identical): sp.svydesign refuses zero weights, so the design is declared on the 16,862 respondents with kwgtr > 0, the rows that carry Stata's estimates; Stata's svy keeps every zero-weight row in e(sample), even 34 with missing values, and reports e(N) = 18,375",
    "sec3_1_svy_clwt": "N only (coefficients and SEs identical): sp.svydesign refuses zero weights, so the design is declared on the 16,862 respondents with kwgtr > 0, the rows that carry Stata's estimates; Stata's svy keeps every zero-weight row in e(sample), even 34 with missing values, and reports e(N) = 18,375",
}

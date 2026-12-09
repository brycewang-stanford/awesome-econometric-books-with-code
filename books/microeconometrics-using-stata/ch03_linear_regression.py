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
# # Chapter 3 — Linear Regression Basics
#
# A. Colin Cameron and Pravin K. Trivedi, *Microeconometrics Using Stata*
# (2nd ed., Stata Press, 2022), Chapter 3, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch03.do`](stata/ch03.do) runs the authors' `mus203reg.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Data: the 2003 Medical Expenditure Panel Survey, people aged 65 and over;
# `ltotexp` is the log of total medical expenditure.
#
# Stata's `vce(robust)` is `robust="hc1"`. `cnsreg` is `sp.cnsreg` and
# `rreg` (robust regression with Huber and biweights) is `sp.rreg`.
#
# Original code for this chapter: [`mus203reg.do`](original/mus203reg.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mus_data import read_data, sim_csv
from musfit import Fit, mg, summ

df = read_data("mus203mepsmedexp")
x = "suppins + phylim + actlim + totchr + age + female + income"

# %% [markdown]
# ## 3.2 — Data summary

# %%
sec3_2_sum = summ(df, ["totexp", "ltotexp", "posexp", "suppins", "phylim", "actlim",
                       "totchr", "age", "female", "income"])
cv = ["ltotexp", "suppins", "phylim", "actlim", "totchr", "age", "female", "income"]
sec3_2_corr_suppins = float(df[cv].dropna().corr().loc["ltotexp", "suppins"])
print(sp.sumstats(df, vars=["totexp", "ltotexp", "totchr", "age", "income"], stats=["n", "mean", "sd", "min", "max"]))

# %% [markdown]
# ## 3.4 — OLS with robust standard errors; tests and restrictions
#
# ```stata
# regress ltotexp suppins phylim actlim totchr age female income, vce(robust)
# test phylim = actlim
# test phylim actlim totchr
# cnsreg ltotexp suppins phylim actlim totchr age female income, constraints(1) vce(robust)
# ```

# %%
sec3_4_ols = sp.regress(f"ltotexp ~ {x}", data=df, robust="hc1")
print(sec3_4_ols.summary())
sec3_4_f1 = sp.test(sec3_4_ols, "phylim = actlim")["statistic"]
sec3_4_f3 = sp.test(sec3_4_ols, "phylim actlim totchr")["statistic"]
sec3_4_cnsreg = sp.cnsreg(f"ltotexp ~ {x}", data=df, constraints="phylim = actlim", vce="robust")
sec3_4_educ = sp.regress("ltotexp ~ suppins + phylim + actlim + totchr + age + female + educyr",
                         data=df, robust="hc1")
print(sp.regtable(sec3_4_ols, sec3_4_educ))

# %% [markdown]
# ## 3.5 — Factor variables and interactions
#
# ```stata
# regress ltotexp ... c.income i.famsze c.income#i.famsze, vce(robust)
# testparm i.famsze c.income#i.famsze
# regress ltotexp i.suppins i.phylim i.actlim c.totchr c.age##c.age i.female##c.income, vce(robust)
# margins, dydx(*)
# ```
# Family size 8 and 13 occur once each, so their income interactions are
# collinear with the size dummies and both programs drop them.

# %%
sec3_5_famsze = sp.regress(f"ltotexp ~ C(famsze) + {x} + income:C(famsze)", data=df, robust="hc1")
terms = [t for t in sec3_5_famsze.params.index if "famsze" in t]
sec3_5_f = sp.test(sec3_5_famsze, [f"{t} = 0" for t in terms])["statistic"]
sec3_5_inter = sp.regress("ltotexp ~ suppins + phylim + actlim + totchr + age + female + income"
                          " + I(age**2) + female:income", data=df, robust="hc1")
sec3_5_ame = mg(sp.margins(sec3_5_inter, df, variables=["suppins", "phylim", "actlim", "totchr", "age",
                                                        "female", "income"]))
print(sp.margins(sec3_5_inter, df, variables=["totchr", "age", "female", "income"]))

# %% [markdown]
# ## 3.6 — Cluster-robust standard errors; testing a mean
#
# ```stata
# regress ltotexp ..., vce(cluster age)
# ttest totexp = 7500
# ttest totexp, by(suppins) unequal
# ```

# %%
sec3_6_cluster = sp.regress(f"ltotexp ~ {x}", data=df, cluster="age")
sec3_6_ttest = sp.ttest(df, y="totexp", mu=7500).statistic
sec3_6_ttest_unequal = sp.ttest(df, y="totexp", by="suppins", unequal=True).statistic
sec3_6_diff = sp.regress("totexp ~ suppins", data=df, robust="hc1")
print(f"t (mean = 7500) = {sec3_6_ttest:.4f}; t (by insurance, unequal variances) = {sec3_6_ttest_unequal:.4f}")

# %% [markdown]
# ## 3.7 — Diagnostics, quantile regression and specification tests
#
# ```stata
# predict dfits, dfits
# rreg ltotexp ...
# qreg ltotexp ..., vce(robust)
# rreg totexp ... if totexp > 0
# estat ovtest
# estat hettest, iid
# estat imtest
# boxcox totexp ... if totexp > 0
# ```

# %%
ols = sp.regress(f"ltotexp ~ {x}", data=df)
im = sp.influence_measures(ols)
sec3_7_dfits = summ(pd.DataFrame({"dfits": np.asarray(im.dfits).astype("float32").astype(float)}), ["dfits"])
sec3_7_rreg = sp.rreg(df, formula=f"ltotexp ~ {x}")
qr = sp.qreg(df, formula=f"ltotexp ~ {x}", quantile=0.5, vce="robust")
sec3_7_qreg = qr
sec3_7_rreg_level = sp.rreg(df[df.totexp > 0], formula=f"totexp ~ {x}")
sec3_7_ovtest = sp.estat(sec3_4_ols, "ovtest", powers=4, print_results=False)["statistic"]
sec3_7_hettest_fitted = sp.estat(ols, "hettest", variables="fitted", version="iid", print_results=False)["statistic"]
sec3_7_hettest_x = sp.estat(ols, "hettest", version="iid", print_results=False)["statistic"]
imt = sp.estat(ols, "imtest", print_results=False)
sec3_7_imtest_h, sec3_7_imtest_s, sec3_7_imtest_k = imt["statistic"], imt["skewness"], imt["kurtosis"]
print(imt["table"])
bc = sp.boxcox(f"totexp ~ {x}", data=df[df.totexp > 0])
sec3_7_boxcox_theta = float(bc.lambda_ if hasattr(bc, "lambda_") else bc.lam)
print(f"Box-Cox lambda = {sec3_7_boxcox_theta:.4f}")

# %% [markdown]
# A misspecified model on simulated data (draws from `mus_data.sim_csv`):
# y = exp(1 + 0.25x + 4x²) + u, fitted by a quadratic.

# %%
sim = pd.read_csv(sim_csv("ch03_misspec", 50, {"x": "uniform", "u": "normal"}, 10101))
sim["y"] = (np.exp(1 + 0.25 * sim.x + 4 * sim.x ** 2) + sim.u).astype("float32").astype(float)
sim["xsq"] = (sim.x ** 2).astype("float32").astype(float)
sec3_7_sim = sp.regress("y ~ x + xsq", data=sim)
sec3_7_sim_hettest = sp.estat(sec3_7_sim, "hettest", variables="fitted", version="normal",
                              print_results=False)["statistic"]
sec3_7_sim_ovtest = sp.estat(sec3_7_sim, "ovtest", powers=4, print_results=False)["statistic"]

# %% [markdown]
# ## 3.8 — Weighted regression
#
# ```stata
# mean totexp [pweight=swght]
# regress totexp ... [pweight=swght]
# ```
# `weights_as="sampling"` makes the weights probability weights, with the
# robust variance Stata uses for `[pweight]`.

# %%
df["swght"] = (df.totchr ** 2 + 0.5).astype("float32").astype(float)
m = sp.regress("totexp ~ 1", data=df, weights="swght", weights_as="sampling")
sec3_8_mean, sec3_8_mean_se = float(m.params.iloc[0]), float(m.std_errors.iloc[0])
sec3_8_wls = sp.regress(f"totexp ~ {x}", data=df, weights="swght", weights_as="sampling")
print(f"weighted mean {sec3_8_mean:.2f} (se {sec3_8_mean_se:.2f})")

# %% [markdown]
# ## 3.9 — OLS with robust standard errors by matrix algebra
#
# The authors compute (X'X)⁻¹ X'diag(e²)X (X'X)⁻¹ · n/(n−k) in Mata for the
# positive expenditures; it is `regress ..., vce(robust)`.

# %%
sec3_9_mata = sp.regress(f"ltotexp ~ {x}", data=df[df.totexp > 0], robust="hc1")

PARITY_NOTES = {
    "sec3_7_rreg": "coefficients identical; standard errors 2e-4 apart: sp.rreg approximates rreg's "
                   "pseudovalue variance (StatsPAI documents agreement to about 2e-3)",
    "sec3_7_rreg_level": "coefficients agree to 2e-5 (rreg's weight tolerance 0.01); every standard error "
                         "is 3.4% below Stata's (suppins 111.26 against 115.18), one common factor: "
                         "sp.rreg's variance formula is not Stata's on these heavy-tailed levels",
}

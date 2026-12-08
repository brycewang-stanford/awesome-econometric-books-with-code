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
# # Chapter 9 — More on specification and data issues
#
# Heiss and Brunner, *Using Julia for Introductory Econometrics*,
# Chapter 9, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch09.do`](stata/ch09.do).
#
# Original code for this chapter: [`09/`](original/JlSource/09/)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from hj_data import data, save_draws
from hjfit import ols_slr, scalars

# %% [markdown]
# ## 9.1 Functional form misspecification
#
# ### `Example-9-2.jl` — housing price equation: RESET by hand
#
# Add the squared and cubed fitted values (the book divides both by 1000)
# and test them jointly; the book compares the two models with `ftest`.
#
# Stata: `regress price lotsize sqrft bdrms`, `predict yhat`, then the
# regression with `yhat^2/1000`, `yhat^3/1000` and `test`.

# %%
hprice1 = data("hprice1")
ex9_2 = sp.regress("price ~ lotsize + sqrft + bdrms", data=hprice1)
hprice1["fitted_sq"] = ex9_2.fitted_values() ** 2 / 1000
hprice1["fitted_cub"] = ex9_2.fitted_values() ** 3 / 1000
ex9_2_reset_reg = sp.regress("price ~ lotsize + sqrft + bdrms + fitted_sq + fitted_cub", data=hprice1)
ex9_2_f_manual = sp.test(ex9_2_reset_reg, ["fitted_sq = 0", "fitted_cub = 0"])
ex9_2_p_manual = ex9_2_f_manual["pvalue"]
print(pd.DataFrame({"b": ex9_2_reset_reg.params, "se": ex9_2_reset_reg.std_errors}).round(4))
print(ex9_2_f_manual)

# %% [markdown]
# ### `Nonnested-Test.jl` — levels or logs: the encompassing model
#
# Each model is nested in the comprehensive model with both levels and
# logs; the book's `ftest(reg1.model, reg3.model)` is the F test of the
# terms that model 1 leaves out.
#
# Stata: `regress price lotsize sqrft bdrms llotsize lsqrft`, `test llotsize lsqrft`, `test lotsize sqrft`.

# %%
sec9_1_nonnested = sp.regress("price ~ lotsize + sqrft + bdrms + np.log(lotsize) + np.log(sqrft)",
                              data=hprice1)
sec9_1_anova1 = sp.test(sec9_1_nonnested, ["np.log(lotsize) = 0", "np.log(sqrft) = 0"])
sec9_1_anova2 = sp.test(sec9_1_nonnested, ["lotsize = 0", "sqrft = 0"])
print(sec9_1_anova1, sec9_1_anova2, sep="\n")

# %% [markdown]
# ## 9.2 Measurement error
#
# ### `Sim-ME-Dep.jl`, `Sim-ME-Explan.jl`
#
# 10,000 samples of $n = 1000$ from $y^* = 1 + 0.5x^* + u$. With
# measurement error in $y$ ($y = y^* + e_0$) OLS stays unbiased but less
# precise; with measurement error in $x$ ($x = x^* + e_1$) the slope is
# attenuated towards $0.5 \cdot 1/(1 + 1) = 0.25$. The draws use the book's
# seed with NumPy's generator, in the book's order, and are saved for
# Stata; each replication is a simple regression in closed form
# (`ols_slr`, identical to `sp.regress`).

# %%
n, r, beta0, beta1 = 1000, 10000, 1, 0.5


def sim_me(kind):
    np.random.seed(12345)
    x = stats.norm.rvs(4, 1, size=n)
    UE = np.empty((r, 2, n))
    for i in range(r):
        UE[i, 0] = stats.norm.rvs(0, 1, size=n)  # u
        UE[i, 1] = stats.norm.rvs(0, 1, size=n)  # e0 or e1
    save_draws(f"ch09_me_{kind}", x, UE)
    ystar = beta0 + beta1 * x + UE[:, 0]
    if kind == "dep":
        b1 = ols_slr(ystar, x)[1]
        b1_me = ols_slr(ystar + UE[:, 1], x)[1]
    else:
        b1 = ols_slr(ystar, x)[1]
        b1_me = ols_slr(ystar, x + UE[:, 1])[1]
    return scalars(b1_mean=b1.mean(), b1_me_mean=b1_me.mean(),
                   b1_var=b1.var(ddof=1), b1_me_var=b1_me.var(ddof=1))


sec9_2_me_dep = sim_me("dep")
sec9_3_me_explan = sim_me("explan")
print(pd.DataFrame({"dependent": sec9_2_me_dep.params, "explanatory": sec9_3_me_explan.params}))

# %% [markdown]
# ## 9.3 Missing data and nonrandom samples
#
# ### `NaN-Inf-Missing.jl`
#
# Julia separates `missing` from the floating-point `NaN` and `Inf`; pandas
# marks a missing value with `NaN` (or `pd.NA`), and Stata with `.`, which
# sorts above every number. Means skip missing values only when told to
# (Julia `skipmissing`, pandas by default).

# %%
x1 = pd.Series([0, 2, np.nan, np.inf])
with np.errstate(divide="ignore", invalid="ignore"):
    print(pd.DataFrame({"x1": x1, "logx": np.log(x1), "invx": 0 / x1,
                        "isnanx": np.isnan(x1), "isinfx": np.isinf(x1)}))
x2 = pd.Series([4, 2, None, 3], dtype="float64")
print("mean skipping the missing value:", x2.mean(), "  with it:", x2.mean(skipna=False))

# %% [markdown]
# ### `Missings.jl`, `Missings-Analyses.jl` — missing values in `lawsch85`
#
# Stata: `misstable summarize`, `count if missing(LSAT)`, `summarize LSAT`,
# `regress lsalary LSAT cost age`.

# %%
lawsch85 = data("lawsch85")
missLSAT = lawsch85["LSAT"].isna()
print(lawsch85["LSAT"].iloc[119:129].to_frame().assign(missLSAT=missLSAT.iloc[119:129]))
print(lawsch85.isna().sum(axis=0))
complete = int((lawsch85.isna().sum(axis=1) == 0).sum())
sec9_4_missings_reg = sp.regress("np.log(salary) ~ LSAT + cost + age", data=lawsch85)
sec9_4_missings = scalars(miss_LSAT=missLSAT.sum(), complete_cases=complete,
                          LSAT_mean=np.nanmean(lawsch85["LSAT"]), nobs=sec9_4_missings_reg.nobs)
print(sec9_4_missings.params)

# %% [markdown]
# ## 9.4 Outlying observations
#
# ### `Outliers.jl` — studentized residuals of the R&D intensity equation
#
# Stata: `regress rdintens sales profmarg`, `predict rs, rstudent`.

# %%
rdchem = data("rdchem")
sec9_5_outliers_reg = sp.regress("rdintens ~ sales + profmarg", data=rdchem)
studres = sp.influence_measures(sec9_5_outliers_reg)["rstudent"]
sec9_5_outliers = scalars(studres_max=studres.max(), studres_min=studres.min())
print(sec9_5_outliers.params)
xr = np.linspace(studres.min() - 1, studres.max() + 1)
plt.hist(studres, color="grey", density=True)
plt.plot(xr, stats.gaussian_kde(studres)(xr), color="black")
plt.xlabel("studres")
plt.show()

# %% [markdown]
# ## 9.5 Least absolute deviations (LAD) estimation
#
# ### `LAD.jl` — R&D intensity and firm size
#
# `sp.qreg` is Stata's `qreg` (median regression), the book's `qreg` of
# QuantileRegressions.jl. The coefficients are the same; the compared
# standard errors are Stata's default ones, which the book's package does
# not compute the same way.
#
# Stata: `regress rdintens sales1000 profmarg`, `qreg rdintens sales1000 profmarg`.

# %%
rdchem["sales1000"] = rdchem["sales"] / 1000
sec9_6_ols = sp.regress("rdintens ~ sales1000 + profmarg", data=rdchem)
sec9_6_lad = sp.qreg(rdchem, formula="rdintens ~ sales1000 + profmarg", quantile=0.5)
print(sp.regtable(sec9_6_ols, sec9_6_lad, model_labels=["OLS", "LAD"]))

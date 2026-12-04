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
# # Chapter 7 — Hypothesis Tests and Confidence Intervals in Multiple Regression
#
# Hanck, Arnold, Gerber and Schmelzer, *Introduction to Econometrics with R*
# ([online book](https://www.econometrics-with-r.org/7-htaciimr.html)), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `coeftest(model, vcov. = vcovHC, type = "HC1")` | `sp.regress(..., robust="hc1")` | `regress ..., vce(robust)` |
# | `confint(model, level = 0.9)` | `model.conf_int(alpha=0.1)` | `regress ..., level(90)` |
# | `linearHypothesis(model, c("STR=0", "expenditure=0"))` | `sp.test(model, "STR=0, expenditure=0")` | `test STR expenditure` |
# | `linearHypothesis(..., white.adjust = "hc1")` | `sp.test` on the `robust="hc1"` fit | `test` after `vce(robust)` |
#
# Original code for this chapter: [`07-ch7.Rmd`](original/07-ch7.Rmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from hk_data import CACHE, aer
from hkfit import scalars

SIM = CACHE / "sim"
SIM.mkdir(parents=True, exist_ok=True)

CASchools = aer("CASchools")
CASchools["STR"] = CASchools.students / CASchools.teachers
CASchools["score"] = (CASchools.read + CASchools.math) / 2

# %% [markdown]
# ## 7.1 Hypothesis tests and confidence intervals for a single coefficient
#
# R: `coeftest(model, vcov. = vcovHC, type = "HC1")` for
# `score ~ STR + english`, and the $p$-value of the slope by hand with
# `pt()`.

# %%
sec7_1_hc1 = sp.regress("score ~ STR + english", data=CASchools, robust="hc1")
print(sec7_1_hc1.summary())
t_STR = sec7_1_hc1.tvalues["STR"]
sec7_1_p = scalars(t=t_STR, p=2 * (1 - stats.t.cdf(abs(t_STR), df=sec7_1_hc1.df_resid)))

# %% [markdown]
# R: `confint(model)` and `confint(model, level = 0.9)` use the
# classical variance and the $t$ distribution; the book then builds
# robust intervals by hand with `qnorm(0.975)` and `qnorm(0.95)`.

# %%
model = sp.regress("score ~ STR + english", data=CASchools)
ci95, ci90 = model.conf_int(), model.conf_int(alpha=0.1)
rob_se = sec7_1_hc1.std_errors
b = model.params
terms = ["Intercept", "STR", "english"]
sec7_1_ci = scalars(**{f"{lab}_{lh}_{t}": ci.loc[t].iloc[j] for lab, ci in (("c95", ci95), ("c90", ci90))
                       for t in terms for j, lh in enumerate(("lo", "hi"))},
                    **{f"r{lev}_{lh}_{t}": b[t] + sgn * stats.norm.ppf(q) * rob_se[t]
                       for lev, q in ((95, 0.975), (90, 0.95)) for t in terms
                       for lh, sgn in (("lo", -1), ("hi", 1))})
print(pd.DataFrame({"lower 95%": ci95.iloc[:, 0], "upper 95%": ci95.iloc[:, 1],
                    "robust lower": b - stats.norm.ppf(0.975) * rob_se,
                    "robust upper": b + stats.norm.ppf(0.975) * rob_se}))

# %% [markdown]
# ## 7.2 An application to test scores and the student–teacher ratio
#
# R: expenditure per pupil in thousands of dollars, `score ~ STR + english
# + expenditure` with robust standard errors, and
# `cor(STR, expenditure)`.

# %%
CASchools["expenditure"] = CASchools.expenditure / 1000
sec7_2_hc1 = sp.regress("score ~ STR + english + expenditure", data=CASchools, robust="hc1")
print(sec7_2_hc1.summary())
sec7_2_cor = sp.pwcorr(CASchools, vars=["STR", "expenditure"], output="dataframe").loc["STR", "expenditure"]

# %% [markdown]
# ## 7.3 Joint hypothesis testing using the $F$-statistic
#
# R: `linearHypothesis(model, c("STR=0", "expenditure=0"))`, the same with
# `white.adjust = "hc1"`, the test of all three slopes, and
# `summary(model)$fstatistic`.

# %%
sec7_3_model = sp.regress("score ~ STR + english + expenditure", data=CASchools)
sec7_3_F = sp.test(sec7_3_model, "STR=0, expenditure=0")
sec7_3_F_hc1 = sp.test(sec7_2_hc1, "STR=0, expenditure=0")
sec7_3_F_all = sp.test(sec7_3_model, "STR=0, english=0, expenditure=0")
sec7_3_fstat = sec7_3_model.diagnostics["F-statistic"]
for name, t in (("homoskedastic", sec7_3_F), ("HC1", sec7_3_F_hc1), ("all slopes", sec7_3_F_all)):
    print(f"{name:>14}: F = {t['statistic']:.4f}, p = {t['pvalue']:.6f}")
sec7_3_F_p = sec7_3_F["pvalue"]
sec7_3_F_hc1_p = sec7_3_F_hc1["pvalue"]

# %% [markdown]
# ## 7.4 Confidence sets for multiple coefficients
#
# R: `confidenceEllipse(model, which.coef = c("STR", "expenditure"))`,
# with the classical and the HC1 variance. The 95% confidence set is the
# ellipse $\{\beta: (\hat\beta - \beta)' \hat V^{-1} (\hat\beta - \beta) \le
# \chi^2_{2,0.95}\}$ (`car` uses $2 F_{2, n-k-1; 0.95}$ for an `lm` fit,
# as here).

# %%
def ellipse(fit, terms, crit, k=200):
    V = fit.vcov().loc[terms, terms].to_numpy()
    c = fit.params[terms].to_numpy()
    a = np.linspace(0, 2 * np.pi, k)
    return c[:, None] + np.linalg.cholesky(V * crit) @ np.vstack([np.cos(a), np.sin(a)])


crit = 2 * stats.f.ppf(0.95, 2, sec7_3_model.df_resid)
for fit, col, lab in ((sec7_3_model, "red", "Homoskedasticity-only"), (sec7_2_hc1, "steelblue", "Robust (HC1)")):
    e = ellipse(fit, ["STR", "expenditure"], crit)
    plt.fill(e[0], e[1], alpha=0.3, color=col, label=lab)
plt.xlabel("Coefficients of STR")
plt.ylabel("Coefficients of Expenditure")
plt.title("95% Confidence Sets")
plt.legend()
plt.show()

# %% [markdown]
# ## 7.5 Model specification for multiple regression
#
# R: `score ~ STR + english + lunch` with robust standard errors; then a
# made-up regressor, parking lot space (`PLS`), built from income, STR and
# expenditure plus noise (`set.seed(1)`), which "explains" test scores
# well without any causal meaning; and `cor(calworks, lunch)`.

# %%
sec7_5_lunch = sp.regress("score ~ STR + english + lunch", data=CASchools, robust="hc1")
print(sec7_5_lunch.summary())

rng = np.random.default_rng(1)
CASchools["PLS"] = (22 * CASchools.income - 15 * CASchools.STR + 0.2 * CASchools.expenditure
                    + rng.normal(0, 80, 420) + 3000)
CASchools[["PLS"]].to_csv(SIM / "ch07_pls.csv", index=False)
sec7_5_pls = sp.regress("score ~ PLS", data=CASchools)
print(sec7_5_pls.summary())
sec7_5_cor = sp.pwcorr(CASchools, vars=["calworks", "lunch"], output="dataframe").loc["calworks", "lunch"]

# %% [markdown]
# Note: as in the book's code, `expenditure` is in thousands of dollars by
# now, so its weight in `PLS` is negligible.

# %% [markdown]
# ## 7.6 Analysis of the test score data set
#
# R: the correlations of the score with the three student characteristics,
# then five specifications, all with HC1 standard errors (the book's
# `stargazer` table).

# %%
fig, axs = plt.subplots(1, 3, figsize=(12, 3.5))
for ax, v, t in zip(axs, ("english", "lunch", "calworks"),
                    ("Percentage of English language learners", "Percentage qualifying for reduced price lunch",
                     "Percentage qualifying for income assistance")):
    ax.scatter(CASchools[v], CASchools.score, s=8, color="steelblue")
    ax.set(xlabel=v, ylabel="Score", title=t)
    ax.title.set_fontsize(8)
plt.tight_layout()
plt.show()

c = sp.pwcorr(CASchools, vars=["score", "english", "lunch", "calworks"], output="dataframe")
sec7_6_cor = scalars(english=c.loc["score", "english"], lunch=c.loc["score", "lunch"],
                     calworks=c.loc["score", "calworks"])
print(sec7_6_cor.params)

specs = ["STR", "STR + english", "STR + english + lunch", "STR + english + calworks",
         "STR + english + lunch + calworks"]
for j, rhs in enumerate(specs, 1):
    globals()[f"sec7_6_spec{j}"] = sp.regress(f"score ~ {rhs}", data=CASchools, robust="hc1")
print(sp.regtable(sec7_6_spec1, sec7_6_spec2, sec7_6_spec3, sec7_6_spec4, sec7_6_spec5,
                  model_names=["(I)", "(II)", "(III)", "(IV)", "(V)"]))

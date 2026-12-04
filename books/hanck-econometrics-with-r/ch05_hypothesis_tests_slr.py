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
# # Chapter 5 — Hypothesis Tests and Confidence Intervals in the Simple Linear Regression Model
#
# Hanck, Arnold, Gerber and Schmelzer, *Introduction to Econometrics with R*
# ([online book](https://www.econometrics-with-r.org/5-htaciitslrm.html)),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `lm(y ~ x)`, `summary()` | `sp.regress("y ~ x", data=df)` | `regress y x` |
# | `confint(model)` | `model.conf_int()` | `r(table)` rows 5–6 |
# | `coeftest(model, vcov. = vcovHC, type = "HC1")` | `sp.regress(..., robust="hc1")` | `regress ..., vce(robust)` |
# | `linearHypothesis(model, "X = 1")` | `sp.test(model, "X = 1")` | `test X = 1` |
#
# Simulated data are drawn once with NumPy and written to `<cache>/sim/`
# for the Stata run. The two large Monte Carlo studies (10,000 regressions
# on 1,000 observations each) are too big to share as files: there Stata
# draws its own random numbers, and the two rejection rates are compared
# within Monte Carlo error (🎲).
#
# Original code for this chapter: [`05-ch5.Rmd`](original/05-ch5.Rmd)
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
PARITY_MC = {}

CASchools = aer("CASchools")
CASchools["STR"] = CASchools.students / CASchools.teachers
CASchools["score"] = (CASchools.read + CASchools.math) / 2

# %% [markdown]
# ## 5.1 Testing two-sided hypotheses concerning the slope coefficient
#
# R: `summary(linear_model)$coefficients`, `linear_model$df.residual`, and
# the $p$-value of $t = -4.751327$ from the $t_{418}$ and the normal
# distribution.

# %%
sec5_1_lm = sp.regress("score ~ STR", data=CASchools)
print(sec5_1_lm.summary())
sec5_1_p = scalars(df=sec5_1_lm.df_resid, p_t=2 * stats.t.cdf(-4.751327, df=418),
                   p_norm=2 * stats.norm.cdf(-4.751327), t_STR=sec5_1_lm.tvalues["STR"],
                   p_STR=sec5_1_lm.pvalues["STR"])
print(sec5_1_p.params)

# %% [markdown]
# ## 5.2 Confidence intervals for regression coefficients
#
# R: 100 draws from $N(5, 25)$ and the 95% interval for the mean with
# known $\sigma = 5$; then 10,000 such samples and the share of intervals
# that cover 5.

# %%
rng = np.random.default_rng(4)
Y = rng.normal(5, 5, 100)
pd.DataFrame({"y": Y}).to_csv(SIM / "ch05_ci_sample.csv", index=False)
sec5_2_ci_known = scalars(lower=Y.mean() - 1.96 * 5 / 10, upper=Y.mean() + 1.96 * 5 / 10)
print(sec5_2_ci_known.params)

draws = rng.normal(5, 5, size=(10000, 100))
np.savetxt(SIM / "ch05_ci_draws.csv", draws, delimiter=",", fmt="%.17g")
lower, upper = draws.mean(axis=1) - 1.96 * 5 / 10, draws.mean(axis=1) + 1.96 * 5 / 10
cover = (lower <= 5) & (5 <= upper)
sec5_2_coverage = float(cover.mean())
print(f"coverage of 10,000 intervals: {sec5_2_coverage:.4f}")

fig, ax = plt.subplots(figsize=(5, 7))
for j in range(100):
    ax.plot([lower[j], upper[j]], [j, j], color="grey" if cover[j] else "red")
ax.axvline(5, ls="--")
ax.set(xlabel=r"$\mu$", ylabel="Sample", title="Confidence Intervals")
plt.show()

# %% [markdown]
# R: `confint(linear_model)`, and the interval for the slope by hand with
# `qt(0.975, df)`.

# %%
ci = sec5_1_lm.conf_int()
print(ci)
tcrit = stats.t.ppf(0.975, sec5_1_lm.df_resid)
sec5_2_confint = scalars(lo_cons=ci.loc["Intercept"].iloc[0], hi_cons=ci.loc["Intercept"].iloc[1],
                         lo_STR=ci.loc["STR"].iloc[0], hi_STR=ci.loc["STR"].iloc[1],
                         lo_hand=sec5_1_lm.params["STR"] - tcrit * sec5_1_lm.std_errors["STR"],
                         hi_hand=sec5_1_lm.params["STR"] + tcrit * sec5_1_lm.std_errors["STR"])

# %% [markdown]
# ## 5.3 Regression when $X$ is a binary variable
#
# R: `D <- STR < 20`; `lm(score ~ D)` and `confint(dummy_model)`.

# %%
CASchools["D"] = (CASchools.STR < 20).astype(float)
sec5_3_dummy = sp.regress("score ~ D", data=CASchools)
print(sec5_3_dummy.summary())
ci = sec5_3_dummy.conf_int()
sec5_3_confint = scalars(lo_cons=ci.iloc[0, 0], hi_cons=ci.iloc[0, 1], lo_D=ci.iloc[1, 0], hi_D=ci.iloc[1, 1])

plt.scatter(CASchools.D, CASchools.score, color="steelblue", s=12)
plt.xlabel(r"$D_i$")
plt.ylabel("Test Score")
plt.title("Dummy Regression")
plt.show()

# %% [markdown]
# ## 5.4 Heteroskedasticity and homoskedasticity
#
# R: an artificial example with error variance growing in $x$, then
# `lm(y ~ x)`.

# %%
x = np.repeat([10.0, 15, 20, 25], 25)
e = np.concatenate([rng.normal(0, sd, 25) for sd in (10, 15, 20, 25)])
het = pd.DataFrame({"x": x, "y": 720 - 3.3 * x + e})
het.to_csv(SIM / "ch05_het.csv", index=False)
sec5_4_het = sp.regress("y ~ x", data=het)
plt.scatter(het.x, het.y, color="steelblue", s=12)
plt.plot([10, 25], [sec5_4_het.params.iloc[0] + sec5_4_het.params.iloc[1] * v for v in (10, 25)], color="darkred")
plt.title("An Example of Heteroskedasticity")
plt.show()

# %% [markdown]
# ### A real-world example: earnings and education
#
# R: `data("CPSSWEducation")`; `lm(earnings ~ education)`, `confint()`,
# and the homoskedasticity-only standard error of the slope by hand,
# $\sqrt{SER^2 / \sum (X_i - \bar X)^2}$.

# %%
cps = aer("CPSSWEducation")
print(sp.sumstats(cps, vars=["age", "earnings", "education"]))
sec5_4_labor = sp.regress("earnings ~ education", data=cps)
print(sec5_4_labor.summary())
ci = sec5_4_labor.conf_int()
ser = np.sqrt(np.sum(sec5_4_labor.residuals() ** 2) / sec5_4_labor.df_resid)
V = (len(cps) - 1) * cps.education.var()
sec5_4_labor_ci = scalars(lo_cons=ci.iloc[0, 0], hi_cons=ci.iloc[0, 1], lo_educ=ci.iloc[1, 0],
                          hi_educ=ci.iloc[1, 1], SER=ser, se_hand=np.sqrt(ser**2 / V))

# %% [markdown]
# ### Heteroskedasticity-robust standard errors
#
# R: `vcovHC(linear_model, type = "HC1")` and
# `coeftest(linear_model, vcov. = vcov)`. StatsPAI:
# `robust="hc1"` (Stata `vce(robust)`).

# %%
sec5_4_hc1 = sp.regress("score ~ STR", data=CASchools, robust="hc1")
print(sec5_4_hc1.summary())
print(sec5_4_hc1.vcov())

# %% [markdown]
# R: 500 heteroskedastic observations, $Y \sim N(X, (0.6X)^2)$; the test
# of $H_0: \beta_1 = 1$ (true) with the classical and the robust variance.

# %%
X = np.arange(1.0, 501.0)
lh = pd.DataFrame({"X": X, "Y": rng.normal(X, 0.6 * X)})
lh.to_csv(SIM / "ch05_lh.csv", index=False)
reg = sp.regress("Y ~ X", data=lh)
reg_rob = sp.regress("Y ~ X", data=lh, robust="hc1")
t1, t2 = sp.test(reg, "X = 1"), sp.test(reg_rob, "X = 1")
sec5_4_lh = scalars(F=t1["statistic"], p=t1["pvalue"], F_hc1=t2["statistic"], p_hc1=t2["pvalue"])
print(sec5_4_lh.params)

# %% [markdown]
# R: the same test in 10,000 samples of 1,000 observations: how often is
# the true null rejected at 5%? The classical test rejects far too often;
# the robust one is close to 5% (the book: 0.073 and 0.050).
#
# The F statistic of a single restriction is $t^2$; the loop computes it
# in closed form for all samples at once (`sp.test` above gives the same
# number on one sample). Stata repeats the study in Mata with its own
# random numbers.

# %%
X = np.arange(1.0, 1001.0)
n = len(X)
xc = X - X.mean()
rej, rej_rob = np.empty(10000, bool), np.empty(10000, bool)
crit = stats.f.ppf(0.95, 1, n - 2)
for i in range(10000):
    y = rng.normal(X, 0.6 * X)
    b1 = np.sum(xc * (y - y.mean())) / np.sum(xc**2)
    u = y - y.mean() - b1 * xc
    se = np.sqrt(np.sum(u**2) / (n - 2) / np.sum(xc**2))
    se_rob = np.sqrt(n / (n - 2) * np.sum(xc**2 * u**2)) / np.sum(xc**2)
    rej[i], rej_rob[i] = ((b1 - 1) / se) ** 2 > crit, ((b1 - 1) / se_rob) ** 2 > crit
sec5_4_mc_t = float(rej.mean())
sec5_4_mc_trob = float(rej_rob.mean())
PARITY_MC.update(sec5_4_mc_t=10000, sec5_4_mc_trob=10000)
print(f"rejection rates: classical {sec5_4_mc_t:.3f}, robust {sec5_4_mc_trob:.3f}")

# %% [markdown]
# ## 5.5 The Gauss–Markov theorem: OLS against a weighted estimator
#
# R: $10^5$ samples of 100 standard normal draws; the sample mean (OLS)
# and a weighted mean with weights $(1 \pm 0.8)/n$. Both are unbiased; OLS
# has the smaller variance ($1/n = 0.01$ against $(1 + 0.8^2)/n = 0.0164$).
# The book plots the two densities.

# %%
n, reps, eps = 100, 100000, 0.8
w = np.r_[np.full(n // 2, (1 + eps) / n), np.full(n // 2, (1 - eps) / n)]
ols = np.empty(reps)
weighted = np.empty(reps)
for start in range(0, reps, 10000):
    yy = rng.standard_normal((10000, n))
    ols[start:start + 10000], weighted[start:start + 10000] = yy.mean(axis=1), yy @ w
print(f"variance: OLS {ols.var(ddof=1):.5f}, weighted {weighted.var(ddof=1):.5f}")
g = np.linspace(-0.5, 0.5, 300)
plt.plot(g, stats.gaussian_kde(ols)(g), color="red", lw=2, label="OLS")
plt.plot(g, stats.gaussian_kde(weighted)(g), color="steelblue", lw=2, label="Weighted")
plt.axvline(0, ls="--")
plt.legend()
plt.title("Density of OLS and Weighted Estimator")
plt.show()

# %% [markdown]
# ## 5.6 The $t$-statistic when the sample size is small
#
# R: 10,000 samples of $n = 20$ with normal errors: the $t$-statistics of
# both coefficients follow the $t_{18}$ distribution (the book plots
# them). The first sample is fitted with `sp.regress`; the loop uses the
# closed-form statistics.

# %%
tb0, tb1 = np.empty(10000), np.empty(10000)
for i in range(10000):
    Xs = rng.uniform(0, 20, 20)
    Ys = rng.normal(Xs, 1)
    if i == 0:
        r0 = sp.regress("y ~ x", data=pd.DataFrame({"y": Ys, "x": Xs}))
    xm = Xs.mean()
    sxx = np.sum((Xs - xm) ** 2)
    b1 = np.sum((Xs - xm) * (Ys - Ys.mean())) / sxx
    b0 = Ys.mean() - b1 * xm
    s2 = np.sum((Ys - b0 - b1 * Xs) ** 2) / 18
    tb0[i] = b0 / np.sqrt(s2 * (1 / 20 + xm**2 / sxx))
    tb1[i] = (b1 - 1) / np.sqrt(s2 / sxx)
    if i == 0:
        assert np.isclose(tb0[0], r0.tvalues.iloc[0]) and np.isclose(tb1[0], (r0.params.iloc[1] - 1) / r0.std_errors.iloc[1])
fig, axs = plt.subplots(1, 2, figsize=(9, 3.5))
g = np.linspace(-4, 4, 300)
for ax, tt, lab in ((axs[0], tb0, r"$\hat\beta_0$"), (axs[1], tb1, r"$\hat\beta_1$")):
    ax.plot(g, stats.gaussian_kde(tt)(g), lw=2)
    ax.plot(g, stats.t.pdf(g, 18), "r--", lw=2)
    ax.set(title=lab, ylim=(0, 0.5))
plt.tight_layout()
plt.show()

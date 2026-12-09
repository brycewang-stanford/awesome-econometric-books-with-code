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
# # Chapter 4 — Linear Regression with One Regressor
#
# Hanck, Arnold, Gerber and Schmelzer, *Introduction to Econometrics with R*
# ([online book](https://www.econometrics-with-r.org/4-lrwor.html)), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# `lm()` becomes `sp.regress` (Stata `regress`). The California test score
# data are AER's `CASchools`; the simulations draw their data once with
# NumPy and write them to `<cache>/sim/`, where the Stata run reads them.
#
# Original code for this chapter: [`04-ch4.Rmd`](original/04-ch4.Rmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from hk_data import CACHE, aer
from hkfit import scalars

pd.set_option("display.width", 120)
SIM = CACHE / "sim"
SIM.mkdir(parents=True, exist_ok=True)

# %% [markdown]
# ## 4.2 Estimating the coefficients of the linear regression model
#
# R: `data(CASchools)`; the student–teacher ratio `STR = students/teachers`
# and the test score `score = (read + math)/2`; their means, standard
# deviations and quantiles (`quantile()`, R's default type 7: linear
# interpolation between order statistics, `sp.sample_quantile(type=7)`).
# Stata has no type-7 percentile, so the do-file computes the same
# interpolation by hand.

# %%
CASchools = aer("CASchools")
CASchools["STR"] = CASchools.students / CASchools.teachers
CASchools["score"] = (CASchools.read + CASchools.math) / 2

quantiles = [0.10, 0.25, 0.4, 0.5, 0.6, 0.75, 0.9]
summary = pd.DataFrame(
    {v: [CASchools[v].mean(), CASchools[v].std()] + list(sp.sample_quantile(CASchools[v], quantiles, type=7))
     for v in ("STR", "score")},
    index=["Average", "StandardDeviation"] + [f"quantile.{int(q * 100)}%" for q in quantiles]).T
print(summary.round(2))
sec4_2_summary = scalars(**{f"{c}_{v}": summary.loc[v, c] for v in ("STR", "score") for c in summary.columns})

plt.scatter(CASchools.STR, CASchools.score, color="steelblue", s=12)
plt.xlabel("STR (X)")
plt.ylabel("Test Score (Y)")
plt.title("Scattterplot of TestScore and STR")
plt.show()

# %% [markdown]
# R: `cor(STR, score)`; the OLS formulas
# $\hat\beta_1 = \sum (X_i - \bar X)(Y_i - \bar Y) / \sum (X_i - \bar X)^2$,
# $\hat\beta_0 = \bar Y - \hat\beta_1 \bar X$; then
# `lm(score ~ STR, data = CASchools)`.

# %%
X, Y = CASchools.STR, CASchools.score
beta_1 = np.sum((X - X.mean()) * (Y - Y.mean())) / np.sum((X - X.mean()) ** 2)
beta_0 = Y.mean() - beta_1 * X.mean()
sec4_2_formula = scalars(cor=sp.pwcorr(CASchools, vars=["STR", "score"], output="dataframe").loc["STR", "score"],
                         beta_1=beta_1, beta_0=beta_0)
print(sec4_2_formula.params)

sec4_2_lm = sp.regress("score ~ STR", data=CASchools)
print(sec4_2_lm.summary())

plt.scatter(CASchools.STR, CASchools.score, color="steelblue", s=12)
xs = np.linspace(CASchools.STR.min(), CASchools.STR.max(), 2)
plt.plot(xs, sec4_2_lm.params["Intercept"] + sec4_2_lm.params["STR"] * xs, color="black")
plt.xlabel("STR (X)")
plt.ylabel("Test Score (Y)")
plt.show()

# %% [markdown]
# ## 4.3 Measures of fit
#
# R: `summary(linear_model)`; $R^2 = 1 - SSR/TSS$ and the standard error
# of the regression $SER = \sqrt{SSR/(n-2)}$ by hand. Stata: `e(r2)`,
# `e(rmse)`.

# %%
SSR = np.sum(sec4_2_lm.residuals() ** 2)
TSS = np.sum((Y - Y.mean()) ** 2)
n = len(CASchools)
sec4_3_fit = scalars(R2=1 - SSR / TSS, R2_sp=sec4_2_lm.r2, SER=np.sqrt(SSR / (n - 2)))
print(sec4_3_fit.params)

# %% [markdown]
# ## 4.4 The least squares assumptions
#
# ### Assumption 1: $E(u \mid X) = 0$
#
# R: `set.seed(321)`; $Y = X^2 + 2X + u$ with $X \sim U(-5, 5)$: a
# straight line (`mod_simple`) has errors whose mean depends on $X$; the
# quadratic model `lm(Y ~ X + I(X^2))` fits.

# %%
rng = np.random.default_rng(321)
a1 = pd.DataFrame({"X": rng.uniform(-5, 5, 50)})
a1["Y"] = a1.X ** 2 + 2 * a1.X + rng.normal(0, 1, 50)
a1.to_csv(SIM / "ch04_assumption1.csv", index=False)
sec4_4_simple = sp.regress("Y ~ X", data=a1)
sec4_4_quadratic = sp.regress("Y ~ X + I(X**2)", data=a1)
print(sp.regtable(sec4_4_simple, sec4_4_quadratic, model_names=["Linear", "Quadratic"]))

xs = np.sort(a1.X)
plt.scatter(a1.X, a1.Y, color="steelblue", s=12)
plt.plot(xs, sec4_4_simple.params["Intercept"] + sec4_4_simple.params["X"] * xs, color="red", label="Linear Regression Line")
q = sec4_4_quadratic.params
plt.plot(xs, q.iloc[0] + q.iloc[1] * xs + q.iloc[2] * xs**2, color="black", label="Quadratic Model")
plt.legend()
plt.show()

# %% [markdown]
# ### Assumption 2: i.i.d. data
#
# R: an autoregressive series $X_t = -50 + 0.98 X_{t-1} + u_t$ for
# 1951–2000; the book only plots it.

# %%
x = np.empty(50)
x[0] = 5000
for t in range(1, 50):
    x[t] = -50 + 0.98 * x[t - 1] + rng.normal(0, 200)
plt.plot(np.arange(1951, 2001), x, color="steelblue")
plt.xlabel("Date")
plt.ylabel("Workers")
plt.title("Number of Employees")
plt.show()

# %% [markdown]
# ### Assumption 3: large outliers are rare
#
# R: ten points with one outlier (`Y[9] <- 2000`), and the regression with
# and without it.

# %%
out = pd.DataFrame({"X": np.sort(rng.uniform(30, 70, 10)), "Y": rng.normal(200, 50, 10)})
out.loc[8, "Y"] = 2000
out.to_csv(SIM / "ch04_outlier.csv", index=False)
sec4_4_outlier = sp.regress("Y ~ X", data=out)
sec4_4_no_outlier = sp.regress("Y ~ X", data=out.drop(index=8))
print(sp.regtable(sec4_4_outlier, sec4_4_no_outlier, model_names=["With outlier", "Without"]))

# %% [markdown]
# ## 4.5 The sampling distribution of the OLS estimator
#
# ### Simulation study 1
#
# R: a population of $N = 100{,}000$ with $Y = -2 + 3.5 X + u$,
# $X \sim U(0, 20)$, $u \sim N(0, 10^2)$; the large-sample variances of
# $\hat\beta_0$ and $\hat\beta_1$ for $n = 100$ (Key Concept 4.4), then
# 10,000 samples of 100 and the variance of the estimates.
#
# The 10,000 regressions use the closed-form OLS on the stacked samples
# (one `sp.regress` call per sample takes about 10 ms; the first sample is
# fitted with `sp.regress` as a check). The do-file reads the same
# population and sample indices and runs the regressions in Mata.

# %%
N = 100000
pop = pd.DataFrame({"X": rng.uniform(0, 20, N)})
pop["u"] = rng.normal(0, 10, N)
pop["Y"] = -2 + 3.5 * pop.X + pop.u
pop.to_csv(SIM / "ch04_population.csv", index=False)

n = 100
Xp, up = pop.X.to_numpy(), pop.u.to_numpy()
H = 1 - Xp.mean() / np.mean(Xp**2) * Xp
var_b0 = np.var(H * up, ddof=1) / (n * np.mean(H**2) ** 2)
var_b1 = np.var((Xp - Xp.mean()) * up, ddof=1) / (n * np.var(Xp, ddof=1) ** 2)

reps = 10000
idx = np.array([rng.choice(N, n, replace=False) for _ in range(reps)])
pd.DataFrame(idx + 1).to_csv(SIM / "ch04_indices.csv", index=False, header=False)


def ols_draws(idx):
    xs, ys = pop.X.to_numpy()[idx], pop.Y.to_numpy()[idx]
    xc = xs - xs.mean(axis=1, keepdims=True)
    b1 = np.sum(xc * (ys - ys.mean(axis=1, keepdims=True)), axis=1) / np.sum(xc**2, axis=1)
    return ys.mean(axis=1) - b1 * xs.mean(axis=1), b1


b0, b1 = ols_draws(idx)
first = sp.regress("Y ~ X", data=pop.iloc[idx[0]])
assert np.allclose(first.params.to_numpy(), [b0[0], b1[0]])
sec4_5_sim1 = scalars(var_b0=var_b0, var_b1=var_b1, mc_var_b0=np.var(b0, ddof=1), mc_var_b1=np.var(b1, ddof=1),
                      mc_mean_b0=b0.mean(), mc_mean_b1=b1.mean())
print(sec4_5_sim1.params)

fig, axs = plt.subplots(1, 2, figsize=(9, 3.5))
from scipy.stats import norm
for ax, b, true, v, lab in ((axs[0], b0, -2, var_b0, r"$\hat\beta_0$"), (axs[1], b1, 3.5, var_b1, r"$\hat\beta_1$")):
    ax.hist(b, bins=40, density=True, color="steelblue")
    g = np.linspace(b.min(), b.max(), 200)
    ax.plot(g, norm.pdf(g, true, np.sqrt(v)), color="red", lw=2)
    ax.set_title(lab)
plt.tight_layout()
plt.show()

# %% [markdown]
# ### Simulation study 2
#
# R: 1,000 samples each of $n = 100, 250, 1000, 3000$: the distribution of
# $\hat\beta_1$ tightens around 3.5 as $n$ grows (the book plots the
# densities; the variances are shown here too).

# %%
var_by_n = {}
fig, ax = plt.subplots()
for nn in (100, 250, 1000, 3000):
    _, bb = ols_draws(np.array([rng.choice(N, nn, replace=False) for _ in range(1000)]))
    var_by_n[nn] = bb.var(ddof=1)
    g = np.linspace(2.5, 4.5, 300)
    from scipy.stats import gaussian_kde
    ax.plot(g, gaussian_kde(bb)(g), label=f"n = {nn}")
ax.axvline(3.5, ls="--", color="grey")
ax.legend()
plt.show()
print(pd.Series(var_by_n, name="variance of the slope"))

# %% [markdown]
# ### Simulation study 3
#
# R: 100 draws from a bivariate normal ($\mu = (5, 5)$, variances 5,
# covariance 4); the regression on the points with $|X - \bar X| > 1$
# (`set1`) estimates the slope more precisely than the regression on the
# points close to the mean (`set2`).

# %%
bvn = pd.DataFrame(rng.multivariate_normal([5, 5], [[5, 4], [4, 5]], 100), columns=["X", "Y"])
bvn.to_csv(SIM / "ch04_bvn.csv", index=False)
far = (bvn.X - bvn.X.mean()).abs() > 1
sec4_5_set1 = sp.regress("Y ~ X", data=bvn[far])
sec4_5_set2 = sp.regress("Y ~ X", data=bvn[~far])
print(sp.regtable(sec4_5_set1, sec4_5_set2, model_names=["set1", "set2"]))

plt.scatter(bvn.X[far], bvn.Y[far], color="steelblue", s=12, label="Set1")
plt.scatter(bvn.X[~far], bvn.Y[~far], color="red", s=12, label="Set2")
g = np.linspace(bvn.X.min(), bvn.X.max(), 2)
plt.plot(g, sec4_5_set1.params.iloc[0] + sec4_5_set1.params.iloc[1] * g, color="steelblue")
plt.plot(g, sec4_5_set2.params.iloc[0] + sec4_5_set2.params.iloc[1] * g, color="red")
plt.legend()
plt.show()

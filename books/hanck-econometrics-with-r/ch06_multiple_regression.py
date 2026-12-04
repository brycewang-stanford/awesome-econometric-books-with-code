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
# # Chapter 6 — Regression Models with Multiple Regressors
#
# Hanck, Arnold, Gerber and Schmelzer, *Introduction to Econometrics with R*
# ([online book](https://www.econometrics-with-r.org/6-rmwmr.html)), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# `lm()` becomes `sp.regress`. When a regressor is perfectly collinear with
# the others, R reports its coefficient as `NA`; `sp.regress` drops it (with
# a warning) and Stata's `regress` marks it `o.` (omitted): the remaining
# estimates are the same.
#
# Original code for this chapter: [`06-ch6.Rmd`](original/06-ch6.Rmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from hk_data import CACHE, aer
from hkfit import scalars

SIM = CACHE / "sim"
SIM.mkdir(parents=True, exist_ok=True)

CASchools = aer("CASchools")
CASchools["STR"] = CASchools.students / CASchools.teachers
CASchools["score"] = (CASchools.read + CASchools.math) / 2

# %% [markdown]
# ## 6.1 Omitted variable bias
#
# R: `cor(STR, score)`, `cor(STR, english)`; the short regression
# `lm(score ~ STR)` and the long one `lm(score ~ STR + english)`.

# %%
c = sp.pwcorr(CASchools, vars=["STR", "score", "english"], output="dataframe")
sec6_1_cor = scalars(STR_score=c.loc["STR", "score"], STR_english=c.loc["STR", "english"])
print(sec6_1_cor.params)

sec6_1_short = sp.regress("score ~ STR", data=CASchools)
sec6_1_long = sp.regress("score ~ STR + english", data=CASchools)
print(sp.regtable(sec6_1_short, sec6_1_long))

# %% [markdown]
# ## 6.2 The multiple regression model
#
# R: `summary(mult.mod)$coef` — the long regression above. The book shows
# the regression plane in 3D:

# %%
fig = plt.figure(figsize=(6, 5))
ax = fig.add_subplot(projection="3d")
ax.scatter(CASchools.STR, CASchools.english, CASchools.score, s=6, color="steelblue")
g1, g2 = np.meshgrid(np.linspace(CASchools.STR.min(), CASchools.STR.max(), 25),
                     np.linspace(CASchools.english.min(), CASchools.english.max(), 25))
b = sec6_1_long.params
ax.plot_surface(g1, g2, b["Intercept"] + b["STR"] * g1 + b["english"] * g2, color="red", alpha=0.4)
ax.set(xlabel="STR", ylabel="PctEL", zlabel="TestScore")
plt.show()

# %% [markdown]
# ## 6.3 Measures of fit in multiple regression
#
# R: $SER = \sqrt{SSR/(n-k-1)}$, $R^2 = 1 - SSR/TSS$ and
# $\bar R^2 = 1 - \frac{n-1}{n-k-1} SSR/TSS$ by hand.

# %%
n, k = len(CASchools), 2
SSR = np.sum(sec6_1_long.residuals() ** 2)
TSS = np.sum((CASchools.score - CASchools.score.mean()) ** 2)
sec6_3_fit = scalars(SER=np.sqrt(SSR / (n - k - 1)), R2=1 - SSR / TSS,
                     adj_R2=1 - (n - 1) / (n - k - 1) * SSR / TSS,
                     R2_sp=sec6_1_long.r2, adj_R2_sp=sec6_1_long.r2_adj)
print(sec6_3_fit.params)

# %% [markdown]
# ## 6.4 OLS assumptions in multiple regression: multicollinearity
#
# ### Perfect multicollinearity
#
# R: `FracEL <- english / 100` is a multiple of `english`; R gives `NA`
# for `FracEL`. Then `NS`, a dummy for `STR < 12`... which is 1 for every
# district (no district has fewer than 12 students per teacher), so it
# equals the constant: R drops `NS`.

# %%
CASchools["FracEL"] = CASchools.english / 100
sec6_4_fracel = sp.regress("score ~ STR + english + FracEL", data=CASchools)
print(sec6_4_fracel.summary())

CASchools["NS"] = np.where(CASchools.STR < 12, 0.0, 1.0)
sec6_4_ns = sp.regress("score ~ computer + english + NS", data=CASchools)
print(sec6_4_ns.summary())
print(CASchools.NS.value_counts())

# %% [markdown]
# R: `set.seed(1)`; a random `direction` (North, South, East, West) for each
# district, entered as a factor: R makes three dummies with `East`, the
# first level, left out — the dummy-variable trap is avoided
# automatically, as with `C(direction)` here and `i.direction` in Stata.
# The draws are NumPy's and are saved for the Stata run.

# %%
rng = np.random.default_rng(1)
CASchools["direction"] = rng.choice(["West", "North", "South", "East"], 420)
CASchools[["direction"]].to_csv(SIM / "ch06_direction.csv", index=False)
sec6_4_direction = sp.regress("score ~ STR + english + C(direction)", data=CASchools)
print(sec6_4_direction.summary())

# %% [markdown]
# R: `PctES <- 100 - english`; with a constant, `english + PctES = 100`
# is perfectly collinear: `PctES` is dropped.

# %%
CASchools["PctES"] = 100 - CASchools.english
sec6_4_pctes = sp.regress("score ~ STR + english + PctES", data=CASchools)
print(sec6_4_pctes.summary())

# %% [markdown]
# ### Simulation study: imperfect multicollinearity
#
# R: 10,000 samples of $n = 50$ with $Y = 5 + 2.5 X_1 + 3 X_2 + u$ and
# $\text{corr}(X_1, X_2) = 0.25$, then 0.85; the variance of both slope
# estimates rises with the correlation. The loop uses the closed-form OLS
# (`np.linalg.lstsq`); the first sample is fitted with `sp.regress` and
# compared with Stata. The variances themselves are random and not
# compared.

# %%
n = 50
S1 = [[10, 2.5], [2.5, 10]]
S2 = [[10, 8.5], [8.5, 10]]
coefs1, coefs2 = np.empty((10000, 2)), np.empty((10000, 2))
for i in range(10000):
    X = rng.multivariate_normal([0, 0], S1, n)
    u = rng.normal(0, 5, n)
    Y = 5 + 2.5 * X[:, 0] + 3 * X[:, 1] + u
    if i == 0:
        first = pd.DataFrame({"Y": Y, "X1": X[:, 0], "X2": X[:, 1]})
    coefs1[i] = np.linalg.lstsq(np.c_[np.ones(n), X], Y, rcond=None)[0][1:]
    X = rng.multivariate_normal([0, 0], S2, n)
    Y = 5 + 2.5 * X[:, 0] + 3 * X[:, 1] + u
    coefs2[i] = np.linalg.lstsq(np.c_[np.ones(n), X], Y, rcond=None)[0][1:]
first.to_csv(SIM / "ch06_first.csv", index=False)
sec6_4_first = sp.regress("Y ~ X1 + X2", data=first)
assert np.allclose(sec6_4_first.params.iloc[1:].to_numpy(), coefs1[0])
print("variances, corr 0.25:", coefs1.var(axis=0, ddof=1).round(5))
print("variances, corr 0.85:", coefs2.var(axis=0, ddof=1).round(5))

# %% [markdown]
# ## 6.5 The distribution of the OLS estimators in multiple regression
#
# R: 10,000 samples with $\mu = (50, 100)$; the joint distribution of
# $(\hat\beta_1, \hat\beta_2)$ is bivariate normal with a negative
# correlation (the book shows a 3D density; here a 2D one).

# %%
coefs = np.empty((10000, 2))
for i in range(10000):
    X = rng.multivariate_normal([50, 100], S1, n)
    Y = 5 + 2.5 * X[:, 0] + 3 * X[:, 1] + rng.normal(0, 5, n)
    coefs[i] = np.linalg.lstsq(np.c_[np.ones(n), X], Y, rcond=None)[0][1:]
print(f"cor(hat beta_1, hat beta_2) = {np.corrcoef(coefs.T)[0, 1]:.4f}")
plt.hexbin(coefs[:, 0], coefs[:, 1], gridsize=40, cmap="Blues")
plt.xlabel(r"$\hat\beta_1$")
plt.ylabel(r"$\hat\beta_2$")
plt.show()

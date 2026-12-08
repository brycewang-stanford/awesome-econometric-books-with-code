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
# # Chapter 14 — Generalized method of moments
#
# Hamilton, *Time Series Analysis* (1994), Section 14.1 (pp. 409–415): the
# degrees of freedom ν of a Student t sample estimated by maximum
# likelihood, by the method of moments [14.1.5] and by two-step GMM with the
# second and fourth moments [14.1.7], [14.1.18], [14.1.27]; and the same GMM
# recipe for a symmetric gamma sample, as RcompHam94's `p410.R` computes
# them, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch14.do`](stata/ch14.do).
#
# | R (RcompHam94) | StatsPAI | Stata |
# |---|---|---|
# | `optimize(f=-sum(log(dt(Y, df=nu))))` | `sp.gmm` with the score of the t log density (exactly identified: the MLE) | `mlexp (lngamma((ν+1)/2) − ...)` |
# | `nu <- 2*mu2/(mu2-1)` [14.1.5] | NumPy | `summarize`, `display` |
# | `compute.estimates(Y, h)`: W = I, then Ŝ⁻¹ with Ŝ = (1/T) Σ h h′ [14.1.18]; J = T·Q [14.1.27] | `sp.gmm(moments, theta0, method="twostep")`, `T * Q` | `gmm (...) (...), twostep winitial(identity)`; `e(J)` |
#
# **Draws.** `p410.R` draws `rt(500, 10)` and `rgamma(500, 10) * sign(runif(500, -1, 1))`
# without a seed, so its numbers cannot be reproduced. Here the draws are
# made once in NumPy with a fixed seed and written to the data cache, and
# the Stata run reads the same numbers.
#
# **A slip in `p410.R`.** The script evaluates Ŝ at
# `THETA = stage.1.results$objective`, the value of the first-step
# criterion, instead of at the first-step estimate. Here Ŝ is evaluated at
# the first-step estimate, as [14.1.18] says (and as Stata's `gmm` does).
#
# **Standard errors.** The ML standard error is the sandwich (`mlexp, vce(robust)`),
# which is what GMM on the score gives; for the two-step GMM the robust
# sandwich with the weight of the second step (Stata's convention:
# `sandwich_weight="estimation"`).
#
# Original code for this chapter:
# [`p410.R`](original/RcompHam94/demo/p410.R), explained in
# [`p410.H`](original/RcompHam94/doc/p410.H)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.special import digamma
from ham_data import CACHE
from hamfit import Fit, scalars

PARITY_NOTES = {
    "ex14_410_ml": "same estimate; Stata's vce(robust) after mlexp multiplies the sandwich by n/(n-1) = 500/499, "
                   "sp.gmm does not, so the standard error differs by 1e-3 (relative)",
}

rng = np.random.default_rng(410)
draws = pd.DataFrame({
    "y": rng.standard_t(10, size=500),
    "yg": rng.gamma(10.0, size=500) * np.sign(rng.uniform(-1, 1, size=500)),
})
(CACHE / "sim").mkdir(parents=True, exist_ok=True)
draws.to_csv(CACHE / "sim" / "p410.csv", index=False, float_format="%.17g")
Y, YG = draws.y.to_numpy(), draws.yg.to_numpy()


def as_fit(g, name):
    return Fit(pd.Series(g.params.to_numpy(), index=[name]), pd.Series(g.std_errors.to_numpy(), index=[name]),
               nobs=len(Y))


# %% [markdown]
# ## Maximum likelihood of ν (top of p. 410)
#
# ```r
# objective <- function(nu, Y) { -sum(log(dt(Y, df=nu))) }
# classical.results <- optimize(interval=c(1,30), f=objective, Y=Y)
# ```
#
# Stata: `mlexp (lngamma(({nu}+1)/2) - lngamma({nu}/2) - .5*ln(_pi*{nu}) - ({nu}+1)/2*ln(1+y^2/{nu})), vce(robust)`


# %%
def t_score(theta, data=None):
    nu = theta[0]
    return (0.5 * digamma((nu + 1) / 2) - 0.5 * digamma(nu / 2) - 1 / (2 * nu)
            - 0.5 * np.log1p(Y ** 2 / nu) + (nu + 1) / 2 * Y ** 2 / (nu ** 2 + nu * Y ** 2))[:, None]


ml = sp.gmm(t_score, np.array([10.0]), method="onestep", small=False, param_names=["nu"])
ex14_410_ml = as_fit(ml, "nu")
print(ex14_410_ml)

# %% [markdown]
# ## Method of moments, ν = 2μ₂/(μ₂ − 1) [14.1.5]

# %%
mu2 = np.mean(Y ** 2)
ex14_410_mom = 2 * mu2 / (mu2 - 1)
print(ex14_410_mom)

# %% [markdown]
# ## Two-step GMM with E[Y²] = ν/(ν−2) and E[Y⁴] = 3ν²/((ν−2)(ν−4)), and the J test
#
# ```r
# h <- function(Yt, THETA) { nu <- THETA; c(Yt^2 - nu/(nu-2), Yt^4 - 3*nu^2 / ((nu - 2) * (nu- 4))) }
# estimates <- compute.estimates(Y %o% 1, h, interval=c(5,30))
# ```
#
# Stata: `gmm (y^2 - {nu}/({nu}-2)) (y^4 - 3*{nu}^2/(({nu}-2)*({nu}-4))), twostep winitial(identity)`


# %%
def t_moments(theta, data=None):
    nu = theta[0]
    return np.column_stack([Y ** 2 - nu / (nu - 2), Y ** 4 - 3 * nu ** 2 / ((nu - 2) * (nu - 4))])


gt = sp.gmm(t_moments, np.array([10.0]), method="twostep", small=False, sandwich_weight="estimation",
            param_names=["nu"])
ex14_410_gmm = as_fit(gt, "nu")
gbar = t_moments(gt.params.to_numpy()).mean(axis=0)
h1 = t_moments(sp.gmm(t_moments, np.array([10.0]), method="onestep", small=False).params.to_numpy())
W = np.linalg.inv(h1.T @ h1 / len(Y))
ex14_410_gmm_J = len(Y) * float(gbar @ W @ gbar)
print(ex14_410_gmm, ex14_410_gmm_J)

# %% [markdown]
# ## The same recipe for a symmetric gamma sample (end of `p410.R`)
#
# ```r
# Yg <- rgamma(500,10) * sign(runif(500, -1, 1))
# hg <- function(Yt, THETA) { k <- THETA; ...; c(Yt^2 - sigma - mu^2, Yt^4 - (kurt*(sigma^2)+3) - 4*(skew*sigma^1.5)*mu - 6*sigma*mu^2 - mu^4) }
# ```
#
# with μ = σ = k, skewness 2/√k and excess kurtosis 6/k, as the script writes
# them. Stata: `gmm` with the same two moments.


# %%
def g_moments(theta, data=None):
    k = theta[0]
    mu = sigma = k
    skew, kurt = 2 / np.sqrt(k), 6 / k
    return np.column_stack([YG ** 2 - sigma - mu ** 2,
                            YG ** 4 - (kurt * sigma ** 2 + 3) - 4 * (skew * sigma ** 1.5) * mu
                            - 6 * sigma * mu ** 2 - mu ** 4])


gg = sp.gmm(g_moments, np.array([10.0]), method="twostep", small=False, sandwich_weight="estimation",
            param_names=["k"])
ex14_410_gamma = Fit(pd.Series(gg.params.to_numpy(), index=["k"]), pd.Series(gg.std_errors.to_numpy(), index=["k"]),
                     nobs=len(YG))
print(ex14_410_gamma)

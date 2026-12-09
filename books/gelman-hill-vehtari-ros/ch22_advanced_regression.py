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
# # Chapter 22 — Advanced regression and multilevel models
#
# Gelman, Hill & Vehtari, *Regression and Other Stories* (2020), Chapter 22,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch22.do`](stata/ch22.do) is the Stata 18 reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `stan_glm(cbind(y, n-y) ~ x, family=binomial(link="logit"))` (golf putts) | `sp.logit` on the putts expanded to one row each | `logit` on the same expanded data |
# | the same on the 19 grouped rows | `sp.glm("cbind(y, n - y) ~ x", family="binomial")` | `glm y x, family(binomial n)` |
# | `stan(file="golf_trig.stan")` (geometry-based model) | `sp.mle` with the binomial log likelihood | `mlexp` |
#
# **How the book's numbers compare.** The grouped binomial likelihood
# equals the likelihood of the putts one by one, so the maximum likelihood
# logit on the 2,929 expanded putts is the book's model; the book's
# `stan_glm` medians agree with it to the printed digits.
#
# The geometry-based golf model (`golf_trig.stan`) has one parameter, the
# angle error σ, and a flat prior on σ > 0, so its posterior median (0.0267
# in the book) sits next to the maximum likelihood estimate, which is
# compared: `sp.mle` with a user-written log likelihood, Stata `mlexp`.
#
# **Not covered:** the
# same-sex-marriage splines and GAMs (`stan_gamm4`), and the scalability
# demonstration (timing of `stan_glm` algorithms).
#
# Original code for this chapter:
# [`golf.Rmd`](original/Golf/golf.Rmd),
# [`golf_trig.stan`](original/Golf/golf_trig.stan)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from ros_data import read

golf = read("golf")
putts = pd.DataFrame({
    "x": np.repeat(golf["x"].to_numpy(), golf["n"].to_numpy()),
    "made": np.concatenate([np.r_[np.ones(s), np.zeros(n - s)] for n, s in zip(golf["n"], golf["y"])]),
})

# %%
sec22_1_golf_logit = sp.logit("made ~ x", data=putts)
sec22_1_golf_logit.summary()

# %% [markdown]
# The same model on the 19 grouped rows: successes and failures in each
# row, R's `cbind(y, n - y)` (Stata: `glm y x, family(binomial n)`).

# %%
sec22_2_golf_grouped = sp.glm("cbind(y, n - y) ~ x", data=golf, family="binomial")
sec22_2_golf_grouped.summary()

# %% [markdown]
# ## The geometry-based model
#
# ```stan
# vector[J] p = 2*Phi(asin((R-r) ./ x) / sigma) - 1;
# y ~ binomial(n, p);
# ```
#
# A putt goes in when the angle error is below asin((R − r)/x), with the
# ball's radius r = 1.68/2 inches and the hole's R = 4.25/2 inches (x in
# feet). The binomial log likelihood of the 19 rows, maximised over σ
# (`sp.mle`, observed-information SE; Stata `mlexp` from the same start).

# %%
from scipy.special import gammaln
from scipy.stats import norm

r_ball, R_hole = (1.68 / 2) / 12, (4.25 / 2) / 12


def golf_trig_ll(theta, d):
    p = 2 * norm.cdf(np.arcsin((R_hole - r_ball) / d["x"].to_numpy()) / theta[0]) - 1
    n, y = d["n"].to_numpy(), d["y"].to_numpy()
    return gammaln(n + 1) - gammaln(y + 1) - gammaln(n - y + 1) + y * np.log(p) + (n - y) * np.log1p(-p)


# Stata: mlexp (lnfactorial(n) - ... + y*ln(2*normal(asin((R-r)/x)/{sigma})-1) + ...), start sigma = .02
# (the parameter is named sigma_angle: tools/compare.py sets terms named sigma aside)
sec22_3_golf_trig = sp.mle(golf_trig_ll, {"sigma_angle": 0.02}, data=golf)
sigma = sec22_3_golf_trig.params["sigma_angle"]
print(f"sigma = {sigma:.5f} radians ({np.degrees(sigma):.2f} degrees), "
      f"SE {sec22_3_golf_trig.std_errors['sigma_angle']:.5f}; "
      f"log likelihood {sec22_3_golf_trig.diagnostics['log_likelihood']:.4f}")

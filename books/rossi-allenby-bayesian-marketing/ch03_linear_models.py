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
# # Chapter 3 — Linear, multinomial logit, probit and SUR models
#
# Rossi, Allenby & McCulloch, *Bayesian Statistics and Marketing*: the cheese
# regressions (per retailer and hierarchical, `rhierLinearModel`), the
# multinomial logit on the margarine data (`rmnlIndepMetrop`), and the
# simulated examples of `rbprobitGibbs` and `rsurGibbs` (Chapter 3 of the 1st
# edition; the data and code are bayesm 3.1-7, the release for the 2nd
# edition, 2024), re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch03.do`](stata/ch03.do) is the Stata 18 reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | bayesm (R) | StatsPAI | Stata |
# |---|---|---|
# | `apply(cheese[,2:4], 2, quantile)` | `numpy.quantile` (type 7) | type-7 quantiles in Mata |
# | `lsfit` per retailer | `sp.regress` per retailer | `regress` per retailer |
# | `rhierLinearModel` | `sp.bayes_mixed(..., random=["DISP", "lprice"])` (one common error variance) | `bayes: mixed ... \|\| RETAILER: DISP lprice, covariance(unstructured)` |
# | MNL likelihood (`llmnl`), its maximum | `sp.clogit` on long data | `clogit ..., group(obs)` |
# | `rmnlIndepMetrop` | `sp.bayes_custom` on the MNL log posterior (shown) | (`bayes: clogit` did not converge) |
# | `rbprobitGibbs` | `sp.bayes_regress(model="probit")` | `bayes: probit` |
# | `rsurGibbs` | `sp.bayes_sur` | `bayesmh` with a bivariate normal likelihood |
# | `rnmixGibbs` | — (no multivariate normal mixture) | — |
#
# **Priors.** bayesm's defaults wherever both sides can take them: N(0, 100)
# on coefficients (precision A = 0.01 I), Σ ~ IW(ν = 5, 5 I) in the SUR,
# and for the hierarchical model V_β ~ IW(6, 6 I). Posterior means are
# compared within Monte Carlo error (🎲).
#
# **What is not the book's model.**
# - `rhierLinearModel` gives each retailer its own error variance τᵢ, and
#   its prior on the mean of the retailer coefficients is scaled by V_β.
#   Neither StatsPAI nor Stata's `bayes: mixed` has unit-specific variances,
#   so both fit the common-variance model with independent N(0, 100) priors
#   on the fixed effects and σ² ~ IG(1.5, 1.5 var(y)); the comparison is
#   StatsPAI against Stata, not against bayesm.
# - `rmnlIndepMetrop` samples the MNL posterior with an independence
#   Metropolis chain (a t proposal centred at the MLE). StatsPAI 1.48.0's
#   `sp.bayes_custom` samples the same posterior by random-walk Metropolis
#   (shown). **Not compared with Stata**: `bayes: clogit` with the 28
#   coefficients in one block did not converge in 200,000 draws (means up to
#   one posterior s.d. from the MLE, e.g. a10 −5.82 against −6.35;
#   efficiency 0.001), and a blocked sampler (price; each alternative's
#   three coefficients) ran at about 0.1 s per draw, too slow for a usable
#   reference. The MLE, at the centre of bayesm's proposal, is compared (✅).
# - `rnmixGibbs` (mixture of multivariate normals) has no StatsPAI or Stata
#   counterpart (⛔).
# - The simulated examples are redrawn with NumPy (R's `set.seed(66)` cannot
#   be reproduced); Stata reads the same draws.
#
# Original code for this chapter:
# [`cheese.Rd`](original/man/cheese.Rd#L29-L78),
# [`bayesm_Overview_Vignette.Rmd`](original/vignettes/bayesm_Overview_Vignette.Rmd#L456-L540),
# [`rbprobitGibbs.Rd`](original/man/rbprobitGibbs.Rd#L60-L86),
# [`rsurGibbs.Rd`](original/man/rsurGibbs.Rd#L70-L105),
# [`rnmixGibbs.Rd`](original/man/rnmixGibbs.Rd#L84-L124)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from bsm_data import read
from bsmfit import mc, q7, simfile, vec

cheese = read("cheese")
cheese = cheese.assign(VOLUME=cheese["VOLUME"].astype(float), DISP=cheese["DISP"].astype(float),
                       PRICE=cheese["PRICE"].astype(float))
cheese["lvol"] = np.log(cheese["VOLUME"])
cheese["lprice"] = np.log(cheese["PRICE"])

# %% [markdown]
# ## Quantiles of the variables (cheese.Rd:30-33)

# %%
ex3_1_q = q7(cheese, ["VOLUME", "DISP", "PRICE"])
print(ex3_1_q.params.to_frame("quantile"))

# %% [markdown]
# ## A regression for each retailer (cheese.Rd:36-64)
#
# log VOLUME on DISP and log PRICE, retailer by retailer (88 retailers,
# numbered in sorted order of their names). Where DISP does not vary within a
# retailer, the book keeps only the intercept and the price coefficient; so
# do we.

# %%
retailers = sorted(cheese["RETAILER"].unique())
coef, se, nodisp = {}, {}, 0
for i, r in enumerate(retailers, start=1):
    g = cheese[cheese["RETAILER"] == r]
    if g["DISP"].var() == 0:
        nodisp += 1
        fit = sp.regress("lvol ~ lprice", data=g)
    else:
        fit = sp.regress("lvol ~ DISP + lprice", data=g)
    for t in fit.params.index:
        name = f"r{i}_{'cons' if t == 'Intercept' else t}"
        coef[name], se[name] = fit.params[t], fit.std_errors[t]
ex3_2 = vec(coef, se)
ex3_2_nodisp = float(nodisp)
print(len(retailers), "retailers;", nodisp, "without variation in DISP")
lscoef = pd.DataFrame({k: [coef.get(f"r{i}_{k}", np.nan) for i in range(1, len(retailers) + 1)]
                       for k in ("cons", "DISP", "lprice")}, index=retailers)
print(lscoef.describe().T)

# %% [markdown]
# ## Hierarchical linear model (cheese.Rd:66-77)
#
# Retailer coefficients βᵢ ~ N(β̄, V_β); V_β ~ IW(6, 6 I) as in bayesm;
# common error variance (see the note above). `sp.bayes_mixed` takes the
# inverse-Wishart prior as `re_prior=(df, scale)` with scale matrix
# df · scale, so `(6, 1.0)` is IW(6, 6 I).

# %%
ssq = cheese["lvol"].var()
fit_h = sp.bayes_mixed("lvol ~ DISP + lprice", data=cheese, group="RETAILER",
                       random=["DISP", "lprice"], prior_mean=0.0, prior_var=100.0,
                       sigma2_prior=(3.0, 3.0 * ssq), re_prior=(6, 1.0),
                       draws=10000, burnin=2500, seed=66)
print(fit_h.summary())

# %%
ex3_3, _mcse3 = mc(fit_h, {
    "DISP": "DISP", "lprice": "lprice", "Intercept": "_cons", "sigma2": "sigma2",
    "var(Intercept)": "var_cons", "var(DISP)": "var_DISP", "var(lprice)": "var_lprice",
    "cov(Intercept,DISP)": "cov_cons_DISP", "cov(Intercept,lprice)": "cov_cons_lprice",
    "cov(DISP,lprice)": "cov_DISP_lprice"})

# %% [markdown]
# ## Multinomial logit on the margarine data (Overview vignette, lines 466-535)
#
# 4,470 purchases among 10 alternatives. The design of `createX(..., base=1)`:
# nine alternative intercepts, price, and Income and family size each
# interacted with the nine alternative dummies (28 columns). In long format
# (one row per alternative) this is a conditional logit.

# %%
mg = read("margarine")
marg = mg["choicePrice"].merge(mg["demos"], on="hhid")
prices = list(mg["choicePrice"].columns[2:12])
long = marg.reset_index(drop=True).assign(obs=lambda d: np.arange(1, len(d) + 1))
long = long.melt(id_vars=["obs", "choice", "Income", "Fam_Size"], value_vars=prices,
                 var_name="alt_name", value_name="price")
long["alt"] = long["alt_name"].map({p: k for k, p in enumerate(prices, start=1)})
long = long.sort_values(["obs", "alt"]).reset_index(drop=True)
long["chosen"] = (long["choice"] == long["alt"]).astype(float)
for k in range(2, 11):
    long[f"a{k}"] = (long["alt"] == k).astype(float)
for k in range(2, 11):
    long[f"inc_a{k}"] = long[f"a{k}"] * long["Income"]
for k in range(2, 11):
    long[f"fs_a{k}"] = long[f"a{k}"] * long["Fam_Size"]
terms = ["price"] + [f"a{k}" for k in range(2, 11)] + [f"inc_a{k}" for k in range(2, 11)] \
    + [f"fs_a{k}" for k in range(2, 11)]
print(len(marg), "choice occasions;", len(terms), "coefficients")

ex3_4_mle = sp.clogit("chosen ~ " + " + ".join(terms), data=long, group="obs")
print(ex3_4_mle.summary())

# %% [markdown]
# ## The Bayesian MNL (`rmnlIndepMetrop`, Overview vignette, lines 520-535)
#
# ```r
# X <- cbind(X1, X2[,10:ncol(X2)])
# out <- rmnlIndepMetrop(Data = list(y=y, X=X, p=10),
#                        Mcmc = list(R=1e4, nprint=1e3))
# summary.bayesm.mat(out$betadraw[,10], names = "Price")
# ```
#
# bayesm's default prior, β ~ N(0, 100 I) (A = 0.01 I). `sp.bayes_custom`
# (StatsPAI 1.48.0) runs random-walk Metropolis on the MNL log posterior,
# started at the MLE. Stata's `bayes: clogit` did not give a usable reference (see the top of the script), so
# StatsPAI's posterior is shown, not compared; its means sit on the MLE, as
# bayesm's vignette says they should with 4,470 choices.

# %%
Xm = long[terms].to_numpy(float).reshape(-1, 10, len(terms))
cm = long["chosen"].to_numpy().reshape(-1, 10).argmax(1)


def mnl_logpost(b):
    v = Xm @ b
    vmax = v.max(1)
    ll = (v[np.arange(len(v)), cm] - vmax - np.log(np.exp(v - vmax[:, None]).sum(1))).sum()
    return ll - 0.5 * (b @ b) / 100.0


fit_mnl = sp.bayes_custom(mnl_logpost, init=np.asarray(ex3_4_mle.params[terms], float),
                          param_names=terms, draws=20_000, burnin=5_000, seed=66)
print(pd.DataFrame({"posterior mean": fit_mnl.params[terms], "MLE": ex3_4_mle.params[terms]}).head(10).round(4))

# %% [markdown]
# ## Binary probit by Gibbs sampling (rbprobitGibbs.Rd:60-86)
#
# n = 200, X = (1, U, U), β = (0, 1, −1); prior N(0, 100 I).

# %%
rng = np.random.default_rng(66)
n = 200
X = np.column_stack([rng.uniform(size=n), rng.uniform(size=n)])
yst = X @ np.array([1.0, -1.0]) + rng.standard_normal(n)
sim_p = pd.DataFrame({"y": (yst >= 0).astype(float), "x1": X[:, 0], "x2": X[:, 1]})

fit_p = sp.bayes_regress("y ~ x1 + x2", data=sim_p, model="probit", prior_mean=0.0,
                         prior_var=100.0, draws=20000, burnin=2000, seed=66)
print(fit_p.summary())
ex3_5, _mcse5 = mc(fit_p, {"x1": "x1", "x2": "x2", "Intercept": "_cons"})

# %% [markdown]
# ## Seemingly unrelated regressions by Gibbs sampling (rsurGibbs.Rd:70-105)
#
# n = 100; y₁ on (1, U) with β₁ = (1, 2); y₂ on (1, U, U) with
# β₂ = (1, −1, −2); Σ = [[.5, .2], [.2, .5]]. bayesm's prior: N(0, 100 I)
# on the coefficients and Σ ~ IW(5, 5 I).

# %%
n = 100
x1 = rng.uniform(size=n)
x2, x3 = rng.uniform(size=n), rng.uniform(size=n)
Sig = np.array([[0.5, 0.2], [0.2, 0.5]])
E = rng.standard_normal((n, 2)) @ np.linalg.cholesky(Sig).T
sim_s = pd.DataFrame({"y1": 1 + 2 * x1 + E[:, 0], "y2": 1 - x2 - 2 * x3 + E[:, 1],
                      "x1": x1, "x2": x2, "x3": x3})

fit_s = sp.bayes_sur(["y1 ~ x1", "y2 ~ x2 + x3"], data=sim_s, prior_mean=0.0, prior_var=100.0,
                     sigma_prior=(5, 5.0), draws=20000, burnin=2000, seed=66)
print(fit_s.summary())
ex3_6, _mcse6 = mc(fit_s, {
    "y1:x1": "x1", "y1:Intercept": "_cons", "y2:x2": "y2:x2", "y2:x3": "y2:x3",
    "y2:Intercept": "y2:_cons", "var(y1)": "var_y1", "var(y2)": "var_y2",
    "cov(y1,y2)": "cov_y1_y2"})

# %%
# Data for the Stata run
sim_p.to_csv(simfile("sim_ch03_probit"), index=False, float_format="%.17g")
sim_s.to_csv(simfile("sim_ch03_sur"), index=False, float_format="%.17g")

# %% [markdown]
# ## Not ported
#
# - `rnmixGibbs` (ex3_7): mixtures of multivariate normals; `sp.bayes_mixture`
#   is a univariate regression mixture.

# %%
PARITY_MCMC = {"ex3_3": _mcse3, "ex3_5": _mcse5, "ex3_6": _mcse6}
PARITY_NOTES = {
    "ex3_2": "all 88 retailers, intercept, DISP and log price (DISP dropped where it does not vary)",
    "ex3_3": "common error variance (not bayesm's unit-specific τᵢ); same priors on both sides",
    "ex3_4_mle": "the MLE at the centre of rmnlIndepMetrop's proposal",
    "ex3_5": "simulated data drawn with NumPy and shared with Stata",
    "ex3_6": "simulated data drawn with NumPy and shared with Stata",
}

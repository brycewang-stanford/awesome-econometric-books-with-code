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
# # Chapter 7 — Multivariate models
#
# Ramírez-Hassan, *Introduction to Bayesian Econometrics*, Chapter 7 (data
# at commit `349106c` of the BSTApp repository). Stata reference:
# [`stata/ch07.do`](stata/ch07.do).
#
# | R (book) | StatsPAI / Python | Stata |
# |---|---|---|
# | `lm` per equation | `sp.regress` | `mvreg` |
# | conjugate multivariate regression by hand (`rinvwishart`, `rmatrixnorm`) | `sp.conjugate_mvreg` | Mata closed form |
# | SUR (FGLS anchor) | `sp.sureg` | `sureg` |
# | `bayesm::rsurGibbs` | `sp.bayes_sur` | the same Gibbs sampler in Mata (`bayesmh` does not mix) |
# | 2SLS (anchor) | `sp.ivreg` | `ivregress 2sls` |
# | `bayesm::rivGibbs` | `sp.bayes_ivreg` | `bayesmh`, two-equation `mvnormal` |
# | bivariate probit (anchor) | `sp.biprobit` | `biprobit` |
# | `bayesm::rmvpGibbs` | `sp.bayes_mvprobit` | — (`bayes:` has no `biprobit`) |
#
# **How the book's numbers compare.** §7.3 is a Monte Carlo study (100
# simulated samples of 100 observations); here one sample, drawn with
# NumPy, is estimated on both sides. The book's posterior summaries are
# from random draws; the conjugate model of §7.1 is compared in closed
# form (posterior means and standard deviations of B, posterior mean of Σ).
#
# Original code for this chapter: [`sec71.R`](original/chapters/sec71.R),
# [`sec72.R`](original/chapters/sec72.R), [`sec73.R`](original/chapters/sec73.R),
# [`sec74.R`](original/chapters/sec74.R) ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp

from bhfit import Fit, mcmc_part, scalars, sim_iv
from bst_data import read

warnings.filterwarnings("ignore")
SEED = 10101


def eq_fit(res, eq, n=None):
    """One equation of a system result, terms without the equation prefix."""
    keep = [t for t in res.params.index if t.startswith(eq + ":")]
    p = res.params[keep].rename(lambda t: t.split(":", 1)[1])
    s = res.std_errors[keep].rename(lambda t: t.split(":", 1)[1])
    return Fit(p.astype(float), s.astype(float), n)


# %% [markdown]
# ## 7.1 — Multivariate regression: institutions and GDP
#
# 64 countries; log GDP per capita (1995) and the protection against
# expropriation risk (PAER) on log settler mortality and continent
# dummies. Conjugate prior: B | Σ ~ MN(0, 100 I, Σ), Σ ~ IW(5, 5 I). The
# posterior is matrix-normal–inverse-Wishart with
# V_n = (V₀⁻¹ + X'X)⁻¹, B_n = V_n X'Y, Ψ_n = Ψ₀ + S + B̂'X'XB̂ − B_n'V_n⁻¹B_n,
# a_n = a₀ + N; the marginal posterior of B is matrix-t, with
# Var(B_km) = V_n,kk Ψ_n,mm / (a_n − M − 1). StatsPAI:
# `sp.conjugate_mvreg` (`prior_var` is V₀, `prior_df` a₀, `prior_scale` Ψ₀).
# Stata: `mvreg logpcGDP95 PAER = logMort Africa Asia Other` (anchor) and
# Mata for the closed form.

# %%
inst = read("4Institutions")
xs1 = ["logMort", "Africa", "Asia", "Other"]
ex7_1_ols_gdp = sp.regress("logpcGDP95 ~ " + " + ".join(xs1), data=inst)
ex7_1_ols_paer = sp.regress("PAER ~ " + " + ".join(xs1), data=inst)

cm = sp.conjugate_mvreg("logpcGDP95 + PAER ~ " + " + ".join(xs1), data=inst,
                        prior_mean=0.0, prior_var=100.0, prior_df=5, prior_scale=5.0)
print(cm.summary())
N, an = cm.n_obs, cm.posterior["nun"]
terms = ["_cons"] + xs1


def mv_eq(outcome):
    t = cm.table.loc[[f"{outcome}:{v}" for v in ["Intercept"] + xs1]]
    return Fit(pd.Series(t["mean"].to_numpy(), terms), pd.Series(t["sd"].to_numpy(), terms), N)


ex7_1_gdp, ex7_1_paer = mv_eq("logpcGDP95"), mv_eq("PAER")
Sig_mean = cm.sigma.to_numpy()
ex7_1_sigma = scalars(s11=Sig_mean[0, 0], s12=Sig_mean[0, 1], s22=Sig_mean[1, 1], a_n=an)
print(ex7_1_gdp, ex7_1_paer, ex7_1_sigma, sep="\n\n")

# %% [markdown]
# The effect of property rights on GDP is the ratio of the two log-mortality
# coefficients (the reduced form); the book summarises it from 10,000
# draws of the posterior. Here: 10,000 draws from the matrix-normal–
# inverse-Wishart posterior, shown, not compared.

# %%
draws = cm.sample(draws=10_000, seed=SEED)
ratios = draws["logpcGDP95:logMort"] / draws["PAER:logMort"]
print("beta2 = B[logMort, GDP] / B[logMort, PAER]: median",
      np.round(np.median(ratios), 3), " 95% interval", np.round(np.quantile(ratios, [0.025, 0.975]), 3))

# %% [markdown]
# ## 7.2 — Seemingly unrelated regressions: demand for utilities
#
# Households with positive spending on electricity, water and gas; three log
# demand equations with different regressors. FGLS (Stata `sureg`) as the
# anchor, then the book's Gibbs sampler with β ~ N(0, 100 I) and
# Σ ~ IW(3, 5 I). Stata's `bayesmh` with an `mvnormal` likelihood samples
# the 27 coefficients by adaptive Metropolis–Hastings and did not move here
# (invalid initial state, efficiency 0.001), so the Stata-side reference is
# the book's Gibbs sampler written in Mata (β | Σ normal, Σ | β inverse
# Wishart; 10,000 draws after 2000, MCSE by batch means; see `stata/ch07.do`).

# %%
ut = read("Utilities")
ut = ut[(ut["Electricity"] != 0) & (ut["Water"] != 0) & (ut["Gas"] != 0)].copy()
for v, s in [("ly1", "Electricity"), ("ly2", "Water"), ("ly3", "Gas")]:
    ut[v] = np.log(ut[s])
prices = ["LnPriceElect", "LnPriceWater", "LnPriceGas", "IndSocio1", "IndSocio2"]
X1 = prices + ["Altitude", "Nrooms", "HouseholdMem", "Lnincome"]
X2 = prices + ["Nrooms", "HouseholdMem"]
X3 = prices + ["Altitude", "Nrooms", "HouseholdMem"]
sur = sp.sureg({"ly1": ("ly1", X1), "ly2": ("ly2", X2), "ly3": ("ly3", X3)}, data=ut)
ex7_2_fgls_e = eq_fit(sur, "ly1", len(ut))
ex7_2_fgls_w = eq_fit(sur, "ly2", len(ut))
ex7_2_fgls_g = eq_fit(sur, "ly3", len(ut))
print(sur.summary())

# %%
bsur = sp.bayes_sur(["ly1 ~ " + " + ".join(X1), "ly2 ~ " + " + ".join(X2), "ly3 ~ " + " + ".join(X3)],
                    data=ut, prior_var=100, sigma_prior=(3, 5.0), draws=10000, burnin=2000, seed=SEED)
coef_terms = [t for t in bsur.params.index if ":" in t and not t.startswith(("var(", "cov(", "corr("))]


def stata_name(t):
    eq, term = t.split(":", 1)
    term = "_cons" if term == "Intercept" else term
    return term if eq == "ly1" else f"{eq}:{term}"


ex7_2, mcse7_2 = mcmc_part(bsur, coef_terms, {t: stata_name(t) for t in coef_terms})
print(bsur.summary())

# %% [markdown]
# ## 7.3 — Instrumental variables (simulated, N = 100)
#
# x = 1 + z + v, y = 1 + x + u, corr(u, v) = 0.8. 2SLS as the anchor; then
# the book's Gibbs sampler (bayesm `rivGibbs`): structural and first-stage
# coefficients ~ N(0, 1000 I), Σ ~ IW(3, 3 I). Only the structural
# coefficients are compared. Stata: `ivregress 2sls y (x = z), small`;
# `bayesmh (y x) (x z), likelihood(mvnormal({Sigma,m})) prior({y:} {x:}, normal(0, 1000)) prior({Sigma,m}, iwishart(2, 3, 3*I(2)))`.

# %%
iv = sim_iv()
ex7_3_2sls = sp.ivreg("y ~ (x ~ z)", data=iv)
biv = sp.bayes_ivreg("y ~ (x ~ z)", data=iv, prior_var=1000, first_stage_prior_var=1000, sigma_prior=(3, 3.0),
                     draws=10000, burnin=2000, seed=SEED)
ex7_3, mcse7_3 = mcmc_part(biv, ["Intercept", "x"])
print(ex7_3_2sls.params, biv.summary(), sep="\n\n")

# %% [markdown]
# ## 7.4 — Bivariate probit: preventive and specialist visits
#
# `7HealthMed` is stacked (two rows per person); reshaped to one row per
# person with the two outcomes y1 and y2 and the common regressors.
# Maximum likelihood (Stata `biprobit`) as the anchor. The book's
# multivariate probit Gibbs sampler (bayesm `rmvpGibbs`) has a StatsPAI
# counterpart, `sp.bayes_mvprobit`, but no Stata one: shown, not compared.

# %%
hm7 = read("7HealthMed")
xv = ["Female", "Age", "Fair", "Good", "Excellent", "PTL"]
wide = hm7.iloc[0::2][["id"] + xv].reset_index(drop=True)
wide["y1"] = hm7["y"].iloc[0::2].to_numpy()
wide["y2"] = hm7["y"].iloc[1::2].to_numpy()
bp = sp.biprobit(wide, y1="y1", y2="y2", x1=xv)
print(bp.params)


def eq_terms(res, eq, n):
    keep = [t for t in res.params.index if t.startswith(eq + ":")]
    return Fit(res.params[keep].rename(lambda t: t.split(":", 1)[1]).astype(float),
               res.std_errors[keep].rename(lambda t: t.split(":", 1)[1]).astype(float), n)


ex7_4_mle_y1 = eq_terms(bp, "eq1", len(wide))
ex7_4_mle_y2 = eq_terms(bp, "eq2", len(wide))
ex7_4_rho = scalars(rho_errors=bp.params["rho"])  # 'rho' itself is skipped by tools/compare.py

# %% [markdown]
# The Bayesian multivariate probit (`sp.bayes_mvprobit`, β ~ N(0, 100 I)),
# a short chain for illustration (the book keeps every fifth of 20,000):

# %%
mvp = sp.bayes_mvprobit(["y1 ~ " + " + ".join(xv), "y2 ~ " + " + ".join(xv)], data=wide, draws=2000,
                        burnin=500, seed=SEED)
print(mvp.summary())

# %%
PARITY_MCMC = {"ex7_2": mcse7_2, "ex7_3": mcse7_3}

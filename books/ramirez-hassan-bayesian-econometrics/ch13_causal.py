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
# # Chapter 13 — Causal inference
#
# Ramírez-Hassan, *Introduction to Bayesian Econometrics*, Chapter 13 (data
# at commit `349106c` of the BSTApp repository; the book reads `401k` from
# the `BEsmarter-consultancy/BSTApp` mirror, the same file). Stata
# reference: [`stata/ch13.do`](stata/ch13.do).
#
# | R (book) | StatsPAI | Stata |
# |---|---|---|
# | `lm` | `sp.regress` | `regress` |
# | `MCMCpack::MCMCregress` | `sp.bayes_regress(model="normal")` | `bayes, gibbs: regress` |
# | 2SLS (`AER::ivreg`) | `sp.ivreg` | `ivregress 2sls` |
# | hand-written Gibbs sampler for the IV model | `sp.bayes_ivreg` | the same Gibbs sampler in Mata |
# | Heckman selection (ML anchor) | `sp.heckman(method="mle")` | `heckman` |
# | `quantreg::rq` | `sp.qreg` | `qreg` |
# | `MCMCpack::MCMCquantreg` | `sp.bayes_regress(model="quantile")` | — |
#
# **Not compared** (see the README): the Bayesian sample-selection model,
# the general-Bayes IV quantile regression, and the simulated RCT,
# synthetic difference-in-differences, fuzzy RD, BETEL and doubly robust
# Bayes sections (§13.2, §13.5, §13.6, §13.8, §13.10), which have no
# StatsPAI function.
#
# Original code for this chapter: [`sec13_3.R`](original/chapters/sec13_3.R),
# [`sec13_4.R`](original/chapters/sec13_4.R), [`sec13_7.R`](original/chapters/sec13_7.R),
# [`sec13_9.R`](original/chapters/sec13_9.R) ([sources and licence](original/README.md)).

# %%
import warnings

import pandas as pd
import statspai as sp

from bhfit import Fit, mcmc_part, scalars, sim_heckman
from bst_data import read

warnings.filterwarnings("ignore")
SEED = 10101

# %% [markdown]
# ## 13.3 — Conditional independence: 401(k) eligibility and net financial assets
#
# 9915 households; net financial assets on 401(k) eligibility and controls.
# MCMCpack's default prior is flat on β; here β ~ N(0, 10¹² I) (vague on
# the dollar scale of the outcome) and σ² ~ IG(0.0005, 0.0005), the
# default c₀ = d₀ = 0.001 halved. Stata: `regress net_tfa e401 ...`;
# `bayes, gibbs prior({net_tfa:}, normal(0, 1e12)) prior({sigma2}, igamma(0.0005, 0.0005)): regress net_tfa e401 ...`.

# %%
k4 = read("401k")
ctrl = ["age", "inc", "fsize", "educ", "marr", "twoearn", "db", "pira", "hown"]
f133 = "net_tfa ~ e401 + " + " + ".join(ctrl)
ex13_3_ols = sp.regress(f133, data=k4)
ex13_3 = sp.bayes_regress(f133, data=k4, model="normal", prior_var=1e12, sigma2_prior=(0.001, 0.001),
                          draws=10000, burnin=2000, seed=SEED)
print(ex13_3_ols.params, ex13_3.summary(), sep="\n\n")

# %% [markdown]
# ## 13.4 — Instrumental variables: 401(k) participation instrumented by eligibility
#
# Outcome in thousands of dollars. 2SLS, then the book's Gibbs sampler:
# structural and first-stage coefficients ~ N(0, 10⁵ I) (the book's
# precision 10⁻⁵), Σ ~ IW(3, 3000 I). Only the structural coefficients are
# compared. Stata: `ivregress 2sls y ... (p401 = e401), small` (StatsPAI's
# 2SLS standard errors use the small-sample N − k divisor). `bayesmh` with a
# two-equation `mvnormal` likelihood mixed too slowly here (efficiency
# 0.003), so the Stata-side reference is the book's Gibbs sampler written in
# Mata ([`stata/bh_gibbs.do`](stata/bh_gibbs.do)), 10,000 draws after 2000.

# %%
k4["y"] = k4["net_tfa"] / 1000
f134 = "y ~ " + " + ".join(ctrl) + " + (p401 ~ e401)"
ex13_4_2sls = sp.ivreg(f134, data=k4)
biv = sp.bayes_ivreg(f134, data=k4, prior_var=1e5, first_stage_prior_var=1e5, sigma_prior=(3, 3000.0),
                     draws=10000, burnin=2000, seed=SEED)
ex13_4, mcse13_4 = mcmc_part(biv, ["Intercept", "p401"] + ctrl)
print(ex13_4_2sls.params, biv.summary(), sep="\n\n")

# %% [markdown]
# ## 13.7 — Sample selection (simulated, N = 1000)
#
# Selection s = 1(1 + z₁ − w₁ + e₂ > 0), outcome y = 2 + x₁ + w₁ + e₁ observed
# when s = 1, cov(e₁, e₂) = 0.8 (NumPy draws, [`bhfit.py`](bhfit.py)).
# Maximum likelihood (Stata `heckman y x1 w1, select(s = z1 w1)`). The
# book's Bayesian selection model has no StatsPAI function.

# %%
hk = sim_heckman()
h = sp.heckman(hk, y="y", x=["x1", "w1"], select="s", z=["z1", "w1"], method="mle")
out = ["Intercept", "x1", "w1"]
ex13_7_out = Fit(h.params[out].rename({"Intercept": "_cons"}), h.std_errors[out].rename({"Intercept": "_cons"}), len(hk))
sel = ["select:Intercept", "select:z1", "select:w1"]
nm = {"select:Intercept": "_cons", "select:z1": "z1", "select:w1": "w1"}
ex13_7_sel = Fit(h.params[sel].rename(nm), h.std_errors[sel].rename(nm), len(hk))
ex13_7_aux = Fit(pd.Series({"athrho_e": h.params["athrho"], "lnsigma_e": h.params["lnsigma"]}),
                 pd.Series({"athrho_e": h.std_errors["athrho"], "lnsigma_e": h.std_errors["lnsigma"]}))
print(h.params)

# %% [markdown]
# ## 13.9 — Quantile regression at the median
#
# y (thousands) on participation and the controls at τ = 0.5 (Stata
# `qreg y p401 ..., quantile(.5)`), and the book's Bayesian quantile
# regression with StatsPAI (shown).

# %%
f139 = "y ~ p401 + " + " + ".join(ctrl)
ex13_9_qr = sp.qreg(k4, formula=f139, quantile=0.5)
bq = sp.bayes_regress(f139, data=k4, model="quantile", quantile=0.5, prior_var=1e5, draws=3000, burnin=1000,
                      seed=SEED)
print(ex13_9_qr.params, bq.summary(), sep="\n\n")

# %%
PARITY_MCMC = {"ex13_3": True, "ex13_4": mcse13_4}

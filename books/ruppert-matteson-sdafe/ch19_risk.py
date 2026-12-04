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
# # Chapter 19 — Risk management
#
# Ruppert & Matteson, *SDAFE* 2e, Chapter 19 (`risk.R`), with StatsPAI.
# Stata reference: [`stata/ch19.do`](stata/ch19.do).
#
# | R | StatsPAI / Python | Stata |
# |---|---|---|
# | `quantile(x, alpha)` (type 7) | `numpy.quantile` (no StatsPAI function) | type-7 interpolation of the sorted data |
# | `mean`, `sd` | `sp.sumstats` | `summarize` |
# | `ugarchfit` (GARCH(1,1), t errors) | `sp.garch(dist="t")` | `arch, arch(1) garch(1) distribution(t)` |
#
# Value-at-Risk and expected shortfall of a $20,000 position over one day,
# at alpha = 0.05, from the last 1000 daily S&P 500 returns of the Ecdat
# series (to 1991).
#
# **Not covered.** The VaR and ES under a t distribution and their
# bootstrap: they need the maximum-likelihood fit of a t distribution
# (`fitdistr(x, "t")`), which neither StatsPAI nor Stata provides; the
# multivariate-t portfolio VaR; the Hill estimator plots.
#
# Original code for this chapter: [`risk.R`](original/risk.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm
from sd_data import frame
from sdfit import scalars, arch_fit

warnings.filterwarnings("ignore")

PARITY_NOTES = {
    "ex19_2_garch_t": "StatsPAI difference: estimates and log likelihood (3215.9126) match Stata; sp.garch's "
                      "observed-information standard errors of omega, alpha and beta are too small (se(beta) "
                      "0.01158 against 0.01695); an independent numerical Hessian of the same likelihood gives "
                      "Stata's 0.01695",
}

# %%
r = frame("SP500").r500.to_numpy(float)[2783 - 1000:2783]
alpha = 0.05
q = float(np.quantile(r, alpha))
below = r < q
s = sp.sumstats(pd.DataFrame({"r": r}), vars=["r"], output="numeric", stats=["mean", "sd"])
m, sd = s.loc["r", "Mean"], s.loc["r", "Std. Dev."]
ex19_1_var = scalars(q=q, VaR_nonp=-20000 * q, n_below=below.sum(),
                     ES_nonp=-20000 * r[below].sum() / below.sum(),
                     VaR_norm=-20000 * (m + sd * norm.ppf(alpha)))
ex19_1_var

# %% [markdown]
# ## GARCH(1,1) with t errors for the same returns

# %%
ex19_2_garch_t = arch_fit(sp.garch(r, dist="t"))
ex19_2_garch_t

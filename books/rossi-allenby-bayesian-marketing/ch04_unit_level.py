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
# # Chapter 4 — Unit-level models: multivariate and multinomial probit
#
# Rossi, Allenby & McCulloch, *Bayesian Statistics and Marketing*: the
# multivariate probit on the `Scotch` purchase data (`rmvpGibbs`), the
# multinomial probit (`rmnpGibbs`) and the nonhomothetic logit (`llnhlogit`)
# (Chapter 4 of the 1st edition; the data and code are bayesm 3.1-7, the
# release for the 2nd edition, 2024), re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch04.do`](stata/ch04.do) is the Stata 18 reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | bayesm (R) | StatsPAI | Stata |
# |---|---|---|
# | `apply(Scotch, 2, mean)` | `DataFrame.mean()` | `summarize` |
# | — (anchor) | `sp.probit("<brand> ~ 1")` for each brand | `probit <brand>` |
# | `rmvpGibbs` (21 equations) | `sp.bayes_mvprobit` (shown, not compared) | none (`bayes:` has no multivariate probit) |
# | `rmnpGibbs` (alternative-specific regressors) | — (`sp.bayes_mnprobit` takes case-specific regressors only) | none |
# | `llnhlogit` | — | — |
#
# **What is compared.** In the multivariate probit with intercepts only, the
# identified quantities are β_j/√σ_jj and the correlations. The marginal
# posterior of β_j/√σ_jj is, up to the prior, the posterior of an
# intercept-only probit for brand j, whose maximum is Φ⁻¹(share of brand j):
# the 21 marginal probits are the anchor that Stata can check (✅). The
# multivariate posterior itself has no Stata counterpart and is shown only.
#
# Original code for this chapter:
# [`Scotch.Rd`](original/man/Scotch.Rd#L23-L65),
# [`rmnpGibbs.Rd`](original/man/rmnpGibbs.Rd#L73-L118),
# [`llnhlogit.Rd`](original/man/llnhlogit.Rd#L49-L59)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from bsm_data import _stata_names, read
from bsmfit import vec

scotch = _stata_names(read("Scotch")).astype(float)
brands = list(scotch.columns)
print(scotch.shape)

# %% [markdown]
# ## Purchase frequency of each brand (Scotch.Rd:24-27)

# %%
ex4_1_means = vec(scotch.mean())
print(ex4_1_means.params.sort_values(ascending=False).to_frame("share"))

# %% [markdown]
# ## Marginal probits, one per brand (anchor of `rmvpGibbs`)

# %%
b, se = {}, {}
for br in brands:
    f = sp.probit(f"{br} ~ 1", data=scotch)
    b[br], se[br] = f.params["Intercept"], f.std_errors["Intercept"]
ex4_2_marg = vec(b, se, nobs=len(scotch))
from scipy.stats import norm
print(pd.DataFrame({"probit intercept": ex4_2_marg.params,
                    "qnorm(share)": norm.ppf(scotch.mean())}).round(5))

# %% [markdown]
# ## The multivariate probit (Scotch.Rd:30-62)
#
# 21 intercept-only equations with correlated errors, R = 2000 as in the
# book. StatsPAI reports the identified scale (intercepts over the error
# standard deviations, and correlations). Not compared with Stata.

# %%
fit_mvp = sp.bayes_mvprobit([f"{br} ~ 1" for br in brands], data=scotch,
                            draws=2000, burnin=500, seed=66)
tid = fit_mvp.tidy().set_index("term")
print(tid.loc[[t for t in tid.index if t.endswith(":Intercept")], ["estimate", "std_error"]].round(4))

# %% [markdown]
# ## Not ported
#
# - `rmnpGibbs` (ex4_3): the book's example has alternative-specific
#   regressors (prices differenced against the base alternative);
#   `sp.bayes_mnprobit` takes regressors of the decision maker only, and
#   Stata's `bayes:` does not support `cmmprobit`.
# - `llnhlogit` (ex4_4): the nonhomothetic logit has no StatsPAI or Stata
#   counterpart.

# %%
PARITY_NOTES = {
    "ex4_2_marg": "anchor of rmvpGibbs: the identified intercept of each brand, Φ⁻¹(share)",
}

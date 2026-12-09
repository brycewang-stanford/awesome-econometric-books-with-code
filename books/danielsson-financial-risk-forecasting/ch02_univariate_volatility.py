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
# # Chapter 2 — Univariate volatility modelling
#
# Daníelsson, *Financial Risk Forecasting* (Wiley, 2011), Chapter 2, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch02.do`](stata/ch02.do).
#
# | R (rugarch) | StatsPAI | Stata |
# |---|---|---|
# | `ugarchspec(garchOrder = c(1, 1), include.mean = FALSE)` | `sp.garch(y, mean=False)` | `arch y, noconstant arch(1) garch(1)` |
# | `garchOrder = c(1, 0)` (ARCH(1)) | `sp.garch(y, p=0, q=1, mean=False)` | `arch y, noconstant arch(1)` |
# | `distribution.model = "std"` | `dist="t"` | `distribution(t)` |
# | `model = "apARCH"`, `fixed.pars = list(delta = 2)` | `sp.garch(y, mean=False, model="gjr")`, then the APARCH parameters | `arch y, noconstant arch(1) tarch(1) garch(1)` |
#
# The data are the index returns in percent, demeaned, and every model has
# no mean (`include.mean = FALSE`): `y = 100*diff(log(Index))`, `y = y - mean(y)`.
#
# **How the estimates compare with the book's.** rugarch starts the variance
# recursion differently from Stata's `arch` (whose convention `sp.garch`
# follows by default, `presample="stata"`), so the book's estimates differ
# from these in the third or fourth digit. Standard errors are the inverse of
# the observed information: `sp.garch(vce="oim")`, Stata `arch, technique(nr)`.
# The t degrees of freedom are compared as Stata reports them, `ln(nu - 2)`.
#
# **APARCH with δ = 2 is the GJR model.** rugarch's APARCH(1,1),
# σ²ₜ = ω + α(|εₜ₋₁| − γεₜ₋₁)^δ + βσ²ₜ₋₁, with δ = 2 is GJR-GARCH with
# α_GJR = α(1 − γ)² and γ_GJR = 4αγ. The GJR form is fitted and compared; the
# APARCH α and γ follow from √α = (√(α_GJR + γ_GJR) + √α_GJR)/2 and
# γ = (√(α_GJR + γ_GJR) − √α_GJR)/(√(α_GJR + γ_GJR) + √α_GJR), on both sides.
#
# **Shown, not compared.** APARCH with δ estimated (Listing 2.3, `res4`):
# `sp.garch(model="aparch")` fits it, but Stata gives no reference. Its
# `arch y, noconstant aparch(1) pgarch(1)` reports a log likelihood of
# −6969.857 at its estimates, while the sum of the normal log densities at
# its own predicted variances is −6970.0118, so its maximum is not that of
# the APARCH likelihood. `sp.garch`'s maximum is −6970.0116.
#
# Original code for this chapter: [`ch02.R`](original/ch02.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from frf_data import read
from frffit import arch_fit, gjr_fit, scalars

PARITY_NOTES = {}

# %% [markdown]
# ## Listing 2.1 — ARCH and GARCH estimation
#
# ```r
# p = read.csv('index.csv'); y = diff(log(p$Index))*100; y = y - mean(y)
# res1 = ugarchfit(ugarchspec(variance.model = list(garchOrder = c(1, 1)),
#        mean.model = list(armaOrder = c(0,0), include.mean = FALSE)), data = y)
# res2 = ... garchOrder = c(1, 0) ...; res3 = ... c(1, 1), distribution.model = "std"
# ```

# %%
y = np.diff(np.log(read("index")["Index"].to_numpy())) * 100
y = y - y.mean()
g1 = sp.garch(y, mean=False, vce="oim")
ex2_1_garch = arch_fit(g1)
ex2_1_garch_ll = g1.log_likelihood
g2 = sp.garch(y, p=0, q=1, mean=False, vce="oim")
ex2_1_arch = arch_fit(g2)
ex2_1_arch_ll = g2.log_likelihood
g3 = sp.garch(y, mean=False, dist="t", vce="oim")
ex2_1_garch_t = arch_fit(g3)
ex2_1_garch_t_ll = g3.log_likelihood
for g in (g1, g2, g3):
    print(g.summary())

# %% [markdown]
# ## Listing 2.3 — APARCH(1,1) with δ = 2
#
# ```r
# spec5 = ugarchspec(variance.model = list(model = "apARCH", garchOrder = c(1, 1)),
#   mean.model = list(armaOrder = c(0,0), include.mean = FALSE), fixed.pars = list(delta = 2))
# res5 = ugarchfit(spec = spec5, data = y)
# ```

# %%
g5 = sp.garch(y, mean=False, model="gjr", vce="oim")
ex2_3_gjr = gjr_fit(g5)
a, g = float(g5.params["alpha[1]"]), float(g5.params["gamma[1]"])
root = (np.sqrt(a + g) + np.sqrt(a)) / 2
ex2_3_aparch_d2 = scalars(a_aparch=root ** 2,
                          g_aparch=(np.sqrt(a + g) - np.sqrt(a)) / (np.sqrt(a + g) + np.sqrt(a)),
                          ll=g5.log_likelihood)
print(g5.summary())
print(ex2_3_aparch_d2)

# %% [markdown]
# ## Listing 2.3 — APARCH(1,1) with δ estimated (`res4`; not compared)
#
# ```r
# spec4 = ugarchspec(variance.model = list(model="apARCH", garchOrder = c(1, 1)),
#   mean.model = list(armaOrder = c(0,0), include.mean = FALSE))
# res4 = ugarchfit(spec = spec4, data = y)
# ```
#
# rugarch writes the news term as (|ε| − γε)^δ. No Stata reference (see the
# top of the chapter), so this fit is shown only.

# %%
g4 = sp.garch(y, mean=False, model="aparch", vce="oim")
print(g4.summary())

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
# # Chapter 8 — Modelling volatility
#
# Pfaff, *Financial Risk Modelling and Portfolio Optimization with R*
# (2nd ed., 2016), Chapter 8 (listing `C8R1`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch08.do`](stata/ch08.do).
#
# | R (fGarch) | StatsPAI | Stata |
# |---|---|---|
# | `garchFit(~garch(1, 1), cond.dist = "std")` | `sp.garch(y, p=1, q=1, dist="t", vce="oim")` | `arch y, arch(1) garch(1) distribution(t)` |
# | `predict(gfit, n.ahead = 1)[3]` | `sqrt(res.forecast(1))` | the variance recursion one step on |
# | `coef(gfit)["shape"]` | `res.nu` | `exp(e(b)[lndfm2]) + 2` |
#
# **How the estimates compare with the book's.** fGarch starts the variance
# recursion at the sample variance of the residuals; Stata's `arch` (whose
# convention `sp.garch` follows by default, `presample="stata"`) uses its
# own presample value. The estimates therefore differ from fGarch's in the
# third or fourth digit; StatsPAI is compared with Stata. Standard errors:
# the inverse of the observed information (`vce="oim"`; Stata
# `technique(nr)`), as fGarch reports them. Stata reports the degrees of
# freedom of the t distribution as ln(ν − 2) (term `lndfm2_cons`).
#
# The data are losses, `-100 * diff(log(NYSESW))`: positive numbers are
# losses.
#
# **The back test.** `fapply` refits the t-GARCH on 3002 moving windows of
# 1001 days. Here every 250th window is refitted (13 fits, windows starting
# on days 1, 251, …, 3001), which is enough to check the estimator and the
# ES formula window by window and keeps the Stata run short.
#
# **Not covered.** The plot of the back test.
#
# Original code for this chapter:
# [`C8R1.R`](original/inst/BookEx/C8R1.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import t as tdist
from frapo_data import read
from pffit import scalars, vector, arch_fit

PARITY_NOTES = {
    "ex8_1_roll_nu": "the likelihood is almost flat in the degrees of freedom in some windows (nu = 89.8 in window 3001). "
                    "The do-file takes the last Newton steps from Stata's own estimates with smaller difference steps "
                    "(stata/tsfine.ado)",
}


def es_t(sigma, df, p=0.99):
    """``ESgarch``'s expected shortfall: sigma * dt(q)/(1-p) * (df + q^2)/(df - 1), q = qt(p, df)."""
    q = tdist.ppf(p, df)
    return sigma * tdist.pdf(q, df) / (1 - p) * (df + q ** 2) / (df - 1)


# %% [markdown]
# ## Listing 8.1 — t-GARCH(1,1) of NYSE losses and the 99% expected shortfall
#
# ```r
# NYSELOSS <- timeSeries(-1.0 * diff(log(NYSESW)) * 100, char.vec = time(NYSESW))
# gfit <- garchFit(formula = ~garch(1, 1), data = y, cond.dist = "std", trace = FALSE)
# sigma <- predict(gfit, n.ahead = 1)[3]; df <- coef(gfit)["shape"]
# ES <- sigma * (dt(qt(p, df), df)/(1 - p)) * ((df + (qt(p, df))^2)/(df - 1))
# ```

# %%
loss = -np.diff(np.log(read("NYSESW")["NYSESW"].to_numpy())) * 100
g = sp.garch(loss, p=1, q=1, dist="t", vce="oim")
ex8_1_tgarch = arch_fit(g)
sig1 = float(np.sqrt(g.forecast(1)[0]))
ex8_1_es = scalars(sigma1=sig1, nu=g.nu, ES99=es_t(sig1, g.nu))
print(g.summary(), ex8_1_es, sep="\n")

# %% [markdown]
# Back test (every 250th of the 3002 windows): the one-step σ forecast,
# ν and the 99% ES of each window.

# %%
starts = np.arange(0, len(loss) - 1000, 250)          # 0, 250, ..., 3000
roll_sig, roll_nu, roll_es = [], [], []
for s0 in starts:
    gw = sp.garch(loss[s0:s0 + 1001], p=1, q=1, dist="t", vce="oim")
    sw = float(np.sqrt(gw.forecast(1)[0]))
    roll_sig.append(sw); roll_nu.append(gw.nu); roll_es.append(es_t(sw, gw.nu))
ex8_1_roll_sigma = vector("w", roll_sig)
ex8_1_roll_nu = vector("w", roll_nu)
ex8_1_roll_es = vector("w", roll_es)
print(pd.DataFrame({"start": starts + 1, "sigma": roll_sig, "nu": roll_nu, "ES99": roll_es}).round(4))

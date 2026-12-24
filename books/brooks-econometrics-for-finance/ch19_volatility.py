# %% [markdown]
# # Chapter 19 — Modelling volatility: ARCH and GARCH
#
# *Python Guide*, Chapter 19: a test for ARCH effects in the pound's daily
# returns, GARCH(1,1), EGARCH and GJR models of the yen's returns, and
# variance forecasts. Stata reference: [`stata/ch19.do`](stata/ch19.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `regress rgbp` + `estat archlm, lags(5)` | `sp.estat(sp.regress("rgbp ~ 1", ...), "archlm", lags=5)` |
# | `arch rjpy, arch(1) garch(1) vce(robust)` | `sp.garch(rjpy, p=1, q=1, vce="robust")` |
# | `arch rjpy, earch(1) egarch(1) vce(robust)` | `sp.garch(rjpy, p=1, q=1, model="egarch", vce="robust")` |
# | `arch rjpy, arch(1) tarch(1) garch(1) vce(robust)` | `sp.garch(rjpy, p=1, q=1, model="gjr", vce="robust")` |
# | `predict v, variance [dynamic()]` | the GARCH recursion with the estimates |
#
# The guide's `arch_model(...).fit()` reports robust (Bollerslev–
# Wooldridge) standard errors by default: Stata's `vce(robust)`. The
# do-file uses Newton–Raphson with tight tolerances so that Stata stops at
# the maximum.
#
# Original code for this chapter:
# [`src/chapter-19-volatility-modelling/`](original/src/chapter-19-volatility-modelling/)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import bf_data
from bffit import Fit, scalars

# %%
data = bf_data.currencies()

# %% [markdown]
# ## 19.1 Testing for ARCH effects

# %%
ols = sp.regress("rgbp ~ 1", data=data)
lm = sp.estat(ols, "archlm", lags=5, print_results=False)
sec19_1_archlm = scalars(chi2=lm["statistic"], p=lm["pvalue"])
print(lm)


# %% [markdown]
# ## 19.2 GARCH(1,1), EGARCH(1,1) and GJR-GARCH(1,1) for the yen
#
# Stata's `tarch()` term multiplies the squared shock when it is
# *positive*; `sp.garch(model="gjr")` (like the guide's `arch_model(...,
# o=1)`) puts γ on negative shocks, so the do-file exports α = arch + tarch
# and γ = −tarch with `lincom` standard errors. In the EGARCH, `earch`
# is the sign term θ and `earch_a` the size term γ.

# %%
def garch_fit(g) -> Fit:
    """sp.garch estimates in the order mean, ARCH/sign, threshold/size, GARCH, constant."""
    p, s = g.params, g.std_errors
    keys = ["mu"] + [k for k in p.index if k.startswith(("alpha[", "theta["))] \
        + [k for k in p.index if k.startswith("gamma[")] + [k for k in p.index if k.startswith("beta[")] + ["omega"]
    names = [{"mu": "m", "alpha[1]": "a1", "theta[1]": "t1", "gamma[1]": "g1", "beta[1]": "b1", "omega": "w"}[k]
             for k in keys]
    return Fit(pd.Series(p[keys].to_numpy(), index=names), pd.Series(s[keys].to_numpy(), index=names), nobs=int(g.n))


rjpy = data["rjpy"].to_numpy()
fits = {}
for m in ("garch", "egarch", "gjr"):
    g = sp.garch(rjpy, p=1, q=1, model=m, vce="robust")
    fits[m] = g
    print(g.summary())
    globals()[f"sec19_2_{m}"] = garch_fit(g)
    globals()[f"sec19_2_{m}_ll"] = g.log_likelihood

# %% [markdown]
# ## 19.3 Forecasting the conditional variance
#
# The model is estimated up to 2 August 2016 and the variance forecast for
# the 700 days from 3 August 2016. The *dynamic* forecasts are the
# multi-step forecasts from the end of the estimation sample; the *static*
# ones are one-step-ahead forecasts that use each day's actual return. The
# guide re-estimates the model before each of its static forecasts (700
# fits); here, as in Stata's `predict, variance`, the estimates of the
# estimation sample are kept fixed.

# %%
ins = data.loc[:"2016-08-02", "rjpy"].to_numpy()
T = len(ins)
g = sp.garch(ins, p=1, q=1, vce="robust")
mu, w, a, b = g.params["mu"], g.params["omega"], g.params["alpha[1]"], g.params["beta[1]"]
s2 = np.asarray(g.sigma2, float)
e = rjpy - mu
static = np.empty(len(rjpy) - T)
dynamic = np.empty(len(rjpy) - T)
prev_s2, prev_e2 = s2[-1], e[T - 1] ** 2
for h in range(len(rjpy) - T):
    static[h] = w + a * prev_e2 + b * prev_s2
    prev_s2, prev_e2 = static[h], e[T + h] ** 2
dynamic[0] = static[0]
for h in range(1, len(dynamic)):
    dynamic[h] = w + (a + b) * dynamic[h - 1]
sec19_3_insample = garch_fit(g)
H = [1, 2, 5, 10, 20, 50, 100, 200, 400, 700]
sec19_3_static = scalars(**{f"h{h}": static[h - 1] for h in H})
sec19_3_dynamic = scalars(**{f"h{h}": dynamic[h - 1] for h in H})
idx = data.index[T:]
plt.plot(idx, static, label="static forecast")
plt.plot(idx, dynamic, label="dynamic forecast")
plt.legend()
plt.show()

# %%
PARITY_NOTES = {
    "sec19_2_egarch": "estimates and log likelihood agree (1e-5); the robust standard error of the mean differs "
                      "by 1% (.00539 against .00533): the EGARCH likelihood has a kink in |z|, which Stata's "
                      "numerical Hessian steps across (its own robust SE of the mean moves from 0.00533 to 0.00562 "
                      "when it recomputes the VCE at its final estimates); StatsPAI holds the sign of each shock "
                      "fixed, and hessian='numeric' gives .00539 too. The OPG matrices agree to 1e-6",
    "sec19_2_gjr": "estimates agree (1e-5); robust standard errors 4e-4 apart: numerical Hessians of a "
                   "likelihood with a kink (the threshold term)",
}

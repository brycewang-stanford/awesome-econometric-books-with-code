# %% [markdown]
# # Chapter 16 — Vector autoregressive models
#
# *Python Guide*, Chapter 16: a VAR for the daily log returns of the euro,
# the pound and the yen against the dollar (7,141 days from 1998), the
# lag-order criteria, a Granger causality test, impulse responses and
# variance decompositions. Stata reference: [`stata/ch16.do`](stata/ch16.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `var reur rgbp rjpy, lags(1/2)` | `sp.var(df, ["reur", "rgbp", "rjpy"], lags=2)` |
# | `varsoc reur rgbp rjpy, maxlag(10)` | `sp.varsoc(df, [...], maxlag=10)` |
# | `vargranger` | `fit.granger_table()` |
# | `irf create ...` / `irf table irf` / `irf table fevd` | `sp.irf(fit, 20, orthogonal=False)` / `fit.fevd(20)` |
#
# Original code for this chapter:
# [`VAR_IRFs.py.py`](original/src/chapter-16-VAR-estimation/VAR_IRFs.py.py)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import pandas as pd
import statspai as sp

import bf_data
from bffit import Fit, scalars

# %%
df = bf_data.currencies().reset_index(drop=True)
Y = ["reur", "rgbp", "rjpy"]


def eq_fit(v, eq) -> Fit:
    """One equation of a VAR in Stata's order: L1..Lp of each variable, then _cons."""
    names = [f"L{l}.{x}" for x in v.var_names for l in range(1, v.lags + 1)]
    keys = [f"{eq}:{n}" for n in names] + [f"{eq}:_cons"]
    return Fit(pd.Series(v.params[keys].to_numpy(), index=names + ["const"]),
               pd.Series(v.std_errors[keys].to_numpy(), index=names + ["const"]), nobs=int(v.n_obs))


def fevd_scalars(v, steps=(1, 2, 5, 10, 20)) -> Fit:
    f = v.fevd(max(steps))
    f = f[f.period.isin(steps)].sort_values(["shock", "response", "period"])  # Stata's irf-file order
    return scalars(**{f"{r.shock}_{r.response}_{r.period}": r.fevd for r in f.itertuples()})


# %% [markdown]
# ## 16.1 A VAR(2)

# %%
var2 = sp.var(df, Y, lags=2)
print(var2.summary())
for e in Y:
    globals()[f"sec16_1_var2_{e}"] = eq_fit(var2, e)
sec16_1_stats = scalars(ll=var2.log_likelihood, aic=var2.aic, hqic=var2.hqic, sbic=var2.bic)

# %% [markdown]
# ## 16.2 Lag-order selection
#
# Both programs fit every order on the sample of the longest lag. Stata
# reports the information criteria of the log likelihood divided by the
# number of observations; statsmodels' `select_order` in the guide reports
# them without the constant terms, so the levels differ from the guide's
# but the ranking is the same.

# %%
soc = sp.varsoc(df, Y, maxlag=10)
print(soc)
sec16_2_varsoc = scalars(**{f"{c}_{lag}": soc.loc[lag, c] for lag in soc.index
                            for c in ["LL", "LR", "p", "FPE", "AIC", "HQIC", "SBIC"]
                            if not (lag == 0 and c in ("LR", "p"))})

# %% [markdown]
# ## 16.3 Granger causality
#
# The guide's `test_causality(caused="reur", causing="rgbp", kind="wald")`
# is the χ² row "reur, excluding rgbp" of Stata's `vargranger`.

# %%
g = var2.granger_table()
print(g)
sec16_3_granger = scalars(**{f"{c}_{r.equation}_{r.excluded}": getattr(r, c)
                             for r in g.itertuples() for c in ("chi2", "p")})

# %% [markdown]
# ## 16.4 Impulse responses and variance decompositions of a VAR(1)
#
# The guide plots statsmodels' `irf(20)`, the responses to a unit shock
# (not orthogonalised): Stata's `irf`. The variance decompositions use the
# Cholesky factor in the order reur, rgbp, rjpy and then in the reverse
# order.

# %%
var1 = sp.var(df, Y, lags=1)
ir = sp.irf(var1, 20, orthogonal=False)
sec16_4_irf = scalars(**{f"{k.split('->')[0].strip()}_{k.split('->')[1].strip()}_{h}": path[h]
                         for k, path in sorted(ir["irf"].items()) for h in range(1, 21)})
sec16_4_fevd = fevd_scalars(var1)
var1r = sp.var(df, Y[::-1], lags=1)
sec16_4_fevd_reversed = fevd_scalars(var1r)
print(var1.fevd(20).query("period == 20"))

# %%
fig, axes = plt.subplots(3, 3, figsize=(9, 7), sharex=True)
for k, path in ir["irf"].items():
    imp, resp = [s.strip() for s in k.split("->")]
    ax = axes[Y.index(resp), Y.index(imp)]
    ax.plot(path)
    ax.set_title(f"{imp} → {resp}", fontsize=8)
plt.tight_layout()
plt.show()

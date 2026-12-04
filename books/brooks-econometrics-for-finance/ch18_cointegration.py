# %% [markdown]
# # Chapter 18 — Cointegration tests and error-correction models
#
# *Python Guide*, Chapter 18: the Engle–Granger approach for the S&P 500
# spot and futures prices, two error-correction regressions, and the
# Johansen approach for six US Treasury yields. Stata reference:
# [`stata/ch18.do`](stata/ch18.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `regress lspot lfuture`; `dfgls u, maxlag(12) notrend` | `sp.regress`; `sp.unitroot(u, test="dfgls", trend="c", lags=12)` |
# | `varsoc ..., maxlag(12) noconstant` | `sp.varsoc(df, [...], maxlag=12, trend="n")` |
# | `vecrank ..., lags(2) trend(trend) max` | `sp.johansen(df, [...], lags=1, trend="ct", test="trace"/"maxeig")` |
# | `vec ..., rank(5) lags(2) trend(constant)` | `sp.vec(df, [...], lags=1, rank=5, trend="c")` |
#
# StatsPAI counts the lagged differences of a VECM, Stata the lags of the
# levels: Stata's `lags(2)` is `lags=1`, the guide's `k_ar_diff=1`.
#
# Original code for this chapter:
# [`cointegration.py.py`](original/src/chapter-18-cointegration-tests/cointegration.py.py)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import bf_data
from bffit import Fit, scalars

# %% [markdown]
# ## 18.1 Engle–Granger

# %%
d = bf_data.read_excel("SandPhedge.xls", index_col=0)
d["lspot"] = np.log(d["Spot"])
d["lfuture"] = np.log(d["Futures"])
sec18_1_eg = sp.regress("lspot ~ lfuture", data=d)
print(sec18_1_eg.summary())
d["u"] = np.asarray(sec18_1_eg.residuals())
r = sp.unitroot(d["u"].to_numpy(), test="dfgls", trend="c", lags=12)
sec18_1_dfgls_resid = r.statistic
print(r.summary())

# %% [markdown]
# ### Error-correction regressions
#
# The guide's second specification is labelled "rspot rfutures L.rspot
# L.rfutures" but its formula, `rspot ~ rfuture + lspot + lfuture`, uses
# the current log levels; it is reproduced as written.

# %%
d["rspot"] = bf_data.log_diff(d["Spot"])
d["rfuture"] = bf_data.log_diff(d["Futures"])
d["lresid"] = d["u"].shift(1)
sec18_2_ecm = sp.regress("rspot ~ rfuture + lresid", data=d)
print(sec18_2_ecm.summary())
sec18_2_levels = sp.regress("rspot ~ rfuture + lspot + lfuture", data=d)
print(sec18_2_levels.summary())

# %% [markdown]
# ## 18.2 Johansen: six Treasury yields
#
# The guide's `vecm.select_order` fits VARs without deterministic terms;
# the lag-order table below is Stata's `varsoc, noconstant` (orders of the
# VAR in levels).

# %%
f = bf_data.read_excel("fred.xls", index_col=0)
f.columns = [c.lower() for c in f.columns]
Y = list(f.columns)
soc = sp.varsoc(f, Y, maxlag=12, trend="n")
print(soc)
# Stata has no lag-0 row without a constant, hence no LR test for lag 1
sec18_3_varsoc = scalars(**{f"{c}_{lag}": soc.loc[lag, c] for lag in soc.index if lag > 0
                            for c in ["LL", "LR", "p", "FPE", "AIC", "HQIC", "SBIC"]
                            if not (lag == 1 and c in ("LR", "p"))})

# %% [markdown]
# `select_coint_rank(det_order=1, k_ar_diff=1)` in the guide detrends
# with a linear trend; the nearest of Stata's five cases is
# `trend(trend)`, an unrestricted constant and trend, but statsmodels'
# detrending is not exactly that case (its trace statistics are about 1%
# from Stata's; with `det_order=0` it is `trend(constant)` exactly).
# The guide's printed statistics (208.2, ...) also come from an earlier
# copy of the yields than the published `fred.xls`.

# %%
tr = sp.johansen(f, Y, lags=1, trend="ct", test="trace")
mx = sp.johansen(f, Y, lags=1, trend="ct", test="maxeig")
print(tr.summary())
sec18_4_vecrank = scalars(**{f"trace{r}": v for r, v in enumerate(tr.test_stats)},
                          **{f"max{r}": v for r, v in enumerate(mx.test_stats)},
                          **{f"lambda{r + 1}": v for r, v in enumerate(tr.eigenvalues)})


# %% [markdown]
# ## 18.3 The VECM with five cointegrating relations
#
# The guide's `deterministic="co"` (a constant outside the cointegrating
# relations) is Stata's `trend(constant)`.

# %%
def vec_eq(v, eq) -> Fit:
    """One equation of a VECM in Stata's order: L._ce*, the lagged differences, _cons."""
    t = v.coefs[eq]
    ce = [k for k in t.index if k.startswith("L._ce")]
    diffs = [k for x in v.var_names for k in t.index if k.endswith(f"D.{x}")]
    keys = ce + diffs + ["_cons"]
    idx = ce + diffs + ["const"]
    return Fit(pd.Series(t.coef[keys].to_numpy(), index=idx), pd.Series(t.se[keys].to_numpy(), index=idx),
               nobs=int(v.n_obs))


def vec_beta(v) -> Fit:
    """The free elements of the cointegrating vectors, as Stata's e(b) lists them."""
    b, s = v.beta, v.beta_se
    keys = [(ce, r) for ce in b.columns for r in b.index if np.isfinite(s.loc[r, ce]) and s.loc[r, ce] > 0]
    idx = [f"{ce}_{r}" for ce, r in keys]
    return Fit(pd.Series([b.loc[r, ce] for ce, r in keys], index=idx),
               pd.Series([s.loc[r, ce] for ce, r in keys], index=idx), nobs=int(v.n_obs))


vecm = sp.vec(f, Y, lags=1, rank=5, trend="c")
print(vecm.summary())
for e in Y:
    globals()[f"sec18_5_vec_{e}"] = vec_eq(vecm, f"D_{e}")
sec18_5_beta = vec_beta(vecm)
sec18_5_ll = vecm.log_likelihood

# %%
f.plot()
plt.ylabel("per cent")
plt.show()

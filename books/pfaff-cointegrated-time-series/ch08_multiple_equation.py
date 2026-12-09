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
# # Chapter 8 — Multiple-equation methods
#
# Pfaff, *Analysis of Integrated and Cointegrated Time Series with R* (2nd
# ed., 2008), Chapter 8, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
# Johansen's tests and restrictions for the UK purchasing-power-parity and
# uncovered-interest-parity data (listings 8-1 to 8-7) and the Canadian
# labour-market VAR and VECM of Breitung, Brüggemann and Lütkepohl (listings
# 8-8 to 8-13). Stata reference: [`stata/ch08.do`](stata/ch08.do).
#
# | R (urca, vars) | StatsPAI | Stata |
# |---|---|---|
# | `ca.jo(x, type="trace", K=2)` | `sp.johansen(d, vars, lags=1, trend="c", test="trace")` | `vecrank ..., lags(2)` |
# | `ca.jo(..., ecdet="trend", K=3)` | `sp.johansen(..., lags=2, trend="rt")` | `vecrank ..., lags(3) trend(rtrend)` |
# | `cajorls(vecm, r=1)` | `sp.vec(d, vars, lags=2, rank=1, trend="rt")` | `vec ..., lags(3) rank(1) trend(rtrend)` |
# | `alrtest(H1, A, r=2)` | `sp.johansen_lrtest(..., rank=2, loading=A)` | `vec ..., aconstraints()`; `lrtest` |
# | `blrtest(H1, H, r=2)` | `sp.johansen_lrtest(..., beta=H)` | `vec ..., bconstraints()`; `lrtest` |
# | `bh5lrtest(H1, H, r=2)` | `sp.johansen_lrtest(..., beta_known=b)` | `vec ..., bconstraints()`; `lrtest` |
# | `ur.df(x, type="trend", lags=2)` | `sp.unitroot(x, test="adf", trend="ct", lags=2)` | `dfuller x, trend lags(2)` |
# | `VARselect(x, lag.max=8, type="both")` | `sp.varsoc(d, vars, maxlag=8, trend="ct")` | `varsoc ..., maxlag(8) exog(t)` |
# | `VAR(x, p=2, type="both")` | `sp.var(d, vars, lags=2, trend="ct")` | `var ..., lags(1/2) exog(t)` |
# | `normality.test(var)` | `.normality_test()` | `varnorm, jbera skewness kurtosis` |
#
# urca's `K` counts the lags in levels, like Stata's `lags()`; StatsPAI
# counts the lagged differences, so `K = 2` is `lags=1`.
#
# **The book's numbers.** The Canadian results (8.3) are the book's: same
# data, same lags and deterministic terms. vars' `VARselect` reports
# `log det(Σ)` based criteria per observation; Stata's `varsoc` (and
# `sp.varsoc`) the likelihood-based ones, so the criteria differ from the
# book's by a constant per lag while choosing the same orders. For the UK
# PPP/UIP data (8.1, 8.2) the book's model has centred seasonal dummies and
# two oil-price dummies (`season=4, dumvar=`). StatsPAI 1.48.0 takes them
# (`season=4, exog=[...]`), and listing 8-1's trace and maximum-eigenvalue
# tests are run with them (`ex8_1_trace_dum`); Stata enters the same
# centred seasonal dummies and the oil dummies through `sindicators()`. The
# restricted models of 8.2 and the Danish money demand data (8-7) are run
# **without the dummies** on both sides: Stata's `vec, bconstraints()` is
# fitted there without them, and `vecrank` refuses `sindicators()` with the
# restricted constant of the Danish model. Those numbers are checked
# against Stata but are not the book's.
#
# **Not covered.**
# - The book's restricted UK models (8.2) and the Danish model (8-7) with
#   their dummies: see above.
# - `bh6lrtest` (some cointegrating vectors known within a subspace) and the
#   Lütkepohl–Saikkonen–Trenkler test (`cajolst`): no StatsPAI function.
# - The multivariate portmanteau and ARCH-LM tests of the Canadian VARs
#   (listing 8-11): StatsPAI 1.48.0 has them (`VARResult.portmanteau`,
#   `.arch_test`), but Stata has no built-in command to check them. The
#   OLS-CUSUM stability plots: plots only; the statistic itself is compared
#   for the VAR of chapter 2 (`sp.cusum_test(..., method="ols")`).
# - The structural VECM (`SVEC`, listings 8-14 to 8-17) with its long-run
#   restrictions, over-identification test, bootstrapped impulse responses
#   and variance decomposition: StatsPAI has no SVEC and Stata no command.
# - Listing 8-2's transformed series (`ci.1`, `ci.2`) and the plots.
#
# Original code for this chapter: listings [`8-1`](original/inst/book-ex/Rcode-8-1.R)
# to [`8-17`](original/inst/book-ex/Rcode-8-17.R) in
# [`original/inst/book-ex/`](original/inst/book-ex/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from urca_data import read
from pffit import Fit, scalars, table_scalars, var_eq, vec_beta, vec_eq


def jo_scalars(d, v, lags, trend):
    tr = sp.johansen(d, v, lags=lags, trend=trend, test="trace")
    mx = sp.johansen(d, v, lags=lags, trend=trend, test="maxeig")
    return scalars(**{f"trace{r}": s for r, s in enumerate(tr.test_stats)},
                   **{f"max{r}": s for r, s in enumerate(mx.test_stats)},
                   **{f"lambda{r + 1}": s for r, s in enumerate(tr.eigenvalues)})


def lr(t) -> Fit:
    return scalars(chi2=t.statistic, df=t.df, p=t.pvalue)


# %% [markdown]
# ## 8.1 — Johansen's trace and maximum-eigenvalue tests, UK PPP/UIP (listing 8-1)
#
# UK and trade-weighted foreign prices, the exchange rate and the two
# interest rates, 1972 Q1 – 1987 Q2, two lags in levels, an unrestricted
# constant.
#
# ```stata
# vecrank p1 p2 e12 i1 i2, lags(2) max
# vecrank p1 p2 e12 i1 i2, lags(2) sindicators(sd1 sd2 sd3 doilp0 doilp1) max
# vec p1 p2 e12 i1 i2, lags(2) rank(2)
# ```
#
# The VECM and the restrictions below are fitted without the dummies.

# %%
uk = read("UKpppuip")
UKV = ["p1", "p2", "e12", "i1", "i2"]
ex8_1_trace_nodum = jo_scalars(uk, UKV, 1, "c")
# the book's model: centred seasonal dummies (urca's season=4) and the two oil-price dummies
dum = dict(season=4, exog=["doilp0", "doilp1"])
tr = sp.johansen(uk, UKV, lags=1, trend="c", test="trace", **dum)
mx = sp.johansen(uk, UKV, lags=1, trend="c", test="maxeig", **dum)
ex8_1_trace_dum = scalars(**{f"trace{r}": s for r, s in enumerate(tr.test_stats)},
                          **{f"max{r}": s for r, s in enumerate(mx.test_stats)},
                          **{f"lambda{r + 1}": s for r, s in enumerate(tr.eigenvalues)})
print(tr.summary())
print(sp.johansen(uk, UKV, lags=1, trend="c").summary())
v2 = sp.vec(uk, UKV, lags=1, rank=2, trend="c")
ex8_2_beta = vec_beta(v2)
for x in UKV:
    globals()[f"ex8_2_{x}"] = vec_eq(v2, f"D_{x}")
ex8_2_ll = v2.log_likelihood
print(v2.beta)

# %% [markdown]
# ## 8.2 — Restrictions on the loadings and the cointegrating vectors (listings 8-3 to 8-5, without dummies)
#
# With r = 2: `A1` drops the loading of `p2` (is it weakly exogenous?),
# `A2` that of `i2`; `H.31` says that both vectors contain `p1 − p2 − e12`
# (PPP) and the interest rates freely, `H.32` that the interest rates enter
# as their difference `i1 − i2` (UIP); `bh5lrtest` asks whether PPP
# (`H.51`) or UIP (`H.52`) is itself one of the cointegrating vectors.
#
# In Stata each restricted model is a `vec` with constraints, identified
# by fixing one element of each vector, and the test is `lrtest` against
# the unrestricted `vec`:
#
# ```stata
# constraint 1 [D_p2]L._ce1 = 0
# constraint 2 [D_p2]L._ce2 = 0
# vec p1 p2 e12 i1 i2, lags(2) rank(2) aconstraints(1 2)
# lrtest unrestricted .
# ```

# %%
E = np.eye(5)
A1 = E[:, [0, 2, 3, 4]]
A2 = E[:, [0, 1, 2, 3]]
H31 = np.column_stack([[1, -1, -1, 0, 0], E[:, 3], E[:, 4]])
H32 = np.column_stack([E[:, 0], E[:, 1], E[:, 2], [0, 0, 0, 1, -1]])
H51 = np.array([[1, -1, -1, 0, 0]], float).T
H52 = np.array([[0, 0, 0, 1, -1]], float).T
args = dict(rank=2, lags=1, trend="c")
ex8_3_A1 = lr(sp.johansen_lrtest(uk, UKV, loading=A1, **args))
ex8_3_A2 = lr(sp.johansen_lrtest(uk, UKV, loading=A2, **args))
ex8_4_H31 = lr(sp.johansen_lrtest(uk, UKV, beta=H31, **args))
ex8_4_H32 = lr(sp.johansen_lrtest(uk, UKV, beta=H32, **args))
ex8_5_H51 = lr(sp.johansen_lrtest(uk, UKV, beta_known=H51, **args))
ex8_5_H52 = lr(sp.johansen_lrtest(uk, UKV, beta_known=H52, **args))
for k in ["A1", "A2", "H31", "H32", "H51", "H52"]:
    t = globals()[[n for n in globals() if n.endswith("_" + k) and n.startswith("ex8_")][0]]
    print(k, t.params.round(4).to_dict())

# %% [markdown]
# ## 8.3 — Danish money demand (listing 8-7, without seasonal dummies)
#
# Real money, real income, the bond and the deposit rate, 1974 Q1 – 1987 Q3,
# two lags, the constant restricted to the cointegrating space.
#
# ```stata
# vecrank LRM LRY IBO IDE, lags(2) trend(rconstant) max
# ```

# %%
dk = read("denmark")
ex8_7_denmark_nodum = jo_scalars(dk, ["LRM", "LRY", "IBO", "IDE"], 1, "rc")

# %% [markdown]
# ## 8.4 — The Canadian data: unit roots (listing 8-9)
#
# ```stata
# dfuller prod, trend lags(2)
# dfuller D.prod, lags(1)
# ...
# dfuller D.U, noconstant lags(0)
# ```

# %%
can = read("Canada").reset_index(drop=True)
CV = ["prod", "e", "U", "rw"]
ADF = [("prod", 0, "ct", 2), ("prod", 1, "c", 1), ("e", 0, "ct", 2), ("e", 1, "c", 1), ("U", 0, "c", 1),
       ("U", 1, "n", 0), ("rw", 0, "ct", 4), ("rw", 1, "c", 3), ("rw", 1, "c", 0)]
taus = {}
for x, diff, tr, k in ADF:
    s = can[x].to_numpy()
    s = np.diff(s) if diff else s
    taus[f"{'d' if diff else ''}{x}_{tr}_{k}"] = sp.unitroot(s, test="adf", trend=tr, lags=k).statistic
ex8_9_adf = scalars(**taus)
print(pd.Series(taus).round(4))

# %% [markdown]
# ## 8.5 — Lag order, VARs and residual normality (listings 8-10, 8-11)
#
# ```stata
# generate t = _n
# varsoc prod e U rw, maxlag(8) exog(t)
# var prod e U rw, lags(1/3) exog(t)
# varnorm, jbera skewness kurtosis
# ```

# %%
soc = sp.varsoc(can, CV, maxlag=8, trend="ct")
ex8_10_varselect = scalars(**{f"{c}_{lag}": soc.loc[lag, c] for lag in soc.index
                              for c in ["LL", "LR", "FPE", "AIC", "HQIC", "SBIC"] if not (lag == 0 and c == "LR")})
print(soc.round(4))
for p in (1, 2, 3):
    vp = sp.var(can, CV, lags=p, trend="ct")
    for x in CV:
        globals()[f"ex8_11_p{p}ct_{x}"] = var_eq(vp, x)
    nt = vp.normality_test()
    globals()[f"ex8_11_p{p}ct_norm"] = table_scalars(nt, ["test", "equation"], ["chi2"])
print(vp.normality_test())

# %% [markdown]
# ## 8.6 — Johansen tests with a restricted trend and the VECM (listings 8-12, 8-13)
#
# ```stata
# vecrank prod e U rw, lags(3) trend(rtrend) max
# vecrank prod e U rw, lags(2) trend(rtrend) max
# vec rw prod e U, lags(3) rank(1) trend(rtrend)
# ```
#
# The loadings α are the coefficients of `L._ce1` in the four equations;
# their standard errors are the book's `alpha.se`. The cointegrating vector
# is normalised on `rw`, as `cajorls` does.

# %%
ex8_12_K3 = jo_scalars(can, CV, 2, "rt")
ex8_12_K2 = jo_scalars(can, CV, 1, "rt")
RV = ["rw", "prod", "e", "U"]
vc = sp.vec(can, RV, lags=2, rank=1, trend="rt")
ex8_13_beta = vec_beta(vc)
for x in RV:
    globals()[f"ex8_13_{x}"] = vec_eq(vc, f"D_{x}")
print(vc.beta)
print(pd.DataFrame({"alpha": [vc.coefs[f"D_{x}"].coef["L._ce1"] for x in RV],
                    "se": [vc.coefs[f"D_{x}"].se["L._ce1"] for x in RV]}, index=RV))

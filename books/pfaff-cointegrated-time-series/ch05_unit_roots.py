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
# # Chapter 5 — Testing for the order of integration
#
# Pfaff, *Analysis of Integrated and Cointegrated Time Series with R* (2nd
# ed., 2008), Chapter 5, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
# the augmented Dickey–Fuller, Phillips–Perron, DF-GLS and KPSS tests of
# listings 5-1 to 5-5. Stata reference: [`stata/ch05.do`](stata/ch05.do).
#
# | R (urca) | StatsPAI | Stata |
# |---|---|---|
# | `ur.df(y, lags=3, type="trend")` | `sp.unitroot(y, test="adf", trend="ct", lags=3)`; φ₂, φ₃ by `sp.test` on the test regression | `dfuller y, trend lags(3) regress`; `test` |
# | `ur.df(y, lags=3, type="drift")` | `sp.unitroot(y, test="adf", trend="c", lags=3)`; φ₁ | `dfuller y, lags(3) regress`; `test` |
# | `ur.pp(y, type="Z-tau", model="trend", lags="long")` | `sp.unitroot(y, test="pp", trend="ct", lags=l)` | `pperron y, trend lags(l)` |
# | `ur.ers(y, type="DF-GLS", model="trend", lag.max=4)` | `sp.unitroot(y, test="dfgls", trend="ct", lags=4)` | `dfgls y, maxlag(4)` (the 4-lag row) |
# | `ur.kpss(y, type="mu", use.lag=8)` | `sp.unitroot(y, test="kpss", trend="c", lags=8)` | `kpss y, maxlag(8) notrend` (SSC) |
#
# **The book's numbers.** The data are urca's, so the statistics are the
# book's. urca writes the trend of the test regression as 1, 2, ...; here it
# is the observation number, which moves the constant and leaves the τ and φ
# statistics unchanged. `lags="long"` in `ur.pp` is
# ⌊12 (n/100)^¼⌋ = 11 lags for these 98 or 97 observations.
#
# **Not covered.** The ERS point-optimal test (`ur.ers(type="P-test")`,
# listing 5-3) and the Schmidt–Phillips τ and ρ tests (`ur.sp`, listing 5-4):
# StatsPAI 1.48.0 has the first (`sp.unitroot(test="ers")`) but not the
# second, and Stata has no built-in command for either. The plot
# of the ADF regression (`plot(lc.ct)`) is not reproduced.
#
# Original code for this chapter: [`Rcode-5-1.R`](original/inst/book-ex/Rcode-5-1.R),
# [`Rcode-5-2.R`](original/inst/book-ex/Rcode-5-2.R),
# [`Rcode-5-3.R`](original/inst/book-ex/Rcode-5-3.R),
# [`Rcode-5-4.R`](original/inst/book-ex/Rcode-5-4.R) and
# [`Rcode-5-5.R`](original/inst/book-ex/Rcode-5-5.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from urca_data import read
from pffit import reg, scalars


def df_regression(y, k, trend, obs=None):
    """The ADF test regression of ``ur.df`` / ``dfuller, regress``: D.y on L.y,
    k lagged differences and (``trend``) the observation number."""
    y = np.asarray(y, float)
    obs = np.arange(1, len(y) + 1) if obs is None else np.asarray(obs)
    dy = np.diff(y)
    d = pd.DataFrame({"dy": dy[k:], "ylag": y[k:-1]})
    for j in range(1, k + 1):
        d[f"d{j}"] = dy[k - j:len(dy) - j]
    terms = ["ylag"] + [f"d{j}" for j in range(1, k + 1)]
    if trend:
        d["tt"] = obs[k + 1:].astype(float)
        terms.append("tt")
    return sp.regress("dy ~ " + " + ".join(terms), data=d), terms


def adf_with_phi(y, k, trend, obs=None):
    """τ from sp.unitroot; φ₂/φ₃ (trend) or φ₁ (drift) as F tests on the regression."""
    r, terms = df_regression(y, k, trend, obs)
    tau = sp.unitroot(y, test="adf", trend="ct" if trend else "c", lags=k)
    if trend:
        phi2 = sp.test(r, ["ylag = 0", "tt = 0", "Intercept = 0"])["statistic"]
        phi3 = sp.test(r, ["ylag = 0", "tt = 0"])["statistic"]
        stats = scalars(tau3=tau.statistic, phi2=phi2, phi3=phi3, N=tau.n_obs)
    else:
        phi1 = sp.test(r, ["ylag = 0", "Intercept = 0"])["statistic"]
        stats = scalars(tau2=tau.statistic, phi1=phi1, N=tau.n_obs)
    return reg(r, terms), stats, tau


# %% [markdown]
# ## 5.1 — Augmented Dickey–Fuller test for UK consumption (listing 5-1)
#
# Log real consumption `lc`, 1966 Q4 – 1991 Q2, three lagged differences:
# with a trend (τ₃, φ₂, φ₃), with a drift only (τ₂, φ₁), and for the first
# difference with a trend.
#
# ```stata
# dfuller lc, trend lags(3) regress
# regress D.lc L.lc L(1/3)D.lc t
# test L.lc t                  // phi3
# test L.lc t _cons            // phi2
# dfuller lc, lags(3) regress
# test L.lc _cons              // phi1
# ```

# %%
rao = read("Raotbl3")
lc = rao["lc"].to_numpy()
ex5_1_trend_reg, ex5_1_trend, t3 = adf_with_phi(lc, 3, True)
ex5_1_drift_reg, ex5_1_drift, _ = adf_with_phi(lc, 3, False)
dlc = np.diff(lc)
ex5_1_diff_reg, ex5_1_diff, _ = adf_with_phi(dlc, 3, True, obs=np.arange(2, len(lc) + 1))
print(t3.summary())
print(ex5_1_trend, ex5_1_drift, ex5_1_diff, sep="\n\n")

# %% [markdown]
# ## 5.2 — Phillips–Perron test (listing 5-2)
#
# ```stata
# pperron lc, trend lags(11)
# pperron lc, lags(11)
# pperron D.lc, trend lags(11)
# ```

# %%
L_LONG = int(np.floor(12 * ((len(lc) - 1) / 100) ** 0.25))
print("lags:", L_LONG)
pp_trend = sp.unitroot(lc, test="pp", trend="ct", lags=L_LONG)
pp_const = sp.unitroot(lc, test="pp", trend="c", lags=L_LONG)
pp_diff = sp.unitroot(dlc, test="pp", trend="ct", lags=L_LONG)
ex5_2_trend = scalars(Zt=pp_trend.statistic, Zrho=pp_trend.z_rho, N=pp_trend.n_obs)
ex5_2_const = scalars(Zt=pp_const.statistic, Zrho=pp_const.z_rho, N=pp_const.n_obs)
ex5_2_diff = scalars(Zt=pp_diff.statistic, Zrho=pp_diff.z_rho, N=pp_diff.n_obs)
print(pp_trend.summary())

# %% [markdown]
# ## 5.3 — DF-GLS test for US real GNP (listing 5-3)
#
# Log real GNP of the Nelson–Plosser data (1909–1970) and its first
# difference, with a trend and four lagged differences. `ur.ers` fixes the
# lag at `lag.max`; Stata's `dfgls, maxlag(4)` reports lags 4 to 1, the
# first row being the one with four lags.
#
# ```stata
# dfgls lgnp, maxlag(4)
# dfgls D.lgnp, maxlag(4)
# ```

# %%
nporg = read("nporg")
gnp = np.log(nporg["gnp.r"].dropna().to_numpy())
ex5_3_dfgls = sp.unitroot(gnp, test="dfgls", trend="ct", lags=4).statistic
ex5_3_dfgls_diff = sp.unitroot(np.diff(gnp), test="dfgls", trend="ct", lags=4).statistic
print(ex5_3_dfgls, ex5_3_dfgls_diff)

# %% [markdown]
# ## 5.5 — KPSS tests (listing 5-5)
#
# The bond yield `bnd` around a constant and log nominal wages `wg.n`
# around a trend, eight lags of the Bartlett window.
#
# ```stata
# kpss bnd, maxlag(8) notrend          // r(kpss8)
# kpss lwg, maxlag(8)
# ```

# %%
bnd = nporg["bnd"].dropna().to_numpy()
wg = np.log(nporg["wg.n"].dropna().to_numpy())
ex5_5_bnd = sp.unitroot(bnd, test="kpss", trend="c", lags=8).statistic
ex5_5_wg = sp.unitroot(wg, test="kpss", trend="ct", lags=8).statistic
print(ex5_5_bnd, ex5_5_wg)

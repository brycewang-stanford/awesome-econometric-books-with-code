# %% [markdown]
# # Chapter 23 — Simulation methods
#
# *Python Guide*, Chapter 23: Dickey–Fuller critical values by Monte
# Carlo, the price of an Asian option by Monte Carlo, and a bootstrap of
# GARCH residuals for the minimum capital risk requirement (MCRR) of a
# position in the S&P 500. Stata reference: [`stata/ch23.do`](stata/ch23.do).
#
# NumPy and Stata draw different random numbers, so the script writes its
# draws to the data cache (`sim/`) and the do-file reads them: both
# programs then compute from the same numbers. The experiments are smaller
# than the guide's (2,000 instead of 50,000 Dickey–Fuller samples, 10,000
# instead of 50,000 option paths) to keep the shared files small; the
# bootstrap keeps the guide's 10,000 replications.
#
# | Stata | StatsPAI / NumPy |
# |---|---|
# | `regress D.y L.y [t]` in a loop | least squares on the simulated samples (NumPy) |
# | `arch r, arch(1) garch(1)` | `sp.garch(r, p=1, q=1, vce="opg")` |
# | `predict v, variance dynamic()` | `.forecast(10)` |
#
# Original code for this chapter:
# [`src/chapter-23-simulation-methods/`](original/src/chapter-23-simulation-methods/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import bf_data
from bffit import Fit, scalars

# %% [markdown]
# ## 23.1 Dickey–Fuller critical values
#
# A random walk of 1,000 observations starting at zero; the t-ratio of
# y₍t−1₎ in the regression of Δy on y₍t−1₎ with no deterministic terms,
# with a constant, and with a constant and trend. The quantiles are
# NumPy's default (linear interpolation between order statistics).

# %%
R, T = 2000, 1000
rng = np.random.default_rng(2019)
e = rng.standard_normal((R, T))
pd.DataFrame({"e": e.ravel()}).to_stata(bf_data.sim_path("df_draws.dta"), write_index=False)


def tstat(dy, X):
    b, *_ = np.linalg.lstsq(X, dy, rcond=None)
    u = dy - X @ b
    s2 = u @ u / (len(dy) - X.shape[1])
    return b[0] / np.sqrt(s2 * np.linalg.inv(X.T @ X)[0, 0])


t = np.empty((R, 3))
trend = np.arange(1, T)
for i in range(R):
    y = np.concatenate([[0.0], np.cumsum(e[i, 1:])])
    dy, ly = np.diff(y), y[:-1]
    t[i] = [tstat(dy, ly[:, None]),
            tstat(dy, np.column_stack([ly, np.ones(T - 1)])),
            tstat(dy, np.column_stack([ly, np.ones(T - 1), trend]))]
Q = [1, 5, 10]
for j, case in enumerate(["none", "const", "trend"]):
    globals()[f"sec23_1_df_{case}"] = scalars(**{f"q{q}": np.percentile(t[:, j], q) for q in Q})
    print(case, np.percentile(t[:, j], Q).round(3))

# %% [markdown]
# ## 23.2 Pricing an Asian option
#
# An arithmetic-average call and put on the FTSE 100: S₀ = 6,289.70,
# K = 6,500, six months, r = 6.24%, dividend yield 2.42%, σ = 26.52%, 125
# daily steps.

# %%
S0, K, Tm, r, d, sigma = 6289.70, 6500.0, 0.5, 0.0624, 0.0242, 0.2652
n_sim, n_steps = 10_000, 125
dt = Tm / n_steps
z = np.random.default_rng(2020).standard_normal((n_sim, n_steps))
pd.DataFrame({"z": z.ravel()}).to_stata(bf_data.sim_path("asian_draws.dta"), write_index=False)
paths = S0 * np.exp(np.cumsum((r - d - 0.5 * sigma ** 2) * dt + sigma * np.sqrt(dt) * z, axis=1))
avg = paths.mean(axis=1)
call = np.maximum(avg - K, 0) * np.exp(-r * Tm)
put = np.maximum(K - avg, 0) * np.exp(-r * Tm)
sec23_2_asian = scalars(call=call.mean(), put=put.mean())
print(f"call {call.mean():.2f}, put {put.mean():.2f}")

# %% [markdown]
# ## 23.3 Bootstrapping the MCRR
#
# A GARCH(1,1) for the daily log returns of the S&P 500 (1950–2018); ten
# variance forecasts from the end of the sample; for each of 10,000
# replications, ten standardised residuals drawn with replacement give a
# ten-day price path, and the MCRR of a long (short) position comes from
# the minimum (maximum) prices. The model is fitted to returns in per
# cent, which leaves the standardised residuals unchanged and helps both
# optimisers; the guide fits the raw log returns.

# %%
sp500 = bf_data.read_excel("sp500.xlsx", index_col=0)["sp500"]
ret = 100 * np.log(sp500 / sp500.shift(1)).dropna()
g = sp.garch(ret.to_numpy(), p=1, q=1, vce="opg")
print(g.summary())
sec23_3_garch = Fit(pd.Series([g.params["mu"], g.params["alpha[1]"], g.params["beta[1]"], g.params["omega"]],
                              index=["m", "a1", "b1", "w"]),
                    pd.Series([g.std_errors["mu"], g.std_errors["alpha[1]"], g.std_errors["beta[1]"],
                               g.std_errors["omega"]], index=["m", "a1", "b1", "w"]), nobs=int(g.n))
mu = g.params["mu"] / 100
h = np.asarray(g.forecast(10), float) / 100 ** 2
sres = np.asarray(g.residuals, float) / np.sqrt(np.asarray(g.sigma2, float))
B = 10_000
idx = np.random.default_rng(2021).integers(0, len(sres), size=(B, 10))
pd.DataFrame(idx.astype("int32"), columns=[f"i{j + 1}" for j in range(10)]).to_stata(
    bf_data.sim_path("mcrr_idx.dta"), write_index=False)
rtf = mu + np.sqrt(h) * sres[idx]
prices = sp500.iloc[-1] * np.exp(np.cumsum(rtf, axis=1))
long = np.log(prices.min(axis=1) / sp500.iloc[-1])
short = np.log(prices.max(axis=1) / sp500.iloc[-1])
mcrrl = 1 - np.exp(-1.645 * long.std() + long.mean())
mcrrs = np.exp(1.645 * short.std() + short.mean()) - 1
sec23_3_mcrr = scalars(h1=h[0], h10=h[9], long=mcrrl, short=mcrrs)
print(f"MCRR long {mcrrl:.4f}, short {mcrrs:.4f}")

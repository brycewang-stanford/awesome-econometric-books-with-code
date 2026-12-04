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
# # Chapter 7 — Forecasting: random walk, VAR and Bayesian VAR
#
# Paccagnini, *Macroeconometrics*, Chapter 7, the author's
# `empirical_example_forecasting_comparison.py` (Tables 7.4–7.6):
# recursive (expanding-window) forecasts of GDP growth, inflation and the
# funds rate, 1–4 quarters ahead, from a random walk, a VAR(4) and a
# Minnesota BVAR(4), 1970Q1–2007Q4, the first window ending in 1985Q4.
# The chapter's data files `GDP.xlsx`, `GDPDEFL.xlsx` and `FFR.xlsx` are
# byte-for-byte the same series as Chapter 3's `GDPC1`, `GDPDEF` and
# `FEDFUNDS` files, so they are read from there. Stata reference:
# [`stata/ch07.do`](stata/ch07.do).
#
# | Book (numpy) | StatsPAI | Stata |
# |---|---|---|
# | OLS VAR(4) + iterated forecasts, $\hat\Sigma_u$ with $T-p-Kp-1$ | `sp.var(...).forecast(4, sigma_df="unbiased")` | `var ..., dfk` + `fcast compute`; variances in Mata |
# | dummy-observation BVAR | the book's numpy code | Mata |
# | RMSE, MAE | `sp.forecast_accuracy` | Mata |
# | `diebold_mariano` | `sp.dm_test(..., varestimator="bartlett", harvey=False)` | Mata |
# | log score, CRPS of $N(\hat y, \hat\sigma^2)$ | the book's formulas | Mata |
#
# **Diebold–Mariano variance.** The book's `diebold_mariano` estimates the
# variance of the loss differential with `np.var(d, ddof=1)` at lag 0 and
# the mean over the $n-k$ overlapping pairs at lag $k$; `sp.dm_test` (and
# the textbook formula) divides every autocovariance by $n$. The statistics
# differ in the second decimal; both are printed, the latter is compared.
# The book's Amisano–Giacomini test of log scores, which has no StatsPAI
# counterpart, is printed only.
#
# Original code for this chapter: [`Chapter7/`](original/Chapter7/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm
from pa_data import fred3
from pafit import scalars

pd.set_option("display.width", 160)
VARS = ["gdp_growth", "inflation", "fedfunds"]
f3 = fred3()
data = pd.DataFrame({"q": f3.q, "gdp_growth": 400 * np.log(f3.GDPC1).diff(),
                     "inflation": 400 * np.log(f3.GDPDEF).diff(), "fedfunds": f3.FEDFUNDS}).dropna()
data = data[(data.q >= 40) & (data.q <= 191)].reset_index(drop=True)
Y = data[VARS].to_numpy()
T, K = Y.shape
p, H, window = 4, 4, 60
start = window + p - 1          # last row of the first window (1985Q4)
n_fc = T - start - H
print(T, "quarters;", n_fc, "forecast origins")

# %% [markdown]
# ## The book's BVAR
#
# The same dummy observations as Chapter 5 except that the AR(1) scales use
# `ddof=1` and the constant's dummy is $10^{-4}$ (a diffuse prior); the
# forecast variance uses $\hat\Sigma_u$ of the BVAR residuals on the actual
# data, divisor $T-p-Kp-1$.

# %%
def lagmat(Y, p):
    T_ = len(Y)
    return np.column_stack([np.ones(T_ - p)] + [Y[p - l:T_ - l] for l in range(1, p + 1)])


def bvar_book(Y, p, lambda1=0.2, lambda3=1.0):
    T_, K_ = Y.shape
    sig = np.array([np.std(Y[1:, i] - lagmat(Y[:, [i]], 1) @ np.linalg.lstsq(lagmat(Y[:, [i]], 1), Y[1:, i],
                                                                               rcond=None)[0], ddof=1)
                    for i in range(K_)])
    Yd, Xd = np.zeros((K_ * p + K_ + 1, K_)), np.zeros((K_ * p + K_ + 1, 1 + K_ * p))
    row = 0
    for l in range(1, p + 1):
        for i in range(K_):
            Yd[row, i] = Xd[row, 1 + (l - 1) * K_ + i] = sig[i] / (lambda1 * l ** lambda3)
            row += 1
    for i in range(K_):
        Yd[row, i] = sig[i] / lambda1
        for l in range(1, p + 1):
            Xd[row, 1 + (l - 1) * K_ + i] = sig[i] / lambda1
        row += 1
    Xd[row, 0] = 1e-4
    X = lagmat(Y, p)
    B = np.linalg.lstsq(np.vstack([Xd, X]), np.vstack([Yd, Y[p:]]), rcond=None)[0]
    u = Y[p:] - X @ B
    return B, u.T @ u / (T_ - p - K_ * p - 1)


def forecast(Y, B, S, p, H):
    z = list(Y[-p:][::-1])
    mean = []
    for _ in range(H):
        y = B[0] + sum(B[1 + j * K:1 + (j + 1) * K].T @ z[j] for j in range(p))
        mean.append(y)
        z = [y] + z[:-1]
    Phi = [np.eye(K)]
    for i in range(1, H):
        Phi.append(sum(Phi[i - j - 1] @ B[1 + j * K:1 + (j + 1) * K].T for j in range(min(i, p))))
    var = np.array([sum(np.diag(Phi[j] @ S @ Phi[j].T) for j in range(i + 1)) for i in range(H)])
    return np.array(mean), np.sqrt(var)


# %% [markdown]
# ## Recursive forecasts
#
# ```stata
# forvalues t = 64/... {
#     var gdp_growth inflation fedfunds in 1/`t', lags(1/4) dfk
#     fcast compute f_, step(4)
# }
# ```

# %%
fc = {m: np.zeros((H, n_fc, K)) for m in ("RW", "VAR", "BVAR")}
sd = {m: np.zeros((H, n_fc, K)) for m in ("RW", "VAR", "BVAR")}
act = np.zeros((H, n_fc, K))
for t in range(n_fc):
    end = start + t
    Ye = Y[:end + 1]
    s_rw = np.std(np.diff(Ye, axis=0), axis=0, ddof=1)
    v = sp.var(data.iloc[:end + 1], VARS, lags=p)
    f = v.forecast(H, sigma_df="unbiased")
    mb, sb = forecast(Ye, *bvar_book(Ye, p), p, H)
    for h in range(H):
        fc["RW"][h, t], sd["RW"][h, t] = Ye[-1], s_rw * np.sqrt(h + 1)
        fc["VAR"][h, t] = [f[e].iloc[h] for e in VARS]
        sd["VAR"][h, t] = [f[f"{e}_se"].iloc[h] for e in VARS]
        fc["BVAR"][h, t], sd["BVAR"][h, t] = mb[h], sb[h]
        act[h, t] = Y[end + h + 1]
err = {m: act - fc[m] for m in fc}

# %% [markdown]
# ## Table 7.4 — point-forecast accuracy

# %%
for i, e in enumerate(VARS):
    out = {}
    for h in range(H):
        a = sp.forecast_accuracy(act[h, :, i], {m: fc[m][h, :, i] for m in fc})
        for m in fc:
            out[f"rmse_{m}_h{h + 1}"] = a.loc[m, "RMSE"]
            out[f"mae_{m}_h{h + 1}"] = a.loc[m, "MAE"]
    globals()[f"ex7_1_accuracy_{e}"] = scalars(**out)
print(pd.DataFrame({m: [np.sqrt(np.mean(err[m][h, :, i] ** 2)) for h in (0, 3) for i in range(K)] for m in fc},
                   index=[f"{e} h={h + 1}" for h in (0, 3) for e in VARS]).round(3))

# %% [markdown]
# ## Table 7.5 — Diebold–Mariano tests (squared-error loss)

# %%
PAIRS = [("VAR", "RW"), ("BVAR", "RW"), ("BVAR", "VAR")]


def dm_book(e1, e2, h):
    d = e1 ** 2 - e2 ** 2
    n, db = len(d), d.mean()
    g = np.var(d, ddof=1) + sum(2 * (1 - k / h) * np.mean((d[k:] - db) * (d[:-k] - db)) for k in range(1, h))
    return db / np.sqrt(g / n)


for i, e in enumerate(VARS):
    out, book = {}, {}
    for h in range(H):
        for m1, m2 in PAIRS:
            r = sp.dm_test(err[m1][h, :, i], err[m2][h, :, i], h=h + 1, varestimator="bartlett", harvey=False)
            out[f"dm_{m1}_{m2}_h{h + 1}"] = r["statistic"]
            out[f"p_{m1}_{m2}_h{h + 1}"] = r["pvalue"]
            book[f"{m1} vs {m2} h={h + 1}"] = dm_book(err[m1][h, :, i], err[m2][h, :, i], h + 1)
    globals()[f"ex7_2_dm_{e}"] = scalars(**out)
    print(e, pd.DataFrame({"sp.dm_test": [out[f"dm_{a}_{b}_h{h}"] for h in (1, 4) for a, b in PAIRS],
                           "book": [book[f"{a} vs {b} h={h}"] for h in (1, 4) for a, b in PAIRS]},
                          index=[f"{a} vs {b} h={h}" for h in (1, 4) for a, b in PAIRS]).round(3), sep="\n")

# %% [markdown]
# ## Table 7.6 — density forecasts: log score and CRPS
#
# Gaussian predictive densities $N(\hat y_{t+h}, \hat\sigma_h^2)$.

# %%
def log_score(a, mu, s):
    z = (a - mu) / s
    return -0.5 * np.log(2 * np.pi) - np.log(s) - 0.5 * z ** 2


def crps(a, mu, s):
    z = (a - mu) / s
    return s * (z * (2 * norm.cdf(z) - 1) + 2 * norm.pdf(z) - 1 / np.sqrt(np.pi))


for i, e in enumerate(VARS):
    globals()[f"ex7_3_density_{e}"] = scalars(**{
        f"{k}_{m}_h{h + 1}": f(act[h, :, i], fc[m][h, :, i], sd[m][h, :, i]).mean()
        for h in range(H) for m in fc for k, f in (("ls", log_score), ("crps", crps))})
print(pd.DataFrame({m: [crps(act[h, :, i], fc[m][h, :, i], sd[m][h, :, i]).mean() for h in (0, 3) for i in range(K)]
                    for m in fc}, index=[f"{e} h={h + 1}" for h in (0, 3) for e in VARS]).round(3))

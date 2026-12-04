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
# # Chapter 8 — High dimensionality: a FAVAR in the manner of Bernanke, Boivin and Eliasz (2005)
#
# Paccagnini, *Macroeconometrics*, Chapter 8, the author's
# `empirical_example_high_dimensionality.py`: FRED-MD (vintage 2025-12),
# transformed to stationarity with its codes; five principal-component
# factors of the panel without the funds rate; a VAR(12) in industrial
# production, CPI and the funds rate against a FAVAR(12) in the five
# factors and the funds rate; responses to a 25 bp funds-rate shock in
# three samples; recursive one-month-ahead forecasts of the funds rate with
# Clark–West tests. Stata reference: [`stata/ch08.do`](stata/ch08.do).
#
# | Book | StatsPAI / numpy | Stata |
# |---|---|---|
# | `StandardScaler` + `PCA(5)` (sklearn) | numpy SVD of the standardised panel | `pca` of the same panel, scores in Mata |
# | OLS VAR(12), Cholesky IRF scaled to 0.25 on impact | `sp.var`, `sp.irf` | `var`, `irf create` |
# | FAVAR responses $\sigma_i \lambda_i' \partial F_{t+h}/\partial\varepsilon_t$ | the same mapping | Mata |
# | recursive forecasts, `clark_west_test` | `sp.var(...).forecast(1)`, the book's formula | `fcast compute`, Mata |
#
# **What is not reproduced.**
#
# * The 500-draw residual-bootstrap bands of the VAR responses (random).
# * The book's forecasts. `rolling_forecasts` puts only the latest
#   observation into the VAR's state vector and leaves lags 2–12 at zero,
#   so its "VAR(12)" forecasts use the first-lag coefficients alone. Here
#   the forecasts are the VAR's own (`sp.var(...).forecast(1)`); the RMSEs
#   and Clark–West statistics therefore differ from the book's.
# * The Giacomini–Rossi fluctuation test (no StatsPAI or Stata
#   counterpart; its critical values are hard-coded in the book).
#
# Factor signs are arbitrary (the book notes that its MATLAB, R and Python
# versions differ in them); the factors are compared through quantities
# that do not depend on the signs: the share of variance each explains and
# the responses mapped back to the observed series.
#
# Original code for this chapter: [`Chapter8/`](original/Chapter8/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from pa_data import md
from pafit import scalars

pd.set_option("display.width", 160)
raw, tcode = md()
X = raw.drop(columns=["date", "t"])


def transform(x, c):
    if c == 1: return x
    if c == 2: return x.diff()
    if c == 3: return x.diff().diff()
    if c == 4: return np.log(x.clip(lower=1e-6))
    if c == 5: return np.log(x.clip(lower=1e-6)).diff()
    if c == 6: return np.log(x.clip(lower=1e-6)).diff().diff()
    if c == 7: return (x / x.shift(1) - 1).diff()
    return x


tr = pd.DataFrame({v: transform(X[v], tcode[v]) for v in X.columns})
tr.insert(0, "t", raw.t)
VV = ["INDPRO", "CPIAUCSL", "FEDFUNDS"]
SAMPLES = {"pre": (24, 299), "gm": (300, 575), "full": (24, 575)}  # 1962m1-1984m12, 1985m1-2007m12


def sample(a, b, n_factors=5):
    s = tr[(tr.t >= a) & (tr.t <= b)]
    s = s.loc[:, s.isna().mean() < 0.10]
    panel = s.drop(columns=["t", "FEDFUNDS"]).dropna()
    Z = (panel - panel.mean()) / panel.std(ddof=0)
    _, sv, Vt = np.linalg.svd(Z.to_numpy(), full_matrices=False)
    F = Z.to_numpy() @ Vt[:n_factors].T
    out = pd.DataFrame(F, index=panel.index, columns=[f"f{i + 1}" for i in range(n_factors)])
    out = out.join(s[VV]).dropna()
    return out, Vt[:n_factors], panel.std(ddof=0), panel.columns, sv ** 2 / (sv ** 2).sum()


def scaled_irf(v, shock, H=48):
    r = sp.irf(v, H - 1, orthogonal=True)
    k = 0.25 / r["irf"][f"{shock} -> {shock}"][0]
    return {resp: np.asarray(r["irf"][f"{shock} -> {resp}"]) * k for resp in v.var_names}


res = {}
for tag, (a, b) in SAMPLES.items():
    d, L, sd, cols, evr = sample(a, b)
    globals()[f"ex8_1_{tag}_panel"] = scalars(T=len(d), N=len(cols), **{f"evr{i + 1}": evr[i] for i in range(5)})
    irf_v = scaled_irf(sp.var(d, VV, lags=12), "FEDFUNDS")
    fv = sp.var(d, ["f1", "f2", "f3", "f4", "f5", "FEDFUNDS"], lags=12)
    irf_f = scaled_irf(fv, "FEDFUNDS")
    Fr = np.column_stack([irf_f[f"f{i + 1}"] for i in range(5)])
    favar = {x: Fr @ L[:, list(cols).index(x)] * sd[x] for x in ["INDPRO", "CPIAUCSL"]}
    favar["FEDFUNDS"] = irf_f["FEDFUNDS"]
    for x in VV:
        globals()[f"ex8_2_{tag}_var_{x}"] = scalars(**{f"h{h}": irf_v[x][h] for h in range(48)})
        globals()[f"ex8_3_{tag}_favar_{x}"] = scalars(**{f"h{h}": favar[x][h] for h in range(48)})
    res[tag] = (d, irf_v, favar)
    print(f"{tag}: T = {len(d)}, N = {len(cols)}, first five factors explain {evr[:5].sum():.3f};",
          "CPI response > 0 in the first year:", int((irf_v['CPIAUCSL'][:12] > 0).sum()), "(VAR),",
          int((favar['CPIAUCSL'][:12] > 0).sum()), "(FAVAR)")

# %% [markdown]
# Responses (× 100) of industrial-production and CPI growth to the 25 bp
# shock, full sample.

# %%
_, iv, ifv = res["full"]
print(pd.DataFrame({"VAR IP": iv["INDPRO"], "FAVAR IP": ifv["INDPRO"], "VAR CPI": iv["CPIAUCSL"],
                    "FAVAR CPI": ifv["CPIAUCSL"]}).iloc[[0, 3, 6, 12, 24, 47]].mul(100).round(3))

# %% [markdown]
# ## Recursive one-month-ahead forecasts of the funds rate
#
# Full sample, first window 120 months, expanding; random walk, VAR(12)
# and FAVAR(12).
#
# ```stata
# forvalues t = 120/... {
#     var INDPRO CPIAUCSL FEDFUNDS in 1/`t', lags(1/12)
#     fcast compute v_, step(1)
#     ...
# }
# ```

# %%
d = res["full"][0].reset_index(drop=True)
T = len(d)
fc = {"RW": [], "VAR": [], "FAVAR": []}
actual = []
for t in range(120, T - 1):
    est = d.iloc[:t]
    actual.append(d.FEDFUNDS.iloc[t])
    fc["RW"].append(d.FEDFUNDS.iloc[t - 1])
    fc["VAR"].append(sp.var(est, VV, lags=12).forecast(1)["FEDFUNDS"].iloc[0])
    fc["FAVAR"].append(sp.var(est, ["f1", "f2", "f3", "f4", "f5", "FEDFUNDS"], lags=12).forecast(1)["FEDFUNDS"].iloc[0])
actual = np.array(actual)
fc = {k: np.array(v) for k, v in fc.items()}
acc = sp.forecast_accuracy(actual, fc)
print(acc[["RMSE", "MAE"]].round(4))


def clark_west(a, f_bench, f_model):
    c = (a - f_bench) ** 2 - ((a - f_model) ** 2 - (f_bench - f_model) ** 2)
    return c.mean() / (c.std(ddof=1) / np.sqrt(len(c)))


ex8_4_forecast = scalars(n=len(actual), **{f"{s}_{m}": acc.loc[m, s] for m in fc for s in ("RMSE", "MAE")},
                         cw_var_rw=clark_west(actual, fc["RW"], fc["VAR"]),
                         cw_favar_rw=clark_west(actual, fc["RW"], fc["FAVAR"]),
                         cw_favar_var=clark_west(actual, fc["VAR"], fc["FAVAR"]))
print(ex8_4_forecast)

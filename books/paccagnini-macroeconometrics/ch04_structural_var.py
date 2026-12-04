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
# # Chapter 4 — Structural VARs: Cholesky and proxy (external-instrument) identification
#
# Paccagnini, *Macroeconometrics*, Chapter 4 (Section 4.18), the author's
# `example1_Cholesky_VAR.py` and `example2_proxy_svar.py`, with StatsPAI.
# Stata reference: [`stata/ch04.do`](stata/ch04.do).
#
# | Book (numpy) | StatsPAI | Stata |
# |---|---|---|
# | OLS VAR(4), $\hat\Sigma_u = U'U/(T-p-Kp-1)$ | `sp.var(..., lags=4)` | `var ..., lags(1/4) dfk` |
# | Cholesky IRFs $\Phi_h P$ | `sp.irf(v, 20, sigma_df="unbiased")` | `irf create` (oirf) |
# | FEVD | `v.fevd(21)` | `irf table fevd` |
# | historical decomposition | `sp.svar(v, A=..., B=...).historical_decomposition()` | Mata (below) |
# | proxy SVAR, $b = \mathrm{Cov}(u, z)/\mathrm{Cov}(u_{ff}, z)$ | `sp.svar(v, proxy=z, proxy_target="fedfunds")` | `ivregress 2sls u_i (u_ff = z)` |
#
# The book's percentile bootstrap bands (300 and 500 residual-bootstrap
# draws, 2,000 wild-bootstrap draws for the proxy SVAR) are random and are
# not reproduced.
#
# Original code for this chapter: [`Chapter4/`](original/Chapter4/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from pa_data import qd, fred3, rr
from pafit import Fit, scalars, matrix_fit

pd.set_option("display.width", 160)
nan = np.nan

# %% [markdown]
# ## Example 1 — A recursive VAR with oil prices (`example1_Cholesky_VAR.py`)
#
# GDP growth, oil-price growth and GDP-deflator inflation (quarterly log
# differences × 100) and the funds rate, FRED-QD 2026-01, 1971Q1–2007Q4
# (148 quarters, 144 after the four lags); the monetary-policy shock is
# ordered last.
#
# ```stata
# var gdp_growth oil_growth inflation fedfunds, lags(1/4) dfk
# irf create chol, set(ch04_irf) step(21)
# ```

# %%
V1 = ["gdp_growth", "oil_growth", "inflation", "fedfunds"]
d = qd()
df = pd.DataFrame({"q": d.q, "gdp_growth": 100 * np.log(d.GDPC1).diff(),
                   "oil_growth": 100 * np.log(d.OILPRICEx).diff(),
                   "inflation": 100 * np.log(d.GDPCTPI).diff(), "fedfunds": d.FEDFUNDS})
df = df[(df.q >= 44) & (df.q <= 191)].dropna().reset_index(drop=True)  # 1971Q1-2007Q4
v = sp.var(df, V1, lags=4)
print(len(df), "quarters,", v.n_obs, "in the VAR")

H = 20
r = sp.irf(v, H, orthogonal=True, sigma_df="unbiased", ci="asymptotic")
for resp in V1:
    k = f"fedfunds -> {resp}"
    idx = [f"h{h}" for h in range(H + 1)]
    globals()[f"ex4_1_irf_mp_{resp}"] = Fit(pd.Series(r["irf"][k], index=idx), pd.Series(r["se"][k], index=idx),
                                            nobs=int(v.n_obs))
P = np.array([[r["irf"][f"{s} -> {e}"][0] for s in V1] for e in V1])
ex4_1_chol = matrix_fit(np.tril(P)[np.tril_indices(4)][None, :], "p")
print(pd.DataFrame(P, index=V1, columns=V1).round(4))

# %% [markdown]
# The book's FEVD at horizon $h = 0, \dots, 20$ is Stata's step $h+1$.

# %%
f = v.fevd(H + 1)
steps = [1, 4, 8, 12, 21]
f = f[f.period.isin(steps)].sort_values(["shock", "response", "period"])
ex4_2_fevd = scalars(**{f"{x.shock}_{x.response}_{x.period}": x.fevd for x in f.itertuples()})
print(f[f.shock == "fedfunds"].pivot(index="period", columns="response", values="fevd").round(3))

# %% [markdown]
# **Historical decomposition.** Each variable, demeaned by the VAR, is the
# sum of the four shocks' accumulated contributions
# $\sum_{s \le t} \Phi_{t-s} P e_j \varepsilon_{j,s}$. The decomposition does
# not depend on the scale of $\hat\Sigma_u$, so the ML Cholesky of
# `sp.svar` gives the book's numbers. Reported: the contributions at four
# dates.

# %%
A = np.array([[1, 0, 0, 0], [nan, 1, 0, 0], [nan, nan, 1, 0], [nan, nan, nan, 1]])
sv = sp.svar(v, A=A, B=np.diag([nan] * 4))
hd = sv.historical_decomposition()
T_HD = [24, 64, 104, 147]  # rows of df: 1977Q1, 1987Q1, 1997Q1, 2007Q4
for e in V1:
    h_ = hd[(hd.variable == e) & hd.period.isin(T_HD)].sort_values("period")
    globals()[f"ex4_3_hd_{e}"] = scalars(**{f"s{j}_t{t}": h_.loc[h_.period == t, f"shock{j}"].item()
                                            for j in range(1, 5) for t in T_HD})
mp = hd[hd.variable == "fedfunds"].set_index("period")
print(mp[["actual", "baseline", "shock1", "shock2", "shock3", "shock4"]].loc[T_HD].round(3))

# %% [markdown]
# ## Example 2 — Proxy SVAR with the Romer–Romer shocks (`example2_proxy_svar.py`)
#
# GDP growth and GDP-deflator inflation (annualised), the funds rate
# (quarterly average), 1970Q1–2007Q4, VAR(4); the Romer and Romer (2004)
# shocks as updated by Wieland and Yang (2020) are the instrument for the
# monetary-policy shock. The impact vector, normalised so that the funds
# rate rises by one point, is $b_i = \mathrm{Cov}(u_i, z)/\mathrm{Cov}(u_{ff}, z)$,
# the IV coefficient of $u_i$ on $u_{ff}$ with $z$ as instrument.
#
# ```stata
# var gdp_growth inflation fedfunds, lags(1/4) dfk
# predict u1, residuals equation(gdp_growth) ...
# regress u3 rr_shock                 // first stage
# ivregress 2sls u1 (u3 = rr_shock)   // b_1, and likewise b_2
# ```

# %%
V2 = ["gdp_growth", "inflation", "fedfunds"]
f3 = fred3()
rr_ = rr()
data = pd.DataFrame({"q": f3.q, "gdp_growth": 400 * np.log(f3.GDPC1).diff(),
                     "inflation": 400 * np.log(f3.GDPDEF).diff(), "fedfunds": f3.FEDFUNDS})
data = data.merge(rr_[["q", "resid_romer"]].rename(columns={"resid_romer": "rr_shock"}), on="q")
data = data.dropna()
data = data[(data.q >= 40) & (data.q <= 191)].reset_index(drop=True)
v2 = sp.var(data, V2, lags=4)
print(len(data), "quarters,", v2.n_obs, "in the VAR")

u = pd.DataFrame(np.asarray(v2.residuals() if callable(v2.residuals) else v2.residuals), columns=V2)
u["z"] = data.rr_shock.to_numpy()[4:]
fs = sp.regress("fedfunds ~ z", data=u)
ex4_4_first_stage = scalars(F=fs.diagnostics["F-statistic"], r2=fs.diagnostics["R-squared"], n=int(fs.nobs))
pv = sp.svar(v2, proxy=data.rr_shock.to_numpy(), proxy_target="fedfunds", proxy_scale="unit")
b = np.asarray(pv.impact)[:, 0] if np.ndim(pv.impact) == 2 else np.asarray(pv.impact)
ex4_5_proxy_b = scalars(**{e: b[i] for i, e in enumerate(V2)})
print(fs.diagnostics["F-statistic"], b)

# %% [markdown]
# Responses to the identified monetary-policy shock, $\Phi_h b$, for
# $h = 0, \dots, 40$, next to the Cholesky responses to the third shock.

# %%
H2 = 40
pirf = pv.irf(H2)
for e in V2:
    x = pirf[pirf.response == e].sort_values("period")
    globals()[f"ex4_6_proxy_irf_{e}"] = scalars(**{f"h{int(t)}": val for t, val in zip(x.period, x.irf)})
rc = sp.irf(v2, H2, orthogonal=True, sigma_df="unbiased")
for e in V2:
    globals()[f"ex4_6_chol_irf_{e}"] = scalars(**{f"h{h}": val for h, val in enumerate(rc["irf"][f"fedfunds -> {e}"])})
print(pd.DataFrame({"proxy GDP": ex4_6_proxy_irf_gdp_growth.params, "Cholesky GDP": ex4_6_chol_irf_gdp_growth.params,
                    "proxy inflation": ex4_6_proxy_irf_inflation.params,
                    "Cholesky inflation": ex4_6_chol_irf_inflation.params}).iloc[[0, 1, 4, 8, 12, 20, 40]].round(3))

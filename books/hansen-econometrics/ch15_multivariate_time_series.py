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
# # Chapter 15 — Multivariate Time Series: VARs and Structural VARs
#
# Hansen, *Econometrics*, Chapter 15, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch15.do`](stata/ch15.do) runs the author's `chapter15.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. Structural shocks
# are numbered by position: shock 1 belongs to the first variable.
#
# Left out: the graphs and the bootstrap bands of the impulse responses.
#
# Original code for this chapter: [`chapter15.do`](original/chapter15.do) and
# the figure programs [`figure15_*.R`](original/)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
import matplotlib.pyplot as plt
from hansen_data import read_data, f32
from hfit import Fit

# weak-instrument, collinearity and data-type notices repeat many times
warnings.filterwarnings("ignore")


def soc(table, name):
    for lag, row in table.iterrows():
        for c in ["FPE", "AIC", "HQIC", "SBIC"]:
            globals()[f"{name}_L{int(lag)}_{c}"] = float(row[c])


def varfit(v, names, lags, data_terms=None):
    """VAR coefficients in Stata's order (equation by equation, constant last)."""
    p, se = v.params, v.std_errors
    order = []
    for eq in names:
        for x in names:
            order += [f"{eq}:L{k}.{x}" for k in range(1, lags + 1)]
        order += [f"{eq}:_cons"]
    lab = [o.replace("_cons", "constant") for o in order]
    return Fit(pd.Series(p[order].to_numpy(), index=lab), pd.Series(se[order].to_numpy(), index=lab), nobs=v.n_obs)


def irf_values(v, impulse, response, steps, name, cumulative=False):
    r = sp.irf(v, periods=max(steps), impulse=impulse, response=response, cumulative=cumulative)
    path = r["irf"][f"{impulse} -> {response}"]
    for s in steps:
        globals()[f"{name}_s{s}"] = float(path[s])
    return path


# %% [markdown]
# ## A VAR(6) for GDP growth, inflation and the federal funds rate
#
# ```stata
# varsoc y1 y2 y3, maxlag(8)
# var y1 y2 y3, lag(1/6)
# irf create var1, step(20)          // orthogonalized responses to the funds rate
# ```

# %%
q = read_data("FRED-QD").sort_values("time").reset_index(drop=True)
q["gdp"] = f32(100 * np.log(q.gdpc1))
q["price"] = f32(100 * np.log(q.gdpctpi))
q["y1"] = f32(q.gdp.diff())
q["y2"] = f32(q.price.diff())
q["y3"] = q.fedfunds
d = q.dropna(subset=["y1", "y2", "y3"])
names = ["y1", "y2", "y3"]
soc(sp.varsoc(d, names, maxlag=8), "sec15_13_soc1")
v1 = sp.var(d, names, lags=6)
sec15_13_var1 = varfit(v1, names, 6)
p = irf_values(v1, "y3", "y1", [1, 2, 4, 8, 12, 20], "sec15_13_oirf_y3_y1")
irf_values(v1, "y3", "y1", [1, 2, 4, 8, 12, 20], "sec15_13_coirf_y3_y1", cumulative=True)
fig, ax = plt.subplots(figsize=(7, 3.5))
ax.plot(p)
ax.axhline(0, ls="--", c="grey")
ax.set(title="Response of GDP growth to a funds-rate shock", xlabel="quarters")
plt.show()

# %% [markdown]
# ## Kilian (2009): supply, demand and the price of oil

# %%
k = read_data("Kilian2009").reset_index(drop=True)
k["supply"] = f32(-k.oil)
names = ["supply", "output", "price"]
soc(sp.varsoc(k, names, maxlag=24), "sec15_13_soc2")
v2 = sp.var(k, names, lags=4)
sec15_13_var2 = varfit(v2, names, 4)
irf_values(v2, "supply", "price", [0, 1, 3, 6, 12, 24], "sec15_22_oirf_supply_price")
irf_values(v2, "output", "price", [0, 1, 3, 6, 12, 24], "sec15_22_oirf_output_price")

# %% [markdown]
# ## Blanchard and Perotti (2002): fiscal shocks from short-run restrictions
#
# ```stata
# svar gov tax gdp, lags(1/5) aeq(A) beq(B) exog(time time2)
# ```

# %%
f = read_data("FRED-QD").sort_values("time").reset_index(drop=True)
f["gdp"] = f32(100 * np.log(f.gdpc1))
f["gov"] = f32(100 * np.log(f.gcec1))
f["tax"] = f32(100 * np.log(f.fgrecptx))
f["time2"] = f32(f.time ** 2)
soc(sp.varsoc(f, ["gdp", "tax", "gov"], maxlag=8, exog=["time", "time2"]), "sec15_13_soc3")
v3 = sp.var(f, ["gov", "tax", "gdp"], lags=5, exog=["time", "time2"])
nan = np.nan
A = np.array([[1, 0, 0], [0, 1, -2.08], [nan, nan, 1]])
B = np.array([[nan, 0, 0], [nan, nan, 0], [0, 0, nan]])
s3 = sp.svar(v3, A=A, B=B)
print(s3.summary())
Ah, Bh = np.asarray(s3.A), np.asarray(s3.B)
sec15_24_svar_A31, sec15_24_svar_A32 = float(Ah[2, 0]), float(Ah[2, 1])
sec15_24_svar_B11, sec15_24_svar_B21 = abs(float(Bh[0, 0])), abs(float(Bh[1, 0]))
sec15_24_svar_B22, sec15_24_svar_B33 = abs(float(Bh[1, 1])), abs(float(Bh[2, 2]))


def sirf_values(s, shock, response, steps, name, kind="irf"):
    t = getattr(s, kind)
    t = t(periods=max(steps)) if callable(t) else t
    sel = t[(t["shock"] == f"shock{shock}") & (t["response"] == response)].set_index("period")
    for st in steps:
        globals()[f"{name}_s{st}"] = float(sel[kind].loc[st])


sirf_values(s3, 1, "gdp", [0, 1, 2, 4, 8, 16], "sec15_24_sirf_gov_gdp")
sirf_values(s3, 2, "gdp", [0, 1, 2, 4, 8, 16], "sec15_24_sirf_tax_gdp")

# %% [markdown]
# ## Blanchard and Quah (1989): long-run restrictions
#
# The second shock has no long-run effect on output.
# ```stata
# var dgdp ur, lags(1/4)
# svar dgdp ur, lags(1/4) lreq(C) exog(time)
# ```

# %%
b = read_data("FRED-QD").sort_values("time").reset_index(drop=True)
b["gdp"] = f32(100 * np.log(b.gdpc1))
b["dgdp"] = f32(b.gdp.diff())
b["ur"] = f32(-b.unrate)
bd = b.dropna(subset=["dgdp", "ur"])
soc(sp.varsoc(bd, ["dgdp", "ur"], maxlag=12, exog=["time"]), "sec15_13_soc4")
v4 = sp.var(bd, ["dgdp", "ur"], lags=4)
S = np.asarray(v4.sigma_u)
T = v4.n_obs
# e(Sigma) after var divides by T; sigma_u may use T - k
resid = np.asarray(v4.residuals)
Sml = resid.T @ resid / T
sec15_25_bq_sigma11, sec15_25_bq_sigma21, sec15_25_bq_sigma22 = float(Sml[0, 0]), float(Sml[1, 0]), float(Sml[1, 1])

e = b.copy()
e["d_dgdp"] = e.dgdp.diff()
e["d_ur"] = e.ur.diff()
e["L_dgdp"] = e.dgdp.shift()
e["L_ur"] = e.ur.shift()
for k_ in (1, 2, 3):
    e[f"L{k_}D_dgdp"] = e.d_dgdp.shift(k_)
    e[f"L{k_}D_ur"] = e.d_ur.shift(k_)
rhs = "L_dgdp + L_ur + L1D_dgdp + L2D_dgdp + L3D_dgdp + L1D_ur + L2D_ur + L3D_ur"
sec15_25_bq_ec1 = sp.regress(f"d_dgdp ~ {rhs}", data=e)
sec15_25_bq_ec2 = sp.regress(f"d_ur ~ {rhs}", data=e)

v5 = sp.var(bd, ["dgdp", "ur"], lags=4, exog=["time"])
s5 = sp.svar(v5, long_run=[[nan, 0], [nan, nan]])
print(s5.summary())
sirf_values(s5, 1, "ur", [0, 1, 2, 4, 8, 12, 24], "sec15_25_sirf_dgdp_ur")
sirf_values(s5, 2, "ur", [0, 1, 2, 4, 8, 12, 24], "sec15_25_sirf_ur_ur")
sirf_values(s5, 1, "dgdp", [1, 2, 4, 8, 12, 24], "sec15_25_sfevd_dgdp_dgdp", kind="fevd")
sirf_values(s5, 1, "ur", [1, 2, 4, 8, 12, 24], "sec15_25_sfevd_dgdp_ur", kind="fevd")

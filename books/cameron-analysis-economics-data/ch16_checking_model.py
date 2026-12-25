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
# # Chapter 16 — Checking the model and data
#
# Cameron, *Analysis of Economics Data* (2022), Chapter 16, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
# multicollinearity, simulated data with autocorrelated errors and a lagged
# dependent variable, and the democracy-and-growth example with residual
# diagnostics and influential observations (DFITS, DFBETA). The Stata
# reference run is [`stata/ch16.do`](stata/ch16.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `regress y x, vce(robust)` | `sp.regress("y ~ x", data=d, robust="hc1")` |
# | `corrgram e, lags(10)` | `sp.corrgram(d, "e", lags=10)` |
# | `newey y l.y x, lag(10)` | `sp.regress("y ~ ylag + x", data=d, robust="newey", hac_lags=10)` |
# | `predict dfits, dfits`; `predict dfb, dfbeta(growth)` | `sp.influence_measures(m)["dfits"]`, `["dfbeta_growth"]` |
#
# **Simulation.** The book draws 1,000 observations with
# `set seed 10101` in Stata. Here the draws (e, u₁, x) are made once in
# Python (`numpy.random.default_rng(10101)`), written to the data cache and
# read by Stata, so the simulated numbers are not the book's; the AR(1)
# recursions are the book's.
#
# The democracy numbers are the book's (Table 16.2: growth 0.0468 with
# robust standard error 0.0145 in the bivariate regression).
#
# **Not covered.** The diagnostic plots (`rvpplot`, `cprplot`, `avplot`);
# the values behind them (residuals, partial residuals, the added-variable
# regression) are compared.
#
# Original code for this chapter: [`aed_ch16.do`](original/stata/aed_ch16.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from aed_data import CACHE, read
from aedfit import cg, detail, fitstats, scalars, summ, test_dict

csv = CACHE / "csv"
csv.mkdir(parents=True, exist_ok=True)

# %% [markdown]
# ## 16.1–16.2 Multicollinearity: age, education and their interaction

# %%
d = read("earnings_complete")
sec16_1_base = sp.regress("earnings ~ age + education", data=d, robust="hc1")
sec16_1_inter = sp.regress("earnings ~ age + education + agebyeduc", data=d, robust="hc1")
sec16_1_test_age = test_dict(sp.test(sec16_1_inter, ["age = 0", "agebyeduc = 0"]))
sec16_1_test_educ = test_dict(sp.test(sec16_1_inter, ["education = 0", "agebyeduc = 0"]))
c = d[["agebyeduc", "age", "education"]].corr()
sec16_1_corr = scalars(r21=c.iloc[1, 0], r31=c.iloc[2, 0], r32=c.iloc[2, 1])
sec16_1_aux = sp.regress("agebyeduc ~ age + education", data=d)
sec16_1_aux_fit = fitstats(sec16_1_aux)

# %% [markdown]
# ## 16.5 Simulated time series: autocorrelated errors and a lagged dependent variable
#
# u_t = 0.8 u_{t−1} + e_t; y1 = 1 + 2x + u;
# y2_t = 1 + 0.6 y2_{t−1} + 2x_t + e_t; y3_t = 1 + 0.6 y3_{t−1} + 2x_t + u_t.

# %%
rng = np.random.default_rng(10101)
n = 1000
draws = pd.DataFrame({"t": np.arange(1, n + 1), "e": rng.normal(size=n), "u0": rng.normal(size=n),
                      "x": rng.normal(size=n)})
draws.to_csv(csv / "ch16_draws.csv", index=False, float_format="%.17g")
sim = draws.copy()
u = sim["u0"].to_numpy().copy()
e, x = sim["e"].to_numpy(), sim["x"].to_numpy()
for t in range(1, n):
    u[t] = 0.8 * u[t - 1] + e[t]
y2, y3 = np.zeros(n), np.zeros(n)
for t in range(1, n):
    y2[t] = 1 + 0.6 * y2[t - 1] + 2 * x[t] + e[t]
    y3[t] = 1 + 0.6 * y3[t - 1] + 2 * x[t] + u[t]
sim["u"], sim["y1"], sim["y2"], sim["y3"] = u, 1 + 2 * x + u, y2, y3
sim["y2lag"], sim["y3lag"] = sim["y2"].shift(1), sim["y3"].shift(1)
sec16_5_summ = summ(sim, ["t", "e", "u", "x", "y1", "y2", "y3"])
for v in ("e", "u", "y1", "y3"):
    globals()[f"sec16_5_corrgram_{v}"] = cg(sp.corrgram(sim, v, lags=10))

# %%
sec16_5_y1_rob = sp.regress("y1 ~ x", data=sim, robust="hc1")
sim["u1hat"] = np.asarray(sec16_5_y1_rob.residuals(), float)
sec16_5_corrgram_u1hat = cg(sp.corrgram(sim, "u1hat", lags=10))
sec16_5_y1_hac = sp.regress("y1 ~ x", data=sim, robust="newey", hac_lags=10)

s2 = sim.dropna(subset=["y2lag"]).reset_index(drop=True)
sec16_5_y2_rob = sp.regress("y2 ~ y2lag + x", data=s2, robust="hc1")
s2["u2hat"] = np.asarray(sec16_5_y2_rob.residuals(), float)
sec16_5_corrgram_u2hat = cg(sp.corrgram(s2, "u2hat", lags=10))
sec16_5_y2_hac = sp.regress("y2 ~ y2lag + x", data=s2, robust="newey", hac_lags=10)

s3 = sim.dropna(subset=["y3lag"]).reset_index(drop=True)
sec16_5_y3_rob = sp.regress("y3 ~ y3lag + x", data=s3, robust="hc1")
s3["u3hat"] = np.asarray(sec16_5_y3_rob.residuals(), float)
sec16_5_corrgram_u3hat = cg(sp.corrgram(s3, "u3hat", lags=10))
sec16_5_y3_hac = sp.regress("y3 ~ y3lag + x", data=s3, robust="newey", hac_lags=10)
print(sp.regtable(sec16_5_y1_rob, sec16_5_y1_hac, sec16_5_y2_rob, sec16_5_y2_hac, sec16_5_y3_rob, sec16_5_y3_hac))

# %% [markdown]
# ## 16.7 Democracy and growth (Tables 16.1 and 16.2)

# %%
dem = read("democracy")
V = ["democracy", "growth", "constraint", "indcent", "catholic", "muslim", "protestant", "other"]
sec16_7_summ = summ(dem, V)
c = dem[V].corr()
sec16_7_corr = scalars(**{f"r{i + 1}_{j + 1}": c.iloc[i, j] for i in range(len(V)) for j in range(i)})
X = "growth + constraint + indcent + catholic + muslim + protestant"
sec16_7_biv = sp.regress("democracy ~ growth", data=dem)
sec16_7_biv_rob = sp.regress("democracy ~ growth", data=dem, robust="hc1")
sec16_7_mult = sp.regress("democracy ~ " + X, data=dem)
sec16_7_mult_rob = sp.regress("democracy ~ " + X, data=dem, robust="hc1")
print(sp.regtable(sec16_7_biv, sec16_7_biv_rob, sec16_7_mult, sec16_7_mult_rob))

# %% [markdown]
# ## 16.8 Diagnostics
#
# Fitted values and residuals, the partial residual b_growth·growth + û
# (component-plus-residual plot), and the added-variable regression of the
# democracy residual on the growth residual (Frisch–Waugh–Lovell).

# %%
m = sec16_7_mult
dem["yhat"] = np.asarray(m.predict(dem), float)
dem["uhat"] = np.asarray(m.residuals(), float)
dem["prgrowth"] = m.params["growth"] * dem["growth"] + dem["uhat"]
sec16_8_pred = summ(dem, ["yhat", "prgrowth"])
sec16_8_uhat = scalars(sd=dem["uhat"].std(), min=dem["uhat"].min(), max=dem["uhat"].max())
r1 = sp.regress("democracy ~ constraint + indcent + catholic + muslim + protestant", data=dem)
r2 = sp.regress("growth ~ constraint + indcent + catholic + muslim + protestant", data=dem)
dem["uhat1democ"] = np.asarray(r1.residuals(), float)
dem["uhat1growth"] = np.asarray(r2.residuals(), float)
sec16_8_av = sp.regress("uhat1democ ~ uhat1growth", data=dem)

# %% [markdown]
# Influential observations: DFITS with threshold 2√(k/n) and DFBETA for
# growth with threshold 2/√n, and the robust regressions without the
# flagged countries.

# %%
im = sp.influence_measures(m)
dem["dfits"] = im["dfits"].to_numpy()
sec16_8_dfits = scalars(**detail(dem, "dfits"))
k, n_obs = len(m.params), m.nobs
thr = 2 * np.sqrt(k / n_obs)
large = dem["dfits"].abs() > thr
sec16_8_dfits_large = scalars(threshold=thr, count=large.sum(), mean=dem.loc[large, "dfits"].mean())
print(dem.loc[large, ["country", "dfits", "democracy", "growth"]])
sec16_8_all = sec16_7_mult_rob
sec16_8_some = sp.regress("democracy ~ " + X, data=dem[dem["dfits"].abs() < thr], robust="hc1")

dem["dfbgrowth"] = im["dfbeta_growth"].to_numpy()
sec16_8_dfbeta = scalars(**detail(dem, "dfbgrowth"))
thr_b = 2 * np.sqrt(1 / n_obs)
large_b = dem["dfbgrowth"].abs() > thr_b
sec16_8_dfbeta_large = scalars(threshold=thr_b, count=large_b.sum())
print(dem.loc[large_b, ["country", "dfbgrowth", "democracy", "growth"]])
sec16_8_some_dfbeta = sp.regress("democracy ~ " + X, data=dem[dem["dfbgrowth"].abs() < thr_b], robust="hc1")
for k_ in ("all", "some", "some_dfbeta"):
    globals()[f"sec16_8_{k_}_fit"] = fitstats(globals()[f"sec16_8_{k_}"])

# %%
PARITY_ZERO = {"sec16_8_av": {"_cons": "se"}}
PARITY_NOTES = {
    "sec16_8_av": "the constant of a regression of residuals on residuals is zero by construction "
                  "(2.1e-16 in StatsPAI, -5.7e-17 in Stata): its difference is divided by its standard error",
}

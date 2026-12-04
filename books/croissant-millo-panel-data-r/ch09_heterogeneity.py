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
# # Chapter 9 — Panel time series: heterogeneity, cross-sectional dependence, unit roots
#
# Croissant and Millo, *Panel Data Econometrics with R*, Chapter 9, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch09.do`](stata/ch09.do). Code from `?Dialysis`,
# `?HousePricesUS` and `?RDSpillovers`.
#
# | R (`plm`) | StatsPAI / this book's helpers | Stata |
# |---|---|---|
# | `pvcm(model = "random")` (Swamy) | `cmfit.swamy` (one `sp.regress` per unit) | `xtrc` |
# | `pvcm(model = "within")`, `pmg(model = "mg")` | `cmfit.unit_ols` + `cmfit.mean_group` | `regress` by unit, `xtmg` |
# | `pooltest` | sums of `sp.regress` / `sp.panel` residuals | the same, by hand |
# | `pmg(model = "cmg")`, `pcce(model = "mg"/"p")` | `cmfit.cce` | `xtmg, cce`, `xtdcce2` |
# | `purtest(test = "levinlin"/"madwu"/"ips")` | `sp.panel_unitroot(test = "llc"/"fisher"/"ips")` | `xtunitroot llc/fisher/ips` |
# | `pcdtest` | `cmfit.cd_stats` | `pcd` (this book's ado) |
#
# StatsPAI has no Swamy, mean-group or CCE estimator (they are in the
# problem file); the helpers build them from `sp.regress` fits, and Stata's
# own commands check them.
#
# Original code for this chapter: [`Ch9.R`](original/Codes/Ch9.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cm_data import read_data, sim
from cmfit import Fit, cce, cd_stats, cips, mean_group, scalars, swamy, unit_ols

# %% [markdown]
# ## Example 9-1 — Diffusion of dialysis technology: random coefficients
#
# Logit of the share of hospitals with the technology, on a trend and the
# trend interacted with certificate-of-need regulation, with coefficients
# that vary across the 50 states (Swamy). In 21 states regulation does not
# change, so `trreg` cannot be estimated there: `plm` gives it no weight in
# those states, as `swamy` does; Stata's `xtrc` refuses such panels, and the
# Stata side is this book's `swamy.ado`.

# %%
dia = read_data("Dialysis")
dia["ly"] = np.log(dia.diffusion / (1 - dia.diffusion))
dia["trreg"] = dia.trend * dia.regulation
ex9_1_swamy, delta = swamy(dia, "ly ~ trend + trreg", "state")
ex9_1_delta_sd = scalars(**dict(zip(["sd_cons", "sd_trend", "sd_trreg"], np.sqrt(np.diag(delta)))))
print(pd.DataFrame({"coef": ex9_1_swamy.params, "se": ex9_1_swamy.std_errors,
                    "stdev": np.sqrt(np.diag(delta))}))

# %% [markdown]
# ## Example 9-2 — House prices and income: Swamy and mean group
#
# `plm` estimates Swamy's Delta as the covariance of the state coefficients
# minus the average of their OLS covariances; Stata's `xtrc` uses the first
# term alone, so it is compared with `swamy(first_term=True)`, and the
# book's estimate with this book's `swamy.ado`.

# %%
hp = read_data("HousePricesUS")
hp["lp"], hp["li"] = np.log(hp.price), np.log(hp.income)
ex9_2_swamy, _ = swamy(hp, "lp ~ li", "state")
# Stata's xtrc does not subtract the average OLS covariance from Delta:
ex9_2_xtrc, _ = swamy(hp, "lp ~ li", "state", first_term=True)
units = unit_ols(hp, "lp ~ li", "state")
ex9_2_mg = mean_group(units, len(hp))
print(pd.DataFrame({"Swamy": ex9_2_swamy.params, "MG": ex9_2_mg.params}))

# %% [markdown]
# ## Example 9-3 — R&D spillovers: static and dynamic mean group
#
# Production functions with a linear trend, unit by unit (119
# country-sectors); the dynamic model adds the lagged output, and the
# long-run elasticity of R&D is lnrd / (1 - lag), by the delta method with
# the mean-group covariance.

# %%
rds = read_data("RDSpillovers").sort_values(["id", "year"])
prev = rds.groupby("id").year.shift(1)
rds["lag_lny"] = rds.groupby("id").lny.shift(1).where(prev == rds.year - 1)
rds["trend"] = rds.groupby("id").cumcount() + 1.0
mg_rds = unit_ols(rds, "lny ~ lnl + lnk + lnrd + trend", "id")
ex9_3_mg = mean_group(mg_rds, len(rds))
dyn = rds.dropna(subset=["lag_lny"]).copy()
dyn["trend"] = dyn.groupby("id").cumcount() + 1.0
dmg_rds = unit_ols(dyn, "lny ~ lag_lny + lnl + lnk + lnrd + trend", "id")
ex9_3_dmg = mean_group(dmg_rds, len(dyn))
C = dmg_rds[["lag_lny", "lnrd"]].to_numpy(float)
V = np.cov(C.T) / len(C)
b, r = C.mean(0)[1], C.mean(0)[0]
g = np.array([b / (1 - r) ** 2, 1 / (1 - r)])
ex9_3_lr = Fit(pd.Series({"est": b / (1 - r)}), pd.Series({"est": float(np.sqrt(g @ V @ g))}))
print(pd.DataFrame({"static MG": ex9_3_mg.params, "dynamic MG": ex9_3_dmg.params}))

# %% [markdown]
# ## Example 9-4 — Unit-by-unit OLS and the poolability tests
#
# `pooltest` compares the residual sum of squares of the 49 state
# regressions with that of the pooled OLS and of the within model.

# %%
ssr_u, df_u = units._ssr.sum(), units._df.sum()
pool = sp.regress("lp ~ li", data=hp)
within = sp.panel(hp, "lp ~ li", entity="state", time="year", method="fe")
ssr_p = float(np.sum(np.asarray(pool.residuals(), float) ** 2))
ssr_w = float(np.sum(np.asarray(within.residuals(), float) ** 2))
df_p, df_w = len(hp) - 2, len(hp) - hp.state.nunique() - 1
ex9_4_pooltest = scalars(F=((ssr_p - ssr_u) / (df_p - df_u)) / (ssr_u / df_u), df1=df_p - df_u, df2=df_u)
ex9_4_pooltest_within = scalars(F=((ssr_w - ssr_u) / (df_w - df_u)) / (ssr_u / df_u), df1=df_w - df_u)
print(units[["Intercept", "li"]].describe())

# %% [markdown]
# ## Examples 9-5 and 9-6 — Common correlated effects
#
# CCE mean group (`pmg(model = "cmg")` and `pcce(model = "mg")` have the
# same slope) and pooled CCE.

# %%
ex9_5_ccemg = cce(hp, "lp", ["li"], "state", "year", model="mg")
ex9_6_ccep = cce(hp, "lp", ["li"], "state", "year", model="p")
print(pd.DataFrame({"CCEMG": ex9_5_ccemg.params, "CCEP": ex9_6_ccep.params}))

# %% [markdown]
# ## Example 9-7 — Pooled CCE of the R&D production function, spurious regressions
#
# The nonparametric standard errors are compared (the book adds Newey–West
# and White ones of `plm`'s `vcovNW`/`vcovHC`). The panel is unbalanced (11
# to 26 years): `plm` divides the cross-products by the number of
# observations and the dispersion term by the shortest T_i squared, which do
# not cancel; Stata's `xtdcce2` scales each unit by its own T_i.

# %%
ex9_7_ccep = cce(rds, "lny", ["lnl", "lnk", "lnrd"], "id", "year", model="p")
# the same estimates; every unit's moments scaled by its own T_i (xtdcce2):
ex9_7_ccep_unit = cce(rds, "lny", ["lnl", "lnk", "lnrd"], "id", "year", model="p", unit_t=True)
print(pd.DataFrame({"coef": ex9_7_ccep.params, "se": ex9_7_ccep.std_errors}))

# %% [markdown]
# Spurious regression: two independent AR(1) series with rho = 0.2 and
# rho = 1 (random walks), T = 40, 1000 replications: the 2.5 and 97.5
# percentiles of the t statistic of the slope and the share of |t| > 2.
# Then the Dickey–Fuller regression of a random walk (T = 100): the share of
# t < -1.64. The N(0, 1) innovations are drawn once in Python
# (`cm_data.sim_ch09_spurious`, seed 907) and read by Stata.

# %%
draws = sim("sim_ch09_spurious")


def ar(e, rho):
    out = e.copy()
    for t in range(1, out.shape[1]):
        out[:, t] += rho * out[:, t - 1]
    return out


def tstats(y, x):
    """OLS t statistic of the slope, row by row."""
    T = y.shape[1]
    xd = x - x.mean(1, keepdims=True)
    yd = y - y.mean(1, keepdims=True)
    b = (xd * yd).sum(1) / (xd ** 2).sum(1)
    e = yd - b[:, None] * xd
    return b / np.sqrt((e ** 2).sum(1) / (T - 2) / (xd ** 2).sum(1))


def mat(exp, col):
    d = draws[draws.exp == exp].sort_values(["rep", "t"])
    return d[col].to_numpy(float).reshape(d.rep.nunique(), -1)


res = {}
for exp, rho in (("r02", 0.2), ("r1", 1.0)):
    t = tstats(ar(mat(exp, "ey"), rho), ar(mat(exp, "ex"), rho))
    res[exp] = scalars(q025=np.quantile(t, 0.025), q975=np.quantile(t, 0.975), share_gt2=np.mean(np.abs(t) > 2))
ex9_7_spurious_r02, ex9_7_spurious_r1 = res["r02"], res["r1"]
y = ar(mat("df", "ey"), 1.0)
tdf = tstats(np.diff(y, axis=1), y[:, :-1])
ex9_7_df = scalars(share_lt164=np.mean(tdf < -1.64))
print(pd.DataFrame({"rho=0.2": res["r02"].params, "rho=1": res["r1"].params}))

# %% [markdown]
# ## Example 9-8 — Panel unit root tests of house prices
#
# Two lagged differences, individual intercepts and trends. Stata's and
# `plm`'s conventions differ for LLC and IPS (see `sp.panel_unitroot`);
# Stata's are compared, `plm`'s are printed for the book's numbers.

# %%
pur = {t: sp.panel_unitroot(hp, "lp", id="state", time="year", test=t, lags=2, trend="ct")
       for t in ("llc", "fisher", "ips")}
ex9_8_llc = scalars(stat=pur["llc"].statistic)
ex9_8_madwu = scalars(stat=pur["fisher"].statistic)
ex9_8_ips = scalars(stat=pur["ips"].statistic)
plm_conv = {t: sp.panel_unitroot(hp, "lp", id="state", time="year", test=t, lags=2, trend="ct",
                                 convention="plm").statistic for t in ("llc", "fisher", "ips")}
print(pd.DataFrame({"Stata convention": {t: r.statistic for t, r in pur.items()},
                    "plm convention": plm_conv}))

# %% [markdown]
# ## Example 9-9 — Cross-sectional dependence in the ADF regressions
#
# ADF(p) regressions with a trend, state by state, for log income and log
# price; the CD statistic and the average correlation of their residuals.

# %%
hp = hp.sort_values(["state", "year"])
for v in ("li", "lp"):
    hp["d" + v] = hp.groupby("state")[v].diff()
    hp["l" + v] = hp.groupby("state")[v].shift(1)
    for k in range(1, 5):
        hp[f"ld{v}{k}"] = hp.groupby("state")["d" + v].shift(k)
tab = {}
for v, name in (("li", "income"), ("lp", "price")):
    for p in range(1, 5):
        rhs = " + ".join([f"l{v}"] + [f"ld{v}{k}" for k in range(1, p + 1)])
        d = hp.dropna(subset=[f"d{v}", f"l{v}", f"ld{v}{p}"]).copy()
        d["trend"] = d.groupby("state").cumcount() + 1.0
        e = pd.Series(np.nan, index=d.index)
        for _, g in d.groupby("state"):
            f = sp.regress(f"d{v} ~ {rhs} + trend", data=g)
            e.loc[g.index] = np.asarray(f.residuals(), float)
        tab[(name, p)] = cd_stats(e, d.state, d.year)
        globals()[f"ex9_9_{name}_adf{p}"] = tab[(name, p)]
print(pd.DataFrame({k: f.params for k, f in tab.items()}).round(3))

# %% [markdown]
# Pesaran's CIPS test (two lags; StatsPAI has none, see the problem file):
# log price with a constant, its first difference without, and the residuals
# of the CCE mean-group and pooled models of Examples 9-5 and 9-6 without.
#
# In a balanced panel the pooled CCE residuals average to zero in every
# period (every state is projected off the same period means), so the four
# period-mean regressors of their CIPS regressions are rounding noise
# (about 1e-14). `sp.regress` and Stata's `regress` drop them and both give
# -2.862, the plain ADF; R's `lm` keeps them and the book prints -2.234, a
# number set by that noise.

# %%
ex9_9_cips_lp = cips(hp.lp, hp.state, hp.year, kind="drift")
dlp = hp.dropna(subset=["dlp"])
ex9_9_cips_dlp = cips(dlp.dlp, dlp.state, dlp.year, kind="none")
ex9_9_cips_ccemg = cips(ex9_5_ccemg.resid.loc[hp.index], hp.state, hp.year, kind="none")
ex9_9_cips_ccep = cips(ex9_6_ccep.resid.loc[hp.index], hp.state, hp.year, kind="none")
print(pd.Series({k: globals()[f"ex9_9_cips_{k}"].params["cips"] for k in ("lp", "dlp", "ccemg", "ccep")}))

# %%
PARITY_NOTES = {
    "ex9_7_ccep": "same coefficients; plm's pcce standard errors on an unbalanced panel scale "
    "sum X'MX by 1/N_obs and the dispersion by 1/min(T_i)^2 (lnl 0.08808), xtdcce2 scales each "
    "unit by its own T_i (0.04281); ex9_7_ccep_unit computes the latter and matches; not a "
    "StatsPAI problem (StatsPAI has no CCE estimator)",
}

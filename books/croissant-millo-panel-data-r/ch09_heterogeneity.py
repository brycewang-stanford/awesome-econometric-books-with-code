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
# | R (`plm`) | StatsPAI | Stata |
# |---|---|---|
# | `pvcm(model = "random")` (Swamy) | `sp.xtrc(delta="swamy" / "xtrc")` | `xtrc`, this book's `swamy.ado` |
# | `pvcm(model = "within")` | `sp.regress` by unit (`cmfit.unit_ols`) | `regress` by unit |
# | `pmg(model = "mg")` | `sp.xtmg(method="mg")` | `xtmg` |
# | `pooltest` | sums of `sp.regress` / `sp.panel` residuals | the same, by hand |
# | `pmg(model = "cmg")`, `pcce(model = "mg"/"p")` | `sp.xtmg(method="cce" / "cce_pooled")` | `xtmg, cce`, `xtdcce2` |
# | `purtest(test = "levinlin"/"madwu"/"ips")` | `sp.panel_unitroot(test = "llc"/"fisher"/"ips")` | `xtunitroot llc/fisher/ips` |
# | `pcdtest` | `sp.pcdtest` | `pcd` (this book's ado) |
# | `cipstest` | `sp.cips` | `pescadf`, by hand |
#
# Original code for this chapter: [`Ch9.R`](original/Codes/Ch9.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cm_data import read_data, sim
from cmfit import lc, scalars, subset, unit_ols


def cd_stats(data, variable=None, **kw):
    """pcdtest's CD statistic and the average correlation and absolute
    correlation, from sp.pcdtest."""
    r = {t: sp.pcdtest(data, variable, test=t, **kw).statistic for t in ("cd", "rho", "absrho")}
    return scalars(cd=r["cd"], mean_rho=r["rho"], mean_absrho=r["absrho"])

# %% [markdown]
# ## Example 9-1 — Diffusion of dialysis technology: random coefficients
#
# Logit of the share of hospitals with the technology, on a trend and the
# trend interacted with certificate-of-need regulation, with coefficients
# that vary across the 50 states (Swamy). In 21 states regulation does not
# change, so `trreg` cannot be estimated there: `plm` gives it no weight in
# those states, as `sp.xtrc` does; Stata's `xtrc` refuses such panels, and
# the Stata side is this book's `swamy.ado`. Here plm's Δ (the covariance
# of the state coefficients minus their average OLS covariance) is not
# positive semi-definite, so `delta="swamy"` falls back to the first term,
# as `plm` does.

# %%
dia = read_data("Dialysis")
dia["ly"] = np.log(dia.diffusion / (1 - dia.diffusion))
dia["trreg"] = dia.trend * dia.regulation
ex9_1_swamy = sp.xtrc(dia, "ly ~ trend + trreg", id="state", delta="swamy")
delta = ex9_1_swamy.model_info["delta"].to_numpy(float)
ex9_1_delta_sd = scalars(**dict(zip(["sd_cons", "sd_trend", "sd_trreg"], np.sqrt(np.diag(delta)))))
print(pd.DataFrame({"coef": ex9_1_swamy.params, "se": ex9_1_swamy.std_errors,
                    "stdev": np.sqrt(np.diag(delta))}))

# %% [markdown]
# ## Example 9-2 — House prices and income: Swamy and mean group
#
# `plm` estimates Swamy's Delta as the covariance of the state coefficients
# minus the average of their OLS covariances; Stata's `xtrc` uses the first
# term alone (`sp.xtrc`'s default, `delta="xtrc"`); the book's estimate
# (`delta="swamy"`) is checked with this book's `swamy.ado`.

# %%
hp = read_data("HousePricesUS")
hp["lp"], hp["li"] = np.log(hp.price), np.log(hp.income)
ex9_2_swamy = sp.xtrc(hp, "lp ~ li", id="state", delta="swamy")
ex9_2_xtrc = sp.xtrc(hp, "lp ~ li", id="state", delta="xtrc")
ex9_2_mg = sp.xtmg(hp, "lp ~ li", id="state", time="year", method="mg")
print(pd.DataFrame({"Swamy": ex9_2_swamy.params, "MG": ex9_2_mg.params}))

# %% [markdown]
# ## Example 9-3 — R&D spillovers: static and dynamic mean group
#
# Production functions with a linear trend, unit by unit (119
# country-sectors); the dynamic model adds the lagged output, and the
# long-run elasticity of R&D is lnrd / (1 - lag), by the delta method with
# the mean-group covariance (`sp.nlcom`). `trend=True` counts 1, 2, ... over
# each unit's own rows, as the book's `trend`.

# %%
rds = read_data("RDSpillovers").sort_values(["id", "year"])
prev = rds.groupby("id").year.shift(1)
rds["lag_lny"] = rds.groupby("id").lny.shift(1).where(prev == rds.year - 1)
rds["trend"] = rds.groupby("id").cumcount() + 1.0
ex9_3_mg = sp.xtmg(rds, "lny ~ lnl + lnk + lnrd", id="id", time="year", method="mg", trend=True)
dyn = rds.dropna(subset=["lag_lny"]).copy()
ex9_3_dmg = sp.xtmg(dyn, "lny ~ lag_lny + lnl + lnk + lnrd", id="id", time="year", method="mg", trend=True)
ex9_3_lr = lc(sp.nlcom(ex9_3_dmg, "lnrd / (1 - lag_lny)"))
print(pd.DataFrame({"static MG": ex9_3_mg.params, "dynamic MG": ex9_3_dmg.params}))

# %% [markdown]
# ## Example 9-4 — Unit-by-unit OLS and the poolability tests
#
# `pooltest` compares the residual sum of squares of the 49 state
# regressions with that of the pooled OLS and of the within model.

# %%
units = unit_ols(hp, "lp ~ li", "state")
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
# same slope) and pooled CCE. The CCE mean group also averages the
# coefficients of the period means; the slope is compared.

# %%
ccemg = sp.xtmg(hp, "lp ~ li", id="state", time="year", method="cce")
ex9_5_ccemg = subset(ccemg, ["li"])
ex9_6_ccep = sp.xtmg(hp, "lp ~ li", id="state", time="year", method="cce_pooled")
print(pd.DataFrame({"CCEMG": ex9_5_ccemg.params, "CCEP": ex9_6_ccep.params}))

# %% [markdown]
# ## Example 9-7 — Pooled CCE of the R&D production function, spurious regressions
#
# The nonparametric standard errors are compared (the book adds Newey–West
# and White ones of `plm`'s `vcovNW`/`vcovHC`). The panel is unbalanced (11
# to 26 years): `plm` divides the cross-products by the number of
# observations and the dispersion term by the shortest T_i squared, which do
# not cancel (`cce_scaling="plm"`); Stata's `xtdcce2` scales each unit by
# its own T_i (`cce_scaling="unit"`).

# %%
ex9_7_ccep = sp.xtmg(rds, "lny ~ lnl + lnk + lnrd", id="id", time="year", method="cce_pooled")
ex9_7_ccep_unit = sp.xtmg(rds, "lny ~ lnl + lnk + lnrd", id="id", time="year", method="cce_pooled",
                          cce_scaling="unit")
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
        tab[(name, p)] = cd_stats(d, id="state", time="year", formula=f"d{v} ~ {rhs} + trend")
        globals()[f"ex9_9_{name}_adf{p}"] = tab[(name, p)]
print(pd.DataFrame({k: f.params for k, f in tab.items()}).round(3))

# %% [markdown]
# Pesaran's CIPS test (`sp.cips`, two lags; the statistic only, `reps=0`
# skips the simulated p-value): log price with a constant, its first
# difference without, and the residuals of the CCE mean-group and pooled
# models of Examples 9-5 and 9-6 without.
#
# In a balanced panel the pooled CCE residuals average to zero in every
# period (every state is projected off the same period means), so the four
# period-mean regressors of their CIPS regressions are rounding noise
# (about 1e-14). Stata's `regress` drops them and gives -2.862, the plain
# ADF; `sp.cips` keeps them, as R's `lm` does, and the statistic is set by
# that noise (here -2.618, in the book -2.234).

# %%
def cips(data, variable, kind):
    return scalars(cips=sp.cips(data, variable, id="state", time="year", lags=2, type=kind, reps=0).statistic)


ex9_9_cips_lp = cips(hp, "lp", "drift")
dlp = hp.dropna(subset=["dlp"])
ex9_9_cips_dlp = cips(dlp, "dlp", "none")
ex9_9_cips_ccemg = cips(hp, ccemg.model_info["resid"].loc[hp.index], "none")
ex9_9_cips_ccep = cips(hp, ex9_6_ccep.model_info["resid"].loc[hp.index], "none")
print(pd.Series({k: globals()[f"ex9_9_cips_{k}"].params["cips"] for k in ("lp", "dlp", "ccemg", "ccep")}))

# %%
PARITY_NOTES = {
    "ex9_7_ccep": "same coefficients; sp.xtmg's default cce_scaling='plm' (plm's pcce) scales "
    "sum X'MX by 1/N_obs and the dispersion by 1/min(T_i)^2 on this unbalanced panel (se of lnl "
    "0.08808), xtdcce2 scales each unit by its own T_i (0.04281); ex9_7_ccep_unit "
    "(cce_scaling='unit') matches; a convention, not a StatsPAI problem",
    "ex9_9_cips_ccep": "the pooled CCE residuals average to zero in every period, so the four "
    "period-mean regressors of the CADF regressions are rounding noise (about 1e-14): Stata's "
    "regress drops them (-2.862), sp.cips keeps them, as R's lm, and gives a number set by the "
    "noise (-2.618; the book's R: -2.234)",
}

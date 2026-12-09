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
# # Chapter 9 — Models of nonstationary time series
#
# Becketti, *Introduction to Time Series Using Stata* (rev. ed., 2020),
# Chapter 9, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
# `coint-1.do` (unit-root tests), `coint-2.do` and `coint-3.do` (the
# construction-wage VECMs of DC, Maryland and Virginia) and `coint-4.do`
# (a spurious regression). Stata reference: [`stata/ch09.do`](stata/ch09.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `dfuller y, lags(4)` | `sp.unitroot(y, test="adf", trend="c", lags=4)` |
# | `dfuller y, lags(4) drift` | `sp.unitroot(y, test="adf", trend="drift", lags=4)` |
# | `dfgls y, maxlag(4) notrend` | `sp.unitroot(y, test="dfgls", trend="c", lags=k, max_lags=4, common_sample=True)` |
# | `pperron y` | `sp.unitroot(y, test="pp", trend="c")` |
# | `vecrank y1 y2 y3, lags(3) trend(rtrend) max` | `sp.johansen(d, [...], lags=2, trend="rt", test="trace"/"maxeig")` |
# | `vecrank ..., ic` | `sp.johansen(...).ic_table` |
# | `vec y1 y2 y3, rank(2) lags(3) trend(trend)` | `sp.vec(d, [...], lags=2, rank=2, trend="ct")` |
# | `vec ..., aconstraints() bconstraints()` | `sp.vec(..., alpha_constraints=[...], beta_constraints=[...])` |
# | `test [D_y1]_trend ... [D_y3]_cons` | Wald test from `.params` and `.vcov` |
# | `vecstable`, `veclmar`, `vecnorm` | `.stability()`, `.lm_test(2)`, `.normality_test()` |
# | `fcast compute O_, step(8)` | `.forecast(8)` |
#
# Stata counts the lags of a VECM in levels; StatsPAI counts the lagged
# differences, so Stata's `lags(p)` is `lags=p - 1`.
#
# **Not covered.** The standard errors of β in the VECM with restrictions
# on α only (`sp.vec` returns none; the estimates are compared), the
# dynamic in-sample forecasts of the constrained `lags(3)` model of
# `coint-3.do` (`fcast compute, dynamic()`; `.forecast()` starts at the end
# of the sample), and the commented-out constrained block of `coint-2.do`,
# which the book does not run. Graphs are not reproduced.
#
# Original code for this chapter: [`coint-1.do`](original/coint-1.do),
# [`coint-2.do`](original/coint-2.do), [`coint-3.do`](original/coint-3.do) and
# [`coint-4.do`](original/coint-4.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from bk_data import read_data, sim_path, tq
from bkfit import Fit, scalars

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)
W = ["dcwage", "mdwage", "vawage"]
TREND = {"trend": "ct", "rtrend": "rt", "constant": "c", "rconstant": "rc", "none": "n"}


def lagged_regression(y, k) -> Fit:
    """dfuller's regression: D.y on L.y, LD.y ... LkD.y and a constant."""
    dy = np.diff(y)
    df = pd.DataFrame({"D_y": dy[k:], "L_y": y[k:-1]})
    for j in range(1, k + 1):
        df[f"L{j}D_y"] = dy[k - j:len(dy) - j]
    return sp.regress("D_y ~ " + " + ".join(df.columns[1:]), data=df)


# %% [markdown]
# ## 9.1 — Unit-root tests (`coint-1.do`)
#
# ```stata
# use quarterly
# generate lgdp = log(gdp2005)
# dfuller lgdp, lags(4) reg
# dfuller lgdp, lags(4) drift
# dfgls lgdp, maxlag(4) notrend
# pperron lgdp
# ```
#
# `dfuller, drift` computes the same statistic as `dfuller` and takes its
# p-value from Student's t distribution: `trend="drift"`.
#
# `dfgls, maxlag(4)` reports the test for 4, 3, 2 and 1 lags, every one of
# them on the sample the longest lag allows: `max_lags=4,
# common_sample=True`. Without it `sp.unitroot` runs each lag on every
# observation that lag allows.

# %%
q = read_data("quarterly")
lgdp = f32(np.log(q.gdp2005))
sec9_1_reg = lagged_regression(lgdp, 4)
adf = sp.unitroot(lgdp, test="adf", trend="c", lags=4)
sec9_1_dfuller = scalars(Zt=adf.statistic, p=adf.pvalue, N=adf.n_obs)
drift = sp.unitroot(lgdp, test="adf", trend="drift", lags=4)
sec9_1_drift = scalars(Zt=drift.statistic, p=drift.pvalue)
dfgls = sp.unitroot(lgdp, test="dfgls", trend="c", lags=4, max_lags=4, common_sample=True)
sec9_1_dfgls_max = dfgls.statistic
PARITY_NOTES = {
    "sec9_4_veclmar": "for a VECM with no lagged differences (lags(1)) .lm_test() and veclmar differ: Stata's "
                      "veclmar uses two rows before the estimation sample (a difference StatsPAI 1.48.0 documents); "
                      "with lagged differences they agree (sec9_4_veclmar_rtrend3)",
    "sec9_4_vecnorm": "for the same lags(1) VECM .normality_test() and vecnorm differ: StatsPAI uses the estimation "
                      "residuals (equal to Stata's predict, residuals); Stata's vecnorm does not, its statistics change "
                      "with the rows kept before the estimation sample (JB for D_dcwage 1.848 with them, 1.584 after "
                      "keep if date>=tq(1990:3)); for the lags(3) model of coint-3.do they agree (sec9_4_pc_vecnorm)",
    "sec9_4_pc_veclmar": "after the VECM with restrictions on alpha and beta, .lm_test() gives 6.795 and 9.929 where "
                         "veclmar gives 5.288 and 7.674; without the restrictions (the none3 model) the two agree "
                         "(3.0259, 6.5265); the cause is not identified",
}
sec9_1_dfgls = scalars(**{f"k{k}": dfgls.lag_table.loc[k, "statistic"] for k in (3, 2, 1)})
print(dfgls.lag_table)
pp = sp.unitroot(lgdp, test="pp", trend="c")
sec9_1_pperron = scalars(Zrho=pp.z_rho, Zt=pp.statistic, p=pp.pvalue, lags=pp.lags)
print(adf.summary())

# %% [markdown]
# A random walk and two stationary AR(1) processes built from the same 200
# normal draws (NumPy, seed 53; the do-file reads the same draws):
#
# ```stata
# generate rw = rw[_n-1] + e
# generate ar = 0.9*L.ar + e
# generate aralt = 0.999*L.aralt + e
# dfuller rw, noconstant
# dfgls rw, maxlag(0) notrend
# pperron rw, noconstant
# ```

# %%
rng = np.random.default_rng(53)
sim = pd.DataFrame({"n": np.arange(1, 201), "e": rng.standard_normal(200)})
sim.to_csv(sim_path("coint1"), index=False)
e = sim.e.to_numpy()
series = {}
for name, phi in [("rw", 1.0), ("ar", 0.9), ("aralt", 0.999)]:
    x = np.empty(200)                      # Stata stores each step as a float
    x[0] = f32(e[0])
    for t in range(1, 200):
        x[t] = f32(phi * x[t - 1] + e[t])
    series[name] = x
    r = sp.unitroot(series[name], test="adf", trend="n", lags=0)
    g = sp.unitroot(series[name], test="dfgls", trend="c", lags=0)
    pn = sp.unitroot(series[name], test="pp", trend="n")
    # dfuller, noconstant reports no p-value
    globals()[f"sec9_1_{name}"] = scalars(Zt=r.statistic, dfgls=g.statistic, pp_Zrho=pn.z_rho, pp_Zt=pn.statistic)
sec9_1_corr = scalars(ar=np.corrcoef(series["rw"], series["ar"])[0, 1],
                      aralt=np.corrcoef(series["rw"], series["aralt"])[0, 1])

# %% [markdown]
# ## 9.2 — Construction wages: unit roots, lag length and rank (`coint-2.do`, `coint-3.do`)
#
# `coint-2.do` works with wage indices (1990q1 = 100), `coint-3.do` with
# wages per member of the labour force.
#
# ```stata
# generate dcwage = 100 * conwgdc/conwgdc[1]        // coint-3: 1000 * conwgdc/lfdcs
# dfgls vawage
# dfuller vawage, trend lags(4)
# varsoc dcwage mdwage vawage
# varsoc dcwage mdwage vawage, maxlag(8)
# vecrank dcwage mdwage vawage
# vecrank dcwage mdwage vawage, max ic lags(1) trend(trend)
# ...                                                // lags 1-3 x 5 trend cases
# ```

# %%
cw = read_data("conwages")
wages = {"idx": cw.assign(**{f"{x}wage": f32(100 * cw[f"conwg{x}"] / cw[f"conwg{x}"].iloc[0]) for x in ("dc", "md", "va")}),
         "pc": cw.assign(**{f"{x}wage": f32(1000 * cw[f"conwg{x}"] / cw[f"lf{x}s"]) for x in ("dc", "md", "va")})}
print(wages["idx"][W].corr())
sec9_2_corr = scalars(**{f"{a}_{b}": cw[[a, b]].corr().iloc[0, 1]
                         for a, b in [("conwgdc", "conwgmd"), ("conwgdc", "conwgva"), ("conwgmd", "conwgva")]})
for tag, c in wages.items():
    va = c.vawage.to_numpy()
    maxlag = int(np.floor(12 * ((len(va) - 1 + 1) / 100) ** 0.25))   # Schwert, as dfgls
    globals()[f"sec9_2_{tag}_dfgls_max"] = sp.unitroot(va, test="dfgls", trend="ct", lags=maxlag).statistic
    a = sp.unitroot(va, test="adf", trend="ct", lags=4)
    globals()[f"sec9_2_{tag}_dfuller"] = scalars(Zt=a.statistic, p=a.pvalue)
    for m in (4, 8):
        soc = sp.varsoc(c, W, maxlag=m)
        globals()[f"sec9_2_{tag}_varsoc{m}"] = scalars(**{f"{k}_{lag}": soc.loc[lag, k] for lag in soc.index
                                                         for k in ["LL", "LR", "p", "FPE", "AIC", "HQIC", "SBIC"]
                                                         if not (lag == 0 and k in ("LR", "p"))})
    j = sp.johansen(c, W, lags=1, trend="c")
    globals()[f"sec9_2_{tag}_vecrank_default"] = scalars(**{f"trace{r}": s for r, s in enumerate(j.test_stats)})
    for trend, code in TREND.items():
        ic = {}
        for p in (1, 2, 3):
            tr = sp.johansen(c, W, lags=p - 1, trend=code, test="trace")
            mx = sp.johansen(c, W, lags=p - 1, trend=code, test="maxeig")
            globals()[f"sec9_2_{tag}_{trend}{p}"] = scalars(
                **{f"trace{r}": s for r, s in enumerate(tr.test_stats)},
                **{f"max{r}": s for r, s in enumerate(mx.test_stats)},
                **{f"lambda{r + 1}": s for r, s in enumerate(tr.eigenvalues)})
            # vecrank, ic: log likelihood and information criteria at each rank
            ic.update({f"{k}{r.rank}_p{p}": getattr(r, k) for r in tr.ic_table.itertuples()
                       for k in ("ll", "sbic", "hqic", "aic")})
        globals()[f"sec9_2_{tag}_{trend}_ic"] = scalars(**ic)
print(sec9_2_idx_rtrend3.params)
print(sp.johansen(wages["idx"], W, lags=0, trend="ct").ic_table)

# %% [markdown]
# ## 9.3 — The VECMs (`coint-2.do`, `coint-3.do`)
#
# ```stata
# vec dcwage mdwage vawage, rank(2) lags(3) trend(trend)
# estimates store trendlags3
# test [D_dcwage]_trend [D_mdwage]_trend [D_vawage]_trend
# test [D_dcwage]_cons [D_mdwage]_cons [D_vawage]_cons
# test [D_dcwage]_trend [D_mdwage]_trend [D_vawage]_trend [D_dcwage]_cons [D_mdwage]_cons [D_vawage]_cons
# quietly vec dcwage mdwage vawage, rank(2) lags(3) trend(rtrend)
# estimates store rtrendlags3
# lrtest trendlags3 rtrendlags3
# ...
# vec dcwage mdwage vawage if date>=tq(1990:4), rank(2) lags(1) trend(rconstant)
# estimates store final
# ```
#
# Every model is fitted from 1990q4, the first quarter `lags(3)` allows, so
# that the likelihood-ratio tests compare models on the same sample.
#
# The joint Wald tests of the trends, of the constants and of both use the
# coefficient covariance matrix `.vcov` (Stata's `e(V)`).

# %%
def vec_eq(v, eq) -> Fit:
    """One equation of a VECM in Stata's order: L._ce*, then the lagged differences
    variable by variable, then _trend and _cons."""
    t = v.coefs[eq]
    ce = [k for k in t.index if k.startswith("L._ce")]
    diffs = [k for x in v.var_names for k in t.index if k.endswith(f"D.{x}")]
    lag = lambda k: int(k.split("D.")[0][1:] or 1)          # "LD.x" -> 1, "L2D.x" -> 2
    names = ce + sorted(diffs, key=lambda k: (v.var_names.index(k.split(".")[1]), lag(k))) + [k for k in ("_trend",) if k in t.index]
    keys = names + [k for k in ("_cons",) if k in t.index]
    idx = names + ["const"] * (len(keys) - len(names))
    return Fit(pd.Series(t.coef[keys].to_numpy(), index=idx), pd.Series(t.se[keys].to_numpy(), index=idx), nobs=int(v.n_obs))


def vec_beta(v) -> Fit:
    """The free elements of the cointegrating vectors, as Stata's e(b) lists them."""
    b, s = v.beta, v.beta_se
    keys = [(ce, r) for ce in b.columns for r in b.index if np.isfinite(s.loc[r, ce]) and s.loc[r, ce] > 0]
    idx = [f"{ce}_{r}" for ce, r in keys]
    return Fit(pd.Series([b.loc[r, ce] for ce, r in keys], index=idx),
               pd.Series([s.loc[r, ce] for ce, r in keys], index=idx), nobs=int(v.n_obs))


def wald(v, names) -> Fit:
    """Joint Wald test that the terms ``names`` are zero, from ``.params``
    and ``.vcov`` (Stata's ``e(b)`` and ``e(V)``)."""
    b = v.params[names].to_numpy()
    chi2 = float(b @ np.linalg.solve(v.vcov.loc[names, names].to_numpy(), b))
    return scalars(chi2=chi2, p=stats.chi2.sf(chi2, len(b)))


def wald_common(v, term) -> Fit:
    return wald(v, [f"D_{x}:{term}" for x in v.var_names])


def fit_vec(c, trend, p, start=tq(1990, 4)):
    return sp.vec(c[c.date >= start - p].reset_index(drop=True), W, lags=p - 1, rank=2, trend=TREND[trend])


def lr(a, b) -> Fit:
    chi2 = 2 * abs(a.log_likelihood - b.log_likelihood)
    df = abs(a.n_params - b.n_params)
    return scalars(chi2=chi2, df=df, p=stats.chi2.sf(chi2, df))


models = {}
for tag, c in wages.items():
    m = {f"{t}3": fit_vec(c, t, 3) for t in TREND}
    if tag == "idx":
        m["rconstant2"] = fit_vec(c, "rconstant", 2)
        m["rconstant1"] = fit_vec(c, "rconstant", 1)
    else:
        m["none2"] = fit_vec(c, "none", 2)
    models[tag] = m
    for e in W:
        globals()[f"sec9_3_{tag}_trend3_{e}"] = vec_eq(m["trend3"], f"D_{e}")
    globals()[f"sec9_3_{tag}_trend3_beta"] = vec_beta(m["trend3"])
    globals()[f"sec9_3_{tag}_test_trend"] = wald_common(m["trend3"], "_trend")
    globals()[f"sec9_3_{tag}_ll"] = scalars(**{k: x.log_likelihood for k, x in m.items()})

mi = models["idx"]
for e in W:
    globals()[f"sec9_3_idx_rtrend3_{e}"] = vec_eq(mi["rtrend3"], f"D_{e}")
    globals()[f"sec9_3_idx_final_{e}"] = vec_eq(mi["rconstant1"], f"D_{e}")
sec9_3_idx_rtrend3_beta = vec_beta(mi["rtrend3"])
sec9_3_idx_final_beta = vec_beta(mi["rconstant1"])
sec9_3_idx_test_cons = wald_common(mi["trend3"], "_cons")
sec9_3_idx_test_both = wald(mi["trend3"], [f"D_{x}:{t}" for t in ("_trend", "_cons") for x in W])
pairs_idx = [("trend3", "rtrend3"), ("rtrend3", "constant3"), ("constant3", "rconstant3"), ("rtrend3", "rconstant3"),
             ("rconstant3", "none3"), ("rconstant3", "rconstant2"), ("rconstant2", "rconstant1"), ("rtrend3", "rconstant1")]
for a, b in pairs_idx:
    globals()[f"sec9_3_idx_lr_{a}_{b}"] = lr(mi[a], mi[b])
mp = models["pc"]
for a, b in [("trend3", "rtrend3"), ("rtrend3", "constant3"), ("constant3", "rconstant3"), ("rconstant3", "none3"),
             ("none3", "none2")]:
    globals()[f"sec9_3_pc_lr_{a}_{b}"] = lr(mp[a], mp[b])
print(mi["rconstant1"].summary())

# %% [markdown]
# `coint-3.do` ends with restrictions on the wages per member of the labour
# force: DC does not adjust to the second relation, Maryland not to the
# first, and then each relation links one state to Virginia.
#
# ```stata
# constraint 1 [D_dcwage]L1._ce2=0
# constraint 2 [D_mdwage]L1._ce1=0
# vec dcwage mdwage vawage, rank(2) lags(3) trend(none) aconstraints(1/2)
# constraint 3 [_ce1]dcwage=1
# constraint 4 [_ce1]mdwage=0
# constraint 5 [_ce2]dcwage=0
# constraint 6 [_ce2]mdwage=1
# vec dcwage mdwage vawage, rank(2) lags(3) trend(none) aconstraints(1/2) bconstraints(3/6)
# estimates store final
# ```
#
# With restrictions on α only, `sp.vec` reports β without standard errors,
# so only the estimates are compared. The fixed coefficients are left out
# of the comparison: Stata reports rounding noise of about 1e-17 for them.

# %%
AC = ["[D_dcwage]L._ce2 = 0", "[D_mdwage]L._ce1 = 0"]
BC = ["[_ce1]dcwage = 1", "[_ce1]mdwage = 0", "[_ce2]dcwage = 0", "[_ce2]mdwage = 1"]
cp = wages["pc"][wages["pc"].date >= tq(1990, 4) - 3].reset_index(drop=True)
va_ = sp.vec(cp, W, lags=2, rank=2, trend="n", alpha_constraints=AC)
sec9_3_pc_aconst = scalars(ll=va_.log_likelihood,
                           **{f"a_{e}{k}": va_.alpha.loc[e, f"_ce{k}"]
                              for e, k in [("D_dcwage", 1), ("D_mdwage", 2), ("D_vawage", 1), ("D_vawage", 2)]},
                           **{f"b{k}_{x}": va_.beta.loc[x, f"_ce{k}"] for k in (1, 2) for x in W})
fpc = sp.vec(cp, W, lags=2, rank=2, trend="n", alpha_constraints=AC, beta_constraints=BC)
FIXED = {"D_dcwage": "L._ce2", "D_mdwage": "L._ce1"}
for e in W:
    f_ = vec_eq(fpc, f"D_{e}")
    keep = [k for k in f_.params.index if k != FIXED.get(f"D_{e}")]
    globals()[f"sec9_3_pc_final_{e}"] = Fit(f_.params[keep], f_.std_errors[keep], nobs=int(fpc.n_obs))
sec9_3_pc_final_beta = vec_beta(fpc)
rt = fpc.restriction_test
sec9_3_pc_final_lr = scalars(chi2=rt["statistic"], df=rt["df"], p=rt["pvalue"], ll=fpc.log_likelihood)
print(fpc.summary())

# %% [markdown]
# ## 9.4 — Checking the final model (`coint-2.do`)
#
# ```stata
# vecstable
# veclmar
# vecnorm
# predict ce1, ce equation(_ce1)
# predict ce2, ce equation(_ce2)
# irf create wages, set(wages) step(20)
# fcast compute O_, step(8)
# display %6.1f = 100 * ((O_dcwage[89]/dcwage[85]) - 1)
# fcast compute w_, step(32) dynamic(tq(2006:1))
# fcast compute W_, step(16) dynamic(tq(2010:1))
# ```
#
# `vecnorm` is `.normality_test()`; for this model, like `veclmar`, it does
# not reproduce Stata's (see the notes in the parity report), for the
# `lags(3)` model of `coint-3.do` below it does. Stata's `irf create` and
# `fcast compute` use the residual
# covariance with divisor $T-d$ after `vec`: `sigma_df="unbiased"`.
# For this model, which has no lagged differences, `.lm_test()` does not
# reproduce `veclmar`, whose auxiliary regression takes two rows from
# before the estimation sample; for the `lags(3)` model of section 9.3 it
# does (both are shown). The dynamic forecasts that start inside the sample are written out from
# the model in levels, $y_t = y_{t-1} + \alpha(\beta' y_{t-1} + \mu)$.

# %%
fin = mi["rconstant1"]
sec9_4_vecstable = scalars(**{f"mod{i + 1}": m for i, m in enumerate(fin.stability().modulus)})
sec9_4_veclmar = scalars(**{f"{k}_{r.lag}": getattr(r, k) for r in fin.lm_test(2).itertuples() for k in ("chi2", "p")})
sec9_4_veclmar_rtrend3 = scalars(**{f"{k}_{r.lag}": getattr(r, k) for r in mi["rtrend3"].lm_test(2).itertuples()
                                    for k in ("chi2", "p")})


def vecnorm(v) -> Fit:
    t = v.normality_test()
    return scalars(**{f"{r.test}_{r.equation}_{k}": getattr(r, k) for r in t.itertuples() for k in ("chi2", "p")},
                   **{f"{r.test}_{r.equation}": r.value for r in t.itertuples() if np.isfinite(r.value)})


sec9_4_vecnorm = vecnorm(fin)
print(fin.normality_test())

c = wages["idx"]
Y = c[W].to_numpy()
B = fin.beta
ce = {k: Y @ B.loc[W, k].to_numpy() + B.loc["_cons", k] for k in B.columns}
sec9_4_ce = scalars(**{f"{k}_{s}": getattr(pd.Series(v_), s)() for k, v_ in ce.items() for s in ("mean", "std", "min", "max")})

ir = fin.irf(20, sigma_df="unbiased")
for k, path in ir["irf"].items():
    imp, resp = [s.strip() for s in k.split("->")]
    globals()[f"sec9_4_oirf_{imp}_{resp}"] = scalars(**{f"s{h}": path[h] for h in (1, 2, 4, 8, 12, 20)})

fc = fin.forecast(8, sigma_df="unbiased")
sec9_4_fcast = scalars(**{f"{e}_{h}": fc.loc[h, e] for e in W for h in range(1, 9)})
sec9_4_fcast_se = scalars(**{f"{e}_{h}": fc.loc[h, f"{e}_se"] for e in W for h in range(1, 9)})
last = c[W].iloc[-1]
sec9_4_growth = scalars(dc4=100 * (fc.loc[4, "dcwage"] / last.dcwage - 1), dc8=100 * (fc.loc[8, "dcwage"] / last.dcwage - 1),
                        md8=100 * (fc.loc[8, "mdwage"] / last.mdwage - 1), va8=100 * (fc.loc[8, "vawage"] / last.vawage - 1))

alpha = fin.alpha.loc[[f"D_{e}" for e in W]].to_numpy()
beta = B.loc[W].to_numpy()
mu = B.loc["_cons"].to_numpy()


def dynamic(start, steps):
    t0 = int(np.flatnonzero(c.date == start)[0])
    y = Y[t0 - 1].copy()
    path = []
    for _ in range(steps):
        y = y + alpha @ (beta.T @ y + mu)
        path.append(y.copy())
    return np.array(path)


for name, start, steps, hs in [("w", tq(2006, 1), 32, (1, 4, 8, 16, 32)), ("W", tq(2010, 1), 16, (1, 4, 8, 16))]:
    p_ = dynamic(start, steps)
    globals()[f"sec9_4_dyn_{name}"] = scalars(**{f"{e}_{h}": p_[h - 1, i] for i, e in enumerate(W) for h in hs})
print(fc.round(2))

# %% [markdown]
# The same checks, IRFs and forecasts on the constrained final model of
# `coint-3.do`:
#
# ```stata
# estimates restore final
# vecstable
# veclmar
# vecnorm
# irf create wages, set(wages) step(20)
# fcast compute O_, step(8)
# ```

# %%
sec9_4_pc_vecstable = scalars(**{f"mod{i + 1}": m for i, m in enumerate(fpc.stability().modulus)})
sec9_4_pc_veclmar = scalars(**{f"{k}_{r.lag}": getattr(r, k) for r in fpc.lm_test(2).itertuples() for k in ("chi2", "p")})
sec9_4_pc_vecnorm = vecnorm(fpc)
ir = fpc.irf(20, sigma_df="unbiased")
for k, path in ir["irf"].items():
    imp, resp = [s.strip() for s in k.split("->")]
    globals()[f"sec9_4_pc_oirf_{imp}_{resp}"] = scalars(**{f"s{h}": path[h] for h in (1, 2, 4, 8, 12, 20)})
fc = fpc.forecast(8, sigma_df="unbiased")
sec9_4_pc_fcast = scalars(**{f"{e}_{h}": fc.loc[h, e] for e in W for h in range(1, 9)})
sec9_4_pc_fcast_se = scalars(**{f"{e}_{h}": fc.loc[h, f"{e}_se"] for e in W for h in range(1, 9)})
print(fc.round(2))

# %% [markdown]
# ## 9.5 — A spurious regression (`coint-4.do`)
#
# ```stata
# set obs 2000
# generate rw1 = rw1[_n-1] + e1          // e1, e2: independent N(0,1)
# generate rw2 = rw2[_n-1] + e2
# regress rw1 rw2
# ```
#
# Two independent random walks (NumPy draws with seeds 47 and 23, shared
# with the do-file) look strongly related in levels.

# %%
e1 = np.random.default_rng(47).standard_normal(2000)
e2 = np.random.default_rng(23).standard_normal(2000)
pd.DataFrame({"e1": e1, "e2": e2}).to_csv(sim_path("coint4"), index=False)


def float_walk(e):
    x = np.empty(len(e))
    x[0] = f32(e[0])
    for t in range(1, len(e)):
        x[t] = f32(x[t - 1] + e[t])
    return x


sp_df = pd.DataFrame({"rw1": float_walk(e1), "rw2": float_walk(e2)})
sec9_5_spurious = sp.regress("rw1 ~ rw2", data=sp_df)
print(sp.regtable(sec9_5_spurious))

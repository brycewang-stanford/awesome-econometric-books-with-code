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
# # Chapter 8 — Vector autoregressions
#
# Becketti, *Introduction to Time Series Using Stata* (rev. ed., 2020),
# Chapter 8, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
# `var-1.do` to `var-9.do` and `fig95.do`, on the quarterly inflation,
# unemployment and Federal funds data of `varexample.dta`. Stata reference:
# [`stata/ch08.do`](stata/ch08.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `var y1 y2 y3, lags(1/4)` | `sp.var(d, [...], lags=4)` |
# | `varsoc ..., maxlag(12)` | `sp.varsoc(d, [...], maxlag=12)` |
# | `vargranger` | `.granger_table()` |
# | `varwle` | `.lag_exclusion()` |
# | `varlmar` | `.lm_test(2)` |
# | `varnorm` | `.normality_test()` |
# | `varstable` | `.stability()` |
# | `irf table oirf` | `sp.irf(fit, 20, ci="asymptotic")` |
# | `irf table fevd` | `.fevd(20)` |
# | `fcast compute F_, step(40)` | `.forecast(40, param_uncertainty=True)` |
# | `svar ..., aeq(A) beq(B)` / `lreq(C)` | `sp.svar(fit, A=, B=)` / `sp.svar(fit, long_run=)` |
# | `svar ..., aeq(A) varconst(1/8)` | `sp.svar(sp.var(..., constraints=[...]), A=, B=np.eye(3))` |
# | `xcorr y x, lags(12)` | `sp.xcorr(y, x, lags=12)` |
#
# StatsPAI's VAR has no `predict`: the one-step predictions, their standard
# errors (`predict, stdp`) and the dynamic forecasts that start inside the
# sample (`fcast compute, dynamic()`) are computed below from the estimated
# coefficients. `tssmooth ma` is written out as a rolling mean.
#
# **Not covered.** The Taylor-rule SVAR on the quarters after 2002q1
# (`var-8.do`): Stata's iterated SURE for the constrained VAR does not
# converge on those 36 quarters, so there is no reference. The book's own
# `varbench` command (`var-3.do`), a forecasting benchmark written in Stata,
# has no StatsPAI counterpart. Graphs are not reproduced.
#
# Original code for this chapter: [`fig95.do`](original/fig95.do),
# [`var-1.do`](original/var-1.do), [`var-2.do`](original/var-2.do),
# [`var-3.do`](original/var-3.do), [`var-4.do`](original/var-4.do),
# [`var-5.do`](original/var-5.do), [`var-6.do`](original/var-6.do),
# [`var-7.do`](original/var-7.do), [`var-8.do`](original/var-8.do),
# [`var-9.do`](original/var-9.do), [`varbench.ado`](original/varbench.ado) and
# [`varbench.sthlp`](original/varbench.sthlp)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read_data, tq
from bkfit import Fit, scalars

pd.set_option("display.width", 160)
IUF = ["inflation", "unrate", "fedfunds"]
FUI = ["fedfunds", "unrate", "inflation"]
d = read_data("varexample")
est = d[d.date <= tq(2002, 1)].reset_index(drop=True)


def eq_fit(v, eq) -> Fit:
    """One equation of a VAR in Stata's order: L1..Lp of each variable, then _cons."""
    names = [f"L{l}.{x}" for x in v.var_names for l in range(1, v.lags + 1)]
    keys = [f"{eq}:{n}" for n in names] + [f"{eq}:_cons"]
    return Fit(pd.Series(v.params[keys].to_numpy(), index=names + ["const"]),
               pd.Series(v.std_errors[keys].to_numpy(), index=names + ["const"]), nobs=int(v.n_obs))


def table_scalars(df, key_cols, val_cols) -> Fit:
    out = {}
    for _, r in df.iterrows():
        key = "_".join(str(r[c]) for c in key_cols)
        for c in val_cols:
            out[f"{c}_{key}"] = r[c]
    return scalars(**out)


def fevd_scalars(v, steps=(2, 4, 8, 12, 20)) -> Fit:
    f = v.fevd(max(steps))
    f = f[f.period.isin(steps)].sort_values(["shock", "response", "period"])  # Stata's irf-file order
    return scalars(**{f"{r.shock}_{r.response}_{r.period}": r.fevd for r in f.itertuples()})


# %% [markdown]
# ## 8.1 — The data and the Stock–Watson check (`var-1.do`)
#
# ```stata
# keep if date<tq(2001q1)
# var inflation unrate fedfunds, lags(1/4)
# vargranger
# irf create swvar, set(swresults, replace) step(24)
# irf table fevd, impulse(inflation unrate fedfunds) response(inflation)
# ```

# %%
sw = sp.var(d[d.date < tq(2001, 1)], IUF, lags=4)
for e in IUF:
    globals()[f"sec8_1_sw_{e}"] = eq_fit(sw, e)
sec8_1_granger = table_scalars(sw.granger_table(), ["equation", "excluded"], ["chi2", "p"])
sec8_1_fevd = fevd_scalars(sw, (4, 8, 12, 24))
print(sw.granger_table())

# %% [markdown]
# ## 8.2 — An unrestricted VAR (`var-2.do`)
#
# ```stata
# summarize fedfunds inflation unrate if date<=tq(2002q1)
# summarize fedfunds inflation unrate if date>tq(2002q1)
# varsoc inflation unrate fedfunds if date<=tq(2002q1), maxlag(12)
# varbasic inflation unrate fedfunds if date<=tq(2002q1), lags(1 2 3 4) step(12) nograph
# varstable
# varlmar
# varnorm
# varwle
# test [unrate] : L1.inflation L2.inflation L3.inflation L4.inflation
# vargranger
# ```

# %%
sec8_2_mean_in = scalars(**{f"{x}_{s}": getattr(est[x], s)() for x in sorted(IUF) for s in ("mean", "std")})
out = d[d.date > tq(2002, 1)]
sec8_2_mean_out = scalars(**{f"{x}_{s}": getattr(out[x], s)() for x in sorted(IUF) for s in ("mean", "std")})
soc = sp.varsoc(est, IUF, maxlag=12)
print(soc)
sec8_2_varsoc = scalars(**{f"{c}_{lag}": soc.loc[lag, c] for lag in soc.index for c in ["LL", "LR", "p", "FPE", "AIC", "HQIC", "SBIC"]
                           if not (lag == 0 and c in ("LR", "p"))})
v = sp.var(est, IUF, lags=4)
for e in IUF:
    globals()[f"sec8_2_var_{e}"] = eq_fit(v, e)
sec8_2_stats = scalars(ll=v.log_likelihood, aic=v.aic, hqic=v.hqic, sbic=v.bic, fpe=v.fpe, detsig=v.det_sigma)
sec8_2_varstable = scalars(**{f"mod{i + 1}": m for i, m in enumerate(v.stability().modulus)})
sec8_2_varlmar = table_scalars(v.lm_test(2), ["lag"], ["chi2", "p"])
sec8_2_varnorm = table_scalars(v.normality_test(), ["test", "equation"], ["chi2", "p"])
sec8_2_varwle = table_scalars(v.lag_exclusion(), ["equation", "lag"], ["chi2", "p"])
g = v.granger_table()
sec8_2_test = scalars(chi2=g.chi2[(g.equation == "unrate") & (g.excluded == "inflation")].item(),
                      p=g.p[(g.equation == "unrate") & (g.excluded == "inflation")].item())
sec8_2_granger = table_scalars(g, ["equation", "excluded"], ["chi2", "p"])
print(v.normality_test())

# %% [markdown]
# ## 8.3 — Forecasts (`var-4.do`, `fig95.do`)
#
# ```stata
# quietly var inflation unrate fedfunds if date<=tq(2002q1), lags(1 2 3 4)
# predict f_inflation                              // one step ahead, every date
# predict r_inflation, equation(inflation) residuals
# predict s_inflation, equation(inflation) stdp
# fcast compute F_, step(40)
# fcast compute Z_, step(40) dynamic(tq(2000q3))
# ```
#
# `predict, stdp` is $\sqrt{x_t'\,\hat V_{e}\,x_t}$ with
# $\hat V_e = \hat\sigma_{ee}(X'X)^{-1}$, the block of the VAR's covariance
# matrix that belongs to equation $e$.

# %%
lagged = pd.DataFrame({f"L{l}.{x}": d[x].shift(l) for x in IUF for l in range(1, 5)})
lagged["_cons"] = 1.0
in_est = (d.date <= tq(2002, 1)).to_numpy() & lagged.notna().all(axis=1).to_numpy()
X = lagged[in_est].to_numpy()
XtXi = np.linalg.inv(X.T @ X)
cols = lagged.columns.tolist()
sigma = v.sigma_u.loc[IUF, IUF]
pred = {}
for e in IUF:
    b = v.params[[f"{e}:{c}" for c in cols]].to_numpy()
    f = lagged.to_numpy() @ b
    s = np.sqrt(sigma.loc[e, e] * np.einsum("ij,jk,ik->i", lagged.to_numpy(), XtXi, lagged.to_numpy()))
    r = d[e].to_numpy() - f
    o = (d.date > tq(2002, 1)).to_numpy()
    pred[e] = f
    globals()[f"sec8_3_pred_{e}"] = scalars(
        f_mean=np.nanmean(f), f_sd=np.nanstd(f, ddof=1), s_mean=np.nanmean(s), s_max=np.nanmax(s),
        r_in_sd=np.nanstd(r[in_est], ddof=1),
        r_out_mean=np.nanmean(r[o]), r_out_sd=np.nanstd(r[o], ddof=1),
        corr_out=np.corrcoef(d[e][o], f[o])[0, 1])
fc = v.forecast(40, param_uncertainty=True)
H = [1, 2, 4, 8, 20, 40]
sec8_3_fcast = scalars(**{f"{e}_{h}": fc.loc[h, e] for e in IUF for h in H})
sec8_3_fcast_se = scalars(**{f"{e}_{h}": fc.loc[h, f"{e}_se"] for e in IUF for h in H})

# Dynamic forecast from 2000q3: actual data through 2000q2, forecasts after.
B = {e: v.params[[f"{e}:{c}" for c in cols]].to_numpy() for e in IUF}
path = d[IUF].copy()
t0 = int(np.flatnonzero(d.date == tq(2000, 3))[0])
for t in range(t0, t0 + 40):
    x = np.r_[[path[x_].iloc[t - l] for x_ in IUF for l in range(1, 5)], 1.0]
    for e in IUF:
        path.loc[t, e] = x @ B[e]
sec8_3_dynamic = scalars(**{f"{e}_{h}": path[e].iloc[t0 + h - 1] for e in IUF for h in H})
print(pd.DataFrame({"inflation": d.inflation, "F_": np.r_[[np.nan] * len(est), fc.inflation.to_numpy()][:len(d)],
                    "Z_": path.inflation}).iloc[t0 - 2:t0 + 8].round(3))

# %% [markdown]
# ## 8.4 — Impulse responses and variance decompositions (`var-5.do`)
#
# ```stata
# irf create iuf, set(macrovar) step(20)
# irf table oirf
# irf table fevd, noci response(inflation)
# irf create fui, order(fedfunds unrate inflation) step(20)
# ```
#
# The FUI ordering is the same VAR with the variables listed as
# fedfunds, unrate, inflation, so its Cholesky factor differs.

# %%
def oirf_fits(v, tag, steps=20):
    r = sp.irf(v, steps, ci="asymptotic")
    for k, path in r["irf"].items():
        imp, resp = [s.strip() for s in k.split("->")]
        idx = [f"s{h}" for h in range(1, steps + 1)]
        globals()[f"sec8_4_{tag}_{imp}_{resp}"] = Fit(pd.Series(path[1:], index=idx),
                                                      pd.Series(r["se"][k][1:], index=idx), nobs=int(v.n_obs))


oirf_fits(v, "iuf")
sec8_4_iuf_fevd = fevd_scalars(v)
vf = sp.var(est, FUI, lags=4)
oirf_fits(vf, "fui")
sec8_4_fui_fevd = fevd_scalars(vf)
print(pd.DataFrame({"oirf": sec8_4_iuf_inflation_unrate.params, "se": sec8_4_iuf_inflation_unrate.std_errors}).head(9))

# %% [markdown]
# ## 8.5 — Structural VARs (`var-6.do`, `var-9.do`)
#
# ```stata
# matrix A = [1,0,0\.,1,0\.,.,1]
# matrix B = [.,0,0\0,.,0\0,0,.]
# svar fedfunds unrate inflation if date<=tq(2002q1), lags(1 2 3 4) aeq(A) beq(B)
# matrix A = [1,0,0\.,1,0\.,0,1]                   // over-identified
# svar fedfunds unrate inflation if date<=tq(2002q1), lags(1 2 3 4) aeq(A) beq(B)
# matrix C = [.,.\0,.]
# svar fedfunds unrate if date<=tq(2002q1), lags(1 2 3 4) lreq(C)
# matrix C = [.,0,0\0,.,0\.,0,.]
# svar fedfunds unrate inflation if date<=tq(2002q1), lags(1 2 3 4) lreq(C)
# ```
#
# Stata stores the free elements of A, B and C as `a_i_j`, `b_i_j` and
# `c_i_j`, column by column.

# %%
def svar_fit(r) -> Fit:
    t = r.table.copy()
    ij = t.index.str.extract(r"(\w)\[(\d),(\d)\]").to_numpy()
    t["name"] = [f"{m.lower()}_{i}_{j}" for m, i, j in ij]
    t["key"] = [("abc".index(m.lower()), int(j), int(i)) for m, i, j in ij]
    t = t.sort_values("key")
    return Fit(pd.Series(t.estimate.to_numpy(), index=t.name), pd.Series(t.se.to_numpy(), index=t.name),
               nobs=int(r.n_obs))


nan = np.nan
sr = sp.svar(vf, A=[[1, 0, 0], [nan, 1, 0], [nan, nan, 1]], B=np.diag([nan] * 3))
sec8_5_svar = svar_fit(sr)
sec8_5_svar_ll = sr.log_likelihood
ov = sp.svar(vf, A=[[1, 0, 0], [nan, 1, 0], [nan, 0, 1]], B=np.diag([nan] * 3))
sec8_5_overid = svar_fit(ov)
sec8_5_overid_lr = scalars(chi2=ov.overid["statistic"], p=ov.overid["pvalue"], ll=ov.log_likelihood)
v2 = sp.var(est, ["fedfunds", "unrate"], lags=4)
lr2 = sp.svar(v2, long_run=[[nan, nan], [0, nan]])
sec8_5_lr2 = svar_fit(lr2)
lr3 = sp.svar(vf, long_run=[[nan, 0, 0], [0, nan, 0], [nan, 0, nan]])
sec8_5_lr3 = svar_fit(lr3)
sec8_5_lr3_test = scalars(chi2=lr3.overid["statistic"], p=lr3.overid["pvalue"])
print(sr.summary())
print(lr3.summary())

# %% [markdown]
# The over-identified SVAR once more, now with three coefficients of the
# fedfunds equation set to zero (`varconst(1/3) var`, `var-6.do`):
#
# ```stata
# constraint 1 [fedfunds]L4.fedfunds = 0
# constraint 2 [fedfunds]L3.unrate = 0
# constraint 3 [fedfunds]L3.inflation = 0
# svar fedfunds unrate inflation if date<=tq(2002q1), lags(1 2 3 4) aeq(A) beq(B) varconst(1/3) var
# ```
#
# `sp.var(constraints=)` fits the constrained VAR by iterated SURE, as
# Stata's `isure`.

# %%
c3 = ["[fedfunds]L4.fedfunds = 0", "[fedfunds]L3.unrate = 0", "[fedfunds]L3.inflation = 0"]
vc = sp.var(est, FUI, lags=4, constraints=c3)
sec8_5_varconst_fedfunds = eq_fit(vc, "fedfunds")
sec8_5_varconst_ll = vc.log_likelihood
oc = sp.svar(vc, A=[[1, 0, 0], [nan, 1, 0], [nan, 0, 1]], B=np.diag([nan] * 3))
sec8_5_varconst = svar_fit(oc)
sec8_5_varconst_lr = scalars(chi2=oc.overid["statistic"], p=oc.overid["pvalue"], ll=oc.log_likelihood)
print(oc.table)

# %% [markdown]
# ## 8.6 — Cross-correlations (`var-7.do`)
#
# ```stata
# correlate inflation L10.inflation unrate L10.unrate if date<=tq(2002q1)
# xcorr unrate inflation if date<=tq(2002q1), lags(12)
# xcorr unrate inflation if date<tq(1985q1), lags(12)
# xcorr unrate inflation if date>=tq(1985q1) & date<=tq(2002q1), lags(12)
# xcorr unrate inflation if date>tq(2002q1), lags(12)
# ...                                   // inflation-fedfunds, unrate-fedfunds
# ```
#
# The two programs sign the lag the opposite way: lag $k$ of `sp.xcorr(y, x)`
# is lag $-k$ of Stata's `xcorr y x`. The values below are listed in
# Stata's order, from lag −12 to lag 12.

# %%
cd = d.assign(**{f"L10_{x}": d[x].shift(10) for x in ("inflation", "unrate")})
cm = cd[cd.date <= tq(2002, 1)][["inflation", "L10_inflation", "unrate", "L10_unrate"]].dropna().corr()
sec8_6_corr = scalars(**{f"{a}__{b}": cm.loc[a, b] for i, a in enumerate(cm) for b in list(cm)[i + 1:]})
periods = {"all": d.date <= tq(2002, 1), "early": d.date < tq(1985, 1),
           "late": (d.date >= tq(1985, 1)) & (d.date <= tq(2002, 1)), "out": d.date > tq(2002, 1)}
for y, x in [("unrate", "inflation"), ("inflation", "fedfunds"), ("unrate", "fedfunds")]:
    for p, m in periods.items():
        xc = sp.xcorr(d.loc[m, y].to_numpy(), d.loc[m, x].to_numpy(), lags=12).table.xcorr
        # StatsPAI's lag k is Stata's lag -k: Stata's table runs from -12 to 12
        globals()[f"sec8_6_{y}_{x}_{p}"] = scalars(**{f"k{k + 12}": xc.loc[-k] for k in range(-12, 13)})
print(sec8_6_unrate_inflation_all.params.round(3).to_numpy())

# %% [markdown]
# ## 8.7 — A Taylor rule in the VAR (`var-6.do`, `var-8.do`)
#
# The book first imposes the rule on the VAR itself: the fedfunds equation
# gets the coefficients 1.5/4 on each lag of inflation and −1.25/4 on each
# lag of unrate, and A links the inflation and unrate shocks (B = I, as
# `aeq()` alone means in Stata; `var-6.do` fits the same model with the
# variables in another order):
#
# ```stata
# matrix A = [1,.,0\.,1,0\0,0,1]
# constraint 1 [fedfunds]L.inflation  = 1.5/4      // ... to L4.inflation
# constraint 5 [fedfunds]L.unrate  = -1.25/4       // ... to L4.unrate
# svar inflation unrate fedfunds if date<=tq(2002q1), lags(1 2 3 4) aeq(A) varconst(1/8) noislog
# ```
#
# The likelihood of this SVAR has several local maxima. From its default
# start Stata stops at one of them (log likelihood −1262.67); the reference
# run starts Stata from several points and keeps the highest maximum,
# −1201.587, which is the one `sp.svar` finds.

# %%
tc = ([f"[fedfunds]L{l}.inflation = {1.5 / 4}" for l in range(1, 5)]
      + [f"[fedfunds]L{l}.unrate = {-1.25 / 4}" for l in range(1, 5)])
vt = sp.var(est, IUF, lags=4, constraints=tc)
# the free coefficients of the fedfunds equation (the others are fixed by the rule;
# Stata reports rounding noise of 1e-14 as their standard errors)
free = [f"L{l}.fedfunds" for l in range(1, 5)] + ["_cons"]
sec8_7_rule_fedfunds = scalars(**{f"{k}_{n}": getattr(vt, a)[f"fedfunds:{n}"] for n in free
                                  for k, a in (("b", "params"), ("se", "std_errors"))})
st = sp.svar(vt, A=[[1, nan, 0], [nan, 1, 0], [0, 0, 1]], B=np.eye(3))
sec8_7_rule = svar_fit(st)
sec8_7_rule_lr = scalars(chi2=st.overid["statistic"], p=st.overid["pvalue"], ll=st.log_likelihood,
                         var_ll=vt.log_likelihood)
print(st.table)

# %% [markdown]
# Then Gustavo Sanchez's version, with the rule as a variable:
#
# ```stata
# tssmooth ma umean = unrate, window(4 0 0)
# tssmooth ma imean = inflation, window(4 0 0)
# generate taylor = fedfunds - 1.5*imean + 1.25*umean
# var inflation unrate taylor if date<=tq(2002q1), lags(1 2 3 4)
# var inflation unrate fedfunds if date<=tq(2002q1), exog(taylor) lags(1 2)
# ```
#
# `window(4 0 0)` averages the four previous quarters and leaves the current
# one out; at the start of the sample the average runs over the lags that
# exist, and the first quarter, which has none, is missing.

# %%
t = d.copy()
for x, m in [("unrate", "umean"), ("inflation", "imean")]:
    t[m] = t[x].shift(1).rolling(4, min_periods=1).mean().astype("float32").astype(float)
t["taylor"] = (t.fedfunds - 1.5 * t.imean + 1.25 * t.umean).astype("float32").astype(float)
sec8_7_taylor = scalars(mean=t.taylor.mean(), sd=t.taylor.std(), first=t.taylor.dropna().iloc[0], N=t.taylor.count())
te = t[t.date <= tq(2002, 1)].dropna(subset=["taylor"]).reset_index(drop=True)
gv = sp.var(te, ["inflation", "unrate", "taylor"], lags=4)
for e in ["inflation", "unrate", "taylor"]:
    globals()[f"sec8_7_gustavo_{e}"] = eq_fit(gv, e)
# Stata's sample for this VAR starts in 1960q3: the first quarter, where
# taylor is missing, still supplies the lags, and so it does in sp.var.
g2 = sp.var(t[t.date <= tq(2002, 1)], IUF, lags=2, exog=["taylor"])



def eq_fit_ex(v, eq, exog) -> Fit:
    """An equation of a VAR with exogenous regressors (Stata order: lags, exog, _cons)."""
    names = [f"L{l}.{x}" for x in v.var_names for l in range(1, v.lags + 1)] + exog
    keys = [f"{eq}:{n}" for n in names] + [f"{eq}:_cons"]
    return Fit(pd.Series(v.params[keys].to_numpy(), index=names + ["const"]),
               pd.Series(v.std_errors[keys].to_numpy(), index=names + ["const"]), nobs=int(v.n_obs))


for e in IUF:
    globals()[f"sec8_7_g2_{e}"] = eq_fit_ex(g2, e, ["taylor"])

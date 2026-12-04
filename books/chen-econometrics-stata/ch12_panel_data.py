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
# # Chapter 12 — Panel Data
#
# 陈强《计量经济学及Stata应用》(2nd ed., 2023), Chapter 12 (第12章 短面板),
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch12.do`](stata/ch12.do), the author's
# `Chapter_12.do`.
#
# Section 12.13 re-estimates Lin (1992): the output of 28 Chinese provinces,
# 1970–1987, on land, labour, machinery, fertiliser, the household
# responsibility system (`hrs`), prices and cropping patterns.
#
# `sp.panel(data, formula, entity=, time=, method=...)` is `xtreg` with
# `fe`, `re`, `be` or `mle`; `robust="robust"` is `xtreg, r`, which Stata
# clusters on the panel. `sp.xtsum`, `sp.xtserial`, `sp.xtoverid` and
# `sp.hausman` are `xtsum`, `xtserial`, `xtoverid` and `hausman`; the
# Breusch–Pagan test `xttest0` is the `bp_lm_test()` method of a
# random-effects fit.
#
# Original code for this chapter: [`Chapter_12.do`](original/Chapter_12.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from statspai.panel.xt_tools import xt_statistics
from cq_data import read_data
from cqfit import Fit, scalars

d = read_data("lin_1992").sort_values(["province", "year"]).reset_index(drop=True)
X = ["ltlan", "ltwlab", "ltpow", "ltfer", "hrs", "mipric1", "giprice", "mci", "ngca"]
X2 = ["ltlan", "ltwlab", "ltpow", "ltfer", "hrs", "mci", "ngca"]
f = "ltvfo ~ " + " + ".join(X)
f2 = "ltvfo ~ " + " + ".join(X2)
panel = dict(entity="province", time="year")


def keep(r, names) -> Fit:
    return Fit(r.params[names], r.std_errors[names], nobs=int(r.nobs))


# %% [markdown]
# ## 12.13 — Within and between variation
#
# ```stata
# xtset province year
# xtsum ltvfo ltlan ltwlab ltpow ltfer hrs mipric1 giprice mci ngca
# ```

# %%
xs = sp.xtsum(d, ["ltvfo"] + X, id="province")
for v in ["ltvfo"] + X:
    o, b, w = (xs.loc[(v, p)] for p in ("overall", "between", "within"))
    globals()[f"sec12_13_xtsum_{v}"] = scalars(
        mean=o["mean"], sd=o["sd"], sd_b=b["sd"], sd_w=w["sd"], min=o["min"], max=o["max"],
        min_b=b["min"], max_b=b["max"], min_w=w["min"], max_w=w["max"])
print(xs.round(4))

# %% [markdown]
# ## 12.13 — Pooled OLS, fixed effects and LSDV
#
# ```stata
# reg ltvfo ltlan ... ngca, vce(cluster province)
# reg ltvfo ltlan ... ngca
# xtreg ltvfo ltlan ... ngca, fe r
# xtreg ltvfo ltlan ... ngca, fe
# reg ltvfo ltlan ... ngca i.province, vce(cluster province)
# ```
# `sp.panel(method="fe")` reports the slopes only. The constant `xtreg, fe`
# prints (the average province effect), σ_u, σ_e and ρ come from
# `statspai.panel.xt_tools.xt_statistics`, which is not exported as `sp.*`.
# The F test that all u_i = 0 is `f_test_effects()`.

# %%
sec12_13_ols_cluster = sp.regress(f, data=d, cluster="province")
sec12_13_ols = sp.regress(f, data=d)
sec12_13_fe_robust = sp.panel(d, f, method="fe", robust="robust", **panel)
sec12_13_fe = sp.panel(d, f, method="fe", **panel)
xt = xt_statistics(d, "ltvfo", X, id="province", params=sec12_13_fe.params, method="fe")
dg = sec12_13_fe.diagnostics
sec12_13_fe_stats = scalars(sigma_u=xt["sigma_u"], sigma_e=xt["sigma_e"], rho_u=xt["rho"],
                            r2_w=dg["R-squared (within)"], r2_b=dg["R-squared (between)"],
                            r2_o=dg["R-squared (overall)"], F_f=sec12_13_fe.f_test_effects()["statistic"])
sec12_13_lsdv = keep(sp.regress(f + " + C(province)", data=d, cluster="province"), X + ["Intercept"])
print(sec12_13_fe_robust.summary())
print(f"constant {xt['cons']:.4f}, sigma_u {xt['sigma_u']:.4f}, sigma_e {xt['sigma_e']:.4f}, rho {xt['rho']:.4f}")

# %% [markdown]
# ## 12.13 — Serial correlation: Wooldridge's test
#
# ```stata
# xtserial ltvfo ltlan ... ngca, output
# ```
# With `output`, `xtserial` shows the first-difference regression
# (no constant, clustered by province); `sp.xtserial` returns it too.
# `sp.panel(method="fd")` should be the same regression but is not here:
# `hrs` is missing in 1980, and `sp.panel` drops those rows first and then
# differences 1981 against 1979 (420 vs 448 observations).

# %%
xsr = sp.xtserial(d, "ltvfo", X, **{"id": "province", "time": "year"})
sec12_13_xtserial = scalars(F=xsr["statistic"], corr=xsr["rho"])
sec12_13_fd = Fit(xsr["params"], xsr["std_errors"], nobs=int(xsr["n_obs"]))
sec12_13_fd_panel = sp.panel(d, f, method="fd", cluster="province", **panel)
print(f"Wooldridge F(1, 27) = {xsr['statistic']:.3f}, p = {xsr['pvalue']:.4f}")

# %% [markdown]
# ## 12.13 — Time trend and two-way fixed effects
#
# ```stata
# xtreg ltvfo ltlan ... ngca t, fe r
# tab year, gen(year)
# xtreg ltvfo ltlan ltwlab ltpow ltfer hrs mci ngca year2-year18, fe r
# test year2 year3 ... year10 year12 ... year18
# xtreg ltvfo ltlan ltwlab ltpow ltfer hrs mci ngca i.year, fe r
# ```
# 1980 (`year11`) has no observation with `hrs`, so its dummy drops out.

# %%
sec12_13_fe_trend = sp.panel(d, f + " + t", method="fe", robust="robust", **panel)
years = sorted(d.year.unique())
for j, y in enumerate(years, 1):
    d[f"year{j}"] = (d.year == y).astype(float)
dums = [f"year{j}" for j in range(2, 19)]
sec12_13_fe_tw = sp.panel(d, f2 + " + " + " + ".join(dums), method="fe", robust="robust", **panel)
t = sp.test(sec12_13_fe_tw, [v for v in dums if v != "year11"])
sec12_13_fe_tw_test = scalars(F=t["statistic"], p=t["pvalue"])
sec12_13_fe_tw_iyear = sp.panel(d, f2 + " + C(year)", method="fe", robust="robust", **panel)
print(f"year dummies: F{t['df']} = {t['statistic']:.3f}")

# %% [markdown]
# ## 12.13 — Random effects, the LM test and maximum likelihood
#
# ```stata
# xtreg ltvfo ltlan ltwlab ltpow ltfer hrs mci ngca, re r theta
# xttest0
# xtreg ltvfo ltlan ltwlab ltpow ltfer hrs mci ngca, re
# xtreg ltvfo ltlan ltwlab ltpow ltfer hrs mci ngca, mle nolog
# ```

# %%
sec12_13_re_robust = sp.panel(d, f2, method="re", robust="robust", **panel)
mi = sec12_13_re_robust.model_info
sec12_13_re_stats = scalars(theta=mi["theta"], sigma_u=mi["sigma_u"], sigma_e=mi["sigma_e"])
sec12_13_re = sp.panel(d, f2, method="re", **panel)
sec12_13_xttest0 = sec12_13_re.bp_lm_test()["statistic"]
sec12_13_mle = sp.panel(d, f2, method="mle", **panel)
mi = sec12_13_mle.model_info
sec12_13_mle_stats = scalars(sigma_u=mi["sigma_u"], sigma_e=mi["sigma_e"], rho_u=mi["rho"], ll=mi["ll"],
                             chi2_c=mi["lr_sigma_u"])
print(sec12_13_re.summary())
print(f"theta {sec12_13_re_stats.params['theta']:.4f}; xttest0 chi2 = {sec12_13_xttest0:.2f}; "
      f"MLE sigma_u {mi['sigma_u']:.4f}, log L {mi['ll']:.3f}")

# %% [markdown]
# ## 12.13 — Fixed or random effects?
#
# ```stata
# hausman FE RE, constant sigmamore
# quietly xtreg ltvfo ltlan ltwlab ltpow ltfer hrs mci ngca, r
# xtoverid
# ```
# `FE` is the fixed-effects fit with all nine regressors, `RE` the
# random-effects fit with seven; the test compares the seven common slopes
# and, with `constant`, the constant.

# %%
h = sp.hausman(sec12_13_fe, sec12_13_re, constant=True, sigmamore=True)
sec12_13_hausman = scalars(chi2=h["statistic"], df=h["df"])
xo = sp.xtoverid(d, "ltvfo", X2, id="province", cluster="province")
sec12_13_xtoverid = scalars(j=xo["statistic"], df=xo["df"])
print(h["table"].round(4))
print(f"Hausman chi2({h['df']}) = {h['statistic']:.2f}; xtoverid chi2({xo['df']}) = {xo['statistic']:.2f}")

# %% [markdown]
# ## 12.13 — Between estimator
#
# ```stata
# xtreg ltvfo ltlan ltwlab ltpow ltfer hrs mci ngca, be
# ```

# %%
sec12_13_be = sp.panel(d, f2, method="be", **panel)
print(sec12_13_be.summary())

# %%
PARITY_NOTES = {
    "sec12_13_xtsum_giprice": "giprice is a national price, the same in every province: Stata's between sd is "
                              "exactly 0, StatsPAI's 9e-16 (rounding); every other number is identical",
    "sec12_13_fd_panel": "StatsPAI problem: sp.panel(method='fd') drops the rows with a missing hrs (1980) "
                         "and then differences 1981 against 1979; Stata's D. operator (and sp.xtserial) "
                         "leaves D.x missing in 1981: 448 vs 420 observations, ltlan 1.0556 vs 0.9807",
    "sec12_13_hausman": "StatsPAI problem: constant=True is silently ignored for an sp.panel FE fit, which "
                        "carries no constant: chi2(7) = 38.82 is Stata's hausman without constant; with "
                        "constant Stata reports chi2(8) = 38.56",
    "sec12_13_be": "N reported differently: xtreg, be reports the 476 observations, sp.panel the 28 provinces; "
                   "coefficients and standard errors are identical",
}

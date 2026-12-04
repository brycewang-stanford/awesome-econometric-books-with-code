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
# # Chapter 12 — Serial Correlation and Heteroskedasticity in Time Series Regressions
#
# Wooldridge, *Introductory Econometrics: A Modern Approach* (7th ed.), Chapter 12,
# re-estimated with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Each example lists the Stata command it replaces; the do-file
# [`stata/ch12.do`](stata/ch12.do) runs the same examples, and
# [`parity/PARITY.md`](parity/PARITY.md) compares the two number by number.
#
# The tests use `sp.estat`, StatsPAI's counterpart of Stata's post-estimation
# `estat`; feasible GLS uses `sp.prais`, the counterpart of `prais`.
#
# Original code for this chapter:
# [`upfie/Python/12/`](original/upfie/Python/12/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
import wooldridge as woo


def add_residual_lag(df, result, name, time):
    """Store a model's residuals as `name` and their first lag as `name_1`."""
    df[name] = result.residuals(as_series=True)
    df[f"{name}_1"] = sp.lag(df, name, 1, time=time)


# %% [markdown]
# ## Example 12.1 — Testing for AR(1) serial correlation in Phillips curves
#
# Regress the OLS residuals on their own lag. In the static Phillips curve the
# residuals are strongly autocorrelated; in the expectations augmented curve
# they are not.
#
# Stata:
# ```stata
# tsset year
# regress inf unem if year <= 1996
# predict u if e(sample), residuals
# regress u L.u
# ```

# %%
phillips = woo.data("phillips")
phillips = phillips[phillips["year"] <= 1996].copy()
static = sp.regress("inf ~ unem", data=phillips)
add_residual_lag(phillips, static, "u", "year")
ex12_1_static = sp.regress("u ~ u_1", data=phillips)

phillips["d_inf"] = sp.diff(phillips, "inf", time="year")
augmented = sp.regress("d_inf ~ unem", data=phillips)
add_residual_lag(phillips, augmented, "e", "year")
ex12_1_augmented = sp.regress("e ~ e_1", data=phillips)
print(sp.regtable(ex12_1_static, ex12_1_augmented,
                  model_labels=["Static curve", "Expectations augmented"]))

# %% [markdown]
# $\hat\rho = 0.573$ (t ≈ 4.9) for the static curve, $\hat\rho = -0.036$ for
# the expectations augmented one.
#
# ## Example 12.2 — Testing for AR(1) serial correlation in the minimum wage equation
#
# With regressors that may not be strictly exogenous, add them to the
# residual regression: that is Durbin's alternative test.
#
# Stata:
# ```stata
# tsset year
# regress lprepop lmincov lprgnp lusgnp t
# estat durbinalt
# predict u, residuals
# regress u L.u
# regress u lmincov lprgnp lusgnp t L.u
# ```

# %%
prminwge = woo.data("prminwge")
f_prmin = "np.log(prepop) ~ np.log(mincov) + np.log(prgnp) + np.log(usgnp) + t"
prmin_ols = sp.regress(f_prmin, data=prminwge)
add_residual_lag(prminwge, prmin_ols, "u", "year")
ex12_2 = sp.regress("u ~ u_1", data=prminwge)
ex12_2_durbin = sp.regress("u ~ np.log(mincov) + np.log(prgnp) + np.log(usgnp) + t + u_1",
                           data=prminwge)
print(sp.regtable(ex12_2, ex12_2_durbin,
                  model_labels=["Strictly exogenous", "Durbin's alternative"],
                  keep=["u_1"]))

# %%
ex12_2_durbinalt = sp.estat(prmin_ols, "durbinalt", lags=1, print_results=False)
print(f"Durbin's alternative test: chi2(1) = {ex12_2_durbinalt['statistic']:.3f}, "
      f"p = {ex12_2_durbinalt['pvalue']:.4f}")

# %% [markdown]
# ## Example 12.3 — Testing for AR(3) serial correlation
#
# Breusch–Godfrey test with three lags on the barium chloride equation of
# Example 10.5. The textbook reports the F form; Stata's `estat bgodfrey`
# reports the LM (chi-squared) form. Both fill the missing lagged residuals of
# the first periods with zero.
#
# Stata: `estat bgodfrey, lags(3)` after the Example 10.5 regression.

# %%
barium = woo.data("barium")
f_barium = ("np.log(chnimp) ~ np.log(chempi) + np.log(gas) + np.log(rtwex)"
            " + befile6 + affile6 + afdec6")
barium_ols = sp.regress(f_barium, data=barium)
ex12_3_bg_f = sp.estat(barium_ols, "bgodfrey", lags=3, version="fstat", print_results=False)
ex12_3_bg = sp.estat(barium_ols, "bgodfrey", lags=3, print_results=False)
print(f"F({ex12_3_bg_f['df1']}, {ex12_3_bg_f['df2']}) = {ex12_3_bg_f['statistic']:.2f}, "
      f"p = {ex12_3_bg_f['pvalue']:.4f}")
print(f"LM chi2(3) = {ex12_3_bg['statistic']:.2f}, p = {ex12_3_bg['pvalue']:.4f}")

# %% [markdown]
# ## Example 12.4 — Prais–Winsten estimation in the event study
#
# Stata:
# ```stata
# tsset t
# prais lchnimp lchempi lgas lrtwex befile6 affile6 afdec6
# ```

# %%
ex12_4 = sp.prais(f_barium, data=barium, time="t")
ex12_4_rho = ex12_4.model_info["rho"]
print(ex12_4.summary())
print(f"rho = {ex12_4_rho:.3f}")

# %% [markdown]
# With $\hat\rho \approx 0.29$ the estimates stay close to OLS (Example 10.5),
# and the filing dummy `befile6` remains insignificant.
#
# ## Example 12.5 — Static Phillips curve by Prais–Winsten and Cochrane–Orcutt
#
# Stata: `prais inf unem if year <= 1996` and `prais inf unem if year <= 1996, corc`

# %%
ex12_5 = sp.prais("inf ~ unem", data=phillips, time="year")
ex12_5_rho = ex12_5.model_info["rho"]
ex12_5_corc = sp.prais("inf ~ unem", data=phillips, time="year", method="corc")
ex12_5_corc_rho = ex12_5_corc.model_info["rho"]
print(sp.regtable(static, ex12_5, ex12_5_corc,
                  model_labels=["OLS", "Prais-Winsten", "Cochrane-Orcutt"]))
print(f"rho: Prais-Winsten {ex12_5_rho:.3f}, Cochrane-Orcutt {ex12_5_corc_rho:.3f}")

# %% [markdown]
# Feasible GLS turns the slope negative (−0.716): the tradeoff reappears once
# the serial correlation is taken into account.
#
# ## Example 12.6 — Differencing the interest rate equation
#
# The residuals of Example 10.2 are highly autocorrelated; those of the
# equation in first differences are not.
#
# Stata:
# ```stata
# tsset year
# regress i3 inf def
# predict u, residuals
# regress u L.u
# regress D.i3 D.inf D.def
# predict e, residuals
# regress e L.e
# ```

# %%
intdef = woo.data("intdef")
levels = sp.regress("i3 ~ Q('inf') + Q('def')", data=intdef)
add_residual_lag(intdef, levels, "u", "year")
ex12_6_levels_ar = sp.regress("u ~ u_1", data=intdef)

for v in ["i3", "inf", "def"]:
    intdef[f"d_{v}"] = sp.diff(intdef, v, time="year")
ex12_6 = sp.regress("d_i3 ~ d_inf + d_def", data=intdef)
add_residual_lag(intdef, ex12_6, "e", "year")
ex12_6_diff_ar = sp.regress("e ~ e_1", data=intdef)
print(ex12_6.summary())
print(f"rho in levels: {ex12_6_levels_ar.params['u_1']:.3f}; "
      f"in differences: {ex12_6_diff_ar.params['e_1']:.3f}")

# %% [markdown]
# ## Example 12.7 — The Puerto Rican minimum wage: serial-correlation-robust SEs
#
# Newey–West standard errors with two lags. Stata's `newey` scales the HAC
# matrix by $n/(n-k)$; `hac_small=True` applies the same scaling.
#
# Stata: `newey lprepop lmincov lprgnp lusgnp t, lag(2)` and
# `prais lprepop lmincov lprgnp lusgnp t`

# %%
ex12_7_ols = prmin_ols
ex12_7_nw = sp.regress(f_prmin, data=prminwge, robust="hac", hac_lags=2, hac_small=True)
ex12_7_pw = sp.prais(f_prmin, data=prminwge, time="year")
print(sp.regtable(ex12_7_ols, ex12_7_nw, ex12_7_pw,
                  model_labels=["OLS", "OLS, Newey-West SE", "Prais-Winsten"]))

# %% [markdown]
# The Newey–West SE on `log(mincov)` is a little larger than the usual one; the
# Prais–Winsten estimate of the elasticity is smaller in magnitude.
#
# ## Example 12.8 — Heteroskedasticity and the efficient markets hypothesis
#
# A Breusch–Pagan style regression of the squared residuals of Example 11.4 on
# the lagged return: the variance of returns falls after a high return.
#
# Stata:
# ```stata
# tsset t
# regress return L.return, vce(robust)
# regress return L.return
# predict u, residuals
# generate u2 = u^2
# regress u2 L.return
# ```

# %%
nyse = woo.data("nyse")
nyse["ret_1"] = sp.lag(nyse, "return", 1, time="t")
ex12_8_robust = sp.regress("return ~ ret_1", data=nyse, robust="hc1")
returns_ols = sp.regress("return ~ ret_1", data=nyse)
nyse["u"] = returns_ols.residuals(as_series=True)
nyse["u2"] = nyse["u"] ** 2
ex12_8 = sp.regress("u2 ~ ret_1", data=nyse)
print(sp.regtable(ex12_8_robust, ex12_8, model_labels=["return (robust SE)", "u squared"]))

# %% [markdown]
# ## Example 12.9 — ARCH in stock returns
#
# Regress the squared residuals on their lag; Stata's `estat archlm` runs the
# LM form of the same test.
#
# Stata:
# ```stata
# regress u2 L.u2
# estat archlm, lags(1)   // after: regress return L.return
# ```

# %%
nyse["u2_1"] = sp.lag(nyse, "u2", 1, time="t")
ex12_9 = sp.regress("u2 ~ u2_1", data=nyse)
print(ex12_9.summary())
ex12_9_archlm = sp.estat(returns_ols, "archlm", lags=1, print_results=False)
print(f"ARCH LM test: chi2(1) = {ex12_9_archlm['statistic']:.2f}, p = {ex12_9_archlm['pvalue']:.2e}")

# %% [markdown]
# The coefficient on the lagged squared residual (0.337, t ≈ 9) is strong
# evidence of ARCH: large shocks are followed by large shocks.

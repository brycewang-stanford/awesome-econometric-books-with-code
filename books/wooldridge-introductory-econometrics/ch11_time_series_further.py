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
# # Chapter 11 — Further Issues in Using OLS with Time Series Data
#
# Wooldridge, *Introductory Econometrics: A Modern Approach* (7th ed.), Chapter 11,
# re-estimated with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Each example lists the Stata command it replaces; the do-file
# [`stata/ch11.do`](stata/ch11.do) runs the same examples, and
# [`parity/PARITY.md`](parity/PARITY.md) compares the two number by number.
#
# `sp.lag` and `sp.diff` are StatsPAI's versions of Stata's `L.` and `D.`
# operators: they read the time variable, so the estimation sample is the one
# Stata uses after `tsset`.
#
# Original code for this chapter:
# [`upfie/Python/11/`](original/upfie/Python/11/)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import statspai as sp
import wooldridge as woo

# %% [markdown]
# ## Section 11.3 — Highly persistent series: random walks
#
# Thirty simulated random walks $y_t = y_{t-1} + e_t$ with standard normal
# shocks. The spread keeps widening: the variance of $y_t$ grows with $t$.

# %%
rng = np.random.default_rng(1)
paths = rng.standard_normal((30, 50)).cumsum(axis=1)
fig, ax = plt.subplots(figsize=(7, 4))
ax.plot(np.arange(1, 51), paths.T, color="0.4", linewidth=0.8)
ax.axhline(0, color="black", linewidth=1)
ax.set(xlabel="t", ylabel="y", title="Thirty random walks")
plt.show()

# %% [markdown]
# ## Example 11.4 — Efficient markets hypothesis
#
# Weekly NYSE returns. Under the efficient markets hypothesis, past returns do
# not predict this week's return.
#
# Stata:
# ```stata
# tsset t
# regress return L.return
# regress return L.return L2.return
# test L.return L2.return
# ```

# %%
nyse = woo.data("nyse")
nyse[["ret_1", "ret_2"]] = sp.lag(nyse, "return", [1, 2], time="t")
ex11_4 = sp.regress("return ~ ret_1", data=nyse)
ex11_4_ar2 = sp.regress("return ~ ret_1 + ret_2", data=nyse)
print(sp.regtable(ex11_4, ex11_4_ar2, model_labels=["AR(1)", "AR(2)"]))

# %%
ex11_4_f = sp.test(ex11_4_ar2, ["ret_1 = 0", "ret_2 = 0"])
print(f"H0: past returns do not predict  F = {ex11_4_f['statistic']:.3f}, p = {ex11_4_f['pvalue']:.3f}")

# %% [markdown]
# Neither lag is significant on its own, and jointly they are not either
# (p ≈ 0.19).
#
# ## Example 11.5 — Expectations augmented Phillips curve
#
# With adaptive expectations, $\inf^e_t = \inf_{t-1}$, the model is
# $\Delta \inf_t = \beta_0 + \beta_1 unem_t + e_t$, and the natural rate of
# unemployment is $\mu_0 = \beta_0 / (-\beta_1)$.
#
# Stata:
# ```stata
# tsset year
# regress D.inf unem if year <= 1996
# nlcom -_b[_cons] / _b[unem]
# ```

# %%
phillips = woo.data("phillips")
phillips = phillips[phillips["year"] <= 1996].copy()
phillips["d_inf"] = sp.diff(phillips, "inf", time="year")
ex11_5 = sp.regress("d_inf ~ unem", data=phillips)
print(ex11_5.summary())

# %%
ex11_5_natural = -ex11_5.params["Intercept"] / ex11_5.params["unem"]
print(f"Estimated natural rate of unemployment: {ex11_5_natural:.2f}%")

# %% [markdown]
# A one-point rise in unemployment lowers the change in inflation by about
# 0.54 points: once expectations are allowed for, the tradeoff appears.
#
# ## Example 11.6 — Fertility equation in first differences
#
# `gfr` and `pe` look like unit-root processes, so Example 10.4 is re-estimated
# in first differences, first without and then with two lags of $\Delta pe$.
#
# The first-order autocorrelations of the levels show why: both are close to one.
#
# Stata:
# ```stata
# tsset year
# regress gfr L.gfr
# regress pe L.pe
# regress D.gfr D.pe
# regress D.gfr D.pe LD.pe L2D.pe
# ```

# %%
fertil3 = woo.data("fertil3")
fertil3["gfr_lag"] = sp.lag(fertil3, "gfr", 1, time="year")
fertil3["pe_lag"] = sp.lag(fertil3, "pe", 1, time="year")
ex11_6_ar_gfr = sp.regress("gfr ~ gfr_lag", data=fertil3)
ex11_6_ar_pe = sp.regress("pe ~ pe_lag", data=fertil3)
print(f"rho(gfr) = {ex11_6_ar_gfr.params['gfr_lag']:.3f}, "
      f"rho(pe) = {ex11_6_ar_pe.params['pe_lag']:.3f}")

# %%
fertil3["d_gfr"] = sp.diff(fertil3, "gfr", time="year")
fertil3["d_pe"] = sp.diff(fertil3, "pe", time="year")
fertil3[["d_pe_1", "d_pe_2"]] = sp.lag(fertil3, "d_pe", [1, 2], time="year")
ex11_6 = sp.regress("d_gfr ~ d_pe", data=fertil3)
ex11_6_lags = sp.regress("d_gfr ~ d_pe + d_pe_1 + d_pe_2", data=fertil3)
print(sp.regtable(ex11_6, ex11_6_lags, model_labels=["No lags", "Two lags"]))

# %% [markdown]
# Only the second lag of $\Delta pe$ matters: changes in the exemption act on
# fertility with a delay of about two years.
#
# ## Example 11.7 — Wages and productivity
#
# Hourly wage and output per hour, US, 1947–1987. In levels with a trend the
# elasticity looks larger than one; in first differences it is about 0.81.
#
# Stata:
# ```stata
# tsset year
# regress lhrwage loutphr t
# regress D.lhrwage D.loutphr
# ```

# %%
earns = woo.data("earns")
earns["lhrwage"] = np.log(earns["hrwage"])
earns["loutphr"] = np.log(earns["outphr"])
ex11_7_levels = sp.regress("lhrwage ~ loutphr + t", data=earns)
earns["d_lhrwage"] = sp.diff(earns, "lhrwage", time="year")
earns["d_loutphr"] = sp.diff(earns, "loutphr", time="year")
ex11_7 = sp.regress("d_lhrwage ~ d_loutphr", data=earns)
print(sp.regtable(ex11_7_levels, ex11_7, model_labels=["Levels + trend", "First differences"]))

# %% [markdown]
# The levels regression suffers from highly persistent series (its residuals
# are strongly autocorrelated); the regression in differences is the one to
# read.
#
# ## Example 11.8 — Fertility equation: is the model dynamically complete?
#
# Add the lagged dependent variable to the differenced model of Example 11.6.
# If $\Delta gfr_{t-1}$ matters, the distributed lag alone was not dynamically
# complete.
#
# Stata: `regress D.gfr D.pe LD.pe L2D.pe LD.gfr`

# %%
fertil3["d_gfr_1"] = sp.lag(fertil3, "d_gfr", 1, time="year")
ex11_8 = sp.regress("d_gfr ~ d_pe + d_pe_1 + d_pe_2 + d_gfr_1", data=fertil3)
print(ex11_8.summary())

# %% [markdown]
# The coefficient on $\Delta gfr_{t-1}$ is about 0.30 with a t statistic near
# 2.8: the earlier model was not dynamically complete, so its errors are
# serially correlated.

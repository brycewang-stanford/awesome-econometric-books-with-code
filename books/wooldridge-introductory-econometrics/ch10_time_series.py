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
# # Chapter 10 — Basic Regression Analysis with Time Series Data
#
# Wooldridge, *Introductory Econometrics: A Modern Approach* (7th ed.), Chapter 10,
# re-estimated with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Each example lists the Stata command it replaces; the do-file
# [`stata/ch10.do`](stata/ch10.do) runs the same examples, and
# [`parity/PARITY.md`](parity/PARITY.md) compares the two number by number.
#
# Lags are built with `sp.lag`, StatsPAI's version of Stata's `L.` operator:
# it reads the time variable, so a gap in the years gives a missing lag rather
# than the row above.
#
# Original code for this chapter:
# [`upfie/Python/10/`](original/upfie/Python/10/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
import wooldridge as woo

# %% [markdown]
# ## Example 10.1 — Static Phillips curve
#
# Annual US data up to 1996, as in the textbook.
#
# Stata: `regress inf unem if year <= 1996`

# %%
phillips = woo.data("phillips")
phillips = phillips[phillips["year"] <= 1996].copy()
ex10_1 = sp.regress("inf ~ unem", data=phillips)
print(ex10_1.summary())

# %% [markdown]
# The slope is positive (0.468): the static model gives no evidence of a
# tradeoff between inflation and unemployment.
#
# ## Example 10.2 — Effects of inflation and deficits on interest rates
#
# Stata: `regress i3 inf def`

# %%
intdef = woo.data("intdef")
ex10_2 = sp.regress("i3 ~ Q('inf') + Q('def')", data=intdef)
print(ex10_2.summary())

# %% [markdown]
# The formula quotes two names with `Q()`: `def` is a Python keyword, and the
# formula parser reads a bare `inf` on the right-hand side as the number
# infinity.
#
# ## Example 10.3 — Puerto Rican employment and the minimum wage
#
# Stata: `regress lprepop lmincov lusgnp`

# %%
prminwge = woo.data("prminwge")
ex10_3 = sp.regress("np.log(prepop) ~ np.log(mincov) + np.log(usgnp)", data=prminwge)
print(ex10_3.summary())

# %% [markdown]
# A 10% rise in the minimum wage coverage index lowers the employment rate by
# about 1.5%.
#
# ## Example 10.4 — Effects of personal exemption on fertility rates
#
# Static model, then a finite distributed lag (FDL) of order two.
#
# Stata:
# ```stata
# tsset year
# regress gfr pe ww2 pill
# regress gfr pe L.pe L2.pe ww2 pill
# test pe L.pe L2.pe
# test L.pe L2.pe
# lincom pe + L.pe + L2.pe
# ```

# %%
fertil3 = woo.data("fertil3")
ex10_4_static = sp.regress("gfr ~ pe + ww2 + pill", data=fertil3)
print(ex10_4_static.summary())

# %%
fertil3[["pe_1", "pe_2"]] = sp.lag(fertil3, "pe", [1, 2], time="year")
ex10_4 = sp.regress("gfr ~ pe + pe_1 + pe_2 + ww2 + pill", data=fertil3)
print(ex10_4.summary())

# %% [markdown]
# Taken one at a time, none of the three `pe` coefficients is significant,
# but jointly they are; the two lags alone are not.

# %%
ex10_4_f_all = sp.test(ex10_4, ["pe = 0", "pe_1 = 0", "pe_2 = 0"])
ex10_4_f_lags = sp.test(ex10_4, ["pe_1 = 0", "pe_2 = 0"])
print(f"H0: all pe terms are zero  F = {ex10_4_f_all['statistic']:.3f}, p = {ex10_4_f_all['pvalue']:.4f}")
print(f"H0: both lags are zero     F = {ex10_4_f_lags['statistic']:.3f}, p = {ex10_4_f_lags['pvalue']:.4f}")

# %% [markdown]
# The long-run propensity (LRP) is the sum of the three `pe` coefficients.

# %%
lrp = ex10_4.lincom("pe + pe_1 + pe_2")
ex10_4_lrp = lrp["estimate"]
ex10_4_lrp_se = lrp["se"]
print(f"LRP = {ex10_4_lrp:.4f} (se {ex10_4_lrp_se:.4f}), p = {lrp['pvalue']:.4f}")

# %% [markdown]
# ## Example 10.5 — Antidumping filings and chemical imports
#
# Monthly data on barium chloride imports from China. `befile6`, `affile6` and
# `afdec6` mark the six months before the filing, after the filing and after
# the final decision.
#
# Stata: `regress lchnimp lchempi lgas lrtwex befile6 affile6 afdec6`

# %%
barium = woo.data("barium")
f_barium = ("np.log(chnimp) ~ np.log(chempi) + np.log(gas) + np.log(rtwex)"
            " + befile6 + affile6 + afdec6")
ex10_5 = sp.regress(f_barium, data=barium)
print(ex10_5.summary())

# %% [markdown]
# ## Example 10.6 — Election outcomes and economic performance
#
# Fair's model of the Democratic share of the two-party presidential vote,
# 1916–1992.
#
# Stata: `regress demvote partyWH incum c.partyWH#c.gnews c.partyWH#c.inf if year <= 1992`

# %%
fair = woo.data("fair")
fair = fair[fair["year"] <= 1992].copy()
ex10_6 = sp.regress("demvote ~ partyWH + incum + partyWH:gnews + partyWH:Q('inf')", data=fair)
print(ex10_6.summary())

# %% [markdown]
# Good economic news helps the incumbent party; inflation hurts it.
#
# ## Example 10.7 — Housing investment and prices
#
# Without a trend the price elasticity of investment is large and significant;
# once a linear trend is added it turns negative and insignificant.
#
# Stata: `regress linvpc lprice` and `regress linvpc lprice t`

# %%
hseinv = woo.data("hseinv")
ex10_7 = sp.regress("np.log(invpc) ~ np.log(price)", data=hseinv)
ex10_7_trend = sp.regress("np.log(invpc) ~ np.log(price) + t", data=hseinv)
print(sp.regtable(ex10_7, ex10_7_trend, model_labels=["No trend", "Linear trend"]))

# %% [markdown]
# ## Example 10.8 — Fertility equation with a trend
#
# Stata: `regress gfr pe ww2 pill t` and `regress gfr pe ww2 pill t tsq`

# %%
ex10_8 = sp.regress("gfr ~ pe + ww2 + pill + t", data=fertil3)
ex10_8_quad = sp.regress("gfr ~ pe + ww2 + pill + t + I(t**2)", data=fertil3)
print(sp.regtable(ex10_8, ex10_8_quad, model_labels=["Linear trend", "Quadratic trend"]))

# %% [markdown]
# ## Example 10.9 — Puerto Rican employment with a trend
#
# Adding a trend turns the elasticity with respect to US GNP from negative and
# insignificant to about one.
#
# Stata: `regress lprepop lmincov lusgnp t`

# %%
ex10_9 = sp.regress("np.log(prepop) ~ np.log(mincov) + np.log(usgnp) + t", data=prminwge)
print(ex10_9.summary())

# %% [markdown]
# ## Example 10.10 — Housing investment: R-squared after detrending
#
# The R-squared of Example 10.7 with a trend (0.341) mostly reflects the trend.
# Detrending the dependent variable first gives an R-squared that measures how
# much `lprice` explains.
#
# Stata:
# ```stata
# regress linvpc t
# predict linvpc_dt, residuals
# regress linvpc_dt lprice t
# ```

# %%
hseinv["linvpc_dt"] = sp.regress("np.log(invpc) ~ t", data=hseinv).residuals()
ex10_10 = sp.regress("linvpc_dt ~ np.log(price) + t", data=hseinv)
ex10_10_r2 = ex10_10.r2
print(f"R-squared with trend: {ex10_7_trend.r2:.3f}; after detrending: {ex10_10_r2:.3f}")

# %% [markdown]
# ## Example 10.11 — Effects of antidumping filings, with monthly dummies
#
# Stata:
# ```stata
# regress lchnimp lchempi lgas lrtwex befile6 affile6 afdec6 feb-dec
# test feb mar apr may jun jul aug sep oct nov dec
# ```

# %%
months = ["feb", "mar", "apr", "may", "jun", "jul", "aug", "sep", "oct", "nov", "dec"]
ex10_11 = sp.regress(f_barium + " + " + " + ".join(months), data=barium)
print(ex10_11.summary())

# %%
ex10_11_f = sp.test(ex10_11, [f"{m} = 0" for m in months])
print(f"H0: no seasonality  F = {ex10_11_f['statistic']:.3f}, p = {ex10_11_f['pvalue']:.3f}")

# %% [markdown]
# The monthly dummies are jointly insignificant (p ≈ 0.59): the import series
# shows no seasonality once the other regressors are controlled for.

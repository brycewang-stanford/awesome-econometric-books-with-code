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
# # Chapter 9 — More on Specification and Data Issues
#
# Wooldridge, *Introductory Econometrics: A Modern Approach* (7th ed.), Chapter 9,
# re-estimated with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Each example lists the Stata command it replaces; the do-file
# [`stata/ch09.do`](stata/ch09.do) runs the same examples, and
# [`parity/PARITY.md`](parity/PARITY.md) compares the two number by number.
#
# Original code for this chapter:
# [`upfie/Python/09/`](original/upfie/Python/09/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
import wooldridge as woo
import pandas as pd


def textbook_data(name):
    """Read the textbook's own data file, the one Stata's `bcuse` loads.

    A few files in the `wooldridge` package differ slightly from it (401k,
    jtrain, mlb1, rdchem, vote1, ...), so those are read from the source.
    """
    url = f"http://fmwww.bc.edu/ec-p/data/wooldridge/{name}.dta"
    df = pd.read_stata(url, convert_categoricals=False)
    return df.astype({c: "float64" for c in df.columns if df[c].dtype == "float32"})

# %% [markdown]
# ## Example 9.1 — Economic model of crime
#
# Adding quadratics in `pcnv`, `ptime86` and `inc86` to the arrest equation.
#
# Stata: `regress narr86 pcnv pcnvsq avgsen tottime ptime86 pt86sq qemp86 inc86 inc86sq black hispan`
# followed by `test pcnvsq pt86sq inc86sq`.

# %%
crime1 = woo.data("crime1")
ex9_1_linear = sp.regress(
    "narr86 ~ pcnv + avgsen + tottime + ptime86 + qemp86 + inc86 + black + hispan", data=crime1)
ex9_1_quad = sp.regress(
    "narr86 ~ pcnv + pcnvsq + avgsen + tottime + ptime86 + pt86sq + qemp86"
    " + inc86 + inc86sq + black + hispan", data=crime1)
print(sp.regtable(ex9_1_linear, ex9_1_quad, model_labels=["Linear", "Quadratics"]))

ex9_1_f = sp.test(ex9_1_quad, ["pcnvsq = 0", "pt86sq = 0", "inc86sq = 0"])
print(f"F = {ex9_1_f['statistic']:.2f} (p = {ex9_1_f['pvalue']:.2e})")

# %% [markdown]
# The quadratics are jointly very significant. The `pcnv` quadratic implies
# that arrests rise with the conviction rate up to about 0.37 and fall after.
#
# ## Example 9.2 — Housing price equation: RESET
#
# RESET adds $\hat y^2$ and $\hat y^3$ to the model and tests them jointly.
# `sp.estat(..., "reset", powers=3)` is that test; Stata's `estat ovtest` adds
# powers up to 4, so the do-file builds the textbook version by hand.

# %%
hprice1 = woo.data("hprice1")
ex9_2_level = sp.regress("price ~ lotsize + sqrft + bdrms", data=hprice1)
ex9_2_log = sp.regress("np.log(price) ~ np.log(lotsize) + np.log(sqrft) + bdrms", data=hprice1)

ex9_2_reset_level = sp.estat(ex9_2_level, "reset", powers=3, print_results=False)
ex9_2_reset_log = sp.estat(ex9_2_log, "reset", powers=3, print_results=False)
print(f"RESET, level model: F = {ex9_2_reset_level['statistic']:.2f} (p = {ex9_2_reset_level['pvalue']:.3f})")
print(f"RESET, log model  : F = {ex9_2_reset_log['statistic']:.2f} (p = {ex9_2_reset_log['pvalue']:.3f})")

# %% [markdown]
# The level model fails RESET at the 5% level; the log model passes.
#
# ## Section 9.1 — Tests against nonnested alternatives
#
# Model 1 has `lotsize` and `sqrft` in levels, model 2 in logs.
#
# *Encompassing test* (Mizon-Richard): put both sets of regressors in one
# model and test each set.
#
# Stata: `regress price lotsize sqrft bdrms llotsize lsqrft`, then
# `test llotsize lsqrft` and `test lotsize sqrft`.

# %%
hprice1["llotsize"] = np.log(hprice1["lotsize"])
hprice1["lsqrft"] = np.log(hprice1["sqrft"])
encompass = sp.regress("price ~ lotsize + sqrft + bdrms + llotsize + lsqrft", data=hprice1)
sec9_1_encompass_logs = sp.test(encompass, ["llotsize = 0", "lsqrft = 0"])
sec9_1_encompass_levels = sp.test(encompass, ["lotsize = 0", "sqrft = 0"])
print(f"H0 model 1 (log terms = 0)  : F = {sec9_1_encompass_logs['statistic']:.2f}")
print(f"H0 model 2 (level terms = 0): F = {sec9_1_encompass_levels['statistic']:.2f}")

# %% [markdown]
# *Davidson-MacKinnon test*: add the fitted values of model 2 to model 1
# and look at their t statistic.
#
# Stata: `regress price llotsize lsqrft bdrms`, `predict yhat2`,
# `regress price lotsize sqrft bdrms yhat2`

# %%
model2 = sp.regress("price ~ llotsize + lsqrft + bdrms", data=hprice1)
hprice1["yhat2"] = model2.fitted_values()
dm = sp.regress("price ~ lotsize + sqrft + bdrms + yhat2", data=hprice1)
sec9_1_dm_t = float(dm.tvalues["yhat2"])
print(f"Davidson-MacKinnon t = {sec9_1_dm_t:.2f}")

# %% [markdown]
# ## Example 9.3 — IQ as a proxy for ability
#
# Stata: `regress lwage educ exper tenure married south urban black`, the same
# with `IQ`, and with `IQ` and `educIQ = educ*IQ`.

# %%
wage2 = woo.data("wage2")
controls = "exper + tenure + married + south + urban + black"
ex9_3_noiq = sp.regress(f"np.log(wage) ~ educ + {controls}", data=wage2)
ex9_3_iq = sp.regress(f"np.log(wage) ~ educ + {controls} + IQ", data=wage2)
ex9_3_interact = sp.regress(f"np.log(wage) ~ educ + {controls} + IQ + educ:IQ", data=wage2)
print(sp.regtable(ex9_3_noiq, ex9_3_iq, ex9_3_interact,
                  model_labels=["No proxy", "IQ", "IQ + educ×IQ"]))

# %% [markdown]
# Adding IQ lowers the return to education from about 6.5% to 5.4%,
# consistent with omitted ability biasing the first estimate upward.
#
# ## Example 9.4 — City crime rates (lagged dependent variable)
#
# A lagged outcome controls for historical factors that drive both crime and
# spending.
#
# Stata: `regress lcrmrte unem llawexpc if year == 87`, then add `lcrmrt_1`.

# %%
crime2 = woo.data("crime2").query("year == 87")
ex9_4_static = sp.regress("lcrmrte ~ unem + llawexpc", data=crime2)
ex9_4_lagged = sp.regress("lcrmrte ~ unem + llawexpc + lcrmrt_1", data=crime2)
print(sp.regtable(ex9_4_static, ex9_4_lagged, model_labels=["Static", "Lagged crime rate"]))

# %% [markdown]
# Without the lag, spending on law enforcement appears to *raise* crime;
# once the 1982 crime rate is controlled for, the effect is negative and
# insignificant.
#
# ## Section 9.5 — Missing data
#
# Rows with a missing value in any variable of the model are dropped
# (listwise deletion), as in Stata. StatsPAI reports how many rows it drops.
#
# Stata: `regress lsalary LSAT GPA llibvol lcost rank`

# %%
lawsch85 = textbook_data("lawsch85")
print(lawsch85[["LSAT", "GPA", "libvol", "cost", "rank"]].isna().sum())
sec9_5_missing = sp.regress("np.log(salary) ~ LSAT + GPA + np.log(libvol) + np.log(cost) + rank",
                            data=lawsch85)
print(f"rows in data: {len(lawsch85)}, used: {sec9_5_missing.nobs}")

# %% [markdown]
# ## Example 9.8 — R&D intensity and firm size (outliers)
#
# One firm has sales about three times larger than any other.
#
# Stata: `regress rdintens sales profmarg`, then the same `if sales < 39709`.

# %%
rdchem = textbook_data("rdchem")
small = rdchem.query("sales < sales.max()")
ex9_8_all = sp.regress("rdintens ~ sales + profmarg", data=rdchem)
ex9_8_drop = sp.regress("rdintens ~ sales + profmarg", data=small)
print(sp.regtable(ex9_8_all, ex9_8_drop, model_labels=["All firms", "Largest firm dropped"]))

# %% [markdown]
# Dropping a single firm triples the sales coefficient and makes it significant.
#
# ## Example 9.9 — R&D intensity in logs
#
# In the constant-elasticity form the largest firm no longer drives the result.
# Is the elasticity of R&D with respect to sales equal to one?
#
# Stata:
# ```stata
# regress lrd lsales profmarg
# test lsales = 1
# regress lrd lsales profmarg if sales < 39709
# ```

# %%
ex9_9_all = sp.regress("lrd ~ lsales + profmarg", data=rdchem)
ex9_9_drop = sp.regress("lrd ~ lsales + profmarg", data=small)
ex9_9_unit = sp.test(ex9_9_all, "lsales = 1")
print(sp.regtable(ex9_9_all, ex9_9_drop, model_labels=["All firms", "Largest firm dropped"]))
print(f"H0: elasticity = 1, F = {ex9_9_unit['statistic']:.3f}, p = {ex9_9_unit['pvalue']:.3f}")

# %% [markdown]
# The elasticity is about 1.08 with or without the largest firm, and a unit
# elasticity is not rejected: in logs the outlier hardly matters.
#
# ## Section 9.6 — Least absolute deviations (LAD)
#
# LAD estimates the conditional median and is far less sensitive to the
# outlier. `sp.qreg` with `quantile=0.5` matches Stata's `qreg` and its
# default (iid, fitted-sparsity) standard errors.
#
# Stata: `qreg rdintens sales profmarg`, then the same `if sales < 39709`.

# %%
sec9_6_lad_all = sp.qreg(rdchem, formula="rdintens ~ sales + profmarg", quantile=0.5)
sec9_6_lad_drop = sp.qreg(small, formula="rdintens ~ sales + profmarg", quantile=0.5)
print(sec9_6_lad_all.summary())
print(sec9_6_lad_drop.summary())

# %% [markdown]
# ## Example 9.10 — State infant mortality rates
#
# Washington, D.C. is an outlier: high income, many physicians, and very high
# infant mortality.
#
# Stata: `regress infmort lpcinc lphysic lpopul if year == 1990`, then
# `if year == 1990 & DC == 0`.

# %%
infmrt = woo.data("infmrt").query("year == 1990")
f9_10 = "infmort ~ lpcinc + lphysic + lpopul"
ex9_10_all = sp.regress(f9_10, data=infmrt)
ex9_10_nodc = sp.regress(f9_10, data=infmrt.query("DC == 0"))
print(sp.regtable(ex9_10_all, ex9_10_nodc, model_labels=["With D.C.", "Without D.C."]))

# %% [markdown]
# With D.C. in the sample, physicians per capita seem to *raise* infant
# mortality; without it, the sign turns negative, as expected.

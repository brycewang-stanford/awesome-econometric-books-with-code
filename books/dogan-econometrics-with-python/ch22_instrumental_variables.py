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
# # Chapter 22 — Instrumental Variables Regression
#
# Doğan and Taşpınar, *Introduction to Econometrics with Python*, Chapter 22
# (Stock and Watson, Chapter 12): the demand for cigarettes, with sales and
# cigarette-specific taxes as instruments, and the effect of institutions on
# income (Acemoglu, Johnson and Robinson, 2001), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch22.do`](stata/ch22.do).
#
# The book fits the IV models with `linearmodels.IV2SLS(...).fit(cov_type="robust")`:
# heteroskedasticity-robust standard errors **without** a degrees-of-freedom
# correction (HC0), which is Stata's `ivregress 2sls ..., vce(robust)` and
# `sp.iv(..., robust="robust", small=False)`. The first-stage regressions use
# `statsmodels` with `cov_type="HC1"` (Stata `regress ..., robust`).
#
# Original code for this chapter:
# [`Chapter12-IVRegression.qmd`](original/Chapter12-IVRegression.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import chi2
from dg_data import read
from dgfit import Fit, scalars, summ


def order(res, names):
    """Coefficients in Stata's order (instrumented regressor first, constant last)."""
    const = res.params.index[0]
    src = names + [const]
    return Fit(pd.Series(res.params[src].to_numpy(), index=names + ["_cons"]),
               pd.Series(res.std_errors[src].to_numpy(), index=names + ["_cons"]), nobs=int(res.nobs))


# %% [markdown]
# ## The IV estimator with a single regressor and a single instrument
#
# The supply and demand figures of the section are drawn from fixed lines;
# here is the first one (three periods, shifting supply and demand).

# %%
q = np.linspace(0, 110, 100)
fig, ax = plt.subplots(figsize=(5, 4))
for (a_d, a_s), ls in zip([(100, 10), (130, 60), (160, -50)], ["-", "--", ":"]):
    ax.plot(q, a_d - 0.8 * q, color="black", linestyle=ls)
    ax.plot(q, a_s + 1.5 * q, color="steelblue", linestyle=ls)
    qe = (a_d - a_s) / 2.3
    ax.plot(qe, a_s + 1.5 * qe, "bo")
ax.set_xlabel("Quantity"); ax.set_ylabel("Price"); ax.set_xlim(0, 130)
plt.show()

# %% [markdown]
# ### Application to the demand for cigarettes
#
# Real prices, taxes and income (deflated by the CPI), then the summary
# statistics of Table 22.1 over both years (1985 and 1995, 96 rows).
# `summ` reports Stata's percentiles (`summarize, detail`); pandas'
# `describe()` in the book interpolates, so its quartiles can differ in the
# second decimal.

# %%
cig = read("cig_ch12.xlsx")
cig["rprice"] = cig.avgprs / cig.cpi
cig["salestax"] = (cig.taxs - cig.tax) / cig.cpi
cig["cigtax"] = cig.tax / cig.cpi
cig["rincome"] = (cig.income / cig["pop"]) / cig.cpi

variables = ["rprice", "salestax", "cigtax", "rincome", "packpc"]
# Stata: summarize rprice salestax cigtax rincome packpc, detail
sec22_1_summ = summ(cig, variables)
print(sp.sumstats(cig, vars=variables, stats=["n", "mean", "sd", "min", "p25", "p50", "p75", "max"],
                  output="dataframe").round(2))

# %%
c95 = cig[cig.year == 1995].copy()
# Stata: ivregress 2sls lpackpc (lrprice = salestax), vce(robust)
iv1 = sp.iv("np.log(packpc) ~ (np.log(rprice) ~ salestax)", data=c95, robust="robust", small=False)
sec22_2_iv = order(iv1, ["np.log(rprice)"])
print(iv1.summary())

# %% [markdown]
# ## The general IV regression model
#
# Add log real income as an exogenous regressor; then use both taxes as
# instruments.

# %%
# Stata: ivregress 2sls lpackpc lrincome (lrprice = salestax), vce(robust)
iv2 = sp.iv("np.log(packpc) ~ np.log(rincome) + (np.log(rprice) ~ salestax)", data=c95, robust="robust", small=False)
sec22_3_iv_inc = order(iv2, ["np.log(rprice)", "np.log(rincome)"])
# Stata: ivregress 2sls lpackpc lrincome (lrprice = salestax cigtax), vce(robust)
iv3 = sp.iv("np.log(packpc) ~ np.log(rincome) + (np.log(rprice) ~ salestax + cigtax)", data=c95, robust="robust", small=False)
sec22_4_iv_two = order(iv3, ["np.log(rprice)", "np.log(rincome)"])
print(sp.regtable([iv2, iv3]))

# %% [markdown]
# ## Checking instrument validity: ten-year differences, 1985–1995
#
# Changes of the logs of packs per capita, real price and real income, and
# changes of the two real taxes (the 48 states, in the same order in both
# years).

# %%
c85 = cig[cig.year == 1985]
assert (c95.state.to_numpy() == c85.state.to_numpy()).all()
diff = pd.DataFrame({
    "packdiff": np.log(c95.packpc.to_numpy()) - np.log(c85.packpc.to_numpy()),
    "pricediff": np.log(c95.rprice.to_numpy()) - np.log(c85.rprice.to_numpy()),
    "incomediff": np.log(c95.rincome.to_numpy()) - np.log(c85.rincome.to_numpy()),
    "salestaxdiff": c95.salestax.to_numpy() - c85.salestax.to_numpy(),
    "cigtaxdiff": c95.cigtax.to_numpy() - c85.cigtax.to_numpy(),
})

instruments = {1: ["salestaxdiff"], 2: ["cigtaxdiff"], 3: ["salestaxdiff", "cigtaxdiff"]}
models = {}
for k, z in instruments.items():
    # Stata: ivregress 2sls packdiff incomediff (pricediff = <z>), vce(robust)
    models[k] = sp.iv(f"packdiff ~ incomediff + (pricediff ~ {' + '.join(z)})", data=diff, robust="robust", small=False)
    globals()[f"sec22_5_col{k}"] = order(models[k], ["pricediff", "incomediff"])
print(sp.regtable(list(models.values())))

# %% [markdown]
# ### First-stage F statistics
#
# The first stages with heteroskedasticity-robust (HC1) standard errors and
# the robust F test that the instruments' coefficients are zero.

# %%
for k, z in instruments.items():
    # Stata: regress pricediff <z> incomediff, robust ; test <z>
    first = sp.regress(f"pricediff ~ {' + '.join(z)} + incomediff", data=diff, robust="hc1")
    t = sp.test(first, [f"{v} = 0" for v in z])
    globals()[f"sec22_6_first{k}"] = first
    globals()[f"sec22_6_first{k}_F"] = scalars(F=t["statistic"], p=t["pvalue"])
    print(f"column ({k}): first-stage F = {t['statistic']:.2f} (p = {t['pvalue']:.4f})")

# %% [markdown]
# ### The J test of over-identifying restrictions
#
# As in the book: regress the residuals of column (3) on the instruments and
# the exogenous regressor (classical standard errors), J = m F with m = 2,
# compared with χ²(m − 1) = χ²(1).

# %%
diff["residuals"] = np.asarray(models[3].residuals())
# Stata: predict e, resid ; regress e salestaxdiff cigtaxdiff incomediff ; test salestaxdiff cigtaxdiff
aux = sp.regress("residuals ~ salestaxdiff + cigtaxdiff + incomediff", data=diff)
F = sp.test(aux, ["salestaxdiff = 0", "cigtaxdiff = 0"])["statistic"]
J = 2 * F
sec22_7_J = scalars(J=J, p=chi2.sf(J, 1))
print(f"J = {J:.4f}, p-value = {chi2.sf(J, 1):.4f}")

# %% [markdown]
# StatsPAI also reports the over-identification tests directly. After a
# robust fit Stata's `estat overid` gives Wooldridge's robust score test;
# `sp.estat(..., "overid")` reports it as the Hansen J statistic, together
# with the i.i.d. Sargan and Basmann statistics.

# %%
# Stata: estat overid (after ivregress 2sls ..., vce(robust)), and after the classical fit
ov = sp.estat(models[3], "overid")
ov_iid = sp.estat(sp.iv("packdiff ~ incomediff + (pricediff ~ salestaxdiff + cigtaxdiff)", data=diff, small=False), "overid")
sec22_7_overid = scalars(score=ov["statistic"], p_score=ov["pvalue"],
                         sargan=ov_iid["iid_errors"]["sargan"], p_sargan=ov_iid["iid_errors"]["sargan_pvalue"],
                         basmann=ov_iid["iid_errors"]["basmann"], p_basmann=ov_iid["iid_errors"]["basmann_pvalue"])

# %% [markdown]
# ## Application to the effect of institutions on economic performance
#
# Acemoglu, Johnson and Robinson (2001): log GDP per capita in 1995 and the
# average protection against expropriation risk, 1985–95.
#
# Note on the book's code: `smf.ols(...).fit(vcov="HC1")` passes a keyword
# that `statsmodels` ignores, so the OLS regressions of this section (and
# the first-stage F test) use classical standard errors. We reproduce what
# the book computes.

# %%
ajr1 = read("maketable1.dta")
base = ajr1.dropna(subset=["logpgp95", "avexpr"])
base = base[base.baseco == 1]
# Stata: regress logpgp95 avexpr if baseco == 1
sec22_8_fig_ols = sp.regress("logpgp95 ~ avexpr", data=base)

fig, ax = plt.subplots(figsize=(5, 4))
ax.scatter(base.avexpr, base.logpgp95, marker="")
for _, r in base.iterrows():
    ax.annotate(r.shortnam, (r.avexpr, r.logpgp95), fontsize=8)
ax.plot(base.avexpr, np.asarray(sec22_8_fig_ols.fitted_values()), color="steelblue", linewidth=1)
ax.set_xlim([3.3, 11]); ax.set_ylim([4, 11])
ax.set_xlabel("Average expropriation risk over 1985-95"); ax.set_ylabel("Log GDP per capita in 1995")
plt.show()

# %%
ajr2 = read("maketable2.dta")
# Stata: regress logpgp95 avexpr ; ... lat_abst ; ... lat_abst asia africa other
sec22_9_ols1 = sp.regress("logpgp95 ~ avexpr", data=ajr2)
sec22_9_ols2 = sp.regress("logpgp95 ~ avexpr + lat_abst", data=ajr2)
sec22_9_ols3 = sp.regress("logpgp95 ~ avexpr + lat_abst + asia + africa + other", data=ajr2)
print(sp.regtable([sec22_9_ols1, sec22_9_ols2, sec22_9_ols3]))

# %% [markdown]
# ### The first stage: settler mortality and expropriation risk

# %%
fs = ajr1.dropna(subset=["logem4", "avexpr"])
# Stata: regress avexpr logem4 ; test logem4
sec22_10_first = sp.regress("avexpr ~ logem4", data=fs)
t = sp.test(sec22_10_first, "logem4 = 0")
sec22_10_first_F = scalars(F=t["statistic"], p=t["pvalue"])
print(f"first-stage F = {t['statistic']:.2f}")

fig, ax = plt.subplots(figsize=(5, 4))
ax.scatter(fs.logem4, fs.avexpr, marker="")
for _, r in fs.iterrows():
    ax.annotate(r.shortnam, (r.logem4, r.avexpr), fontsize=8)
ax.plot(fs.logem4, np.asarray(sec22_10_first.fitted_values()), color="steelblue", linewidth=1)
ax.set_xlim([1.8, 8.4]); ax.set_ylim([3.3, 10.4])
ax.set_xlabel("Log of settler mortality"); ax.set_ylabel("Average expropriation risk 1985-95")
plt.show()

# %% [markdown]
# ### TSLS with settler mortality as the instrument

# %%
ajr4 = read("maketable4.dta")
ajr4 = ajr4[ajr4.baseco == 1]
# Stata: ivregress 2sls logpgp95 (avexpr = logem4) if baseco == 1, vce(robust)
iv_ajr = sp.iv("logpgp95 ~ (avexpr ~ logem4)", data=ajr4, robust="robust", small=False)
sec22_11_iv = order(iv_ajr, ["avexpr"])
print(iv_ajr.summary())

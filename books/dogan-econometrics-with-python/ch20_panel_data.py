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
# # Chapter 20 — Regression with Panel Data
#
# Doğan and Taşpınar, *Introduction to Econometrics with Python*
# ([Chapter 20](https://osmdogan.github.io/Python_Book/Chapter10-RegressionPanelData.html)):
# traffic fatalities and the beer tax in 48 US states, 1982–1988, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata reference:
# [`stata/ch20.do`](stata/ch20.do).
#
# The book fits the fixed-effects models with `linearmodels`, whose clustered
# standard errors carry no small-sample correction. Here every model is
# checked against its Stata counterpart, which does correct:
# `sp.panel(..., method="fe", cluster="state")` is
# `xtreg, fe vce(cluster state)`, and the dummy-variable (LSDV) regressions
# with `sp.regress(..., cluster="state")` are `regress ..., vce(cluster state)`.
# The coefficients are the book's; the clustered standard errors are larger
# than the book's by the factor √(G/(G − 1) · (N − 1)/(N − K)).
#
# Original code for this chapter:
# [`Chapter10-RegressionPanelData.qmd`](original/Chapter10-RegressionPanelData.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from dg_data import read
from dgfit import Fit, scalars, summ

fatality = read("fatality.csv")
# Fatalities per 10,000 people
fatality["mrall"] = 1e4 * fatality["mrall"]

# %% [markdown]
# ## Panel data — descriptive statistics (Table 20.1)
#
# Stata's percentiles (`summarize, detail`), not pandas' interpolated ones.

# %%
# Stata: summarize mrall beertax jaild comserd vmiles unrate, detail
sec20_1_summ = summ(fatality, ["mrall", "beertax", "jaild", "comserd", "vmiles", "unrate"])
sp.sumstats(fatality, vars=["mrall", "beertax", "jaild", "comserd", "vmiles", "unrate"],
            percentile_method="stata")

# %% [markdown]
# ## Panel data with two time periods: "before and after" comparisons

# %%
df_1982 = fatality[fatality["year"] == 1982].reset_index(drop=True)
df_1988 = fatality[fatality["year"] == 1988].reset_index(drop=True)
# Stata: regress mrall beertax if year == 1982
sec20_2_y1982 = sp.regress("mrall ~ beertax", data=df_1982)
# Stata: regress mrall beertax if year == 1988
sec20_2_y1988 = sp.regress("mrall ~ beertax", data=df_1988)

fig, axs = plt.subplots(1, 2, figsize=(10, 4))
for ax, d, r, y in [(axs[0], df_1982, sec20_2_y1982, 1982), (axs[1], df_1988, sec20_2_y1988, 1988)]:
    b = r.params
    ax.scatter(d.beertax, d.mrall, color="steelblue", s=15)
    xs = np.sort(d.beertax.to_numpy())
    ax.plot(xs, b["Intercept"] + b["beertax"] * xs, color="black", linewidth=1)
    ax.set_title(f"{y}: fatality rate = {b['Intercept']:.2f} + {b['beertax']:.2f} beer tax")
    ax.set_xlabel("Beer Tax")
    ax.set_ylabel("Fatalities")
plt.tight_layout()
plt.show()

# %%
# The 1988 - 1982 differences (both frames are sorted by state)
df_diff = pd.DataFrame({"Dmrall": df_1988.mrall - df_1982.mrall,
                        "Dbeertax": df_1988.beertax - df_1982.beertax})
# Stata: regress Dmrall Dbeertax
sec20_3_diff = sp.regress("Dmrall ~ Dbeertax", data=df_diff)
print(sec20_3_diff.summary())

# %% [markdown]
# ## Fixed effects regression
#
# ### Entity fixed effects: the LSDV and within estimators
#
# The LSDV regression lists the state dummies before `beertax`, as the
# formula expands them; the Stata run lists `i.state` first too.

# %%
# Stata: regress mrall i.state beertax, vce(cluster state)
sec20_4_lsdv_state = sp.regress("mrall ~ beertax + C(state)", data=fatality, cluster="state")
print(sec20_4_lsdv_state.params[["Intercept", "beertax"]])

# Stata: xtreg mrall beertax, fe vce(cluster state)
sec20_4_within_state = sp.panel(fatality, "mrall ~ beertax", entity="state", time="year",
                                method="fe", cluster="state")
print(sec20_4_within_state.summary())

# %% [markdown]
# ### Time fixed effects

# %%
# Stata: regress mrall i.year beertax, vce(cluster state)
sec20_5_lsdv_year = sp.regress("mrall ~ beertax + C(year)", data=fatality, cluster="state")
print(sec20_5_lsdv_year.params[["Intercept", "beertax"]])

# Stata: reghdfe mrall beertax, absorb(year) vce(cluster state)
sec20_5_within_year = sp.feols("mrall ~ beertax | year", data=fatality, cluster="state")
print(sec20_5_within_year.summary())

# %% [markdown]
# ### Entity and time fixed effects

# %%
# Stata: regress mrall i.state i.year beertax, vce(cluster state)
sec20_6_lsdv_twoway = sp.regress("mrall ~ beertax + C(state) + C(year)", data=fatality, cluster="state")
print(sec20_6_lsdv_twoway.params[["Intercept", "beertax"]])

# Stata: xtreg mrall beertax i.year, fe vce(cluster state)
sec20_6_within_twoway = sp.panel(fatality, "mrall ~ beertax + C(year)", entity="state", time="year",
                                 method="fe", cluster="state")
print(sec20_6_within_twoway.summary())

# %% [markdown]
# ### Random effects
#
# The book passes `EntityEffects + TimeEffects` to `linearmodels`'
# `RandomEffects`, which ignores them: the model it fits is the usual
# random-effects (GLS) regression on `beertax` with a random state effect.

# %%
# Stata: xtreg mrall beertax, re vce(cluster state)
sec20_7_re = sp.panel(fatality, "mrall ~ beertax", entity="state", time="year",
                      method="re", cluster="state")
print(sec20_7_re.summary())

# %% [markdown]
# ## Drunk driving laws and traffic deaths (Table 20.2)

# %%
df = fatality.copy()
df["lperinc"] = np.log(df["perinc"])
df["vmiles"] = df["vmiles"] / 1e3
df["drink18"] = (df["mlda"] == 18).astype(int)
df["drink19"] = (df["mlda"] == 19).astype(int)
df["drink20"] = (df["mlda"] == 20).astype(int)
# A missing comserd counts as "no community service", as in the book
df["punish"] = ((df["jaild"] == 1) | (df["comserd"] == 1)).astype(int)

fe = lambda rhs, data=df: sp.panel(data, f"mrall ~ {rhs}", entity="state", time="year",
                                   method="fe", cluster="state")
x4 = "beertax + drink18 + drink19 + drink20 + punish + vmiles + unrate + lperinc"
# Stata: regress mrall beertax, vce(cluster state)
sec20_8_m1 = sp.regress("mrall ~ beertax", data=df, cluster="state")
# Stata: xtreg mrall beertax, fe vce(cluster state)
sec20_8_m2 = fe("beertax")
# Stata: xtreg mrall beertax i.year, fe vce(cluster state)
sec20_8_m3 = fe("beertax + C(year)")
# Stata: xtreg mrall beertax drink18 drink19 drink20 punish vmiles unrate lperinc i.year, fe vce(cluster state)
sec20_8_m4 = fe(f"{x4} + C(year)")
# Stata: xtreg mrall beertax drink18 drink19 drink20 punish vmiles i.year, fe vce(cluster state)
sec20_8_m5 = fe("beertax + drink18 + drink19 + drink20 + punish + vmiles + C(year)")
# Stata: xtreg mrall beertax mlda punish vmiles unrate lperinc i.year, fe vce(cluster state)
sec20_8_m6 = fe("beertax + mlda + punish + vmiles + unrate + lperinc + C(year)")
# Stata: xtreg ... i.year if year == 1982 | year == 1988, fe vce(cluster state)
sec20_8_m7 = fe(f"{x4} + C(year)", data=df[df["year"].isin([1982, 1988])])

models = [sec20_8_m1, sec20_8_m2, sec20_8_m3, sec20_8_m4, sec20_8_m5, sec20_8_m6, sec20_8_m7]
terms = ["beertax", "drink18", "drink19", "drink20", "mlda", "punish", "vmiles", "unrate", "lperinc"]
table = pd.DataFrame({f"({k})": m.params.reindex(terms) for k, m in enumerate(models, start=1)})
table.loc["N"] = [int(m.nobs) for m in models]
table.round(3).astype(object).fillna("")

# %% [markdown]
# ### Joint tests in model (4)
#
# `linearmodels`' `wald_test` reports the Wald χ² with its uncorrected
# covariance; Stata's `test` after `xtreg` and `sp.test` report the F form
# with the corrected one.

# %%
# Stata: test drink18 drink19 drink20
t = sp.test(sec20_8_m4, "drink18 drink19 drink20")
sec20_9_age = scalars(F=t["statistic"], p=t["pvalue"])
# Stata: test unrate lperinc
t = sp.test(sec20_8_m4, "unrate lperinc")
sec20_9_econ = scalars(F=t["statistic"], p=t["pvalue"])
print(sec20_9_age.params.round(4).to_dict(), sec20_9_econ.params.round(4).to_dict())

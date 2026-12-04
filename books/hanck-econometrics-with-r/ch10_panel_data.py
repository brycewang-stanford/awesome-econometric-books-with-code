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
# # Chapter 10 — Regression with Panel Data
#
# Hanck, Arnold, Gerber and Schmelzer, *Introduction to Econometrics with R*
# ([online book](https://www.econometrics-with-r.org/10-rwpd.html)), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch10.do`](stata/ch10.do).
#
# | R (`plm`, `AER`) | StatsPAI | Stata |
# |---|---|---|
# | `plm(y ~ x, index = c("state", "year"), model = "within")` | `sp.panel(df, "y ~ x", entity="state", time="year", method="fe")` | `xtreg y x, fe` |
# | `... effect = "twoways"` | add `C(year)` | add `i.year` |
# | `coeftest(m, vcov. = vcovHC, type = "HC1")` on a `plm` fit | `cluster="state"` | `vce(cluster state)` |
# | `lm(y ~ x + state - 1)` | `sp.regress("y ~ x + C(state) - 1")` | `regress y x ibn.state, noconstant` |
#
# **Standard errors.** For a `plm` fit, `vcovHC(type = "HC1")` is the
# Arellano estimator clustered by state with the factor $n/(n-k)$ ($k$
# slope coefficients), without Stata's $G/(G-1)$. StatsPAI's
# `cluster="state"` gives Stata's `vce(cluster state)`, which is what is
# compared here; the book's numbers are smaller by the factor
# $\sqrt{\frac{n/(n-k)}{G/(G-1) \cdot (N-1)/(N-K)}}$ (about 1%; for example
# 0.2888 against Stata's 0.2919 for the beer tax with state effects). The
# coefficients are identical.
#
# Original code for this chapter: [`10-ch10.Rmd`](original/10-ch10.Rmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from hk_data import aer
from hkfit import scalars

# %% [markdown]
# ## 10.1 Panel data
#
# R: `data(Fatalities)`, 48 states × 7 years (1982–1988); the fatality
# rate per 10,000 people.

# %%
Fatalities = aer("Fatalities")
print(Fatalities.shape)
Fatalities["fatal_rate"] = Fatalities.fatal / Fatalities["pop"] * 10000
print(Fatalities[["state", "year"]].describe(include="all").loc[["count", "unique"]])

F1982 = Fatalities[Fatalities.year == 1982]
F1988 = Fatalities[Fatalities.year == 1988]
sec10_1_1982 = sp.regress("fatal_rate ~ beertax", data=F1982, robust="hc1")
sec10_1_1988 = sp.regress("fatal_rate ~ beertax", data=F1988, robust="hc1")
print(sp.regtable(sec10_1_1982, sec10_1_1988, model_names=["1982", "1988"]))

fig, axs = plt.subplots(1, 2, figsize=(10, 3.5))
for ax, d, m, y in ((axs[0], F1982, sec10_1_1982, 1982), (axs[1], F1988, sec10_1_1988, 1988)):
    ax.scatter(d.beertax, d.fatal_rate, s=10, color="steelblue")
    g = np.linspace(0, d.beertax.max(), 2)
    ax.plot(g, m.params.iloc[0] + m.params.iloc[1] * g, color="darkred")
    ax.set(ylim=(0, 4.5), xlabel="Beer tax (in 1988 dollars)", ylabel="Fatality rate (per 10000)",
           title=f"Traffic Fatality Rates and Beer Taxes in {y}")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## 10.2 Panel data with two time periods: "before and after" comparisons
#
# R: the 1988-minus-1982 changes of both variables and
# `lm(diff_fatal_rate ~ diff_beertax)` with HC1 standard errors; and the
# mean fatality rate.

# %%
chg = pd.DataFrame({"diff_fatal_rate": F1988.fatal_rate.to_numpy() - F1982.fatal_rate.to_numpy(),
                    "diff_beertax": F1988.beertax.to_numpy() - F1982.beertax.to_numpy()})
sec10_2_diff = sp.regress("diff_fatal_rate ~ diff_beertax", data=chg, robust="hc1")
print(sec10_2_diff.summary())
sec10_2_mean = float(Fatalities.fatal_rate.mean())
print(f"mean fatality rate: {sec10_2_mean:.4f}")

# %% [markdown]
# ## 10.3 Fixed effects regression
#
# R: the regression with a dummy for every state and no intercept
# (`lm(fatal_rate ~ beertax + state - 1)`), then the same slope from
# `plm(..., model = "within")` with clustered standard errors.

# %%
sec10_3_lsdv = sp.regress("fatal_rate ~ beertax + C(state) - 1", data=Fatalities)
print(sec10_3_lsdv.params.head(4))
sec10_3_fe = sp.panel(Fatalities, "fatal_rate ~ beertax", entity="state", time="year", method="fe",
                      cluster="state")
print(sec10_3_fe.summary())

# %% [markdown]
# ## 10.4 Regression with time fixed effects
#
# R: state and year dummies with `lm()`, and the two-way `plm()` model;
# `coeftest(fatal_tefe_lm_mod, vcov = vcovHC, type = "HC1")[1, ]` gives
# the beer tax with heteroskedasticity-robust (not clustered) standard
# errors, the `plm` fit the clustered ones.

# %%
sec10_4_lsdv = sp.regress("fatal_rate ~ C(state) + C(year) + beertax - 1", data=Fatalities, robust="hc1")
print(sec10_4_lsdv.params[["beertax"]], sec10_4_lsdv.std_errors[["beertax"]])
sec10_4_twoway = sp.panel(Fatalities, "fatal_rate ~ beertax + C(year)", entity="state", time="year",
                          method="fe", cluster="state")
print(sec10_4_twoway.summary())

# %% [markdown]
# ## 10.6 Drunk driving laws and traffic deaths
#
# R: the minimum legal drinking age in four classes, `[18,19)`, `[19,20)`,
# `[20,21)` and `[21,22]` (the base), and `punish` (mandatory jail or
# community service). California 1988 has no value for either law, so
# models (4)–(7) use 335 observations. Seven specifications, with
# clustered standard errors for the `plm` fits ((2)–(7)) and HC1 for the
# pooled regression (1).

# %%
F = Fatalities
F["da18"] = ((F.drinkage >= 18) & (F.drinkage < 19)).astype(float)
F["da19"] = ((F.drinkage >= 19) & (F.drinkage < 20)).astype(float)
F["da20"] = ((F.drinkage >= 20) & (F.drinkage < 21)).astype(float)
F["punish"] = np.where(F.jail.isna() & F.service.isna(), np.nan,
                       ((F.jail == "yes") | (F.service == "yes")).astype(float))
F["log_income"] = np.log(F.income)
F8288 = F[F.year.isin([1982, 1988])]

laws = "da18 + da19 + da20 + punish + miles"
fe = lambda rhs, data=F: sp.panel(data, f"fatal_rate ~ {rhs}", entity="state", time="year", method="fe",
                                  cluster="state")
sec10_6_mod1 = sp.regress("fatal_rate ~ beertax", data=F, robust="hc1")
sec10_6_mod2 = fe("beertax")
sec10_6_mod3 = fe("beertax + C(year)")
sec10_6_mod4 = fe(f"beertax + {laws} + unemp + log_income + C(year)")
sec10_6_mod5 = fe(f"beertax + {laws} + C(year)")
sec10_6_mod6 = fe("beertax + drinkage + punish + miles + unemp + log_income + C(year)")
sec10_6_mod7 = fe(f"beertax + {laws} + unemp + log_income + C(year)", F8288)
keep = ["beertax", "da18", "da19", "da20", "drinkage", "punish", "miles", "unemp", "log_income"]
table = pd.DataFrame({f"({j})": globals()[f"sec10_6_mod{j}"].params.reindex(keep) for j in range(1, 8)})
print(table.round(3).astype(object).fillna(""))
print("N:", [globals()[f"sec10_6_mod{j}"].nobs for j in range(1, 8)])

# %% [markdown]
# R: `linearHypothesis(fat_mod4, ..., vcov. = vcovHC, type = "HC1")`: are
# the drinking-age dummies jointly zero, and the two economic indicators?

# %%
sec10_6_F_age = sp.test(sec10_6_mod4, "da18 = 0, da19 = 0, da20 = 0")
sec10_6_F_econ = sp.test(sec10_6_mod4, "log_income = 0, unemp = 0")
for k, t in (("drinking age", sec10_6_F_age), ("economic indicators", sec10_6_F_econ)):
    print(f"{k}: F = {t['statistic']:.3f}, p = {t['pvalue']:.4g}")

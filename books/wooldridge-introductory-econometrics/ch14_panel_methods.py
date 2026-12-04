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
# # Chapter 14 — Advanced Panel Data Methods
#
# Wooldridge, *Introductory Econometrics: A Modern Approach* (7th ed.), Chapter 14,
# re-estimated with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Each example lists the Stata command it replaces; the do-file
# [`stata/ch14.do`](stata/ch14.do) runs the same examples, and
# [`parity/PARITY.md`](parity/PARITY.md) compares the two number by number.
#
# Data come from the [`wooldridge`](https://pypi.org/project/wooldridge/) package,
# the same files as Stata's `bcuse`.
#
# All panel estimators go through one function, `sp.panel(data, formula,
# entity=..., time=..., method=...)`, with `method` one of `"pooled"`, `"fe"`,
# `"re"`, `"fd"`, `"mundlak"`, ... In Stata the panel is declared once with
# `xtset id year`.
#
# Original code for this chapter:
# [`upfie/Python/14/`](original/upfie/Python/14/)
# ([sources and licence](original/README.md)).

# %%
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
# ## Example 14.1 — Effect of job training on firm scrap rates
#
# Michigan manufacturing firms, 1987–1989. The fixed-effects (within) estimator
# removes each firm's time-constant productivity. `grant` is a job-training grant
# this year and `grant_1` one last year.
#
# Stata: `xtset fcode year` then `xtreg lscrap d88 d89 grant grant_1, fe`

# %%
jtrain = textbook_data("jtrain")
ex14_1 = sp.panel(jtrain, "lscrap ~ d88 + d89 + grant + grant_1",
                  entity="fcode", time="year", method="fe")
print(ex14_1.summary())

# %% [markdown]
# A grant received last year lowers the scrap rate by about
# $100\,[\exp(-0.422) - 1] \approx -34$ percent. Only firms with scrap data in
# all years enter: 54 firms, 162 observations.
#
# ### The dummy variable regression
#
# Putting a dummy for every firm into pooled OLS gives exactly the FE slopes
# (Section 14.1); only the reported $R^2$ and the number of parameters differ.
#
# Stata: `regress lscrap d88 d89 grant grant_1 i.fcode`

# %%
lsdv = sp.regress("lscrap ~ d88 + d89 + grant + grant_1 + C(fcode)", data=jtrain)
print(lsdv.params[["d88", "d89", "grant", "grant_1"]])
print(ex14_1.params)

# %% [markdown]
# ### Without the lagged grant
#
# If the grant only works with a lag, dropping `grant_1` hides the effect.
#
# Stata: `xtreg lscrap d88 d89 grant, fe`

# %%
ex14_1_nolag = sp.panel(jtrain, "lscrap ~ d88 + d89 + grant",
                        entity="fcode", time="year", method="fe")
print(ex14_1_nolag.summary())

# %% [markdown]
# The contemporaneous grant effect is now only about −0.08 and insignificant.
#
# ## Example 14.2 — Has the return to education changed over time?
#
# Education is constant for these men (1980–1987), so its level effect is
# absorbed by the fixed effect. Its interactions with the year dummies are not:
# they measure how the return to education changed relative to 1980.
#
# Stata: `gen d8Neduc = d8N*educ` for N = 1..7, then
# `xtreg lwage married union d81-d87 d81educ-d87educ, fe`

# %%
wagepan = woo.data("wagepan")
years = [f"d8{k}" for k in range(1, 8)]
for d in years:
    wagepan[f"{d}educ"] = wagepan[d] * wagepan["educ"]
inter = [f"{d}educ" for d in years]

ex14_2 = sp.panel(wagepan, "lwage ~ married + union + " + " + ".join(years + inter),
                  entity="nr", time="year", method="fe")
print(ex14_2.summary())

# %% [markdown]
# By 1987 the return to a year of education is about 3 percentage points higher
# than in 1980, but the interactions are not jointly significant:
#
# Stata: `testparm d81educ-d87educ`

# %%
ex14_2_ftest = sp.test(ex14_2, [f"{v}=0" for v in inter])
print(ex14_2_ftest)

# %% [markdown]
# ## Example 14.3 — Fixed effects with an unbalanced panel
#
# Back to the scrap-rate data of Example 14.1, now controlling for firm size
# with log sales and log employment. Sales or employment are missing for some
# firm-years, so the panel becomes unbalanced; FE uses every firm observed at
# least twice.
#
# Stata: `xtreg lscrap d88 d89 grant grant_1 lsales lemploy, fe`

# %%
ex14_3 = sp.panel(jtrain, "lscrap ~ d88 + d89 + grant + grant_1 + lsales + lemploy",
                  entity="fcode", time="year", method="fe")
print(ex14_3.summary())

# %% [markdown]
# Both grant effects grow somewhat in magnitude once firm size is held fixed:
# the lagged grant now lowers the scrap rate by about
# $100\,[\exp(-0.536) - 1] \approx -41$ percent, on 148 observations.

# %% [markdown]
# ## Example 14.4 — A wage equation using panel data
#
# The same wage equation by pooled OLS, random effects and fixed effects. Race,
# ethnicity and education are constant over time, so FE cannot estimate them;
# experience rises by one each year for everyone, so its linear term is
# collinear with the year dummies under FE.
#
# Stata: `regress lwage educ black hisp exper expersq married union d81-d87`,
# `xtreg ..., re` and `xtreg lwage expersq married union d81-d87, fe`

# %%
rhs_all = "educ + black + hisp + exper + expersq + married + union + " + " + ".join(years)
rhs_fe = "expersq + married + union + " + " + ".join(years)

ex14_4_pooled = sp.panel(wagepan, "lwage ~ " + rhs_all, entity="nr", time="year", method="pooled")
ex14_4_re = sp.panel(wagepan, "lwage ~ " + rhs_all, entity="nr", time="year", method="re")
ex14_4_fe = sp.panel(wagepan, "lwage ~ " + rhs_fe, entity="nr", time="year", method="fe")
print(sp.regtable(ex14_4_pooled, ex14_4_re, ex14_4_fe,
                  keep=["educ", "black", "hisp", "exper", "expersq", "married", "union"],
                  model_labels=["Pooled OLS", "Random effects", "Fixed effects"]))

# %% [markdown]
# The marriage premium falls from about 10.8% (pooled) to 6.4% (RE) to 4.7%
# (FE): much of the pooled premium reflects who marries, not marriage itself.
# The union premium falls the same way. RE is closer to FE than to pooled OLS
# because its quasi-demeaning parameter $\hat\theta \approx 0.64$ is closer to
# one than to zero.
#
# ### Hausman test: FE or RE?
#
# Under the RE assumptions both estimators are consistent and RE is efficient;
# a large statistic says the unobserved effect is correlated with the
# regressors, so FE is preferred. `sp.hausman(consistent, efficient)` compares
# the coefficients the two fitted models share (here the ten time-varying ones).
#
# Stata: `xtreg ..., fe` / `estimates store fe` / `xtreg ..., re` /
# `estimates store re` / `hausman fe re`

# %%
ex14_4_hausman = sp.hausman(ex14_4_fe, ex14_4_re)
print(ex14_4_hausman["interpretation"])
print("V_FE - V_RE not positive semi-definite:", ex14_4_hausman["psd_violation"])

# %% [markdown]
# As in Stata, the difference of the two covariance matrices is not positive
# semi-definite here, so the statistic should be read with care; the CRE test
# below is a robust alternative. (The shortcut `ex14_4_fe.hausman_test()`
# refits RE on the FE regressors only, without `educ`, `black`, `hisp` and
# `exper`, and so tests a different RE model.)

# %% [markdown]
# ### Cluster-robust standard errors
#
# The usual FE standard errors assume the idiosyncratic errors are serially
# uncorrelated. Clustering by person allows any correlation within a person.
#
# Stata: `xtreg lwage expersq married union d81-d87, fe vce(cluster nr)`

# %%
ex14_4_fe_cluster = sp.panel(wagepan, "lwage ~ " + rhs_fe, entity="nr", time="year",
                             method="fe", cluster="nr")
print(sp.regtable(ex14_4_fe, ex14_4_fe_cluster, keep=["expersq", "married", "union"],
                  model_labels=["Usual", "Clustered"]))

# %% [markdown]
# The clustered standard errors are noticeably larger: the usual ones overstate
# precision.
#
# ## Section 14.3 — The correlated random effects approach
#
# Mundlak's device: add the person-level means of the time-varying regressors to
# a random-effects regression. Their coefficients reproduce the FE slopes
# exactly, and the model still estimates the time-constant variables. (The
# means of the year dummies are the same for everyone in a balanced panel, so
# StatsPAI leaves them out.)
#
# Stata: `egen mean_X = mean(X), by(nr)` for X in expersq, married, union, then
# `xtreg lwage expersq married union d81-d87 educ black hisp mean_expersq mean_married mean_union, re`

# %%
sec14_3_cre = sp.panel(wagepan, "lwage ~ " + rhs_fe + " + educ + black + hisp",
                       entity="nr", time="year", method="mundlak")
print(sec14_3_cre.summary())
print(sec14_3_cre.params[["expersq", "married", "union"]], ex14_4_fe.params[["expersq", "married", "union"]], sep="\n\n")

# %% [markdown]
# A Wald test that the three means are zero is a robust form of the Hausman test:
#
# Stata: `test mean_expersq mean_married mean_union`

# %%
sec14_3_cre_test = sp.test(sec14_3_cre, ["_mean_expersq=0", "_mean_married=0", "_mean_union=0"])
print(sec14_3_cre_test)

# %% [markdown]
# ### Airline fares and market concentration
#
# The AIRFARE data (used in the Chapter 14 computer exercises) follow 1,149
# routes from 1997 to 2000. `concen` is the largest carrier's market share;
# route distance is constant, so FE drops it. Pooled OLS, RE, FE and CRE:
#
# Stata: `xtset id year`, `regress lfare concen ldist ldistsq y98 y99 y00`,
# `xtreg ..., re`, `xtreg lfare concen y98 y99 y00, fe`, and the CRE regression
# with `mean_concen`.

# %%
airfare = woo.data("airfare")
air_rhs = "concen + ldist + ldistsq + y98 + y99 + y00"
sec14_3_air_pooled = sp.panel(airfare, "lfare ~ " + air_rhs, entity="id", time="year", method="pooled")
sec14_3_air_re = sp.panel(airfare, "lfare ~ " + air_rhs, entity="id", time="year", method="re")
sec14_3_air_fe = sp.panel(airfare, "lfare ~ concen + y98 + y99 + y00", entity="id", time="year", method="fe")
sec14_3_air_cre = sp.panel(airfare, "lfare ~ concen + y98 + y99 + y00 + ldist + ldistsq",
                           entity="id", time="year", method="mundlak")
print(sp.regtable(sec14_3_air_pooled, sec14_3_air_re, sec14_3_air_fe, sec14_3_air_cre,
                  keep=["concen", "ldist", "ldistsq"],
                  model_labels=["Pooled", "RE", "FE", "CRE"]))

# %% [markdown]
# Ten more points of concentration raise fares by about 3.6% under pooled OLS
# but by about 1.7% once route effects are removed (FE = CRE).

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
# # Chapter 13 — Pooling Cross Sections across Time: Simple Panel Data Methods
#
# Wooldridge, *Introductory Econometrics: A Modern Approach* (7th ed.), Chapter 13,
# re-estimated with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Each example lists the Stata command it replaces; the do-file
# [`stata/ch13.do`](stata/ch13.do) runs the same examples, and
# [`parity/PARITY.md`](parity/PARITY.md) compares the two number by number.
#
# Data come from the [`wooldridge`](https://pypi.org/project/wooldridge/) package,
# the same files as Stata's `bcuse`.
#
# Original code for this chapter:
# [`upfie/Python/13/`](original/upfie/Python/13/)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
import wooldridge as woo

# %% [markdown]
# ## Example 13.1 — Women's fertility over time
#
# A pooled cross section of women interviewed every other year from 1972 to
# 1984. The year dummies (base 1972) pick up the drop in fertility that the
# other regressors leave unexplained.
#
# Stata: `regress kids educ age agesq black east northcen west farm othrural town smcity y74 y76 y78 y80 y82 y84`

# %%
fertil1 = woo.data("fertil1")
ex13_1 = sp.regress(
    "kids ~ educ + age + agesq + black + east + northcen + west + farm + othrural"
    " + town + smcity + y74 + y76 + y78 + y80 + y82 + y84",
    data=fertil1,
)
print(ex13_1.summary())

# %% [markdown]
# Holding education and the other factors fixed, a woman in 1984 has about half
# a child fewer than one in 1972. The year dummies are jointly significant:
#
# Stata: `test y74 y76 y78 y80 y82 y84`

# %%
ex13_1_ftest = sp.test(ex13_1, ["y74=0", "y76=0", "y78=0", "y80=0", "y82=0", "y84=0"])
print(ex13_1_ftest)

# %% [markdown]
# ## Example 13.2 — Changes in the return to education and the gender wage gap
#
# CPS samples of 1978 and 1985. Interacting `y85` with `educ` and `female` lets
# the return to education and the gender gap change between the two years.
#
# Stata: `regress lwage y85 educ y85educ exper expersq union female y85fem`

# %%
cps78_85 = woo.data("cps78_85")
ex13_2 = sp.regress(
    "lwage ~ y85 + educ + y85educ + exper + expersq + union + female + y85fem",
    data=cps78_85,
)
print(ex13_2.summary())

# %% [markdown]
# The return to a year of education rose by about 1.85 percentage points, and
# the gender gap narrowed by about 8.5 log points, between 1978 and 1985.
#
# ## Example 13.3 — Effect of a garbage incinerator's location on housing prices
#
# Houses in North Andover, Massachusetts, sold in 1978 (before the incinerator
# was rumoured) and 1981 (after construction began). `nearinc` marks houses
# near the site; `rprice` is the price in 1978 dollars.
#
# Stata: `regress rprice nearinc if year == 1981` and `... if year == 1978`

# %%
kielmc = woo.data("kielmc")
ex13_3_1981 = sp.regress("rprice ~ nearinc", data=kielmc[kielmc["year"] == 1981])
ex13_3_1978 = sp.regress("rprice ~ nearinc", data=kielmc[kielmc["year"] == 1978])
print(ex13_3_1981.params, ex13_3_1978.params, sep="\n\n")

# %% [markdown]
# Houses near the site were already cheaper in 1978. The difference-in-differences
# estimator nets that out: the effect is the coefficient on `y81nrinc`
# (`y81 × nearinc`).
#
# Stata: `regress rprice y81 nearinc y81nrinc`

# %%
ex13_3_did = sp.regress("rprice ~ y81 + nearinc + y81nrinc", data=kielmc)
print(ex13_3_did.summary())

# %% [markdown]
# The by-hand difference of the four means gives the same number:

# %%
m = kielmc.groupby(["y81", "nearinc"])["rprice"].mean()
print(f"(1981 near - 1981 far) - (1978 near - 1978 far) = {(m[1, 1] - m[1, 0]) - (m[0, 1] - m[0, 0]):.2f}")

# %% [markdown]
# Adding the house's age, then a fuller set of house characteristics:
#
# Stata: `regress rprice y81 nearinc y81nrinc age agesq` and
# `regress rprice y81 nearinc y81nrinc age agesq intst land area rooms baths`

# %%
ex13_3_age = sp.regress("rprice ~ y81 + nearinc + y81nrinc + age + agesq", data=kielmc)
ex13_3_full = sp.regress(
    "rprice ~ y81 + nearinc + y81nrinc + age + agesq + intst + land + area + rooms + baths",
    data=kielmc,
)
print(sp.regtable(ex13_3_did, ex13_3_age, ex13_3_full,
                  keep=["y81", "nearinc", "y81nrinc"],
                  model_labels=["(1)", "(2)", "(3)"]))

# %% [markdown]
# In logs the effect reads as a percentage (about −6.3% without controls):
#
# Stata: `regress lrprice y81 nearinc y81nrinc`

# %%
ex13_3_log = sp.regress("lrprice ~ y81 + nearinc + y81nrinc", data=kielmc)
print(ex13_3_log.summary())

# %% [markdown]
# ## Example 13.4 — Effect of worker compensation laws on weeks out of work
#
# Meyer, Viscusi and Durbin (1995): in July 1980 Kentucky raised the cap on
# weekly benefits, which binds only for high earners. The treatment group is
# `highearn`, the period dummy is `afchnge`, and the effect is `afhigh`.
#
# Stata: `regress ldurat afchnge highearn afhigh if ky == 1`

# %%
injury = woo.data("injury")
ky = injury[injury["ky"] == 1]
ex13_4 = sp.regress("ldurat ~ afchnge + highearn + afhigh", data=ky)
print(ex13_4.summary())

# %% [markdown]
# The cap increase lengthened time out of work for high earners by about 19%.
# With demographic, industry and injury-type controls:
#
# Stata: `regress ldurat afchnge highearn afhigh male married head neck upextr trunk lowback lowextr occdis manuf construc if ky == 1`

# %%
ex13_4_controls = sp.regress(
    "ldurat ~ afchnge + highearn + afhigh + male + married + head + neck + upextr"
    " + trunk + lowback + lowextr + occdis + manuf + construc",
    data=ky,
)
print(ex13_4_controls.summary())

# %% [markdown]
# The estimate rises a little, to about 0.23, and the $R^2$ stays small: the law
# explains little of the variation in durations, which does not make the effect
# less credible. (Missing injury and industry codes drop the sample from 5,626
# to 5,349.)
#
# ## Example 13.5 — Sleeping versus working
#
# A two-period panel (1975 and 1981). Differencing removes each person's fixed
# taste for sleep; the `c*` columns are the 1981 − 1975 changes.
#
# Stata: `regress cslpnap ctotwrk ceduc cmarr cyngkid cgdhlth`

# %%
slp75_81 = woo.data("slp75_81")
ex13_5 = sp.regress("cslpnap ~ ctotwrk + ceduc + cmarr + cyngkid + cgdhlth", data=slp75_81)
print(ex13_5.summary())

# %% [markdown]
# One more hour of work a week reduces sleep by about 0.23 hours; the other
# changes are individually and jointly insignificant.
#
# Stata: `test ceduc cmarr cyngkid cgdhlth`

# %%
ex13_5_ftest = sp.test(ex13_5, ["ceduc=0", "cmarr=0", "cyngkid=0", "cgdhlth=0"])
print(ex13_5_ftest)

# %% [markdown]
# ## Example 13.6 — Crime rates and unemployment
#
# Forty-six cities observed in 1982 and 1987. A single cross section gives a
# wrong-signed, insignificant unemployment effect:
#
# Stata: `regress crmrte unem if d87 == 1`

# %%
crime2 = woo.data("crime2")
ex13_6_1987 = sp.regress("crmrte ~ unem", data=crime2[crime2["d87"] == 1])
print(ex13_6_1987.summary())

# %% [markdown]
# Pooling both years with a year dummy does not help, because the city effect is
# still in the error:
#
# Stata: `regress crmrte d87 unem`

# %%
ex13_6_pooled = sp.regress("crmrte ~ d87 + unem", data=crime2)
print(ex13_6_pooled.summary())

# %% [markdown]
# First differencing removes the city effect. `ccrmrte` and `cunem` are the
# 1982–1987 changes, defined on the 1987 rows only (the 1982 rows are missing
# and dropped).
#
# Stata: `regress ccrmrte cunem`

# %%
ex13_6_fd = sp.regress("ccrmrte ~ cunem", data=crime2)
print(ex13_6_fd.summary())

# %% [markdown]
# Now a one-point rise in unemployment raises the crime rate by about 2.2
# crimes per 1,000 people, and the effect is significant. The heteroskedasticity-
# robust standard error tells the same story:
#
# Stata: `regress ccrmrte cunem, vce(robust)`

# %%
ex13_6_fd_robust = sp.regress("ccrmrte ~ cunem", data=crime2, robust="hc1")
print(ex13_6_fd_robust.summary())

# %% [markdown]
# ## Example 13.7 — Effect of drunk driving laws on traffic fatalities
#
# Changes between 1985 and 1990 for the 50 states and DC. `copen` and `cadmn`
# are the changes in an open-container law and an administrative per se law.
#
# Stata: `regress cdthrte copen cadmn`

# %%
traffic1 = woo.data("traffic1")
ex13_7 = sp.regress("cdthrte ~ copen + cadmn", data=traffic1)
print(ex13_7.summary())

# %% [markdown]
# Adopting an open-container law lowers the death rate by about 0.42 deaths per
# 100 million miles driven; the administrative law effect is smaller and not
# significant.
#
# ## Example 13.8 — Effect of enterprise zones on unemployment claims
#
# Twenty-two Indiana cities, 1980–1988. `guclms` is the change in
# log(unemployment claims) and `cez` the change in the enterprise-zone dummy;
# the year dummies (base 1981, the first differenced year) absorb aggregate
# shocks.
#
# Stata: `regress guclms d82 d83 d84 d85 d86 d87 d88 cez`

# %%
ezunem = woo.data("ezunem")
ex13_8 = sp.regress("guclms ~ d82 + d83 + d84 + d85 + d86 + d87 + d88 + cez", data=ezunem)
print(ex13_8.summary())

# %% [markdown]
# An enterprise zone cuts unemployment claims by about
# $100\,[\exp(-0.182) - 1] \approx -16.6$ percent.
#
# ## Example 13.9 — County crime rates in North Carolina
#
# Ninety counties, 1981–1987. The first-differenced equation (the `c*` columns)
# keeps an intercept and the year dummies 1983–1987.
#
# Stata: `regress clcrmrte d83 d84 d85 d86 d87 clprbarr clprbcon clprbpri clavgsen clpolpc`

# %%
crime4 = woo.data("crime4")
fd_formula = ("clcrmrte ~ d83 + d84 + d85 + d86 + d87 + clprbarr + clprbcon"
              " + clprbpri + clavgsen + clpolpc")
ex13_9 = sp.regress(fd_formula, data=crime4)
print(ex13_9.summary())

# %% [markdown]
# Higher probabilities of arrest, conviction and imprisonment all lower crime;
# sentence length does not. The positive police effect is likely reverse
# causality: counties hire police when crime rises.
#
# Differenced errors may be heteroskedastic and serially correlated within a
# county, so the robust and the cluster-robust standard errors are worth a look:
#
# Stata: `regress ... , vce(robust)` and `regress ... , vce(cluster county)`

# %%
ex13_9_robust = sp.regress(fd_formula, data=crime4, robust="hc1")
ex13_9_cluster = sp.regress(fd_formula, data=crime4, cluster="county")
print(sp.regtable(ex13_9, ex13_9_robust, ex13_9_cluster,
                  keep=["clprbarr", "clprbcon", "clprbpri", "clavgsen", "clpolpc"],
                  model_labels=["Usual", "Robust", "Cluster"]))

# %% [markdown]
# ### The same model with `sp.panel(method="fd")`
#
# `sp.panel` differences the level variables itself, between consecutive years
# of each county. It fits the differenced equation without a constant, so the
# year dummies enter in levels (1982–1987; base 1981). The slopes are the same
# as above; only the parameterization of the time effects differs.
#
# Stata: `xtset county year` then
# `regress D.(lcrmrte d82 d83 d84 d85 d86 d87 lprbarr lprbconv lprbpris lavgsen lpolpc), noconstant`

# %%
sec13_9_fd = sp.panel(
    crime4,
    "lcrmrte ~ d82 + d83 + d84 + d85 + d86 + d87 + lprbarr + lprbconv + lprbpris + lavgsen + lpolpc",
    entity="county", time="year", method="fd",
)
print(sec13_9_fd.summary())

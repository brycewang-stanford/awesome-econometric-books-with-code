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
# # Chapter 9 — Difference-in-Differences
#
# Scott Cunningham, *Causal Inference: The Mixtape* (2021), Chapter 9, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch09.do`](stata/ch09.do) runs the book's Stata code;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# These regressions carry dozens of fixed-effect and trend dummies, several of
# them collinear, so the parity check compares the coefficients the book
# reports: the treatment effect, the event-study leads and lags, and the
# repeal-by-year interactions.

# %%
import matplotlib.pyplot as plt
import pandas as pd
import statspai as sp
from mixtape_data import read_data

# %% [markdown]
# ## 9.1 — Castle doctrine laws and homicides (Cheng and Hoekstra 2013)
#
# Stata (`castle_1.do`):
# ```stata
# global lintrend trend_1-trend_51           // state linear trends
# global region r20001-r20104                // region-by-year dummies
# global xvar l_police unemployrt poverty l_income l_prisoner l_lagprisoner $demo $spending
# xi: xtreg l_homicide i.year $region $xvar $lintrend post [aweight=popwt], fe vce(cluster sid)
# ```
# `r20001-r20104` is a Stata variable range: every column from `r20001` to
# `r20104` in the order of the file.

# %%
castle = read_data("castle.dta")
cols = list(castle.columns)


def var_range(first, last):
    """Stata's first-last varlist: the columns between two names, inclusive."""
    return cols[cols.index(first): cols.index(last) + 1]


region = var_range("r20001", "r20104")
lintrend = var_range("trend_1", "trend_51")
demo = ["blackm_15_24", "whitem_15_24", "blackm_25_44", "whitem_25_44"]
spending = ["l_exp_subsidy", "l_exp_pubwelfare"]
xvar = ["l_police", "unemployrt", "poverty", "l_income", "l_prisoner", "l_lagprisoner"] + demo + spending

dd = sp.panel(castle, "l_homicide ~ C(year) + " + " + ".join(region + xvar + lintrend + ["post"]),
              entity="sid", time="year", method="fe", weights="popwt", cluster="sid")
ex9_1_post, ex9_1_post_se, ex9_1_n = dd.params["post"], dd.std_errors["post"], dd.nobs
print(f"castle doctrine: {ex9_1_post:.4f} (SE {ex9_1_post_se:.4f}), N = {ex9_1_n}")

# %% [markdown]
# Stand-your-ground laws raised homicides by about 8 percent.
#
# ## 9.2 — Event study (`castle_2.do`, `castle_3.do`)
#
# ```stata
# xi: xtreg l_homicide i.year $region lead9 ... lead1 lag1-lag5 [aweight=popwt], fe vce(cluster sid)
# ```
# The year of adoption (`lag0`) is the omitted category.

# %%
leads = [f"lead{k}" for k in range(9, 0, -1)]
lags = [f"lag{k}" for k in range(1, 6)]
es = sp.panel(castle, "l_homicide ~ C(year) + " + " + ".join(region + leads + lags),
              entity="sid", time="year", method="fe", weights="popwt", cluster="sid")
event = pd.DataFrame({"b": es.params[leads + lags], "se": es.std_errors[leads + lags]})
event["time"] = list(range(-9, 0)) + list(range(1, 6))
# one variable per coefficient (ex9_2_lead9, ex9_2_lead9_se, ...) for the parity check
for term, row in event.iterrows():
    globals()[f"ex9_2_{term}"], globals()[f"ex9_2_{term}_se"] = row["b"], row["se"]

plot = pd.concat([event, pd.DataFrame({"b": [0.0], "se": [0.0], "time": [0]})]).sort_values("time")
plt.errorbar(plot["time"], plot["b"], yerr=1.96 * plot["se"], fmt="D", capsize=3)
plt.axhline(0, color="black", lw=0.8)
plt.axvline(-0.5, ls=":", color="gray")
plt.xlabel("Years before and after castle doctrine expansion")
plt.ylabel("Log murders")
plt.show()

# %% [markdown]
# ## 9.3 — Goodman-Bacon decomposition (`castle_5.do`)
#
# ```stata
# areg l_homicide post i.year, a(sid) robust
# ddtiming l_homicide post, i(sid) t(year)      // or: bacondecomp l_homicide post, ddetail
# ```
# The two-way fixed-effects estimate is a weighted average of every 2×2
# comparison. Most of the weight here comes from treated-versus-never-treated
# comparisons; the rest compares early and late adopters, including the
# "forbidden" comparisons that use already-treated states as controls.

# %%
twfe = sp.regress("l_homicide ~ post + C(year) + C(sid)", data=castle, robust="hc1")
ex9_3_twfe, ex9_3_twfe_se = twfe.params["post"], twfe.std_errors["post"]

bacon = sp.bacon_decomposition(castle, y="l_homicide", treat="post", time="year", id="sid")
summary = bacon["summary"].set_index("type")
print(summary)
ex9_3_bacon = bacon.estimate
never = summary.loc["Treated vs Untreated"]
timing = summary.drop("Treated vs Untreated")
ex9_3_never_beta, ex9_3_never_weight = never["estimate"], never["weight"]
ex9_3_timing_weight = timing["weight"].sum()
ex9_3_timing_beta = (timing["estimate"] * timing["weight"]).sum() / ex9_3_timing_weight
print(f"TWFE {ex9_3_twfe:.4f} = {ex9_3_never_weight:.3f} x {ex9_3_never_beta:.4f} (vs never treated) "
      f"+ {ex9_3_timing_weight:.3f} x {ex9_3_timing_beta:.4f} (timing comparisons)")

# %% [markdown]
# ## 9.4 — Abortion legalization and gonorrhea: DD (Cunningham and Cornwell 2013)
#
# Five states repealed their abortion bans around 1970, three years before
# *Roe v. Wade*. Stata (`abortion_dd.do`), for black women aged 15–19:
# ```stata
# xi: reg lnr i.repeal*i.year i.fip acc ir pi alcohol crack poverty income ur ///
#     if bf15==1 [aweight=totpop], cluster(fip)
# ```
# One state-year has a population of zero. Stata drops zero analytic weights
# silently; `sp.regress` refuses them, so that row is dropped explicitly.

# %%
abortion = read_data("abortion.dta")
controls = "acc + ir + pi + alcohol + crack + poverty + income + ur"
bf15 = abortion[(abortion.bf15 == 1) & (abortion.totpop > 0)]
dd_abortion = sp.regress(f"lnr ~ C(repeal)*C(year) + C(fip) + {controls}", data=bf15,
                         weights="totpop", cluster="fip")
ex9_4_n = dd_abortion.nobs
years = range(1986, 2001)
dd_terms = {y: f"C(repeal)[T.1.0]:C(year)[T.{y}.0]" for y in years}
for y, term in dd_terms.items():
    globals()[f"ex9_4_dd_{y}"] = dd_abortion.params[term]
    globals()[f"ex9_4_dd_{y}_se"] = dd_abortion.std_errors[term]


def coefplot(result, terms, title):
    b = pd.Series({y: result.params[t] for y, t in terms.items()})
    se = pd.Series({y: result.std_errors[t] for y, t in terms.items()})
    plt.errorbar(b.index, b, yerr=1.96 * se, fmt="o", capsize=3)
    plt.axhline(0, color="black", lw=0.8)
    plt.axvspan(1985.5, 1992.5, color="lightblue", alpha=0.3)
    plt.title(title)
    plt.show()


coefplot(dd_abortion, dd_terms, "Repeal × year, black women 15–19")

# %% [markdown]
# Gonorrhea falls in the repeal states for the cohorts born after repeal and
# the gap closes once *Roe* reaches everyone else, the pattern the abortion
# selection hypothesis predicts.
#
# ## 9.5 — Triple differences: 15–19 against 25–29 year-olds
#
# Stata (`abortion_ddd.do`):
# ```stata
# gen yr = (repeal) & (younger==1)
# xi: reg lnr i.repeal*i.year i.younger*i.repeal i.younger*i.year i.yr*i.year i.fip*t ///
#     acc pi ir alcohol crack poverty income ur ///
#     if bf==1 & (age==15 | age==25) [aweight=totpop], cluster(fip)
# ```

# %%
abortion["yr"] = ((abortion.repeal != 0) & (abortion.younger == 1)).astype(int)
bf = abortion[(abortion.wht == 0) & (abortion.male == 0) & abortion.age.isin([15, 25])
              & (abortion.totpop > 0)]
ddd = sp.regress("lnr ~ C(repeal)*C(year) + C(younger)*C(repeal) + C(younger)*C(year)"
                 " + C(yr)*C(year) + C(fip)*t + acc + pi + ir + alcohol + crack + poverty"
                 " + income + ur", data=bf, weights="totpop", cluster="fip")
ex9_5_n = ddd.nobs
ddd_terms = {y: f"C(yr)[T.1]:C(year)[T.{y}.0]" for y in years}
for y, term in ddd_terms.items():
    globals()[f"ex9_5_ddd_{y}"] = ddd.params[term]
    globals()[f"ex9_5_ddd_{y}_se"] = ddd.std_errors[term]
coefplot(ddd, ddd_terms, "Repeal × 15–19 × year (DDD), black women")

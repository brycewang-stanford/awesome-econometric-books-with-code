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
#
# Original code for this chapter:
# [`abortion_dd.do`](original/Do/abortion_dd.do),
# [`abortion_dd2.do`](original/Do/abortion_dd2.do),
# [`abortion_ddd.do`](original/Do/abortion_ddd.do),
# [`abortion_ddd2.do`](original/Do/abortion_ddd2.do),
# [`baker.do`](original/Do/baker.do),
# [`castle_1.do`](original/Do/castle_1.do),
# [`castle_2.do`](original/Do/castle_2.do),
# [`castle_3.do`](original/Do/castle_3.do),
# [`castle_4.do`](original/Do/castle_4.do) and
# [`castle_5.do`](original/Do/castle_5.do)
# ([sources and licence](original/README.md)). The R and Python versions have
# the same names in [`R/`](original/R/) and [`python/`](original/python/).

# %%
import matplotlib.pyplot as plt
import numpy as np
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
# silently; the script drops that row explicitly (`sp.regress` 1.48.0 also
# drops it, with the same N).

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

# %% [markdown]
# ## 9.6 — The same DD and DDD for black women aged 20–24 (`abortion_dd2.do`, `abortion_ddd2.do`)
#
# If repeal lowered gonorrhea through cohort selection, the effect should move
# with the treated cohorts as they age: for 20–24 year-olds it should appear
# later than for 15–19 year-olds.
#
# Stata:
# ```stata
# xi: reg lnr i.repeal*i.year i.fip acc ir pi alcohol crack poverty income ur ///
#     if (race==2 & sex==2 & age==20) [aweight=totpop], cluster(fip)
# gen younger2 = age == 20
# gen yr2 = (repeal==1) & (younger2==1)
# xi: reg lnr i.repeal*i.year i.younger2*i.repeal i.younger2*i.year i.yr2*i.year i.fip*t ///
#     acc pi ir alcohol crack poverty income ur ///
#     if bf==1 & (age==20 | age==25) [aweight=totpop], cluster(fip)
# ```

# %%
bf20 = abortion[(abortion.race == 2) & (abortion.sex == 2) & (abortion.age == 20)
                & (abortion.totpop > 0)]
dd20 = sp.regress(f"lnr ~ C(repeal)*C(year) + C(fip) + {controls}", data=bf20,
                  weights="totpop", cluster="fip")
ex9_6_n = dd20.nobs
for y, term in dd_terms.items():
    globals()[f"ex9_6_dd_{y}"] = dd20.params[term]
    globals()[f"ex9_6_dd_{y}_se"] = dd20.std_errors[term]
coefplot(dd20, dd_terms, "Repeal × year, black women 20–24")

# %%
abortion["younger2"] = (abortion.age == 20).astype(int)
abortion["yr2"] = ((abortion.repeal == 1) & (abortion.younger2 == 1)).astype(int)
bf2025 = abortion[(abortion.wht == 0) & (abortion.male == 0) & abortion.age.isin([20, 25])
                  & (abortion.totpop > 0)]
ddd20 = sp.regress("lnr ~ C(repeal)*C(year) + C(younger2)*C(repeal) + C(younger2)*C(year)"
                   " + C(yr2)*C(year) + C(fip)*t + acc + pi + ir + alcohol + crack + poverty"
                   " + income + ur", data=bf2025, weights="totpop", cluster="fip")
ex9_7_n = ddd20.nobs
ddd20_terms = {y: f"C(yr2)[T.1]:C(year)[T.{y}.0]" for y in years}
for y, term in ddd20_terms.items():
    globals()[f"ex9_7_ddd_{y}"] = ddd20.params[term]
    globals()[f"ex9_7_ddd_{y}_se"] = ddd20.std_errors[term]
coefplot(ddd20, ddd20_terms, "Repeal × 20–24 × year (DDD), black women")

# %% [markdown]
# ## 9.7 — Why TWFE fails with staggered timing: Baker's simulation (`baker.do`; illustration, no parity)
#
# 1,000 firms in 40 states, 1980–2009. Four groups of states adopt in 1986,
# 1992, 1998 and 2004, so every firm is eventually treated. Two outcomes:
#
# * `y2`: a constant effect $te_g$ (about 10, 8, 6 and 4 by group);
# * `y`: an effect that grows each year, $te_g \times (year - t_g + 1)$.
#
# Stata draws the data with `set seed 20200403`; NumPy's generator gives
# different draws of the same process.

# %%
rng = np.random.default_rng(20200403)
firms = pd.DataFrame({"state": np.repeat(np.arange(1, 41), 25)})
firms["firms"] = rng.uniform(0, 5, size=len(firms))    # firm fixed effect
firms["id"] = np.arange(1, len(firms) + 1)
baker = firms.loc[firms.index.repeat(30)].reset_index(drop=True)
baker["n"] = np.tile(np.arange(1, 31), len(firms))
baker["year"] = 1979 + baker["n"]
baker["group"] = pd.cut(baker["state"], [0, 10, 20, 30, 40], labels=[1, 2, 3, 4]).astype(int)
baker["treat_date"] = baker["group"].map({1: 1986, 2: 1992, 3: 1998, 4: 2004})
baker["treat"] = (baker["year"] >= baker["treat_date"]).astype(int)
baker["e"] = rng.normal(0, 0.5 ** 2, size=len(baker))
baker["te"] = rng.normal(baker["group"].map({1: 10, 2: 8, 3: 6, 4: 4}), 0.2 ** 2)
baker["y"] = (baker["firms"] + baker["n"]
              + baker["treat"] * baker["te"] * (baker["year"] - baker["treat_date"] + 1) + baker["e"])
baker["y2"] = baker["firms"] + baker["n"] + baker["te"] * baker["treat"] + baker["e"]

# %% [markdown]
# TWFE with firm and year fixed effects, as `areg y i.year treat, a(id) robust`.
# `sp.feols` with `vcov="hetero"` reproduces `areg`'s robust standard errors;
# `sp.panel(..., robust="robust")` would cluster by firm, as `xtreg, fe
# vce(robust)` does.

# %%
twfe_const = sp.feols("y2 ~ treat + C(year) | id", data=baker, vcov="hetero")
twfe_dyn = sp.feols("y ~ treat + C(year) | id", data=baker, vcov="hetero")
treated = baker["treat"] == 1
truth = pd.Series({
    "constant effect (y2)": baker.loc[treated, "te"].mean(),
    "growing effect (y)": (baker["te"] * (baker["year"] - baker["treat_date"] + 1))[treated].mean(),
})
print(pd.DataFrame({"TWFE": [twfe_const.params["treat"], twfe_dyn.params["treat"]],
                    "true ATT": truth.values}, index=truth.index).round(2))

# %% [markdown]
# With effects that are constant over time (but differ across groups) TWFE
# gives a variance-weighted average of the group effects: 7.0, against an ATT
# of 8.0 that weights each group by its treated years. With effects that grow
# over time it does not even get the sign right. The Goodman-Bacon decomposition shows why: half of
# the weight falls on "later vs earlier treated" comparisons, in which
# already-treated firms, whose effects are still growing, serve as controls.

# %%
baker_bacon = sp.bacon_decomposition(baker, y="y", treat="treat", time="year", id="id")
print(baker_bacon["summary"].round(3))
print(f"TWFE = weighted sum of the 2x2s: {baker_bacon['weighted_sum']:.3f}")

# %% [markdown]
# The book's event study, `areg y i.year dd1-dd23 dd25-dd48, a(id) robust`,
# puts in every lead and lag but −1. With no never-treated firms, relative
# time, calendar time and the firm effects are collinear: a linear trend in
# relative time cannot be separated from the year effects. With the year
# dummies listed first, as `i.year` is in the book, Stata and `sp.panel` both
# drop the last six lags. Which columns go is only a normalisation: list the
# year dummies last and they are dropped instead, every remaining coefficient
# changes, and neither set is interpretable on its own.
#
# Callaway and Sant'Anna's estimator, with the not-yet-treated firms as
# controls, recovers the dynamic effects (it cannot use 2004 onward, when no
# firm is left untreated).

# %%
cs = sp.callaway_santanna(baker, y="y", g="treat_date", t="year", i="id",
                          control_group="notyettreated", estimator="reg")
print(cs.summary())

# %%
es = cs.model_info["event_study"]
baker["rel"] = baker["year"] - baker["treat_date"]
cells = baker[baker["year"] < 2004]          # the ATT(g,t) cells CS can estimate
true_es = (cells[cells["rel"] >= 0].assign(eff=lambda d: d["te"] * (d["rel"] + 1))
           .groupby(["rel", "treat_date"])["eff"].mean()      # each ATT(g, t)
           .groupby("rel").mean())                            # averaged over cohorts
plt.errorbar(es["relative_time"], es["att"], yerr=1.96 * es["se"], fmt="o", ms=3,
             capsize=2, label="Callaway–Sant'Anna")
plt.plot(true_es.index, true_es.values, "r--", label="true effect")
plt.axhline(0, color="black", lw=0.8)
plt.axvline(-0.5, color="gray", ls=":")
plt.xlabel("Years since treatment")
plt.legend()
plt.show()

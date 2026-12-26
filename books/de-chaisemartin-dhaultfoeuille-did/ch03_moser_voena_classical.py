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
# # Moser and Voena (2012): compulsory licensing, a classical design
#
# de Chaisemartin and D'Haultfœuille, *Causal Inference with
# Differences-in-Differences* (Princeton University Press, 2026), Chapter 3
# part of the authors' solution file `Solutions/Moser and Voena 2012/solution.do`
# (SSC package `cc_xd_didtextbook`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch03.do`](stata/ch03.do).
#
# In 1919 the Trading with the Enemy Act let US firms license patents owned
# by German firms. Moser and Voena compare US patenting in the 336 technology
# subclasses with at least one licensed patent (`treatmentgroup`) with the
# 6,912 other subclasses, 1900–1939: one treatment date, so a classical
# design. `twea` is treated × post-1918, `reltimeminusk` and `reltimeplusk`
# are treated × (year = 1919 − k) and treated × (year = 1918 + k).
#
# Original code for this chapter:
# [`Moser and Voena 2012/solution.do`](original/cc_xd_didtextbook/Solutions/Moser%20and%20Voena%202012/solution.do)
# and [`did_book/chapters/ch03.qmd`](original/did_book/chapters/ch03.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

from dd_data import read
from ddfit import Fit, coef, scalars, table

mv = read("moser_voena")
pre_vars = [f"reltimeminus{k}" for k in range(1, 19)]
post_vars = [f"reltimeplus{k}" for k in range(1, 22)]
print(mv.shape, mv["subclass"].nunique(), mv["treatmentgroup"].mean())

# %% [markdown]
# ## 1. Static TWFE regression
#
# ```stata
# xtreg patents twea i.year, fe i(subclass) cluster(subclass)
# reghdfe patents twea, absorb(subclass year) cluster(subclass)
# ```
#
# The two Stata commands give the same coefficient and the same standard
# error: the subclass effects are nested in the clusters, so neither counts
# them in the small-sample correction.

# %%
twfe = sp.hdfe_ols("patents ~ twea | subclass + year", data=mv, cluster="subclass")
ex3_1_xtreg = coef(twfe, ["twea"])
ex3_1_reghdfe = coef(twfe, ["twea"])
print(twfe.params["twea"], twfe.std_errors["twea"])

# %% [markdown]
# ## 2. The TWFE regression is a DID
#
# With one treatment date, the TWFE coefficient equals the coefficient on
# treated × post in a regression on the two group and period indicators.
#
# ```stata
# reg patents treatmentgroup post twea, cluster(subclass)
# ```

# %%
ex3_2_did = sp.regress("patents ~ treatmentgroup + post + twea", data=mv, cluster="subclass")
print(ex3_2_did.params)

# %% [markdown]
# ## 3. Testing randomized treatment
#
# ```stata
# reg patents treatmentgroup if year<=1918, cluster(subclass)
# ```

# %%
ex3_3_random = sp.regress("patents ~ treatmentgroup", data=mv[mv["year"] <= 1918], cluster="subclass")
print(ex3_3_random.params)

# %% [markdown]
# ## 4. Event-study TWFE regression
#
# Eighteen pre-trend estimators (1901–1918, relative to 1919 − 1 = 1918),
# then 21 effects (1919–1939). The book tests the pre-trends jointly,
# computes the condition number of their covariance (a large number means a
# few linear combinations of them are estimated very precisely), and runs a
# sup-t test.
#
# ```stata
# reg patents i.year treatmentgroup reltimeminus* reltimeplus*, cluster(subclass)
# test reltimeminus1 ... reltimeminus18
# matrix V_pre=e(V)[42..59,42..59]
# matrix symeigen X v=V_pre
# di v[1,1]/v[1,18]
# sotable, pnames(reltimeminus1 ... reltimeminus18)
# ```

# %%
es = sp.regress("patents ~ C(year) + treatmentgroup + " + " + ".join(pre_vars + post_vars),
                data=mv, cluster="subclass")
ex3_4_es = coef(es, pre_vars + post_vars)
pretest = sp.test(es, [f"{v} = 0" for v in pre_vars])
ex3_4_pretest = scalars(F=pretest["statistic"], p=pretest["pvalue"])
V_pre = es.cov_params().loc[pre_vars, pre_vars].to_numpy()
ev = np.linalg.eigvalsh(V_pre)
ex3_4_condition = scalars(cond=ev.max() / ev.min())
bands = sp.uniform_bands(es, terms=pre_vars, n_draws=1_000_000, seed=1)
ex3_4_supt_p = bands.attrs["supt_pvalue"]
ex3_4_supt_crit = bands.attrs["crit_uniform"]
print(pretest, "condition number", ex3_4_condition.params["cond"])

# %% [markdown]
# The coefficient on `reltimeplus1` is the simple DID between 1918 and 1919:

# %%
m = mv[mv["year"].isin([1918, 1919])].groupby(["treatmentgroup", "year"])["patents"].mean()
ex3_4_byhand = (m[1, 1919] - m[1, 1918]) - (m[0, 1919] - m[0, 1918])
print(ex3_4_byhand, es.params["reltimeplus1"])

# %% [markdown]
# ## 5. Event study without pre-trend estimators
#
# Dropping the leads and replacing the year effects by year effects for the
# post-period only (`yearpost` is the year after 1918 and 0 before) gives the
# imputation estimators of Borusyak, Jaravel and Spiess, Gardner and Liu et
# al.; so does keeping all the year effects.
#
# ```stata
# reg patents i.yearpost treatmentgroup reltimeplus*, cluster(subclass)
# did_imputation patents subclass year cohort, horizons(0/20) autosample minn(0)
# reg patents i.year treatmentgroup reltimeplus*, cluster(subclass)
# ```

# %%
es_post = sp.regress("patents ~ C(yearpost) + treatmentgroup + " + " + ".join(post_vars),
                     data=mv, cluster="subclass")
ex3_5_es_post = coef(es_post, post_vars)

mv["cohort"] = np.where(mv["treatmentgroup"] == 1, 1919.0, np.nan)
bjs = sp.did_imputation(mv, y="patents", group="subclass", time="year", first_treat="cohort",
                        horizon=list(range(21)), autosample=True, min_n=0)
bjs_es = bjs.detail
ex3_5_bjs = table(bjs_es, "relative_time", list(range(21)), names=[f"tau{k}" for k in range(21)],
                  nobs=int(bjs_es["n_obs"].sum() + bjs.model_info["n_control_obs"]))

es_all = sp.regress("patents ~ C(year) + treatmentgroup + " + " + ".join(post_vars),
                    data=mv, cluster="subclass")
ex3_5_es_allyears = coef(es_all, post_vars)
print(pd.DataFrame({"no leads": es_post.params[post_vars].to_numpy(),
                    "BJS": bjs_es["att"].to_numpy(),
                    "all year FE": es_all.params[post_vars].to_numpy()}, index=post_vars).round(4))

# %% [markdown]
# ## 6. Linear pre-trends the pre-test could miss
#
# The slope of a linear pre-trend that the pre-test (any of the pre-trend
# estimators significant at 5%) would detect half of the time (Roth, 2022).
# As in the book, only six pre-trend estimators enter: `pretrends, numpre(6)`
# takes the first six coefficients of `e(b)` (`reltimeminus1` to
# `reltimeminus6`) as relative times −6 to −1, in that order;
# `num_pre_periods=6` with the same coefficient vector reproduces it, and
# `threshold=1.96` is the command's critical value (the default is 1.959964).
#
# ```stata
# reghdfe patents reltimeminus* reltimeplus*, absorb(treatmentgroup year) cluster(subclass)
# pretrends power 0.5, numpre(6)
# ```

# %%
es_hd = sp.hdfe_ols("patents ~ " + " + ".join(pre_vars + post_vars) + " | treatmentgroup + year",
                    data=mv, cluster="subclass")
ex3_6_es = coef(es_hd, pre_vars[:6])
names = pre_vars + post_vars
b = es_hd.params[names].to_numpy()
V = es_hd.cov_params().loc[names, names].to_numpy()
power = sp.pretrends_slope_for_power(b, 0.5, sigma=V, num_pre_periods=6, threshold=1.96)
ex3_6_slope = power["slope"]
print("slope detected half of the time:", ex3_6_slope)

# %% [markdown]
# ## 7. The variance of the effect of 14 years of exposure
#
# If the treatment effect is independent of the untreated outcome change, the
# standard deviation of the effect is at least the difference between the
# standard deviations of the 1918–1932 outcome change in the two groups.
#
# ```stata
# sdtest diffpatentswrt1918 if year==1932, by(treatmentgroup)
# scalar sd_effects=r(sd_2)-r(sd_1)
# reg diffpatentswrt1918 treatmentgroup if year==1932
# di _b[treatmentgroup]-1.96*sd_effects,_b[treatmentgroup]+1.96*sd_effects
# ```


# %%
def sdtest(year: int) -> tuple:
    s = sp.sdtest(mv[mv["year"] == year], "diffpatentswrt1918", by="treatmentgroup")
    sd = s.groups["sd"]
    # rows: group 0, group 1, combined -- Stata's r(sd_1) and r(sd_2)
    return float(sd.iloc[0]), float(sd.iloc[1]), float(s.statistic), float(s.pvalue)


sd1, sd2, F, p = sdtest(1932)
ex3_7_sdtest = scalars(sd_1=sd1, sd_2=sd2, F=F, p=p)
ex3_7_sd_effects = sd2 - sd1
ex3_7_reg = sp.regress("diffpatentswrt1918 ~ treatmentgroup", data=mv[mv["year"] == 1932])
b_t = ex3_7_reg.params["treatmentgroup"]
ex3_7_range = scalars(lo=b_t - 1.96 * ex3_7_sd_effects, hi=b_t + 1.96 * ex3_7_sd_effects)
print(ex3_7_sdtest.params, ex3_7_sd_effects, ex3_7_range.params)

# %% [markdown]
# ## 8. Placebo tests of that assumption
#
# Before 1919 the two groups' standard deviations should be equal. The book
# runs the test for 1904, then for every year (1918, where the outcome is
# zero by construction, is left out).
#
# ```stata
# sdtest diffpatentswrt1918 if year==1904, by(treatmentgroup)
# forvalue i=1900/1939 { sdtest diffpatentswrt1918 if year==`i', by(treatmentgroup) }
# ```

# %%
sd1, sd2, F, p = sdtest(1904)
ex3_8_sdtest_1904 = scalars(sd_1=sd1, sd_2=sd2, F=F, p=p)
rows = {}
for y in range(1900, 1940):
    if y == 1918:
        continue
    _, _, F, p = sdtest(y)
    rows[f"F{y}"], rows[f"p{y}"] = F, p
ex3_8_sdtest_all = scalars(**rows)
print(pd.DataFrame({"F": [rows[f"F{y}"] for y in range(1900, 1940) if y != 1918],
                    "p": [rows[f"p{y}"] for y in range(1900, 1940) if y != 1918]},
                   index=[y for y in range(1900, 1940) if y != 1918]).round(4).T)

# %% [markdown]
# ## The event study

# %%
t = list(range(-18, 0)) + list(range(1, 22))
bb = [es.params[f"reltimeminus{-k}"] if k < 0 else es.params[f"reltimeplus{k}"] for k in t]
ss = [es.std_errors[f"reltimeminus{-k}"] if k < 0 else es.std_errors[f"reltimeplus{k}"] for k in t]
fig, ax = plt.subplots(figsize=(8, 4.5))
ax.errorbar(t, bb, yerr=1.96 * np.array(ss), fmt="o-", ms=3, capsize=2)
ax.axhline(0, color="grey", lw=0.8)
ax.set_xlabel("Relative time to the year before TWEA")
ax.set_ylabel("Effect on patents")
plt.show()

# %%
PARITY_NOTES = {
    "ex3_4_supt_p": "sup-t p-value simulated on both sides",
    "ex3_4_supt_crit": "simulated on both sides with 1,000,000 normal draws: the draws differ across platforms, and the "
    "difference is 4e-5 on macOS and 3e-4 on Linux, within Monte Carlo error",
    "ex3_6_slope": "the do-file continues pretrends' root search from the command's r(slope): the command stops at "
    "a tolerance of 1.2e-4 and reports 0.0098335, where the power is 0.50043 and not 0.5. "
    "StatsPAI is given the command's critical value, threshold=1.96",
}
PARITY_MC = {"ex3_4_supt_p": 2000}

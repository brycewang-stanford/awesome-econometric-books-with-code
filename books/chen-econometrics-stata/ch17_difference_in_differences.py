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
# # Chapter 17 — Difference in differences
#
# 陈强《计量经济学及Stata应用》(2nd ed., 2023), Chapter 17 (双重差分法): the
# closure of the Grand Canal in 1826 and rebellions in Qing China (Cao and
# Chen 2022, *Rebel on the Canal*), 575 counties, 1650–1911, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch17.do`](stata/ch17.do).
#
# `reghdfe y x, absorb(...) cluster(county)` is
# `sp.feols("y ~ x | ...", vcov={"CRV1": "county"})`. The absorbed terms
# translate as follows (fixest syntax):
#
# | Stata `absorb()`      | `sp.feols`            |
# |-----------------------|-----------------------|
# | `i.county i.year`     | `county + year`       |
# | `c.prerebel#i.year`   | `year[[prerebel]]` (a slope on prerebel for each year) |
# | `i.prov#i.year`       | `prov^year`           |
# | `i.pref#c.year`       | `pref[[year]]` (a linear trend for each prefecture) |
#
# Original code for this chapter: [`Chapter_17.do`](original/Chapter_17.do)
# and [`Figure_17.2.do`](original/Figure_17.2.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cq_data import read_data
from cqfit import scalars

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)
d = read_data("cao_chen")

# %% [markdown]
# ## 17.x — Transforming the dependent variable
#
# ```stata
# tab rebel_num
# gen rebel_density = rebel_num / (pop1600/1000000)
# sum rebel_density
# gen rebel = asinh(rebel_density)
# sum rebel
# ```
# Rebellions per million inhabitants (of 1600) are mostly zero and very
# skewed; the inverse hyperbolic sine $\operatorname{asinh}(x) = \ln(x +
# \sqrt{x^2+1})$ behaves like $\ln 2x$ for large $x$ but is defined at 0.
# Stata's `gen` stores floats, and a division by zero is missing in Stata
# (`pop1600` is 0 for a few counties) but ±inf in NumPy, hence the
# `replace`.

# %%
print(sp.tab(d, "rebel_num"))
sec17_1_tab = scalars(**{f"n{k}": (d.rebel_num == k).sum() for k in range(4)})
d["rebel_density"] = f32((d.rebel_num / (d.pop1600 / 1_000_000)).replace([np.inf, -np.inf], np.nan))
d["rebel"] = f32(np.arcsinh(d.rebel_density))


def sum5(data, v):
    s = sp.sumstats(data, vars=[v], output="numeric", stats=["n", "mean", "sd", "min", "max"]).loc[v]
    return scalars(mean=s["Mean"], sd=s["Std. Dev."], min=s["Min"], max=s["Max"], N=s["N"])


sec17_1_density = sum5(d, "rebel_density")
sec17_1_rebel = sum5(d, "rebel")
print(sp.sumstats(d, vars=["rebel_density", "rebel"], stats=["n", "mean", "sd", "min", "max"]))

# %% [markdown]
# ## 17.x — Parallel trends: yearly and decade means
#
# ```stata
# collapse (mean) mean_year=rebel, by(canal year)
# gen period = floor((year-1826)/10)*10
# replace period = -60 if period < -60
# tabstat year, by(period) stat(min max) nototal
# tab period, gen(period)
# collapse (mean) mean_decade=rebel if period<80, by(canal period)
# ```
# The book plots these means; the parity check compares the numbers behind
# the plots. `period` counts decades from the 1826 reform (−60 lumps
# everything before 1766); `period1`–`period15` are its dummies.

# %%
yearly = d.groupby(["canal", "year"])["rebel"].mean().rename("mean_year").reset_index()
for c, name in ((1, "canal"), (0, "other")):
    s = sp.sumstats(yearly[yearly.canal == c], vars=["mean_year"], output="numeric",
                    stats=["n", "mean", "sd"]).loc["mean_year"]
    globals()[f"sec17_2_year_{name}"] = scalars(mean=s["Mean"], sd=s["Std. Dev."], N=s["N"])

d["period"] = np.floor((d.year - 1826) / 10) * 10
d.loc[d.period < -60, "period"] = -60
levels = sorted(d.period.unique())
span = d.groupby("period")["year"].agg(["min", "max"])
sec17_2_period_years = scalars(**{f"{k}{j}": span.loc[p, k] for j, p in enumerate(levels, start=1)
                                  for k in ("min", "max")})
for j, p in enumerate(levels, start=1):
    d[f"period{j}"] = (d.period == p).astype(float)

decade = d[d.period < 80].groupby(["canal", "period"])["rebel"].mean()
for c in (0, 1):
    globals()[f"sec17_2_decade_c{c}"] = scalars(**{f"m{j}": v for j, v in enumerate(decade.loc[c], start=1)})
print(decade.unstack(0).round(4))

# %% [markdown]
# ## 17.x — Event study: the parallel-trend test
#
# ```stata
# global cov larea_after rug_after disaster disaster_after flood drought flood_after ///
#     drought_after popden1600_after maize maize_after sweetpotato sweetpotato_after ///
#     wheat_after rice_after
# reghdfe rebel c.canal#(c.period2-period14) $cov if period<80, ///
#     absorb(i.county i.year c.prerebel#i.year i.prov#i.year) cluster(county)
# test c.canal#c.period2 c.canal#c.period3 c.canal#c.period4 c.canal#c.period5 c.canal#c.period6
# ```
# The decade before 1766 (`period1`) is the reference; `period2`–`period6`
# are the five pre-reform decades, so the joint test of their interactions
# is the pre-trend test.

# %%
cov = ["larea_after", "rug_after", "disaster", "disaster_after", "flood", "drought", "flood_after",
       "drought_after", "popden1600_after", "maize", "maize_after", "sweetpotato",
       "sweetpotato_after", "wheat_after", "rice_after"]
for j in range(2, 15):
    d[f"canal_p{j}"] = d.canal * d[f"period{j}"]
leads = [f"canal_p{j}" for j in range(2, 15)]
fe_slopes = "county + year + year[[prerebel]] + prov^year"
sec17_3_event = sp.feols(f"rebel ~ {' + '.join(leads + cov)} | {fe_slopes}",
                         data=d[d.period < 80], vcov={"CRV1": "county"})
t = sp.test(sec17_3_event, [f"canal_p{j} = 0" for j in range(2, 7)])
sec17_3_pretest = scalars(F=t["statistic"], p=t["pvalue"], df_r=t["df"][1])
sec17_3_event_fit = scalars(r2=sec17_3_event.r2, r2_within=sec17_3_event.diagnostics["R-squared (within)"],
                            N_clust=d.loc[d.period < 80].dropna(subset=["rebel"] + cov).county.nunique())
print(sec17_3_event.summary())
print(f"pre-trend test: F = {t['statistic']:.3f}, p = {t['pvalue']:.4f}")

# %% [markdown]
# ## 17.x — Table 3: baseline results
#
# ```stata
# reghdfe rebel canal_post, absorb(i.county i.year) cluster(county)
# reghdfe rebel canal_post, absorb(i.county i.year c.prerebel#i.year) cluster(county)
# reghdfe rebel canal_post, absorb(i.county i.year c.prerebel#i.year i.prov#i.year) cluster(county)
# reghdfe rebel canal_post, absorb(i.county i.year c.prerebel#i.year i.prov#i.year i.pref#c.year)
# reghdfe rebel canal_post $cov, absorb(i.county i.year c.prerebel#i.year i.prov#i.year ///
#     i.pref#c.year) cluster(county)
# ```
# Column 4 has no `cluster()` in the book's do-file, so its standard error
# is the conventional one.

# %%
specs = {"fe": ("canal_post", "county + year", {"CRV1": "county"}),
         "prerebel": ("canal_post", "county + year + year[[prerebel]]", {"CRV1": "county"}),
         "prov": ("canal_post", fe_slopes, {"CRV1": "county"}),
         "pref": ("canal_post", fe_slopes + " + pref[[year]]", "iid"),
         "cov": (" + ".join(["canal_post"] + cov), fe_slopes + " + pref[[year]]", {"CRV1": "county"})}
table3 = {}
for name, (x, fe, vcov) in specs.items():
    m = sp.feols(f"rebel ~ {x} | {fe}", data=d, vcov=vcov)
    globals()[f"sec17_4_{name}"] = m
    globals()[f"sec17_4_{name}_fit"] = scalars(r2=m.r2, r2_within=m.diagnostics["R-squared (within)"])
    table3[name] = {"canal_post": m.params["canal_post"], "se": m.std_errors["canal_post"],
                    "N": m.nobs, "R2": m.r2}
print(pd.DataFrame(table3).round(4))

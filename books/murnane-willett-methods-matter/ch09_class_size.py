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
# # Chapter 9 — Regression discontinuity: Maimonides' rule and class size
#
# Murnane and Willett, *Methods Matter* (2011), Chapter 9, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Angrist and
# Lavy's Israeli data: a fifth-grade cohort of 41 or more pupils is split into
# two classes, so classes are much smaller just above an enrollment of 41.
# The chapter compares reading scores around that cut-off, first as a
# difference in differences of four enrollment groups, then as regressions
# `read ~ csize + small` in wider and wider windows. The Stata reference run
# is [`stata/ch09.do`](stata/ch09.do).
#
# | Stata (UCLA page) | StatsPAI |
# |---|---|
# | `summarize`, `table size, contents(...)`, `tabstat` | pandas (`mwfit.summ`, `groupby`) |
# | `ttest read if size==40 \| size==41, by(small)` | `sp.ttest(d, "read", by="small")` |
# | `regress read first larger first_by_larger` | `sp.regress("read ~ first + larger + first_by_larger", d)` |
# | `regress read csize small if size>=36 & size<=41` | `sp.regress("read ~ csize + small", d_window)` |
# | `rdrobust read size, c(41)` (not on the page) | `sp.rdrobust(d, "read", "size", c=41)` |
#
# **Reconstructed conditions.** UCLA's page was saved by stripping its HTML,
# which deleted everything between a `<` and the next `>`: the page shows
# `if size>=36 & size` and `gen small=0 if size`. The conditions are
# `size<=41` … `size<=53` and `size<41`; each window's upper bound is
# the one that gives the N the page prints (75, 180, 221, 259, 288, 315, 352,
# 385, 423), which is also what the SAS page's symmetric windows imply. The
# page fits the 36–41 and 36–46 windows twice with the same output; they are
# fitted once here. `regress read first##larger` prints the same numbers as
# Example 9.4 and is not repeated. Every number agrees with the page.
#
# **Added.** Example 9.6 is not on the page: the modern local-linear
# regression-discontinuity estimate at 41 with `rdrobust`'s data-driven
# bandwidth, for comparison with the window regressions.
#
# **Not covered.** The box plots and the scatter plot of mean reading scores.
#
# Original code for this chapter: [`ch09.txt`](original/stata/ch09.txt)
# ([SAS version](original/sas/ch09.txt); [sources and licence](original/README.md)).

# %%
import warnings

import pandas as pd
import statspai as sp
from mwfit import scalars, summ, ttest_fit
from mwm_data import read

d = read("ch9_angrist")

# %% [markdown]
# ## Example 9.1 — Summary statistics, and the cohorts of 36 to 46 pupils
# Stata: `summarize read size intended_classize observed_classize`;
# `table size if size>=36 & size<=46, contents(freq mean intended_classize mean observed_classize mean read sd read)`

# %%
ex9_1_sum = summ(d, ["read", "size", "intended_classize", "observed_classize"])
t = (d[d["size"].between(36, 46)].groupby("size")
     .agg(n=("read", "size"), int=("intended_classize", "mean"), obs=("observed_classize", "mean"),
          read=("read", "mean"), sd=("read", "std")))
print(t)
ex9_1_table = scalars(**{f"{c}{s}": t.loc[s, c] for s in t.index for c in t.columns})

# %% [markdown]
# ## Example 9.2 — Cohorts of 40 against cohorts of 41
# Stata: `gen small = 0 if size<41`; `replace small = 1 if size>=41`;
# `ttest read if size==40 | size==41, by(small)`

# %%
d["small"] = (d["size"] >= 41).astype(float)
tt = sp.ttest(d[d["size"].isin([40, 41])], "read", by="small")
print(tt)
ex9_2_ttest = ttest_fit(tt)

# %% [markdown]
# ## Example 9.3 — Four enrollment groups, 38 to 41
# Stata: `keep if size>=38 & size<=41`; `recode size (38=1) (39=2) (40=3) (41=4), into(group)`;
# `tabstat read, statistics(count mean var) by(group)`

# %%
g = d[d["size"].between(38, 41)].copy()
g["group"] = g["size"] - 37
tab = g.groupby("group")["read"].agg(["count", "mean", "var"])
print(tab)
ex9_3_tab = scalars(**{f"{k}{i}": tab.loc[i, c] for i in tab.index
                       for k, c in (("n", "count"), ("mean", "mean"), ("var", "var"))})

# %% [markdown]
# ## Example 9.4 — The difference in differences as a regression
# Stata: `recode group (1 3=0) (2 4=1), into(larger)`; `recode group (1 2=0) (3 4=1), into(first)`;
# `gen first_by_larger = first*larger`; `regress read first larger first_by_larger`
#
# The interaction (4.73, s.e. 6.08) is the difference between the jump from
# 40 to 41 and the jump from 38 to 39.

# %%
g["larger"] = g["group"].isin([2, 4]).astype(float)
g["first"] = g["group"].isin([3, 4]).astype(float)
g["first_by_larger"] = g["first"] * g["larger"]
ex9_4 = sp.regress("read ~ first + larger + first_by_larger", data=g)
print(ex9_4.summary())

# %% [markdown]
# ## Example 9.5 — Regression discontinuity in windows around 41
# Stata: `gen csize = size-41`; `regress read csize small if size>=36 & size<=41`, then
# windows 36–46, 35–47, ..., 29–53
#
# `small` is the jump at the cut-off, `csize` a common linear trend in
# enrollment on both sides.

# %%
d["csize"] = d["size"] - 41
windows = [(36, 41), (36, 46), (35, 47), (34, 48), (33, 49), (32, 50), (31, 51), (30, 52), (29, 53)]
rows = []
for lo, hi in windows:
    m = sp.regress("read ~ csize + small", data=d[d["size"].between(lo, hi)])
    globals()[f"ex9_5_w{lo}_{hi}"] = m
    rows.append((f"{lo}-{hi}", m.nobs, m.params["small"], m.std_errors["small"]))
print(pd.DataFrame(rows, columns=["window", "N", "small", "se"]).to_string(index=False))

# %% [markdown]
# ## Example 9.6 — Local-linear regression discontinuity (not on the page)
# Stata: `rdrobust read size, c(41)`
#
# Conventional estimate, bias-corrected estimate with its robust standard
# error, and the MSE-optimal bandwidths. Enrollment takes few distinct values
# near 41, so both sides treat it as having mass points.

# %%
with warnings.catch_warnings(record=True) as caught:  # print the warnings without file paths
    warnings.simplefilter("always")
    rd = sp.rdrobust(d, "read", "size", c=41)
for w in caught:
    print(f"{w.category.__name__}: {w.message}")
mi = rd.model_info
print(rd.summary())
ex9_6_rdrobust = scalars(conv=mi["conventional"]["estimate"], se_conv=mi["conventional"]["se"],
                         bc=mi["robust"]["estimate"], se_rb=mi["robust"]["se"],
                         h=mi["bandwidth_h"], b=mi["bandwidth_b"])

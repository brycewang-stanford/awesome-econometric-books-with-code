# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 2 — Introduction to Stata (and its tutorial), in pandas
#
# Long and Freese (2014), `rm3ch2-stata.do` and `tutorial.do`: tables,
# summaries, creating and recoding variables. These are data-management
# steps, done with pandas; the chi-squared test uses scipy. Stata reference
# run: [`stata/ch02.do`](stata/ch02.do).
#
# Original code for this chapter:
# [`rm3ch2-stata.do`](original/rm3ch2-stata.do) and
# [`tutorial.do`](original/tutorial.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
from scipy import stats

import lf_data
from lffit import Fit, scalars

lfp = lf_data.load("binlfp4")


def counts(table):
    """A table of counts cell by cell, as ``tabulate ..., matcell()`` (terms r<i>c<j>)."""
    a = np.asarray(table, float)
    vals = {f"r{i + 1}c{j + 1}": a[i, j] for i in range(a.shape[0]) for j in range(a.shape[1])}
    s = pd.Series(vals)
    return Fit(s, pd.Series(0.0, index=s.index))


def summ(x, *stats_):
    x = pd.Series(x).dropna()
    f = {"mean": x.mean(), "sd": x.std(), "min": x.min(), "max": x.max(), "N": float(len(x))}
    return scalars(**{k: f[k] for k in stats_})


# %% [markdown]
# ## Tables and summaries
#
# `tabulate hc wc, row`, for all women and for women over 40.

# %%
tab = pd.crosstab(lfp["hc"], lfp["wc"])
sec2_1_tab_hc_wc = counts(tab)
sec2_1_tab_hc_wc_age40 = counts(pd.crosstab(lfp.loc[lfp["age"] > 40, "hc"], lfp.loc[lfp["age"] > 40, "wc"]))
pd.concat([tab, (pd.crosstab(lfp["hc"], lfp["wc"], normalize="index") * 100).round(2)], axis=1,
          keys=["count", "row %"])

# %%
for v in ("inc", "k5", "wc"):
    globals()[f"sec2_1_sum_{v}"] = summ(lfp[v], "mean", "sd", "min", "max", "N")
sec2_1_sum_inc_age = summ(lfp.loc[lfp["age"].between(25, 65), "inc"], "mean", "N")
lfp[["inc", "k5", "wc"]].describe().T

# %% [markdown]
# `summarize inc, detail`. Stata's percentiles are the empirical
# distribution function averaged at its jumps (NumPy's
# `method="averaged_inverted_cdf"`); the variance has divisor n − 1 and the
# skewness and kurtosis are the moment estimators with divisor n.

# %%
inc = lfp["inc"].astype(float)
q = {f"p{p}": np.percentile(inc, p, method="averaged_inverted_cdf") for p in (1, 5, 10, 25, 50, 75, 90, 95, 99)}
dev = inc - inc.mean()
m2 = (dev ** 2).mean()
sec2_1_inc_detail = scalars(**q, var=inc.var(), skew=(dev ** 3).mean() / m2 ** 1.5, kurt=(dev ** 4).mean() / m2 ** 2)
sec2_1_inc_detail.params.round(4)

# %% [markdown]
# ## Creating variables
#
# Stata's `generate` stores a float unless told otherwise: the new variables
# are rounded to float precision, as Stata keeps them.

# %%
f32 = lambda s: s.astype(np.float32).astype(float)
age = lfp["age"]
new = {"agesq": f32(age ** 2), "lnage": f32(np.log(age)), "age4": f32(age.where(age >= 40, 40))}
for v, s in new.items():
    globals()[f"sec2_2_gen_{v}"] = summ(s, "mean", "sd")
pd.DataFrame(new).describe().T

# %% [markdown]
# ## Recoding (`recode`)
#
# `*` matches every other value, missing included; `nonmissing` only the
# non-missing ones; `min/5` the range from the smallest value to 5.

# %%
rec = lf_data.load("recodedata4")
o = rec["origvar"]
recoded = {
    1: o.replace({1: 2, 3: 4}),
    2: pd.Series(np.where(o == 2, 1, 0), index=o.index),
    3: pd.Series(np.where(o == 2, 1, np.where(o.notna(), 0, np.nan)), index=o.index),
    4: o.where(~o.between(1, 4), 2),
    5: o.where(~o.isin([1, 3, 4, 5]), 7),
    6: o.where(~o.between(o.min(), 5), o.min()),
    7: o.fillna(9),
}
for j, s in recoded.items():
    globals()[f"sec2_3_recode{j}"] = summ(s, "mean", "N")
pd.DataFrame({f"myvar{j}": s for j, s in recoded.items()}).assign(origvar=o).head(12)

# %% [markdown]
# ## A chi-squared test of independence: labor force by wife's college

# %%
chi2, p, dof, _ = stats.chi2_contingency(pd.crosstab(lfp["lfp"], lfp["wc"]), correction=False)
sec2_4_chi2_lfp_wc = scalars(chi2=chi2, p=p)
sec2_4_chi2_lfp_wc.params

# %% [markdown]
# ## Tutorial: science4
#
# Employment of scientists, a faculty indicator, job prestige grouped with
# `recode jobprst 1/1.99=1 2/2.99=2 3/3.99=3 4/5=4`, and the sum of
# publications.

# %%
sci = lf_data.load("science4")
sec2_5_tut_work = summ(sci["work"], "mean", "N")
isfac = (sci["work"] == 1).astype(float).where(sci["work"].notna())
sec2_5_tut_isfac = summ(isfac, "mean", "N")
job = sci["job"]
jobprst = job.copy()
for lo, hi, v in [(1, 1.99, 1), (2, 2.99, 2), (3, 3.99, 3), (4, 5, 4)]:
    jobprst = jobprst.where(~job.between(lo, hi), v)
cnt = jobprst.value_counts(dropna=False)
sec2_5_tut_jobprst = counts([[cnt.get(k, 0)] for k in (1, 2, 3, 4)] + [[jobprst.isna().sum()]])
pubsum = sci["pub3"] + sci["pub6"] + sci["pub9"]
for v, s in {"pub3": sci["pub3"], "pub6": sci["pub6"], "pub9": sci["pub9"], "pubsum": pubsum}.items():
    globals()[f"sec2_5_tut_{v}"] = summ(s, "mean", "sd", "N")
pd.DataFrame({"jobprst": cnt}).sort_index()

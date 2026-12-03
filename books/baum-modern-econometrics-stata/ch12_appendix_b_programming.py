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
# # Appendix B — The basics of Stata programming, in Python
#
# Baum, *An Introduction to Modern Econometrics Using Stata*, 2nd edition,
# Appendix B. The author's do-file is
# [`original/appendixb.do`](original/appendixb.do); the Stata reference run
# is [`stata/ch12.do`](stata/ch12.do). Results are numbered `ex12_1`,
# `ex12_2`, ... (12 for Appendix B).
#
# Local macros and `foreach` / `forvalues` loops are Python lists and `for`
# loops; stored results (`r()`, `e()`) are attributes of StatsPAI results;
# the ado-file `semean` becomes a Python function and the Mata function
# `averageper` a NumPy reshape.

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bm_data import read, webuse
from bmfit import Fit, f32, scalars, summ, vec

# %% [markdown]
# ## Macros and loops

# %%
country, ctycode = ["US", "UK", "DE", "FR"], [111, 112, 136, 134]
print(" ".join(country), " ".join(map(str, ctycode)))
# `local count `count' + 1` without `=` builds the string "0 + 1 + 1 ..."
count = "0"
for c in country:
    count = f"{count} + 1"
    print(f"Country {count} : {c}")
for count, c in enumerate(country, 1):
    print(f"Country {count} : {c}")
print(" ".join(f"{i} {c}" for i, c in enumerate(country, 1)))

# %%
gdp = read("gdp4cty")
fig, axes = plt.subplots(2, 2, figsize=(9, 5))
for ax, c in zip(axes.ravel(), country):
    d = gdp[gdp["cty"] == c]
    ax.plot(d["t"], d["gdp"]); ax.set_title(f"GDP for {c}")
fig.suptitle("Gross domestic product, 1971Q1–1995Q4")
plt.show()
print(f"There are {len(country)} countries:")
for i, wd in enumerate(country, 1):
    print(f"Country {i} is {wd}")

# %%
gdp["rootGDP"] = gdp["gdp"] * np.sqrt(2.0)
ex12_1 = summ(gdp, ["rootGDP"])
for i in range(1, 5):
    gdp[f"lngdp{i}"] = np.log(gdp[f"gdp{i}"])
ex12_2 = summ(gdp, [f"lngdp{i}" for i in range(1, 5)])
# Stata: forvalues y = 1995(2)1999 { forvalues i = 1/4 { summarize gdp`i'_`y' } }
ex12_3 = summ(gdp, [f"gdp{i}_{y}" for y in range(1995, 2000, 2) for i in range(1, 5)])

# %%
life = webuse("lifeexp")
# Stata: foreach v of varlist lexp-safewater { summarize `v'; correlate popgrowth `v' }
cols = list(life.columns)
vals = {}
for v in cols[cols.index("lexp"):cols.index("safewater") + 1]:
    d = life[["popgrowth", v]].dropna()
    vals[f"r_{v}"], vals[f"N_{v}"] = d.corr().iloc[0, 1], len(d)
    print(v, round(vals[f"r_{v}"], 4), len(d))
ex12_4 = scalars(**vals)
ex12_5 = summ(life, ["popgrowth", "lexp", "gnppc", "safewater"])

# %%
gdp = read("gdp4cty")
# Stata: recode cc (1=111) (2=112) (3=136) (4=134), gen(newcc)
rc = {i: c for i, c in enumerate(ctycode, 1)}
print(" ".join(f"({i}={c})" for i, c in rc.items()))
gdp["newcc"] = gdp["cc"].map(rc).fillna(gdp["cc"])
ex12_6 = vec(gdp["newcc"].value_counts().sort_index())
ex12_6_codes = scalars(n=gdp["newcc"].nunique())

# %% [markdown]
# ## Stored results

# %%
ab = read("abdata")
# Stata: summarize emp, detail; scalar iqr = r(p75) - r(p25); scalar semean = r(sd)/sqrt(r(N))
d = sp.sumstats(ab, ["emp"], stats=["mean", "sd", "p25", "p50", "p75", "skewness", "kurtosis", "n"],
                output="numeric", percentile_method="stata")
print(d)
r = d.loc["emp"]
iqr = r["P75"] - r["P25"]
semean = r["Std. Dev."] / np.sqrt(r["N"])
ex12_7 = scalars(mean=r["Mean"], sd=r["Std. Dev."], p25=r["P25"], p50=r["Median"], p75=r["P75"],
                 skew=r["Skewness"], kurt=r["Kurtosis"], iqr=iqr, semean=semean, N=r["N"])
print(f"IQR = {iqr}", f"Mean = {r['Mean']} S.E. = {semean}")

# %%
ab["lowind"] = (ab["ind"] < 6).astype(float)
# Stata: ttest emp, by(lowind)
tt = sp.ttest(ab, "emp", by="lowind")
print(tt)
g = ab.groupby("lowind")["emp"]
ex12_8 = scalars(mu_1=g.mean()[0.0], mu_2=g.mean()[1.0], t=tt.statistic, df=tt.df, p=tt.pvalue,
                 N_1=g.count()[0.0], N_2=g.count()[1.0])
# Stata: regress emp wage cap; ereturn list; matrix list r(table)
ex12_9 = sp.regress("emp ~ wage + cap", data=ab)
print("Regressors:", " ".join(ex12_9.params.index))
print(ex12_9.tidy() if hasattr(ex12_9, "tidy") else ex12_9.summary())

# %% [markdown]
# ## A program of your own: `semean`
#
# The final version of the book's `semean` takes a variable (time-series
# operators allowed), an `if` condition and an optional function, and
# returns the mean, its standard error and the number of observations.

# %%
def semean(data, var, cond=None, function=None, by=None, prefix_diff=False, print_=True):
    """Mean and standard error of the mean of ``var`` (``D.var`` with
    ``prefix_diff``, within each panel), of ``function(var)`` if given, on
    the rows where ``cond`` holds."""
    d = data.sort_values(["id", "year"])
    x = d[var]
    if prefix_diff:
        prev = d.groupby("id")[var].shift()
        gap = d["year"] - d.groupby("id")["year"].shift()
        x = (x - prev).where(gap == 1)
    if function is not None:
        with np.errstate(invalid="ignore", divide="ignore"):
            x = pd.Series({"sqrt": np.sqrt, "log": np.log}[function](x), index=d.index)
        x = x.replace([np.inf, -np.inf], np.nan)
    if cond is not None:
        x = x[cond(d)]
    x = x.dropna()
    out = {"mean": x.mean(), "semean": x.std() / np.sqrt(len(x)), "N": len(x)}
    if print_:
        name = f"{function}({'D.' if prefix_diff else ''}{var})" if function else var
        print(f"Mean of {name} = {out['mean']} S.E. = {out['semean']}")
    return out


ex12_10 = scalars(**semean(ab, "emp"))
ex12_11 = scalars(**semean(ab, "emp", cond=lambda d: d["year"] < 1982, print_=False))
ex12_12 = scalars(**semean(ab, "emp", prefix_diff=True))
ex12_13 = scalars(**semean(ab, "emp", cond=lambda d: d["year"] == 1982))
ex12_14 = scalars(**semean(ab, "emp", function="sqrt"))
ex12_15 = scalars(**semean(ab, "emp", cond=lambda d: d["year"] == 1982, function="log"))
ex12_16 = scalars(**semean(ab, "emp", cond=lambda d: d["year"] == 1982, function="log",
                           prefix_diff=True))
# Stata: by year, sort: semean emp
by_year = {y: semean(ab, "emp", cond=lambda d, y=y: d["year"] == y, print_=False)
           for y in sorted(ab["year"].unique())}
ex12_17 = Fit(pd.Series({f"m{int(y)}": r["mean"] for y, r in by_year.items()}),
              pd.Series({f"m{int(y)}": r["semean"] for y, r in by_year.items()}))

# %% [markdown]
# ## A Mata function: `averageper`
#
# `averageper v, per(k)` averages each run of `k` consecutive observations
# (`colshape(v', k) * J(k, 1, 1/k)`) and stores the result, a float, in the
# first `N/k` rows of a new variable `vAk`.

# %%
def averageper(data, var, per):
    v = data[var].to_numpy(float)
    if per <= 0 or per > len(v):
        raise ValueError("per must be > 0 and < nobs.")
    if len(v) % per:
        raise ValueError("nobs must be a multiple of per.")
    out = np.full(len(v), np.nan)
    out[: len(v) // per] = v.reshape(-1, per).mean(axis=1)
    data[f"{var}A{per}"] = f32(out)


ur = webuse("urates")
averageper(ur, "tenn", 3)    # quarterly averages
averageper(ur, "tenn", 12)   # annual averages
ex12_18 = summ(ur, ["tenn", "tennA3", "tennA12"])
print(ur[["t", "tenn", "tennA3", "tennA12"]].head(12))

# %%
ur = webuse("urates")
cols = list(ur.columns)
for v in cols[cols.index("tenn"):cols.index("arkansas") + 1]:
    averageper(ur, v, 3)
ex12_19 = summ(ur, ["tennA3", "missouriA3", "kentuckyA3", "indianaA3", "illinoisA3", "arkansasA3"])

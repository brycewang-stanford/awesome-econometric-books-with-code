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
# # Chapter 9 — Introduction to linear regression
#
# Kohler, Kreuter and Haensch, *Data Analysis Using Stata*, 4th edition,
# Chapter 9, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Simple and multiple regression, regression diagnostics (Anscombe's
# quartet, leverage and discrepancy with the Beatles and Sgt. Pepper,
# heteroskedasticity, influence), robust standard errors, nonlinear terms,
# interactions and `margins`, nested models, median regression, fixed-effects
# models for panel data, the first step of a regression tree and the
# dependence of standardized coefficients on skewness. The Stata reference
# run is [`stata/ch09.do`](stata/ch09.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `regress y x1 x2` [`, vce(robust)` / `vce(hc3)`] | `sp.regress("y ~ x1 + x2", data=d[, robust="hc1" / "hc3"])` |
# | `regress, beta` | `sp.estat(m, "beta")` |
# | `estat hettest` (Stata's default: fitted values, normal version) | `sp.estat(m, "hettest", variables="fitted", version="normal")` |
# | `estat ovtest` (powers 2–4 of ŷ) | `sp.estat(m, "ovtest", powers=4)` |
# | `estat vif` | `sp.estat(m, "vif")` |
# | `predict, cooksd / leverage / rstudent / dfbeta(x)` | `sp.influence_measures(m)` |
# | `margins, at(...)` | `sp.margins_at(m, d, at={...})` |
# | `qreg y x` | `sp.qreg(d, "y ~ x")` |
# | `xtreg y x, fe` / `re` | `sp.panel(d, "y ~ x", entity=, time=, method="fe" / "re")` |
#
# Two StatsPAI defaults differ from Stata's: `sp.estat(m, "hettest")` uses
# all regressors and the iid version (Stata: `estat hettest, rhs iid`), and
# `sp.estat(m, "ovtest")` adds two powers of ŷ (Stata three). The calls below
# say what Stata does.
#
# **Not covered.** The figures (`granscomb*.do`, `grbeatles.do`,
# `grscatter.do`, `grcleveland.do`, the interactive `grols.do`, `rplot.do`)
# are not redrawn; their regressions are. `anincome.do`'s `esttab` table is
# shown as `sp.regtable`.
#
# Original code for this chapter: [`an2kkh.do`](original/daus4/an2kkh.do),
# [`anincome.do`](original/daus4/anincome.do), [`anbeta.do`](original/daus4/anbeta.do),
# [`ml_step1.do`](original/daus4/ml_step1.do), [`ml_step2.do`](original/daus4/ml_step2.do),
# [`granscomb2.do`](original/daus4/granscomb2.do), [`grbeatles.do`](original/daus4/grbeatles.do),
# [`grscatter.do`](original/daus4/grscatter.do), [`crbeatles.do`](original/daus4/crbeatles.do)
# ([sources and licence](original/README.md)).

# %%
from pathlib import Path

import numpy as np
import pandas as pd
import statspai as sp
from daus_data import CACHE, read
from kkfit import Fit, f32, mg, ordered, scalars, vec

# %% [markdown]
# ## Anscombe's quartet
#
# Four data sets with the same regression line and the same R².

# %%
ans = read("anscombe")
for i in range(1, 5):
    m = sp.regress(f"y{i} ~ x{i}", data=ans)
    globals()[f"sec9_1_anscombe{i}"] = m
    globals()[f"sec9_1_anscombe{i}_fit"] = scalars(r2=m.r2, rmse=np.sqrt(m.data_info["rss"] / m.df_resid))
print(sp.regtable(sec9_1_anscombe1, sec9_1_anscombe2, sec9_1_anscombe3, sec9_1_anscombe4))

# %% [markdown]
# ## Simple and multiple regression of rent

# %%
data1 = read("data1")
# Stata: regress rent size
m = sp.regress("rent ~ size", data=data1)
print(m.summary())
sec9_2_rent = m
sec9_2_rent_fit = scalars(r2=m.r2, rmse=np.sqrt(m.data_info["rss"] / m.df_resid), F=m.diagnostics["F-statistic"])
# Stata: regress rent size hhinc; regress, beta
m2 = sp.regress("rent ~ size + hhinc", data=data1)
sec9_2_rent2 = m2
beta = sp.estat(m2, "beta", print_results=False)["beta"]
sec9_2_beta = vec([beta["size"], beta["hhinc"]])

# %% [markdown]
# ## Diagnostics

# %%
# Stata: estat hettest  (fitted values, normal version)
h = sp.estat(m2, "hettest", variables="fitted", version="normal", print_results=False)
sec9_3_hettest = scalars(chi2=h["statistic"], df=h["df"], p=h["pvalue"])
# Stata: estat hettest, rhs iid   (= StatsPAI's default)
h = sp.estat(m2, "hettest", print_results=False)
sec9_3_hettest_rhs = scalars(chi2=h["statistic"], df=h["df"], p=h["pvalue"])
# Stata: estat ovtest
o = sp.estat(m2, "ovtest", powers=4, print_results=False)
sec9_3_ovtest = scalars(F=o["statistic"], df_r=o["df2"], p=o["pvalue"])
# Stata: estat vif
v = sp.estat(m2, "vif", print_results=False)["vif_table"].set_index("variable")["VIF"]
sec9_3_vif = scalars(size=v["size"], hhinc=v["hhinc"])

# %%
# Stata: predict cook, cooksd; predict lev, leverage; predict rstu, rstudent; predict dfb_size, dfbeta(size)
im = sp.influence_measures(m2)
cols = {"cook": "cooksd", "lev": "leverage", "rstu": "rstudent", "dfb_size": "dfbeta_size"}
infl = {}
for k, c in cols.items():
    infl |= {f"{k}_mean": im[c].mean(), f"{k}_max": im[c].max(), f"{k}_min": im[c].min()}
infl["n_cook4"] = (im["cooksd"] > 4 / m2.nobs).sum()
sec9_3_influence = scalars(**infl)
print(im.describe().T.round(4))

# %%
# Stata: regress rent size hhinc, vce(robust)  /  vce(hc3)
sec9_3_robust = sp.regress("rent ~ size + hhinc", data=data1, robust="hc1")
sec9_3_hc3 = sp.regress("rent ~ size + hhinc", data=data1, robust="hc3")

# %%
# Stata: regress rent c.size##c.size
sec9_4_quad = sp.regress("rent ~ size + I(size**2)", data=data1)
# Stata: regress lnrent lnsize   (rents <= 0 drop out)
logs = data1.assign(lnrent=np.log(data1["rent"].where(data1["rent"] > 0)), lnsize=np.log(data1["size"]))
sec9_4_loglog = sp.regress("lnrent ~ lnsize", data=logs)

# %% [markdown]
# ## Leverage and discrepancy: the Beatles and Sgt. Pepper
#
# `grbeatles.do`: flat size on income of the four Beatles, with and without
# Sgt. Pepper, in three variants (1965: Pepper is an outlier; 1967: high
# leverage on the line; 1971: high leverage off the line).

# %%
pep = pd.DataFrame({"name": ["Ringo", "George", "John", "Paul", "Sgt. Pepper"],
                    "flatsize1965": [50, 60, 70, 80, 80.0], "income1965": [2000, 2300, 2800, 3000, 2525.0]})
pep["income1967"] = pep["income1965"]
pep.loc[4, "income1967"] = 3400
b4 = sp.regress("flatsize1965 ~ income1967", data=pep.iloc[:4])
pep["flatsize1967"] = f32(b4.predict(pep))
pep["income1971"] = pep["income1967"]
pep["flatsize1971"] = pep["flatsize1967"]
pep.loc[4, "flatsize1971"] = 68
for y in (1965, 1967, 1971):
    full = sp.regress(f"flatsize{y} ~ income{y}", data=pep)
    im = sp.influence_measures(full)
    globals()[f"sec9_5_pepper{y}"] = full
    globals()[f"sec9_5_pepper{y}_infl"] = scalars(**{k: v for j in range(5) for k, v in
                                                       ((f"cook{j + 1}", im["cooksd"].iloc[j]),
                                                        (f"lev{j + 1}", im["leverage"].iloc[j]))})
    globals()[f"sec9_5_beatles{y}"] = sp.regress(f"flatsize{y} ~ income{y}", data=pep.iloc[:4])
print(sp.regtable(sec9_5_pepper1965, sec9_5_beatles1965, sec9_5_pepper1971, sec9_5_beatles1971))

# %% [markdown]
# ## Interactions and `margins` (an2kkh.do), nested models (anincome.do)

# %%
d = read("data1")
d.loc[d["income"] == 0, "income"] = np.nan
d["men"] = (d["sex"] == 1).astype(float)
d["age"] = 2020 - d["ybirth"]
keep = d["income"].notna() & d["emp"].notna()
d["c_age"] = (d["age"] - d.loc[keep, "age"].mean()).where(keep)
inter = sp.regress("income ~ C(emp) + men * c_age", data=d)
sec9_6_inter = ordered(inter, "C(emp)", "men", "c_age", "men:c_age")
# Stata: margins, at(c_age = (-25 0 25) men = (0 1))
t = sp.margins_at(inter, d, at={"men": [0, 1], "c_age": [-25, 0, 25]})  # Stata's order: men varies slowest
print(t)
sec9_6_margins = mg(t)

# %%
d = read("data1")
d["men"] = (d["sex"] == 1).astype(float)
d.loc[d["emp"] == 5, "emp"] = np.nan
for k in (1, 2, 4):
    d[f"emp{k}"] = (d["emp"] == k).astype(float).where(d["emp"].notna())
d["age"] = (2020 - d["ybirth"]).astype(float)
touse = d[["men", "emp", "yedu", "age"]].notna().all(axis=1)
d["age"] = f32(d["age"] - d.loc[touse, "age"].mean())
d["yedu"] = f32(d["yedu"] - d.loc[touse, "yedu"].astype(np.float32).astype(float).mean())
d["menage"] = f32(d["men"] * d["age"])
s = d[touse]
sec9_6_nest1 = sp.regress("income ~ men + age", data=s)
sec9_6_nest2 = sp.regress("income ~ men + age + emp2 + emp4 + yedu", data=s)
sec9_6_nest3 = sp.regress("income ~ men + age + emp2 + emp4 + yedu + menage", data=s)
sec9_6_nest3_fit = scalars(r2=sec9_6_nest3.r2, r2_a=sec9_6_nest3.r2_adj)
print(sp.regtable(sec9_6_nest1, sec9_6_nest2, sec9_6_nest3))

# %% [markdown]
# ## The WHO data (grscatter.do)
#
# For each country the latest year with both variables observed, if it is
# 2015 or later.

# %%
who = read("who")
who["childmort"] = f32((who["childmort_f"] + who["childmort_m"]) / 2)
who["literacy"] = f32((who["literacy_f"] + who["literacy_m"]) / 2)
who["mortality"] = f32((who["mortality_f"] + who["mortality_m"]) / 2)
pairs = [("lifeexp_f", "lifeexp_m"), ("childmort", "literacy"), ("mortality", "hexp")]
for i, (y, x) in enumerate(pairs, 1):
    ok = who[[y, x]].notna().all(axis=1)
    last = who[ok].sort_values("year").groupby("cntry").tail(1)
    sel = last[last["year"] >= 2015]
    globals()[f"sec9_7_who{i}"] = sp.regress(f"{y} ~ {x}", data=sel)
print(sp.regtable(sec9_7_who1, sec9_7_who2, sec9_7_who3))

# %% [markdown]
# ## Median regression

# %%
# Stata: qreg rent size hhinc
sec9_8_qreg = sp.qreg(data1, "rent ~ size + hhinc")
print(sec9_8_qreg.summary() if hasattr(sec9_8_qreg, "summary") else sec9_8_qreg)

# %% [markdown]
# ## Panel data
#
# The (fictive) life satisfaction of the four Beatles 1968–1970: the pooled
# regression shows older Beatles as happier, the fixed-effects regression
# shows each of them getting less satisfied as he ages.

# %%
beatles = read("beatles")
sec9_9_pooled = sp.regress("lsat ~ age", data=beatles)
sec9_9_fe = sp.panel(beatles, "lsat ~ age", entity="persnr", time="time", method="fe")
sec9_9_lsdv = ordered(sp.regress("lsat ~ age + C(persnr)", data=beatles), "age", "C(persnr)")
print(sec9_9_fe.summary() if hasattr(sec9_9_fe, "summary") else sec9_9_fe)

# %%
# Stata: reshape long lsat hhinc, i(pid) j(wave); xtreg lsat hhinc1000, fe / re
d2 = read("data2w")
d2 = d2[["pid"] + [c for c in d2.columns if c.startswith(("lsat", "hhinc"))]]
long = sp.reshape(d2, "long", stubs=["lsat", "hhinc"], id="pid", j="wave")
long["hhinc1000"] = long["hhinc"] / 1000
long = long.dropna(subset=["lsat", "hhinc1000"])
sec9_9_soep_fe = sp.panel(long, "lsat ~ hhinc1000", entity="pid", time="wave", method="fe")
sec9_9_soep_re = sp.panel(long, "lsat ~ hhinc1000", entity="pid", time="wave", method="re")
print(sec9_9_soep_fe.params, sec9_9_soep_re.params)

# %% [markdown]
# ## The first step of a regression tree (ml_step1.do)
#
# For every variable and every value `k`, split the sample into `var == k`
# and the rest; the R² of the split is the R² of a regression of income on
# the split dummy.

# %%
t = read("data1")[["sex", "ybirth", "yedu", "emp", "income"]].dropna()
r2 = {}
i = 0
for var in ["sex", "ybirth", "yedu", "emp"]:
    for k in sorted(t[var].unique()):
        i += 1
        r2[f"r2_{i}"] = sp.regress("income ~ split", data=t.assign(split=(t[var] == k).astype(float))).r2
        r2.setdefault("_names", []).append(f"{var}=={k:g}")
names = r2.pop("_names")
sec9_10_splits = scalars(**r2)
print(pd.Series(list(r2.values()), index=names).sort_values(ascending=False).head(10).round(4))

# %% [markdown]
# ## Standardized coefficients and skewness (anbeta.do)
#
# `X1` has half ones, `X2` has the first `i` of 1,000 rows set to one, and
# `Y = 2 X1 + 2 X2 + e`. Both unstandardized slopes are 2, but the
# standardized coefficient of `X2` follows its skewness. The draws (`e`
# and the random order) are made here once and written to
# `<cache>/csv/anbeta_draws.csv` for the Stata run; the do-file's loop over
# `i = 5, ..., 995` is run in steps of 10.

# %%
rng = np.random.default_rng(741967)
sim = pd.DataFrame({"X1": (np.arange(1, 1001) < 500).astype(float), "error": rng.standard_normal(1000),
                    "r": rng.uniform(size=1000)}).sort_values("r", kind="stable").reset_index(drop=True)
(CACHE / "csv").mkdir(parents=True, exist_ok=True)
sim[["X1", "error"]].rename(columns={"X1": "x1"}).to_csv(CACHE / "csv" / "anbeta_draws.csv", index=False, float_format="%.17g")
sx1 = sim["X1"].std()
b1, b2, sk = {}, {}, {}
for i in range(5, 1000, 10):
    s = sim.assign(X2=(np.arange(1, 1001) <= i).astype(float))
    s["Y"] = f32(2 * s["X1"] + 2 * s["X2"] + s["error"])
    m = sp.regress("Y ~ X1 + X2", data=s)
    sy = s["Y"].std()
    b1[f"i{i}"] = m.params["X1"] * sx1 / sy
    b2[f"i{i}"] = m.params["X2"] * s["X2"].std() / sy
    sk[f"i{i}"] = sp.sumstats(s, vars=["X2"], stats=["skewness"], output="numeric").iloc[0, 0]
sec9_11_beta1, sec9_11_beta2, sec9_11_skew = scalars(**b1), scalars(**b2), scalars(**sk)
pd.DataFrame({"skewness": sk, "beta1": b1, "beta2": b2}).plot(x="skewness", ylabel="Standardized coefficient");

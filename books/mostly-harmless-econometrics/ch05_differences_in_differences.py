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
# # Chapter 5 — Parallel Worlds: Fixed Effects, Differences-in-Differences, and Panel Data
#
# Joshua Angrist and Jörn-Steffen Pischke, *Mostly Harmless Econometrics*
# (2009), Chapter 5, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch05.do`](stata/ch05.do) runs the same analysis in
# Stata; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Data (MHE Data Archive and David Autor's archive): Card and Krueger (1994)
# `public.dat`; Card (1992) `tn8992.dat` with `xstate.sas`; Pischke (2007)
# `graderep.dta` with `graderep.do`; Autor (2003) `autor-jole-2003.dta` with
# Autor's Table 7 program. Table 5.2.3 (Besley and Burgess 2004) is not
# covered: the LSE data links are dead.
#
# Original code for this chapter: [`xstate.sas`](original/chapt4/xstate.sas),
# [`graderep.do`](original/graderep.do),
# [`check.sas`](original/njmin/check.sas) and
# [`JOLEcluster-runs_table7.do`](original/table7/JOLEcluster-runs_table7.do)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from mhe_data import read_data

# %% [markdown]
# ## Table 5.2.1 — Average employment per store before and after the New Jersey minimum wage increase
#
# Full-time-equivalent employment (full-time workers + ½ part-time +
# managers) in fast-food restaurants in New Jersey, where the minimum wage
# rose in April 1992, and in eastern Pennsylvania, where it did not. Stata:
# ```stata
# gen FTE  = EMPFT  + 0.5 * EMPPT  + NMGRS
# gen FTE2 = EMPFT2 + 0.5 * EMPPT2 + NMGRS2
# tabstat FTE FTE2, by(STATE) stat(mean semean)
# ttest FTE, by(STATE) unequal
# ```
# The changes and the difference-in-differences come from the stacked
# store data with standard errors clustered by store.

# %%
ck = read_data("public.dat")
ck["FTE1"] = ck.EMPFT + 0.5 * ck.EMPPT + ck.NMGRS
ck["FTE2"] = ck.EMPFT2 + 0.5 * ck.EMPPT2 + ck.NMGRS2
for v, w in [("FTE", "FTE1"), ("FTE2", "FTE2")]:
    for s in (0, 1):
        x = ck.loc[ck.STATE == s, w].dropna()
        globals()[f"ex5_2_1_{v}_s{s}_mean"] = x.mean()
        globals()[f"ex5_2_1_{v}_s{s}_se"] = x.std() / np.sqrt(len(x))
        globals()[f"ex5_2_1_{v}_s{s}_n"] = len(x)
    tt = sp.ttest(ck, w, by="STATE", unequal=True)
    globals()[f"ex5_2_1_{v}_diff"] = -tt.estimate
    globals()[f"ex5_2_1_{v}_diff_se"] = tt.se

ck["store"] = np.arange(1, len(ck) + 1)
long = ck.melt(id_vars=["store", "STATE"], value_vars=["FTE1", "FTE2"], var_name="wave", value_name="FTE")
long["after"] = (long.wave == "FTE2").astype(int)
long["nj_after"] = long.STATE * long.after
ex5_2_1_change_s0 = sp.regress("FTE ~ after", data=long[long.STATE == 0], cluster="store")
ex5_2_1_change_s1 = sp.regress("FTE ~ after", data=long[long.STATE == 1], cluster="store")
ex5_2_1_dd = sp.regress("FTE ~ STATE + after + nj_after", data=long, cluster="store")

fmt = lambda b, se: f"{b:.2f} ({se:.2f})"
print(pd.DataFrame({
    "PA": [fmt(ex5_2_1_FTE_s0_mean, ex5_2_1_FTE_s0_se), fmt(ex5_2_1_FTE2_s0_mean, ex5_2_1_FTE2_s0_se),
           fmt(ex5_2_1_change_s0.params["after"], ex5_2_1_change_s0.std_errors["after"])],
    "NJ": [fmt(ex5_2_1_FTE_s1_mean, ex5_2_1_FTE_s1_se), fmt(ex5_2_1_FTE2_s1_mean, ex5_2_1_FTE2_s1_se),
           fmt(ex5_2_1_change_s1.params["after"], ex5_2_1_change_s1.std_errors["after"])],
    "NJ - PA": [fmt(ex5_2_1_FTE_diff, ex5_2_1_FTE_diff_se), fmt(ex5_2_1_FTE2_diff, ex5_2_1_FTE2_diff_se),
                fmt(ex5_2_1_dd.params["nj_after"], ex5_2_1_dd.std_errors["nj_after"])],
}, index=["FTE before", "FTE after", "Change"]))

# %% [markdown]
# Employment fell in Pennsylvania and rose slightly in New Jersey: the
# difference-in-differences is +2.75 FTE workers per store, the opposite of
# what a competitive labor market predicts.
#
# ## Table 5.2.2 — Regression-DD estimates of minimum wage effects on teens, 1989 to 1992
#
# State-level changes between 1989 and 1992 regressed on the fraction of
# teenagers whose 1989 wage was between the old and the new federal minimum
# (\$3.35–4.25), weighted by the number of teenagers in the 1989 CPS. Stata
# (the regressions of `xstate.sas`, with SAS `WEIGHT` as analytic weights):
# ```stata
# reg dwage2 affect2 [aw=n_89]
# reg dwage2 affect2 demp2 [aw=n_89]
# reg dwage2 affect2 demp2 dwmen [aw=n_89]
# reg dtemp2 affect2 [aw=n_89]
# ...
# ```

# %%
tn = read_data("tn8992.dat")
tn["dtemp2"] = tn.temp92 - tn.temp89
tn["demp2"] = tn.emp92 - tn.emp89
tn["dwage2"] = tn.lwage92 - tn.lwage89
tn["dwmen"] = tn.lwmen92 - tn.lwmen89
w = dict(data=tn, weights="n_89")
ex5_2_2_c1 = sp.regress("dwage2 ~ affect2", **w)
ex5_2_2_c2 = sp.regress("dwage2 ~ affect2 + demp2", **w)
ex5_2_2_c3 = sp.regress("dwage2 ~ affect2 + demp2 + dwmen", **w)
ex5_2_2_c4 = sp.regress("dtemp2 ~ affect2", **w)
ex5_2_2_c5 = sp.regress("dtemp2 ~ affect2 + demp2", **w)
ex5_2_2_c6 = sp.regress("dtemp2 ~ affect2 + demp2 + dwmen", **w)
print(sp.regtable([ex5_2_2_c1, ex5_2_2_c2, ex5_2_2_c3, ex5_2_2_c4, ex5_2_2_c5, ex5_2_2_c6]))

# %% [markdown]
# Teen wages rose most where more teenagers were affected by the increase,
# but once overall employment growth is controlled, teen employment did not
# fall there.
#
# ## Figure 5.2.3 — Grade repetition around the short school years in West Germany
#
# In 1966–67 most West German states shortened two school years to move the
# start of the school year; Bavaria, Berlin and Hamburg did not. Stata
# (`graderep.do`; its Stata 5 `for` and `reshape groups` syntax is written in
# current Stata):
# ```stata
# foreach v of varlist stud* repeat* {
#     replace `v' = . if `v' == 0
# }
# gen rq1 = repeat1/stud1  ...
# drop if bula=="ns"
# gen treat = 1
# replace treat = 2 if bula=="bay"
# replace treat = 3 if bula=="ber" | bula=="hh"
# collapse (sum) repeat1-repeat4 stud1-stud4, by(year treat)
# ```

# %%
gr = read_data("graderep.dta")
for c in [c for c in gr.columns if c.startswith(("stud", "repeat"))]:
    gr[c] = gr[c].where(gr[c] != 0)
for g in range(1, 5):
    gr[f"rq{g}"] = (gr[f"repeat{g}"] / gr[f"stud{g}"]).astype("float32").astype(float)
gr.loc[(gr.bula == "saar") & (gr.year == 1961), "rq4"] = np.nan
temp = gr.copy()

agg = gr[gr.bula != "ns"].copy()
agg["treat"] = np.select([agg.bula == "bay", agg.bula.isin(["ber", "hh"])], [2, 3], 1)
sums = [f"repeat{g}" for g in range(1, 5)] + [f"stud{g}" for g in range(1, 5)]
agg = agg.groupby(["year", "treat"])[sums].sum(min_count=1).reset_index()
for g in range(1, 5):
    agg.loc[agg.year.between(1962, 1964), f"repeat{g}"] = np.nan
    agg[f"rq{g}"] = (agg[f"repeat{g}"] / agg[f"stud{g}"]).astype("float32").astype(float)
    for r in agg.itertuples():
        val = getattr(r, f"rq{g}")
        if not np.isnan(val):
            globals()[f"ex5_2_3_rate_t{r.treat}_g{g}_{r.year}"] = val

fig, ax = plt.subplots(figsize=(7, 4))
names = {1: "Short school years", 2: "Bavaria", 3: "Berlin and Hamburg"}
for t, style in [(1, "o-"), (2, "s--"), (3, "^:")]:
    d = agg[agg.treat == t]
    ax.plot(d.year, d.rq1, style, color="black", label=names[t])
ax.set_xlabel("School year")
ax.set_ylabel("Fraction repeating first grade")
ax.legend()
plt.show()

# %% [markdown]
# The regressions of `graderep.do`: the repetition rate by state, year and
# grade on `ksj`, a dummy for the cohorts in a short school year (`ksj2`
# also treats Lower Saxony, which phased the change in, as untreated).
# ```stata
# reshape long rq stud, i(bula year) j(grade)
# reg rq ksj i.land i.grade i.year [aw=stud]
# reg rq ksj i.land##i.grade i.year [aw=stud]
# reg rq ksj i.land##i.grade i.land##i.year i.grade##i.year [aw=stud]
# reg rq ksj i.land i.grade i.year [aw=stud], cluster(land)
# ```

# %%
long = temp[~temp.year.between(1962, 1964)].melt(
    id_vars=["bula", "year"], value_vars=[f"rq{g}" for g in range(1, 5)], var_name="g", value_name="rq")
studs = temp[~temp.year.between(1962, 1964)].melt(
    id_vars=["bula", "year"], value_vars=[f"stud{g}" for g in range(1, 5)], var_name="g", value_name="stud")
long["grade"] = long.g.str[-1].astype(int)
long["stud"] = studs.stud.to_numpy()
long["ksj"] = 0
long.loc[long.year == 1966, "ksj"] = 1
long.loc[(long.year == 1967) & (long.grade >= 2), "ksj"] = 1
long.loc[(long.year == 1968) & (long.grade >= 3), "ksj"] = 1
long.loc[(long.year == 1969) & (long.grade == 4), "ksj"] = 1
long.loc[long.bula.isin(["bay", "ber", "hh"]), "ksj"] = 0
long["ksj2"] = np.where(long.bula == "ns", 0, long.ksj)
long = long.dropna(subset=["rq", "stud"])

ex5_2_3_mean_rq = np.average(long.rq, weights=long.stud)
specs = {
    1: "C(bula) + C(grade) + C(year)",
    2: "C(bula) * C(grade) + C(year)",
    3: "C(bula) * C(grade) + C(bula) * C(year) + C(grade) * C(year)",
}
res = {}
for r, spec in specs.items():
    for k in ["ksj", "ksj2"]:
        m = sp.regress(f"rq ~ {k} + {spec}", data=long, weights="stud")
        globals()[f"ex5_2_3_r{r}_{k}_b"], globals()[f"ex5_2_3_r{r}_{k}_se"] = m.params[k], m.std_errors[k]
        res[(r, k)] = fmt(m.params[k] * 100, m.std_errors[k] * 100)
    m = sp.regress(f"rq ~ ksj + {spec}", data=long[long.bula != "ns"], weights="stud")
    ex = f"ex5_2_3_r{r}_nons"
    globals()[f"{ex}_b"], globals()[f"{ex}_se"] = m.params["ksj"], m.std_errors["ksj"]
    res[(r, "ksj, no NS")] = fmt(m.params["ksj"] * 100, m.std_errors["ksj"] * 100)
for k in ["ksj", "ksj2"]:
    m = sp.regress(f"rq ~ {k} + {specs[2]}", data=long[long.grade >= 2], weights="stud")
    globals()[f"ex5_2_3_g24_{k}_b"], globals()[f"ex5_2_3_g24_{k}_se"] = m.params[k], m.std_errors[k]
    m = sp.regress(f"rq ~ {k} + {specs[1]}", data=long, weights="stud", cluster="bula")
    globals()[f"ex5_2_3_cl_{k}_b"], globals()[f"ex5_2_3_cl_{k}_se"] = m.params[k], m.std_errors[k]
    res[("clustered", k)] = fmt(m.params[k] * 100, m.std_errors[k] * 100)
print("Effect of a short school year on grade repetition (percentage points)")
print(pd.Series(res))

# %% [markdown]
# A short school year raised grade repetition by about one percentage point,
# on a mean of 3.8%.
#
# ## Figure 5.2.4 — The implied-contract exception and temporary help employment
#
# Leads and lags of the adoption of the implied-contract exception to
# employment at will in a regression of log state temporary help employment
# on state and year effects (and, in the book's figure, state-specific
# linear trends), with standard errors clustered by state. Stata (Autor's
# Table 7 program; the community code writes the dummies with factor
# notation):
# ```stata
# gen lnemp = ln(annemp)
# gen t = year - 78
# drop if state == 98
# keep if year >= 79 & year <= 95
# reg lnths lnemp admico_2 admico_1 admico0 admico1 admico2 admico3 mico4 ///
#     admppa_2 ... mppa4 admgfa_2 ... mgfa4 i.year i.state i.state#c.t, cluster(state)
# ```
# Stata and StatsPAI drop different (but equivalent) collinear state-trend
# columns; the coefficients reported are the same.

# %%
au = read_data("autor-jole-2003.dta")
au["lnemp"] = np.log(au.annemp)
au["t"] = au.year - 78
au = au[(au.state != 98) & au.year.between(79, 95)]
leads = ["admico_2", "admico_1", "admico0", "admico1", "admico2", "admico3", "mico4"]
others = ["admppa_2", "admppa_1", "admppa0", "admppa1", "admppa2", "admppa3", "mppa4",
          "admgfa_2", "admgfa_1", "admgfa0", "admgfa1", "admgfa2", "admgfa3", "mgfa4"]
rhs = " + ".join(["lnemp"] + leads + others)
no_trend = sp.regress(f"lnths ~ {rhs} + C(year) + C(state)", data=au, cluster="state")
trend = sp.regress(f"lnths ~ {rhs} + C(year) + C(state) + C(state):t", data=au, cluster="state")
for tag, m in [("nt", no_trend), ("tr", trend)]:
    for v in ["lnemp"] + leads:
        globals()[f"ex5_2_4_{tag}_{v}_b"] = m.params[v]
        globals()[f"ex5_2_4_{tag}_{v}_se"] = m.std_errors[v]
ex5_2_4_tr_n = trend.nobs

labels = ["2 yr prior", "1 yr prior", "Yr of adopt", "1 yr after", "2 yr after", "3 yr after", "4+ yr after"]
b = trend.params[leads] * 100
se = trend.std_errors[leads] * 100
fig, ax = plt.subplots(figsize=(7, 4))
ax.errorbar(range(7), b, yerr=1.96 * se, fmt="o-", color="black", capsize=3)
ax.axhline(0, color="gray", lw=0.8)
ax.set_xticks(range(7), labels, rotation=30)
ax.set_ylabel("Log points")
ax.set_xlabel("Time relative to adoption of the implied-contract exception")
plt.tight_layout()
plt.show()

# %% [markdown]
# There is no effect before adoption and a growing effect afterwards:
# temporary help employment is about 10–20% higher in the years after a
# state's courts adopted the exception.

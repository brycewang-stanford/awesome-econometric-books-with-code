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
# # Chapter 3 — Organizing and handling economic data
#
# Baum, *An Introduction to Modern Econometrics Using Stata*, 2nd edition,
# Chapter 3, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI)
# and pandas. The author's do-file is [`original/ch3.do`](original/ch3.do);
# the Stata reference run is [`stata/ch03.do`](stata/ch03.do). Results are
# numbered `ex3_1`, `ex3_2`, ... in the order of the do-file.
#
# Stata's `joinby`, `stack`, `separate`, `reshape`, frames (`frlink`,
# `frget`, `frval`, `fralias`) and `tsspell` are pandas merges, concatenations
# and group operations; `collapse`, `reshape`, `dtable`-style tables and the
# regressions use StatsPAI.

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from bm_data import labels, read, webuse
from bmfit import Fit, f32, ordered, scalars, summ, vec

# %% [markdown]
# ## Combining data sets: `joinby`

# %%
parent, child = read("parent"), read("child")
print(parent.sort_values(["family_id", "parent_id"]), child.sort_values(["family_id", "child_id"]))
# Stata: joinby family_id using child  (all pairs within a family; x1 from the master data)
jb = parent.merge(child.drop(columns="x1"), on="family_id").sort_values(
    ["family_id", "parent_id", "child_id"])
print(jb.to_string(index=False))
ex3_1 = scalars(N=len(jb), mean_x1=jb["x1"].mean(), sum_x2=jb["x2"].sum())

# %%
# Stata: bysort family_id: generate partner_id = parent_id[1] if _n == 2; drop if mi(partner_id)
p2 = parent.sort_values("family_id", kind="stable").copy()
pos = p2.groupby("family_id").cumcount()
p2["partner_id"] = p2.groupby("family_id")["parent_id"].transform("first").where(pos == 1)
p2 = p2.dropna(subset=["partner_id"])
jb2 = p2.merge(child.drop(columns="x1"), on="family_id")
ex3_2 = scalars(N=len(jb2))
ex3_2b = summ(jb2, ["x1", "x2", "x3"])
print(jb2)

# %% [markdown]
# ## `stack` and `separate`

# %%
wide = read("mathpnl_wide")
# Stata: stack expp1992 avgsal1992 expp1998 avgsal1998, into(expp sal) wide clear
st = pd.concat([
    pd.DataFrame({"_stack": 1, "expp": wide["expp1992"], "sal": wide["avgsal1992"],
                  "expp1992": wide["expp1992"], "expp1998": np.nan}),
    pd.DataFrame({"_stack": 2, "expp": wide["expp1998"], "sal": wide["avgsal1998"],
                  "expp1992": np.nan, "expp1998": wide["expp1998"]})], ignore_index=True)
ex3_3 = summ(st, ["expp", "sal", "expp1992", "expp1998"])
fig, ax = plt.subplots(figsize=(5, 4))
ax.scatter(st["sal"], st["expp1992"], marker="o", facecolors="none", edgecolors="C0", label="1992")
ax.scatter(st["sal"], st["expp1998"], marker="x", color="C1", label="1998")
ax.set_xlabel("Average salaries"); ax.set_ylabel("Expenditures"); ax.legend(loc="lower right")
ax.set_title("School district expenditures versus average salaries")
plt.show()

# %%
long = read("mathpnl_long")
# Stata: separate expp, by(year) veryshortlabel
for y in sorted(long["year"].dropna().unique()):
    long[f"expp{int(y)}"] = long["expp"].where(long["year"] == y)
ex3_4 = summ(long, [f"expp{y}" for y in range(1992, 1999)])

# %% [markdown]
# ## `collapse`

# %%
grun = webuse("grunfeld")
ex3_5 = summ(grun, ["mvalue", "invest", "kstock"])
yr = sp.collapse(grun, {"mvalue": "mean", "invest": "sum", "kstock": "mean"}, by="year")
yr = yr.rename(columns={"invest": "totinvYr"})
ex3_6 = summ(yr, ["mvalue", "totinvYr", "kstock"])

# %% [markdown]
# ## Panels with gaps: `tsspell`
#
# `tsspell year, cond(D.year == 1)` numbers the runs of consecutive years
# within each company (`_spell`) and counts the position in the run
# (`_seq`); the first year of a run has `D.year` missing or not 1, so it
# gets `_spell = 0` and `_seq = 0`.

# %%
def tsspell(d):
    d = d.sort_values(["company", "year"]).copy()
    prev = d.groupby("company")["year"].shift()
    cond = (d["year"] - prev) == 1
    start = cond & ~cond.groupby(d["company"]).shift(fill_value=False)
    d["_spell"] = start.astype(int).groupby(d["company"]).cumsum().where(cond, 0)
    run = (~cond).cumsum()
    d["_seq"] = cond.astype(int).groupby(run).cumsum().where(cond, 0)
    return d


gaps = read("grunfeldgaps")
sp1 = tsspell(gaps)
nspell = sp1.groupby("company")["_spell"].transform("max")
kept = sp1[nspell <= 1]
ex3_7 = scalars(N=len(kept), ncomp=kept["company"].nunique())
print(kept.groupby("company")["year"].agg(["min", "max", "count"]))

# %%
sp2 = tsspell(gaps)
# Stata: replace _spell = F._spell if _spell == 0  (F. needs the next year to exist)
nxt = sp2.groupby("company")[["year", "_spell"]].shift(-1)
fwd = nxt["_spell"].where(nxt["year"] == sp2["year"] + 1)
sp2["_spell"] = np.where(sp2["_spell"] == 0, fwd, sp2["_spell"])
maxspell = (sp2["_seq"] + 1).groupby([sp2["company"], sp2["_spell"].fillna(-1)]).transform("max")
kept2 = sp2[~(maxspell < 5)]
ex3_8 = scalars(N=len(kept2))
ex3_8b = summ(kept2, ["invest", "mvalue", "kstock"])

# %% [markdown]
# ## `statsby` and moving correlations

# %%
grun = webuse("grunfeld")
# Stata: recode year (1935/1939=1) (1040/1944=2) (1945/1949=3) (1950/1954=4), generate(quinq)
# (1040/1944, a typo in the do-file, still covers 1940-1944)
grun["quinq"] = pd.cut(grun["year"], [1934, 1939, 1944, 1949, 1954], labels=[1, 2, 3, 4]).astype(int)
q = grun.groupby("quinq")["invest"].agg(mean="mean", sd="std").reset_index()
print(q)
ex3_9_quinq, ex3_9_mean, ex3_9_sd = vec(q["quinq"]), vec(f32(q["mean"])), vec(f32(q["sd"]))

# %%
# Stata: mvcorr invest mvalue, window(5) generate(rho)  (on companies 1-4; mvcorr stores a float)
g4 = grun[grun["company"] <= 4].sort_values(["company", "year"])
g4["rho"] = (g4.groupby("company")[["invest", "mvalue"]]
             .apply(lambda d: d["invest"].rolling(5).corr(d["mvalue"])).reset_index(level=0, drop=True))
ex3_10 = vec(f32(g4["rho"].dropna()))
ex3_10_n = scalars(n=g4["rho"].notna().sum())
fig, axes = plt.subplots(1, 4, figsize=(11, 3), sharey=True)
for ax, (c, d) in zip(axes, g4.groupby("company")):
    ax.plot(d["year"], d["rho"]); ax.axhline(0, color="grey", lw=0.8); ax.set_ylim(-1, 1)
    ax.set_title(f"company {int(c)}")
fig.suptitle("Investment versus market value: Moving correlations by firm")
plt.show()

# %% [markdown]
# ## `reshape`

# %%
rs = read("reshapestate")
# Stata: reshape long pop, i(state) j(year)
lg = sp.reshape(rs, "long", stubs="pop", id="state", j="year")
print(lg)
ex3_11 = summ(lg, ["pop", "year", "area"])
# Stata: reshape wide pop, i(state) j(year)
wd = sp.reshape(lg, "wide", stubs="pop", id="state", j="year")
print(wd)
ex3_12 = summ(wd, ["pop1970", "pop1980", "pop1990", "pop2000"])

# %% [markdown]
# ## Frames: linking the Household Pulse microdata to state and group data
#
# Each `frlink m:1 key, frame(f)` + `frget vars, from(f)` is a many-to-one
# left merge.

# %%
pulse = read("pulse_week52")
ex3_13 = summ(pulse, ["hhincome"])
pop = read("pop2020_2023")
votes = read("votes20")
medinc = read("medinc")
med_R = medinc.dropna(subset=["rcat"])[["rcat", "medinc_r", "medinc_del_r", "RACE"]]
med_A = medinc.dropna(subset=["acat"])[["acat", "medinc_a", "medinc_del_a", "arange"]]
med_E = medinc.dropna(subset=["ecat"])[["ecat", "medinc_e", "medinc_del_e", "educ"]]
pf = (pulse.merge(votes[["STATE", "d_share"]], on="STATE", how="left", validate="m:1")
      .merge(pop[["STATE", "lpop2022", "drate2022"]], on="STATE", how="left", validate="m:1")
      .merge(med_R, on="rcat", how="left", validate="m:1")
      .merge(med_A, on="acat", how="left", validate="m:1")
      .merge(med_E, on="ecat", how="left", validate="m:1"))
assert len(pf) == len(pulse)

# %%
# Stata: tabstat hhincome medinc_r if !mi(hhincome), by(RACE) nototal  (and by age, education)
hh = pf.dropna(subset=["hhincome"])
tabs = {}
for c, cat, lab in [("r", "rcat", "RACE"), ("a", "acat", "arange"), ("e", "ecat", "educ")]:
    t = hh.groupby(cat).agg(label=(lab, "first"), hhincome=("hhincome", "mean"),
                            median=(f"medinc_{c}", "mean"))
    print(t)
    vals = {}
    for k, row in t.iterrows():
        vals[f"hh{int(k)}"], vals[f"med{int(k)}"] = row["hhincome"], row["median"]
    tabs[c] = scalars(**vals)
ex3_14_r, ex3_14_a, ex3_14_e = tabs["r"], tabs["a"], tabs["e"]

# %%
base = "hhincome ~ d_share + lpop2022 + drate2022"
# Stata: regress hhincome d_share lpop2022 drate2022 medinc_r medinc_del_r, vce(cluster STATE)
ex3_15 = sp.regress(base + " + medinc_r + medinc_del_r", data=pf, cluster="STATE")
ex3_16 = sp.regress(base + " + medinc_a + medinc_del_a", data=pf, cluster="STATE")
ex3_17 = sp.regress(base + " + medinc_e + medinc_del_e", data=pf, cluster="STATE")
print(sp.esttab(ex3_15, ex3_16, ex3_17, se=False, title="Household income versus median income by category"))

# %%
# Stata: generate cregion = frval(pop, cregion); fralias add census_division = cdivision, from(pop)
pf = pf.merge(pop[["STATE", "cregion", "cdivision"]], on="STATE", how="left")
ex3_18 = vec(pf["cregion"].value_counts().sort_index())
ex3_19 = vec(pf["cdivision"].value_counts().sort_index())
print(pf["cregion"].value_counts().sort_index(), pf["cdivision"].value_counts().sort_index())

# %% [markdown]
# ## Tables of descriptive statistics: `dtable`
#
# `dtable ..., by(g, tests)` reports for each continuous variable the
# p-value of the F test from the regression on the group indicators.

# %%
c2d = read("census2d")
ex3_20 = summ(c2d, ["pop", "medage", "marr", "divr"])
c2d["marr_rate"] = f32(c2d["marr"] / (c2d["pop"] / 100000))
c2d["divr_rate"] = f32(c2d["divr"] / (c2d["pop"] / 100000))
print(sp.sumstats(c2d, ["pop", "medage", "marr", "divr"], by="popsize", stats=["mean", "sd"]))
dt = {}
for by in ["popsize", "region"]:
    b, se, rows = {}, {}, []
    for v in ["pop", "medage", "marr_rate", "divr_rate"]:
        for g in (1, 2):
            x = c2d.loc[c2d[by] == g, v]
            b[f"m{g}_{v}"], se[f"m{g}_{v}"] = x.mean(), x.std()
        r = sp.regress(f"{v} ~ C({by})", data=c2d)
        p = sp.test(r, [t for t in r.params.index if t.startswith(f"C({by})")])["pvalue"]
        b[f"p_{v}"], se[f"p_{v}"] = p, 0.0
        rows.append([v] + [f"{b[f'm{g}_{v}']:.2f} ({se[f'm{g}_{v}']:.2f})" for g in (1, 2)] + [f"{p:.4f}"])
    dt[by] = Fit(pd.Series(b), pd.Series(se))
    print(pd.DataFrame(rows, columns=["", f"{by}=1", f"{by}=2", "Test"]).to_string(index=False))
ex3_21_popsize, ex3_21_region = dt["popsize"], dt["region"]

# %% [markdown]
# ## `table` and `collect`: blood pressure before and after

# %%
bp = read("bpress")
ex3_22 = summ(bp, ["bp", "bp0", "sex", "agegrp", "when"])
print(pd.crosstab(bp["agegrp"], bp["sex"]))
print(bp.pivot_table(index="sex", columns="agegrp", values="bp", aggfunc="mean"))
cells = bp.groupby(["sex", "agegrp", "when"])["bp"].agg(["mean", "median"])
print(cells.unstack("when"))
vals = {}
for (s, a, w), row in cells.iterrows():
    vals[f"mean{int(s)}{int(a)}{int(w)}"] = row["mean"]
    vals[f"p50{int(s)}{int(a)}{int(w)}"] = row["median"]
ex3_23 = scalars(**vals)

# %%
# Stata: table (sex agegrp) (result), command(Before=r(mu_1) After=r(mu_2) Pvalue=r(p): ttest bp, by(when))
vals, rows = {}, []
for (s, a), d in bp.groupby(["sex", "agegrp"]):
    t = sp.ttest(d, "bp", by="when")
    mu1, mu2 = d.loc[d["when"] == 1, "bp"].mean(), d.loc[d["when"] == 2, "bp"].mean()
    vals[f"before{int(s)}{int(a)}"], vals[f"after{int(s)}{int(a)}"] = mu1, mu2
    vals[f"p{int(s)}{int(a)}"] = t.pvalue
    rows.append([int(s), int(a), mu1, mu2, t.pvalue])
ex3_24 = scalars(**vals)
print("Effects of blood-pressure medication")
print(pd.DataFrame(rows, columns=["sex", "agegrp", "Before", "After", "Pvalue"]).round(3).to_string(index=False))

# %%
PARITY_NOTES = {
    "ex3_2b": "bysort family_id without a stable sort leaves the order of the two parents of a family arbitrary: Stata's run listed parent 13 second in family 1026, pandas keeps the file order (parent 14 second); the other rows agree",
}

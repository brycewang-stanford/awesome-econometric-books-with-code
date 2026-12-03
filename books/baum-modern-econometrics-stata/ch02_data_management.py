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
# # Chapter 2 — Working with economic and financial data
#
# Baum, *An Introduction to Modern Econometrics Using Stata*, 2nd edition,
# Chapter 2, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI)
# and pandas. The author's do-file is [`original/ch2.do`](original/ch2.do);
# the Stata reference run is [`stata/ch02.do`](stata/ch02.do). Results are
# numbered `ex2_1`, `ex2_2`, ... in the order of the do-file.
#
# The chapter is about data management: listing, sorting, generating
# variables, `by`-group computations, labels and notes, loops and macros.
# Most of it is pandas. The summaries, tabulations and created variables are
# compared with Stata; listings and the do-file's loops over macros are
# shown as their Python counterparts. Stata's `generate` without `double`
# stores a float, so those variables are rounded with `f32` here.

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bm_data import labels, read, webuse
from bmfit import Fit, f32, scalars, summ, vec

# %% [markdown]
# ## Listing, sorting and describing

# %%
c2c = read("census2c")
region_lbl = labels("census2c", "region", stata=False)
print(c2c.assign(region=c2c["region"].map(region_lbl)).to_string(index=False))
ex2_1 = summ(c2c, ["pop", "popurb", "medage", "marr", "divr"])
# Stata: sort region pop; list, sepby(region)
print(c2c.sort_values(["region", "pop"]).to_string(index=False))

# %%
c2a = read("census2a")
print(c2a.dtypes)
# Stata: encode region, generate(cenreg); tabulate cenreg
# encode numbers the distinct strings in sorted order
c2a["cenreg"] = pd.Categorical(c2a["region"]).codes + 1
print(sp.tab(c2a, "region", test=False))
ex2_2 = vec(c2a["cenreg"].value_counts().sort_index())

# %% [markdown]
# ## Generating and replacing variables

# %%
c2c["urbanized"] = f32(c2c["popurb"] / c2c["pop"])
ex2_3 = summ(c2c, ["urbanized"])
c2c["urbanized"] = f32(100 * c2c["urbanized"])
ex2_4 = summ(c2c, ["urbanized"])
# Stata: gsort region -pop; sort pop; list in 1/5 and in -5/l
print(c2c.sort_values(["region", "pop"], ascending=[True, False])[["region", "state", "pop"]])
print(c2c.nsmallest(5, "pop")[["state", "region", "pop"]], c2c.nlargest(5, "pop")[["state", "region", "pop"]])

# %%
# Stata: generate medagel = medage if pop > 5000
c2c["medagel"] = c2c["medage"].where(c2c["pop"] > 5000)
ex2_5 = summ(c2c, ["medagel"])
ex2_6 = summ(c2c[c2c["pop"] > 5000], ["medage"])
# Stata: generate smallpop = (pop <= 5000) if !mi(pop)
c2c["smallpop"] = (c2c["pop"] <= 5000).astype(float).where(c2c["pop"].notna())
c2c["largepop"] = (c2c["pop"] > 5000).astype(float).where(c2c["pop"].notna())
print(c2c[["state", "pop", "smallpop", "largepop"]].sort_values("state").to_string(index=False))

# %% [markdown]
# ## `by`-group statistics

# %%
# Stata: by region, sort: summarize medage marr divr
ex2_7_r1 = summ(c2c[c2c["region"] == 1], ["medage", "marr", "divr"])
ex2_7_r2 = summ(c2c[c2c["region"] == 2], ["medage", "marr", "divr"])
# Stata: tabstat medage, by(region) statistics(N mean sd min max)
print(sp.sumstats(c2c, ["medage"], by="region", stats=["n", "mean", "sd", "min", "max"]))
c2c["popsize"] = c2c["smallpop"] + 2 * c2c["largepop"]
# Stata: by region popsize, sort: summarize medage marr divr
grp = {(r, p): d for (r, p), d in c2c.groupby(["region", "popsize"])}
ex2_8_r1p1, ex2_8_r1p2, ex2_8_r2p1, ex2_8_r2p2 = (
    summ(grp[(r, p)], ["medage", "marr", "divr"]) for r in (1, 2) for p in (1, 2))
# Stata: label define popsize ...; by popsize, sort: summarize medage
popsize_lbl = {1: "<= 5 million", 2: "> 5 million"}
ex2_9_p1, ex2_9_p2 = (summ(c2c[c2c["popsize"] == p], ["medage"]) for p in (1, 2))
print(c2c.groupby(c2c["popsize"].map(popsize_lbl))["medage"].describe())

# %%
# Stata: generate netmarr2x = cond(marr/divr > 2, 1, 2); tabstat pop medage, by(netmarr2x)
c2c["netmarr2x"] = np.where(c2c["marr"] / c2c["divr"] > 2, 1, 2)
ex2_10_k1, ex2_10_k2 = (summ(c2c[c2c["netmarr2x"] == k], ["pop", "medage"]) for k in (1, 2))
# Stata: generate medagebrack = recode(medage,28,29,30,31,32,33); tabulate medagebrack
cuts = np.array([28, 29, 30, 31, 32, 33], float)
c2c["medagebrack"] = cuts[np.minimum(np.searchsorted(cuts, c2c["medage"].to_numpy(), side="left"),
                                     len(cuts) - 1)]
ex2_11 = vec(c2c["medagebrack"].value_counts().sort_index())
fig, ax = plt.subplots(figsize=(5, 3))
counts = c2c["medagebrack"].value_counts().sort_index()
ax.bar(counts.index, counts.to_numpy(), color="0.9", edgecolor="black")
for x, n in counts.items():
    ax.annotate(str(n), (x, n), ha="center", va="bottom")
ax.set_xlabel("Upper limits of median age"); ax.set_ylabel("Frequency")
ax.set_title("Northeast and north central states: Median age")
plt.show()

# %%
# Stata: gsort region -pop; by region: generate totpop = sum(pop)
c2s = c2c.sort_values(["region", "pop"], ascending=[True, False])
c2s["totpop"] = f32(c2s.groupby("region")["pop"].cumsum())
ex2_12 = vec(c2s["totpop"])
print(c2s.groupby("region").tail(1)[["region", "totpop"]])
# Stata: by region: egen meanpop = mean(pop)
c2s["meanpop"] = f32(sp.egen(c2s, "mean", "pop", by="region"))
ex2_13 = vec(c2s["meanpop"])
# Stata: by region popsize, sort: egen meanpop2 = mean(pop)   (listed here by state)
c2s["meanpop2"] = f32(sp.egen(c2s, "mean", "pop", by=["region", "popsize"]))
ex2_14 = vec(c2s.sort_values("state")["meanpop2"])

# %% [markdown]
# ## Loops over variables

# %%
gdp = read("gdp4cty")
# Stata: foreach c of local country { generate double `c'gdp = gdp`cc' ... }
for cc, c in enumerate(["US", "UK", "DE", "FR"], 1):
    gdp[f"{c}gdp"] = gdp[f"gdp{cc}"]
    gdp[f"lngdp{c}"] = np.log(gdp[f"{c}gdp"])
ex2_15 = summ(gdp, ["lngdpUS", "lngdpUK", "lngdpDE", "lngdpFR"])

# %% [markdown]
# ## Stored results and validation

# %%
c2b = read("census2b")
pop = c2b["pop"].dropna()
smean = pop.mean() / pop.std()
print(f"The standardized mean is {smean} = {pop.mean()}/{pop.std()}")
ex2_16 = scalars(mean=pop.mean(), sd=pop.std(), smean=smean)
ex2_17 = summ(c2b, ["pop", "medage", "drate"])
# Stata: mean pop medage  (estimates with standard errors sd/sqrt(n), on the common sample)
mm = c2b[["pop", "medage"]].dropna()
ex2_18 = Fit(mm.mean(), mm.std() / np.sqrt(len(mm)), len(mm))

# %%
# Stata: list if ~inrange(pop, 300000, 3e7); assert ...  (the asserts fail on purpose)
out_pop = ~c2b["pop"].between(300000, 3e7)          # missing counts as out of range, as in Stata
out_drate = ~c2b["drate"].between(109, 104 + 145)
miss_region = c2b["region"].fillna("").eq("")
print(c2b[out_pop], c2b.loc[miss_region, "state"])
# Stata: duplicates report state
print(c2b[c2b["state"].duplicated(keep=False)])
ex2_19 = scalars(pop_out=out_pop.sum(), drate_out=out_drate.sum(), region_mi=miss_region.sum(),
                 unique=c2b["state"].nunique(), N=len(c2b))

# %%
# Local macros and loops
country, ctycode = ["US", "UK", "DE", "FR"], [111, 112, 136, 134]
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

# %%
for i in range(1, 5):
    gdp[f"lngdp{i}"] = np.log(gdp[f"gdp{i}"])
ex2_20 = summ(gdp, [f"lngdp{i}" for i in range(1, 5)])
# Stata: foreach c of varlist gdp? { replace gdptot = gdptot + `c' }
gdp["gdptot"] = gdp.filter(regex=r"^gdp\d$").sum(axis=1)
ex2_21 = summ(gdp, ["gdp1", "gdp2", "gdp3", "gdp4", "gdptot"])
# Stata: rename gdp`i'_`y' gdp`cname'_`y'
gdp = gdp.rename(columns={f"gdp{i}_{y}": f"gdp{c}_{y}" for i, c in enumerate(country, 1)
                          for y in (1995, 1999)})
ex2_22 = summ(gdp, ["gdpUS_1995", "gdpUS_1999"])
# Stata: scalar root2 = sqrt(2.0); generate double rootGDP = gdp*root2
gdp["rootGDP"] = gdp["gdp"] * np.sqrt(2.0)
ex2_23 = summ(gdp, ["rootGDP"])

# %% [markdown]
# ## `collapse` and `statsby`

# %%
grun = webuse("grunfeld")
ex2_24 = summ(grun, ["mvalue", "invest", "kstock"])
# Stata: collapse (mean) mvalue (sum) totinvYr=invest (mean) kstock, by(year)
yr = sp.collapse(grun, {"mvalue": "mean", "invest": "sum", "kstock": "mean"}, by="year")
yr = yr.rename(columns={"invest": "totinvYr"})
ex2_25 = summ(yr, ["mvalue", "totinvYr", "kstock"])
yr.plot(x="year", y=["mvalue", "totinvYr", "kstock"], title="Time-series data from Grunfeld")
plt.show()

# %%
bp = read("bpress")
# Stata: bysort sex agegrp: summarize bp
print(bp.groupby(["sex", "agegrp"])["bp"].describe())
# Stata: statsby mean=r(mean) sd=r(sd) n=r(N), by(agegrp sex): summarize bp
st = bp.groupby(["agegrp", "sex"])["bp"].agg(mean="mean", sd="std", n="count").reset_index()
print(st)
ex2_26_mean, ex2_26_sd, ex2_26_n = vec(f32(st["mean"])), vec(f32(st["sd"])), vec(st["n"])

# %% [markdown]
# ## Python, Julia and Mata
#
# The do-file evaluates `2^16` in Python, Julia and Mata, then deflates five
# expenditure series in Mata. Here the deflation is a vectorised division.

# %%
print(2 ** 16)
exp = read("expdata")
defl = np.array([87.6, 97.4, 103.5, 110.1, 117.4])
# Stata (Mata): X[.,.] = X :/ D, with D = 0.01 :* defl; the variables are floats
rexp = exp.div(0.01 * defl, axis=1).apply(f32)
rexp.columns = ["r" + c for c in exp.columns]
print(rexp)
ex2_27 = summ(rexp, list(rexp.columns))

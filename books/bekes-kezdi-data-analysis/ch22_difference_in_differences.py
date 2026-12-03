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
# # Chapter 22 — Difference in Differences
#
# Békés and Kézdi, *Data Analysis for Business, Economics, and Policy*,
# Chapter 22, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Case study *How does a merger between airlines affect prices?* — the 2013
# merger of American Airlines and US Airways, with US domestic itineraries
# (origin × final destination × return markets) in 2011 and 2016. The
# authors' code:
# [`ch22-airlines.do`](original/ch22-airline-merger-prices/ch22-airlines.do).
# Stata reference: [`stata/ch22.do`](stata/ch22.do).
#
# The data file is large (860 MB); `bk_data.py` downloads it once. Weighted
# regressions use the 2011 passengers of the market as analytic weights
# (`[w=pass_bef]`, which is `sp.regress(..., weights="pass_bef")`). The
# variable `return` is called `ret` here, because `return` cannot appear in a
# formula. Stata's `ln(0)` is missing; numpy's is `-inf`, so zeros are set
# to missing first.

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read
from bkfit import scalars, stats, tslag

COLS = ["origin", "finaldest", "return", "return_sym", "airports", "stops", "year", "quarter", "passengers",
        "shareAA", "shareUS", "sharelargest", "itinfare", "avgprice"]
panel = read("originfinal-panel.dta", columns=COLS).rename(columns={"return": "ret"})


def ln(x):
    x = pd.Series(x, dtype=float)
    return np.log(x.where(x > 0))


# %% [markdown]
# ## The workfile: markets in 2011 and 2016

# %%
d = panel[panel["year"].isin([2011, 2016])].copy()
d["after"] = (d["year"] == 2016).astype(int)
d["before"] = (d["year"] == 2011).astype(int)
for c in ("AA", "US", "largest"):
    d[f"ptotal{c}"] = d[f"share{c}"] * d["passengers"]
keys = ["origin", "finaldest", "ret", "year"]
g = d.groupby(keys, sort=True)
work = pd.concat([g[["after", "before", "airports", "return_sym", "stops"]].first(),
                  g[["ptotalAA", "ptotalUS", "ptotallargest", "passengers", "itinfare"]].sum(min_count=0)],
                 axis=1).reset_index()
work["avgprice"] = work["itinfare"] / work["passengers"].where(work["passengers"] != 0)
for c in ("AA", "US", "largest"):
    work[f"share{c}"] = work[f"ptotal{c}"] / work["passengers"].where(work["passengers"] != 0)
# Stata: missing > 0 is true
pos = lambda s: (s > 0) | s.isna()
work["AA_and_US"] = (pos(work["shareAA"]) & pos(work["shareUS"])).astype(int)
work["AA_or_US"] = (pos(work["shareAA"]) | pos(work["shareUS"])).astype(int)
work["market"] = work.groupby(["origin", "finaldest", "ret"]).ngroup() + 1
work = work.sort_values(["market", "year"]).reset_index(drop=True)
L = lambda v: tslag(work, v, 5, "market", "year")
F = lambda v: tslag(work, v, -5, "market", "year")
work["pass_bef"] = work["passengers"].where(work["before"] == 1, L("passengers").where(work["after"] == 1))
work["balanced"] = (work.groupby("market")["avgprice"].transform("count") == 2).astype(int)
work["treated"] = L("AA_and_US")
work["treated"] = work["treated"].fillna(F("treated"))
work["untreated"] = 1 - L("AA_or_US")
work["untreated"] = work["untreated"].fillna(F("untreated"))
work["smallmkt"] = (work["passengers"] < 5000).astype(float).where(work["before"] == 1)
work["smallmkt"] = work["smallmkt"].fillna(L("smallmkt"))

cnt = {"N": len(work), "markets": work["market"].max()}
for y in (2011, 2016):
    for b in (0, 1):
        s = work.loc[(work["year"] == y) & (work["balanced"] == b), "passengers"]
        cnt[f"n{y}_b{b}"], cnt[f"pass{y}_b{b}"] = len(s), s.sum()
ex22_1_counts = scalars(**cnt)
ex22_1_pass11 = stats(work.loc[work["year"] == 2011, "passengers"], "p50", "p75", "p90", "mean", "sum", "N")
ex22_1_pass16 = stats(work.loc[work["year"] == 2016, "passengers"], "p50", "p75", "p90", "mean", "sum", "N")
bal = work[work["balanced"] == 1].copy()
grp = {}
for v in ("treated", "untreated"):
    s = bal.loc[(bal[v] == 1) & (bal["before"] == 1), "passengers"]
    grp[f"n_{v}"], grp[f"pass_{v}"] = len(s), s.sum()
ex22_1_groups = scalars(**grp)
ex22_1_price = stats(bal.loc[bal["before"] == 1, "avgprice"], "min", "p25", "p50", "p75", "max", "mean", "sd")
print(pd.Series(ex22_1_counts.params))

# %% [markdown]
# ## First differences: treated markets (AA and US both present in 2011)
#
# Change in log average price from 2011 to 2016, markets with no zero prices.

# %%
bal["lnavgp"] = ln(bal["avgprice"])
bal["d_lnavgp"] = bal["lnavgp"] - tslag(bal, "lnavgp", 5, "market", "year")
fdd = bal[bal.groupby("market")["avgprice"].transform(lambda s: (s == 0).sum()) == 0]


def fd(rhs, sub):
    return sp.regress(f"d_lnavgp ~ {rhs}", data=sub.dropna(subset=["d_lnavgp", "pass_bef"] + [v.strip() for v in rhs.split("+")]), weights="pass_bef", robust="hc1")


ex22_2_fd_all = fd("treated", fdd)
ex22_2_fd_small = fd("treated", fdd[fdd["smallmkt"] == 1])
ex22_2_fd_large = fd("treated", fdd[fdd["smallmkt"] == 0])
means = {}
for a in (0, 1):
    for t in (0, 1):
        s = fdd[(fdd["after"] == a) & (fdd["treated"] == t)].dropna(subset=["lnavgp", "pass_bef"])
        means[f"a{a}_t{t}"] = np.average(s["lnavgp"], weights=s["pass_bef"])
ex22_2_means = scalars(**means)
print(ex22_2_fd_all.summary())
print(pd.Series(ex22_2_means.params).round(4))

# %% [markdown]
# ## Quarterly price trends, treated and untreated markets

# %%
tr = bal.drop_duplicates("market")[["origin", "finaldest", "ret", "treated", "smallmkt"]]
q = panel.merge(tr, on=["origin", "finaldest", "ret"])
q["yq"] = (q["year"] - 1960) * 4 + q["quarter"] - 1


def trend(sub):
    sub = sub.dropna(subset=["avgprice", "passengers"])
    sub = sub[sub["passengers"] > 0]
    m = sub.groupby(["treated", "yq"]).apply(lambda s: np.average(s["avgprice"], weights=s["passengers"]),
                                             include_groups=False)
    return np.log(m.where(m > 0))


for s, sub in (("all", q), ("small", q[q["smallmkt"] == 1]), ("large", q[q["smallmkt"] == 0])):
    t = trend(sub)
    globals()[f"ex22_3_trend_{s}"] = scalars(**{f"t{int(a)}_q{int(b)}": v for (a, b), v in t.items()})
    if s == "all":
        for a, lab in ((1, "Treated markets"), (0, "Untreated markets")):
            plt.plot(t.loc[a].index, t.loc[a], label=lab)
        plt.ylabel("ln(average price, US dollars)")
        plt.xlabel("Quarter (Stata %tq)")
        plt.legend()
        plt.show()

# %% [markdown]
# ## First differences with covariates; the AA–US market share

# %%
b2 = bal.copy()
lnp = ln(b2["passengers"]).where(b2["before"] == 1)
b2["lnpass_bef"] = lnp.fillna(tslag(b2.assign(x=lnp), "x", 5, "market", "year"))
slb = b2["sharelargest"].where(b2["before"] == 1)
b2["sharelarge_bef"] = slb.fillna(tslag(b2.assign(x=slb), "x", 5, "market", "year"))
RHS = "lnpass_bef + ret + stops + sharelarge_bef"
ex22_4_fd_all = fd(f"treated + {RHS}", b2)
ex22_4_fd_small = fd(f"treated + {RHS}", b2[b2["smallmkt"] == 1])
ex22_4_fd_large = fd(f"treated + {RHS}", b2[b2["smallmkt"] == 0])
sb = (b2["shareAA"] + b2["shareUS"]).where(b2["before"] == 1)
b2["share_bef"] = sb.fillna(tslag(b2.assign(x=sb), "x", 5, "market", "year"))
pre = b2[b2["before"] == 1]
sh = {}
for tag, m in (("0", pre["share_bef"] == 0), ("mid", (pre["share_bef"] > 0) & (pre["share_bef"] < 1)),
               ("1", pre["share_bef"] == 1)):
    sh[f"n{tag}"], sh[f"sum{tag}"] = m.sum(), pre.loc[m, "passengers"].sum()
ex22_4_share = scalars(**sh)
ex22_4_share_all = fd(f"share_bef + {RHS}", b2)
ex22_4_share_small = fd(f"share_bef + {RHS}", b2[b2["smallmkt"] == 1])
ex22_4_share_large = fd(f"share_bef + {RHS}", b2[b2["smallmkt"] == 0])
print(ex22_4_fd_all.summary())

# %% [markdown]
# ## Diff-in-diffs on the unbalanced panel
#
# Log price on treatment × after, with the 2011 covariates and their
# interactions with after; standard errors clustered by market.

# %%
w5 = work.copy()
w5["lnavgp"] = ln(w5["avgprice"])
lpb = ln(w5["pass_bef"])
w5["lnpass_bef"] = lpb.where(w5["after"] != 1, tslag(w5.assign(x=lpb), "x", 5, "market", "year"))
slb = w5["sharelargest"].where(w5["before"] == 1)
w5["sharelarge_bef"] = slb.where(w5["after"] != 1, tslag(w5.assign(x=slb), "x", 5, "market", "year"))
for x in ("lnpass_bef", "ret", "stops", "sharelarge_bef"):
    w5[f"{x}Xafter"] = w5[x] * w5["after"]
tb = w5["AA_and_US"].astype(float).where(w5["before"] == 1)
w5["treatment"] = tb.where(w5["after"] != 1, tslag(w5.assign(x=tb), "x", 5, "market", "year"))
w5["treatmentXafter"] = w5["treatment"] * w5["after"]
DID = ("treatmentXafter + treatment + after + lnpass_bef + ret + stops + sharelarge_bef + lnpass_befXafter"
       " + retXafter + stopsXafter + sharelarge_befXafter")


def did(sub):
    cols = ["lnavgp", "pass_bef", "market"] + DID.split(" + ")
    return sp.regress(f"lnavgp ~ {DID}", data=sub.dropna(subset=cols), weights="pass_bef", cluster="market")


ex22_5_did_all = did(w5)
ex22_5_did_small = did(w5[w5["smallmkt"] == 1])
ex22_5_did_large = did(w5[w5["smallmkt"] == 0])
print(ex22_5_did_all.summary())

# %%
PARITY_NOTES = {}

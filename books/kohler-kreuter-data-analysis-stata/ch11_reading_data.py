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
# # Chapter 11 — Reading and writing data
#
# Kohler, Kreuter and Haensch, *Data Analysis Using Stata*, 4th edition,
# Chapter 11, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI)
# and pandas. The chapter reads one small table (the population of the
# German states) from text files in several layouts, combines the files of
# the GSOEP extract with `merge`, and reshapes and collapses panel data.
# Each data set is checked through its `summarize` line. The Stata
# reference run is [`stata/ch11.do`](stata/ch11.do).
#
# | Stata | pandas / StatsPAI |
# |---|---|
# | `import delimited` | `pd.read_csv` |
# | `infile` (free format) | split on white space |
# | `infile using x.dct` (column positions) | `pd.read_fwf` on the bytes (Stata's columns count bytes) |
# | `merge 1:1` / `merge m:1` | `pd.merge(..., validate=, indicator=True)` |
# | `collapse (sum) ..., by()` / `collapse ... [aw=w], by()` | `sp.collapse(d, "sum", by=)` / `sp.collapse(d, "mean", by=, weights=)` |
# | `reshape long` | `sp.reshape(d, "long", stubs=, id=, j=)` |
#
# **Not covered.** `popst1.xls` (`import excel`), and `popst1.sav` and the
# SAS transport file `popst1.v8xpt` (`import spss`, `import sasxport8`),
# which need `pyreadstat` (not in `requirements.txt`); `popst4.raw` is the free
# format of `popst3.raw` again; writing files (`export`, `outsheet`) has no
# number to check.
#
# Original code for this chapter: [`popst5kkh.dct`](original/daus4/popst5kkh.dct),
# [`popst6kkh.dct`](original/daus4/popst6kkh.dct), [`crpop.do`](original/daus4/crpop.do),
# [`crdata2.do`](original/daus4/crdata2.do) ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from daus_data import path, read
from kkfit import scalars, summ

V = ["area", "pop_total", "pop_male", "pop_female", "pop_dens"]

# %% [markdown]
# ## Text files in five layouts

# %%
# Stata: import delimited state area ... using popst1.raw, varnames(nonames)
p1 = pd.read_csv(path("popst1.raw"), header=None, names=["state"] + V, encoding="latin-1")
sec11_1_popst1 = summ(p1, V)
print(p1)
# Stata: import delimited using popst2.raw, varnames(1)
p2 = pd.read_csv(path("popst2.raw"), encoding="latin-1")
sec11_1_popst2 = summ(p2, V)
# Stata: infile str22 state area ... using popst3.raw   (free format: tokens in order)
tok = path("popst3.raw").read_text(encoding="utf-8").split()
p3 = pd.DataFrame(np.array(tok).reshape(-1, 6), columns=["state"] + V)
p3[V] = p3[V].astype(float)
sec11_1_popst3 = summ(p3, V)
# Stata: infile using popst5kkh.dct   (tab separated)
p5 = pd.read_csv(path("popst5.raw"), sep="\t", header=None, names=["state"] + V)
sec11_1_popst5 = summ(p5, V)
# Stata: infile using popst6kkh.dct   (_column(1) str22, (23) %5f, (28) %8f, (36) %7f, (43) %7f, (50) %4f)
with open(path("popst6.raw"), encoding="latin-1") as f:      # one character per byte
    p6 = pd.read_fwf(f, colspecs=[(0, 22), (22, 27), (27, 35), (35, 42), (42, 49), (49, 53)],
                     header=None, names=["state"] + V)
sec11_1_popst6 = summ(p6, V)

# %% [markdown]
# ## Combining the files of the GSOEP extract

# %%
ap = read("kkhsoep/ap")
apequiv = read("kkhsoep/apequiv")
m = ap.merge(apequiv, on="pid", how="outer", validate="1:1", indicator=True, suffixes=("", "_y"))
sec11_2_merge = scalars(both=(m["_merge"] == "both").sum(), N=len(m))
m = m.drop(columns="_merge")
ah = read("kkhsoep/ahbrutto")
mh = m.merge(ah, on="hid_1984", how="outer", validate="m:1", indicator=True, suffixes=("", "_h"))
counts = mh["_merge"].value_counts()
sec11_2_merge_hh = scalars(m1=counts.get("left_only", 0), m2=counts.get("right_only", 0), m3=counts["both"])
sec11_2_merged = summ(mh[(mh["ap6801"] >= 0) & (mh["_merge"] == "both")], ["ap6801", "i1110184"])

# %% [markdown]
# ## Collapse: the population of the states (crpop.do)

# %%
com = read("communities")
pop = sp.collapse(com, {"kmsq": "sum", "n": "sum", "n_male": "sum", "n_female": "sum"}, by="state_name")
pop["pop_dens"] = pop["n"] / pop["kmsq"]
print(pop)
sec11_3_collapse = summ(pop, ["kmsq", "n", "n_male", "n_female", "pop_dens"])

# %% [markdown]
# ## Reshape and collapse: life satisfaction 1984–2020 (crdata2.do)

# %%
d2 = read("data2w")
d2 = d2[["pid", "dweight"] + [c for c in d2.columns if c.startswith(("lsat", "hhinc"))]]
long = sp.reshape(d2, "long", stubs=["lsat", "hhinc"], id="pid", j="wave")
sec11_4_reshape = scalars(N=len(long))
agg = sp.collapse(long, "(mean) lsat hhinc", by="wave", weights="dweight")
print(agg.head())
agg = agg.set_index("wave")
sec11_4_agg_lsat = scalars(**{f"w{int(w)}": agg.loc[w, "lsat"] for w in agg.index})
sec11_4_agg_hhinc = scalars(**{f"w{int(w)}": agg.loc[w, "hhinc"] for w in agg.index})

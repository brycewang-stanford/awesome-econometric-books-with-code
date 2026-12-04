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
# # Chapter 3 — Instrumental Variables
#
# Joshua Angrist and Jörn-Steffen Pischke, *Mastering 'Metrics* (2014),
# Chapter 3, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI)
# from the book's official Stata code. The do-file
# [`stata/ch03.do`](stata/ch03.do) runs that code;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# The book's code for this chapter covers Table 3.3; the KIPP lottery data of
# Tables 3.1–3.2 are not public.
#
# Original code for this chapter:
# [`MDVE_Table33.do`](original/Chapter-3-Table-3-3/MDVE_Table33.do)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
from mm_data import read_data

# %% [markdown]
# ## Table 3.3 — Assigned and delivered treatments in the Minneapolis Domestic Violence Experiment
#
# Police officers were told at random to arrest, advise or separate the
# suspect, but did not always do what they were told. Stata
# (`MDVE_Table33.do`):
# ```stata
# gen d_other=(T_FINAL == 4)
# keep if d_other == 0
# estpost tabstat d_arrest d_advise d_separate total, by(assigned) ///
#     statistics(sum mean) columns(statistics)
# ```
# Treatment codes: 1 arrest, 2 advise, 3 separate (4 other, dropped).

# %%
mdve = read_data("mdve.dta")
mdve = mdve[mdve.T_FINAL != 4].copy()
ex3_3_n = len(mdve)

counts = sp.tab(mdve, "T_RANDOM", "T_FINAL", output="dataframe")
print(counts)
names = {1: "Arrest", 2: "Advise", 3: "Separate"}
for a in range(1, 4):
    assigned = counts.loc[a, "Total"]
    globals()[f"ex3_3_n_assigned{a}"] = int(assigned)
    for d in range(1, 4):
        n = counts.loc[a, d] if d in counts.columns else 0
        globals()[f"ex3_3_n_{a}_{d}"] = int(n)
        globals()[f"ex3_3_pct_{a}_{d}"] = 100 * n / assigned
for d in range(1, 4):
    globals()[f"ex3_3_n_delivered{d}"] = int(counts.loc["Total", d])

print("\nDelivered treatment, % of each assigned treatment")
print(counts.loc[[1, 2, 3], [1, 2, 3]].div(counts.loc[[1, 2, 3], "Total"], axis=0).mul(100)
      .rename(index=names, columns=names).round(1))

# %% [markdown]
# Almost every suspect assigned to arrest was arrested (98.9%), but about a
# fifth of those assigned to a "coddling" treatment were arrested anyway.
# Random assignment is therefore an instrument for the treatment actually
# delivered. The first stage, coddling delivered on coddling assigned:
# ```stata
# reg d_coddled z_coddled, robust
# ```

# %%
mdve["z_coddled"] = (mdve.T_RANDOM != 1).astype(int)
mdve["d_coddled"] = (mdve.T_FINAL != 1).astype(int)
ex3_3_first = sp.regress("d_coddled ~ z_coddled", data=mdve, robust="hc1")
print(ex3_3_first.summary())

# %% [markdown]
# Assignment to coddling raises the probability of being coddled by 0.79, a
# strong first stage.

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
# # Chapter 1 — Introduction: four count variables
#
# Cameron and Trivedi, *Regression Analysis of Count Data* (2nd ed.),
# Chapter 1, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch01.do`](stata/ch01.do) is the Stata reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Section 1.3 shows the histograms of Figures 1.1 and 1.2 and quotes the
# mean and variance of each count: doctor visits, recreational trips,
# completed fertility and daily asthma admissions, plus the
# autocorrelations of the asthma series. The generated Poisson(0.3) draw of
# Figure 1.1 is left out (Stata's and NumPy's random numbers differ); the
# histograms are drawn below but not compared.
#
# Original code for this chapter: [`racd01.do`](original/racd01.do)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import statspai as sp
from racd_data import read
from racdfit import acf, vm

health = read("racd03data")
trips = read("racd06data2rectrips")
fert = read("racd06data4fertilitybritish")
asthma = read("racd01asthmadata")

# %% [markdown]
# ## 1.3 Mean and variance of each count (Figure 1.1)
#
# ```stata
# use racd03data.dta, clear
# sum DVISITS
# di "Mean: " r(mean) "  Variance: " r(Var)
# ```

# %%
sec1_3_dvisits = vm(health["DVISITS"])
sec1_3_trips = vm(trips["TRIPS"])
sec1_3_children = vm(fert["children"])
sec1_3_asthma = vm(asthma["campbelltown"])
print(sp.sumstats(health, vars=["DVISITS"], stats=["n", "mean", "variance", "min", "max"]))

fig, ax = plt.subplots(2, 2, figsize=(9, 6))
for a, (s, lab) in zip(ax.flat, [(health.DVISITS, "Number of doctor visits"),
                                 (trips.TRIPS[trips.TRIPS < 15], "Number of recreational trips"),
                                 (fert.children, "Number of children"),
                                 (asthma.campbelltown, "Admissions for asthma")]):
    v = s.value_counts().sort_index()
    a.bar(v.index, v.values, width=0.8)
    a.set_xlabel(lab)
    a.set_ylabel("Frequency")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## 1.3 Asthma admissions: autocorrelations (Figure 1.2)
#
# ```stata
# ac campbelltown, lags(20)
# generate sqcampbelltown = campbelltown^2
# ac sqcampbelltown, lags(20)
# ```
# The terms are the sample autocorrelations at lags 1 to 20 and the
# Ljung-Box Q at lag 20 (`corrgram`).

# %%
sec1_3_asthma_acf = acf(asthma["campbelltown"], 20)
sec1_3_asthma_sq_acf = acf(asthma["campbelltown"].astype(float) ** 2, 20)
print(sp.corrgram(asthma["campbelltown"], lags=10))

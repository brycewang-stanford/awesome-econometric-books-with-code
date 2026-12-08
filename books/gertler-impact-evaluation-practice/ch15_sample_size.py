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
# # Chapter 15 — Choosing a sample: power calculations
#
# Gertler et al., *Impact Evaluation in Practice* (2nd ed., 2016), Chapter 15
# (the HISP+ sample-size tables; Examples 14–16 of the technical
# companion), with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch15.do`](stata/ch15.do).
#
# How many households are needed to detect a fall of 1, 2 or 3 dollars in
# health expenditures (and a rise of 1, 2 or 3 points in the
# hospitalization rate) with 80% or 90% power, first with households
# randomized individually, then with villages as clusters. Means and
# standard deviations come from the eligible households of the treatment
# villages at follow-up.
#
# | Book's code | StatsPAI | Stata |
# |---|---|---|
# | `sampsi m1 m2, p(0.8) sd1() sd2()` (do-file; normal approximation) | `sp.power_rct(n, effect_size, sigma=sd)` | `sampsi` (still runs in Stata 18) |
# | `pwr.t.test(d = delta / sd, power = 0.8)` (R; t test) | `sp.power_ttest(delta=..., sd=..., power=0.8)` | `power twomeans m1 m2, sd() power(0.8)` |
# | `iclassr y locality` (do-file), `clus.rho(type = 3)` (R) | `sp.loneway(d, y, by="locality_identifier")` | `loneway y locality_identifier` |
# | `sampclus, numclus(100) rho()` (do-file), `crtpwr.2mean(m = 50, ...)` (R) | `sp.power_cluster_rct(n_clusters, cluster_size, effect_size, icc, sigma)` | `power twomeans ..., cluster k1() k2() rho()` |
#
# **What is compared.** `sp.power_ttest` solves for the sample size of the
# t test, as Stata's `power twomeans` and R's `pwr.t.test` do; both the
# integer size per group and the fractional solution are compared.
# StatsPAI has no sample-size solver for the normal-approximation formula
# of the do-file's `sampsi` that rounds per group, nor for the cluster size
# of a cluster-randomized design: the fractional sizes are found here by
# solving `sp.power_rct` and `sp.power_cluster_rct` for 80% power with
# SciPy's root finder, and compared with Stata's `nfractional` solutions.
#
# **Not covered.** `iclassr` (STB sg65) and `sampclus` (STB sxd4) are not
# installed; Stata's built-in `loneway` computes the same ANOVA estimate of
# the intra-cluster correlation, and `power twomeans, cluster` the cluster
# sample sizes. R's `fishmethods::clus.rho` and `clusterPower::crtpwr.2mean`
# are not checked (neither package is installed here), so the R
# walk-through's printed cluster sizes may differ from these. The
# R table's 40.5 clusters per arm is left out (Stata takes whole numbers of
# clusters).
#
# Original code for this chapter:
# [`3. IEP Technical Companion Do File.do`, lines 210–279](original/stata/3.%20IEP%20Technical%20Companion%20Do%20File.do#L210-L279),
# [`08_design-and-sampling.R`](original/r/08_design-and-sampling.R)
# ([sources and licence](original/README.md)).

# %%
import math

import statspai as sp
from iepfit import hisp, scalars
from scipy.optimize import brentq

d = hisp()
s = d[(d.eligible == 1) & (d["round"] == 1) & (d.treatment_locality == 1)]

# %% [markdown]
# ## Example 14 — Mean and standard deviation of the outcomes
#
# ```stata
# sum health_expenditures if round==1 & treatment_locality==1
# ```

# %%
m_h, sd_h = s.health_expenditures.mean(), s.health_expenditures.std()
m_p, sd_p = s.hospital.mean(), s.hospital.std()
ex15_1_stats = scalars(mean_health=m_h, sd_health=sd_h, mean_hosp=m_p, sd_hosp=sd_p)
print(ex15_1_stats)

# %% [markdown]
# ## Sample size per group, t test (R's `pwr.t.test`, Stata's `power twomeans`)
#
# Minimum detectable effects of 1, 2 and 3 dollars; power 0.8 and 0.9.

# %%
def t_sizes(sd, effects, tag):
    out = {}
    for pw in (0.8, 0.9):
        for k, eff in enumerate(effects, start=1):
            r = sp.power_ttest(delta=eff, sd=sd, power=pw)
            out[f"n1_{tag}{k}_p{int(pw * 100)}"] = r.params["n1"]
            out[f"n1frac_{tag}{k}_p{int(pw * 100)}"] = r.params["n_exact"] / 2
    return out


ex15_2_health = scalars(**t_sizes(sd_h, [1, 2, 3], "d"))
ex15_3_hosp = scalars(**t_sizes(sd_p, [0.01, 0.02, 0.03], "pp"))
print(ex15_2_health)

# %% [markdown]
# A fall of one dollar needs 1,005 households in each group at 80% power
# (1,345 at 90%), a fall of two dollars 252 and of three dollars 113. A
# rise of one point in the hospitalization rate needs 7,257 households per
# group.
#
# ## Example 14 in the do-file — `sampsi`, the normal approximation
#
# ```stata
# sampsi `m1' `mde_1', p(0.8) r(1) sd1(`sd') sd2(`sd')
# ```

# %%
z_sizes = {}
for k in (1, 2, 3):
    n1 = brentq(lambda n: float(sp.power_rct(n=2 * n, effect_size=k, sigma=sd_h).power) - 0.8, 10, 1e6,
                xtol=1e-10)
    z_sizes[f"n1frac_d{k}"] = n1
    z_sizes[f"n1_d{k}"] = math.ceil(n1)
ex15_2_sampsi = scalars(**z_sizes)
print(ex15_2_sampsi)

# %% [markdown]
# `sampsi` asks for 1,004 households per group, one fewer than the t test.
#
# ## Example 15 — Intra-cluster correlation of expenditures within villages
#
# ```stata
# iclassr health_expenditures locality_identifier if round==1 & treatment_locality==1, noisily
# ```

# %%
lo = sp.loneway(s, "health_expenditures", by="locality_identifier").estimates
ex15_4_icc = scalars(icc=lo["icc"], se=lo["icc_se"], lb=lo["icc_ci"][0], ub=lo["icc_ci"][1])
icc = lo["icc"]
print(ex15_4_icc)

# %% [markdown]
# ## Examples 15–16 — Cluster-randomized design: households per village
#
# 100 villages (50 per arm), effects of 1, 2 and 3 dollars, 80% power; then
# a 2-dollar effect with 15, 29, 45 or 60 villages per arm (R's table).

# %%
def cluster_size(k_total, eff):
    f = lambda m: float(sp.power_cluster_rct(n_clusters=k_total, cluster_size=m, effect_size=eff,
                                             icc=icc, sigma=sd_h).power) - 0.8
    return brentq(f, 1.0, 1e6, xtol=1e-10)


clus = {}
for k in (1, 2, 3):
    m = cluster_size(100, k)
    clus[f"mfrac_d{k}"], clus[f"m_d{k}"] = m, math.ceil(m)
for kk in (15, 29, 45, 60):
    m = cluster_size(2 * kk, 2)
    clus[f"mfrac_k{kk}"], clus[f"m_k{kk}"] = m, math.ceil(m)
ex15_5_clus = scalars(**clus)
print(ex15_5_clus)

# %% [markdown]
# With 100 villages, detecting a one-dollar fall takes 105 households per
# village (10,500 in all, five times the 2,010 of individual
# randomization); a two-dollar fall takes 7 and a three-dollar fall 3. For
# a two-dollar fall, 15 villages per arm need 50 households each, 60
# villages per arm only 5.

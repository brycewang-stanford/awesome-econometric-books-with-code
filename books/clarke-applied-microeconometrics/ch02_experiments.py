# %% [markdown]
# # Chapter 2 — Randomised experiments
#
# Damian Clarke, *Applied Microeconometrics* (MIT Press, 2026), Chapter 2,
# re-done with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch02.do`](stata/ch02.do), which runs the author's
# Stata code on the same data.
#
# The chapter estimates treatment effects in experiments by regression,
# lets them vary with a baseline covariate, computes an exact Fisher p-value
# by enumerating all 20 assignments of six units, a randomisation-inference
# p-value by permutation, and a bootstrap distribution of a treatment
# effect.
#
# Original code for this chapter: [`ch02.do`](original/ch02.do),
# [`ch02.py`](original/ch02.py) and [`ch02.R`](original/ch02.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import cl_data
import cl_sim
from clfit import scalars, stata_pctile, vec, f32

warnings.filterwarnings("ignore")

# %% [markdown]
# ## Equivalence between regression and comparison of means
#
# Bari et al. (2024): the effect of a business training on total assets in
# the first follow-up wave.
# ```stata
# use "data/Bari_et_al_2024.dta", clear
# reg biz_ta A if wave==1, robust
# summarize biz_ta if A==1 & wave==1
# summarize biz_ta if A==0 & wave==1
# ```

# %%
bari = cl_data.read("Bari_et_al_2024.dta")
w1 = bari[bari["wave"] == 1]
ex2_1_ols = sp.regress("biz_ta ~ A", data=w1, robust="hc1")
print(ex2_1_ols.summary())

means = w1.groupby("A")["biz_ta"].mean()
ex2_1_diff = scalars(mean_treatment=means[1], mean_control=means[0], diff=means[1] - means[0])
print(f"coefficient {ex2_1_ols.params['A']:.5f}, difference in means {means[1] - means[0]:.5f}")

# %% [markdown]
# ## Heterogeneity by a baseline covariate
#
# The baseline management score (wave 0), demeaned, interacted with
# treatment. `egen` and `replace` store floats, hence the `f32` round trips.
# ```stata
# gen temp = mpall if wave==0
# bys id: egen manage = mean(temp)
# sum manage
# replace manage = manage-r(mean)
# gen Amanage = A*manage
# reg biz_ta A Amanage manage if wave==1, robust
# ```

# %%
temp = bari["mpall"].where(bari["wave"] == 0)
bari["manage"] = f32(temp.groupby(bari["id"]).transform("mean"))
bari["manage"] = f32(bari["manage"] - bari["manage"].mean())
bari["Amanage"] = f32(bari["A"] * bari["manage"])
ex2_2_het = sp.regress("biz_ta ~ A + Amanage + manage", data=bari[bari["wave"] == 1], robust="hc1")
print(ex2_2_het.summary())

# %%
h = bari[bari["wave"] == 1].dropna(subset=["manage", "biz_ta"]).sort_values("manage")
fig, ax = plt.subplots(figsize=(6, 4))
for a, style in ((1, "-"), (0, "--")):
    s = h[h["A"] == a]
    b = ex2_2_het.params
    ax.plot(s["manage"], b["Intercept"] + b["manage"] * s["manage"] + a * (b["A"] + b["Amanage"] * s["manage"]),
            style, lw=3, label="Treated" if a else "Untreated")
ax.set_xlabel("Baseline management (demeaned)")
ax.set_ylabel("Predicted assets")
ax.legend()
plt.show()

# %% [markdown]
# ## An exact p-value
#
# Six units, three treated: all 20 assignments are enumerated in the order
# of the book's nested loops and the regression re-run for each.
# ```stata
# qui reg Y Wperm     // for every assignment (t1, t2, t3)
# count if effect >= effect[1]          // one-sided
# count if abs(effect) >= effect[1]     // two-sided
# ```

# %%
toy = pd.DataFrame({"Y": [34, 27, 29, 14, 18, 24], "W": [1, 1, 1, 0, 0, 0]}, dtype=float)
tau_hat = toy.loc[toy.W == 1, "Y"].mean() - toy.loc[toy.W == 0, "Y"].mean()
effects = []
for t1 in range(1, 5):
    for t2 in range(t1 + 1, 6):
        for t3 in range(t2 + 1, 7):
            toy["Wperm"] = [1.0 if i in (t1, t2, t3) else 0.0 for i in range(1, 7)]
            effects.append(sp.regress("Y ~ Wperm", data=toy).params["Wperm"])
effects = np.array(effects)
ex2_3_effects = vec(effects, "perm")
p1 = np.mean(effects >= effects[0])
p2 = np.mean(np.abs(effects) >= effects[0])
ex2_3_exact = scalars(tau_hat=tau_hat, p_one_sided=p1, p_two_sided=p2)
print(f"tau = {tau_hat:.4f}; one-sided p = {p1}, two-sided p = {p2}")

# %%
fig, ax = plt.subplots(figsize=(6, 4))
ax.hist(effects, bins=10)
ax.axvline(tau_hat, color="red", lw=3)
ax.set_xlabel("Permuted effect")
plt.show()

# %% [markdown]
# ## A real example: randomisation inference
#
# Banerjee et al. (2021): asset and financial inclusion indices.
# ```stata
# regress asset_ind_tot_el1 treatment, robust
# regress ind_fin_el1 treatment, robust
# ```

# %%
ban = cl_data.read("Banerjee_et_al_2021.dta")
ex2_4_assets = sp.regress("asset_ind_tot_el1 ~ treatment", data=ban, robust="hc1")
ex2_4_fin = sp.regress("ind_fin_el1 ~ treatment", data=ban, robust="hc1")
print(ex2_4_assets.summary())

# %% [markdown]
# The permutation p-value: 10,000 random assignments of 525 of the 991
# households to treatment, as the book's loop draws them. With a binary
# regressor the OLS coefficient is the difference in means, so the 10,000
# regressions are computed as differences in means. Stata and NumPy draw
# different permutations: the two p-values agree within Monte Carlo error.
# ```stata
# set seed 121316
# forvalues i=1/10000 { ... regress asset_ind_tot_el1 Wperm ...
#     if abs(_b[Wperm])>abs(`assetEffect') local ++pval }
# ```

# %%
def ri_pvalue(y, effect, reps=10_000, n_treat=525, seed=121316):
    rng = np.random.default_rng(seed)
    y = np.asarray(y, float)
    ok = ~np.isnan(y)
    count = 0
    for _ in range(reps):
        w = np.zeros(len(y), bool)
        w[rng.permutation(len(y))[:n_treat]] = True
        d = y[w & ok].mean() - y[~w & ok].mean()
        count += abs(d) > abs(effect)
    return count / reps


ex2_4_ri_assets = ri_pvalue(ban["asset_ind_tot_el1"], ex2_4_assets.params["treatment"])
ex2_4_ri_fin = ri_pvalue(ban["ind_fin_el1"], ex2_4_fin.params["treatment"], seed=1)
print(f"randomisation p-values: assets {ex2_4_ri_assets}, financial inclusion {ex2_4_ri_fin}")
PARITY_MC = {"ex2_4_ri_assets": 10_000, "ex2_4_ri_fin": 10_000}

# %% [markdown]
# ## The bootstrap
#
# Chong et al. (2016): 1,000 bootstrap samples of the students, the effect
# re-estimated in each. The samples are drawn in Python (`cl_sim`) and the
# do-file runs the same samples as frequency weights.
# ```stata
# use "data/Chong_et_al_2016.dta", clear
# keep if wii_total != . & treat != .
# reg wii_total treat
# reg wii_total treat, robust
# forvalues i = 1/1000 { preserve; bsample; reg wii_total treat; ... }
# _pctile taus1, percentiles(2.5 97.5)
# ```

# %%
chong = cl_data.read("Chong_et_al_2016.dta")
chong = chong[chong["wii_total"].notna() & chong["treat"].notna()].reset_index(drop=True)
ex2_5_ols = sp.regress("wii_total ~ treat", data=chong)
ex2_5_robust = sp.regress("wii_total ~ treat", data=chong, robust="hc1")
print(ex2_5_robust.summary())

counts = cl_sim.boot_counts(len(chong), 1000, seed=121316)
cl_sim.save("ch02_chong_boot", pd.DataFrame(counts, columns=[f"w{b}" for b in range(1, 1001)]))
# With a binary regressor each bootstrap coefficient is the difference in
# (frequency-weighted) means, computed for all 1,000 samples at once.
y, d = chong["wii_total"].to_numpy(float), chong["treat"].to_numpy(float)
taus = ((counts * (y * d)[:, None]).sum(0) / (counts * d[:, None]).sum(0)
        - (counts * (y * (1 - d))[:, None]).sum(0) / (counts * (1 - d)[:, None]).sum(0))
ex2_5_boot = scalars(sd=taus.std(ddof=1), p2_5=stata_pctile(taus, 2.5), p97_5=stata_pctile(taus, 97.5),
                     mean=taus.mean())
print(f"bootstrap s.e. {taus.std(ddof=1):.4f}; 95% interval "
      f"[{stata_pctile(taus, 2.5):.4f}, {stata_pctile(taus, 97.5):.4f}]")

# %%
fig, ax = plt.subplots(figsize=(6, 4))
pd.Series(taus).plot.kde(ax=ax)
for q in (stata_pctile(taus, 2.5), stata_pctile(taus, 97.5)):
    ax.axvline(q, color="red", ls="--")
ax.axvline(ex2_5_ols.params["treat"], color="grey", lw=3)
ax.set_xlabel(r"$\tau$")
ax.set_title(r"$\tau$ empirical distribution")
plt.show()

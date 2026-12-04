# %% [markdown]
# # Chapter 3 — Selection on observables: matching and weighting
#
# Damian Clarke, *Applied Microeconometrics* (MIT Press, 2026), Chapter 3,
# re-done with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch03.do`](stata/ch03.do).
#
# Three applications: LaLonde's job-training data as rebuilt by Dehejia and
# Wahba (propensity-score matching by hand: nearest neighbour with and
# without replacement, callipers), Almond et al.'s maternal smoking data
# (common support, trimming, covariate balance), and Millimet and
# Tchernis's GATT/WTO data (`teffects psmatch`, regression adjustment and
# inverse probability weighting).
#
# The book writes its matching estimators as explicit loops over treated
# units; the same loops are written here in NumPy (the propensity scores,
# regressions, t-tests and `teffects` come from StatsPAI). `predict` and
# `gen` store floats, hence the `f32` round trips.
#
# Original code for this chapter: [`ch03.do`](original/ch03.do),
# [`ch03.py`](original/ch03.py) and [`ch03.R`](original/ch03.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import cl_data
import cl_sim
from clfit import Fit, scalars, vec, f32, stata_pctile

warnings.filterwarnings("ignore")

# %% [markdown]
# ## The propensity score in the Dehejia–Wahba data
#
# ```stata
# gen age2 = age*age ... gen edure74 = education*re74
# gen observational = data_id=="CPS1"|treat==1
# logit treat age age2 age3 education educ2 married nodegree black hispanic ///
#       re74 re75 u74 u75 edure74 if observational==1, noconstant
# predict pscore if observational==1
# sum pscore, d
# ```

# %%
dw = cl_data.read("Dehejia_Wahba_2002.dta")
dw["age2"] = f32(dw.age * dw.age)
dw["age3"] = f32(dw.age * dw.age * dw.age)
dw["educ2"] = f32(dw.education * dw.education)
dw["u74"] = (dw.re74 != 0).astype(float)
dw["u75"] = (dw.re75 != 0).astype(float)
dw["edure74"] = f32(dw.education * dw.re74)
dw["observational"] = ((dw.data_id == "CPS1") | (dw.treat == 1)).astype(float)
dw["experimental"] = (dw.data_id == "Dehejia-Wahba Sample").astype(float)
xvars = ["age", "age2", "age3", "education", "educ2", "married", "nodegree", "black", "hispanic",
         "re74", "re75", "u74", "u75", "edure74"]
obs = dw[dw.observational == 1]
ex3_1_logit = sp.logit("treat ~ " + " + ".join(xvars) + " - 1", data=obs)
print(ex3_1_logit.summary())
xb = obs[xvars].to_numpy() @ ex3_1_logit.params[xvars].to_numpy()
dw["pscore"] = np.nan
dw.loc[obs.index, "pscore"] = f32(1 / (1 + np.exp(-xb)))
ps = dw["pscore"].dropna()
ex3_1_pscore = scalars(mean=ps.mean(), sd=ps.std(), p1=stata_pctile(ps, 1), p25=stata_pctile(ps, 25),
                       p50=stata_pctile(ps, 50), p75=stata_pctile(ps, 75), p99=stata_pctile(ps, 99),
                       max=ps.max())

# %%
fig, axes = plt.subplots(1, 2, figsize=(10, 4))
for ax, lo in zip(axes, (0, 0.1)):
    for t, lab in ((1, "Treated"), (0, "Control")):
        s = dw.loc[(dw.treat == t) & (dw.pscore > lo), "pscore"]
        s.plot.kde(ax=ax, bw_method=0.05, label=lab)
    ax.set_xlim(lo, 1)
    ax.legend()
plt.show()

# %% [markdown]
# ## Nearest-neighbour matching by hand
#
# The book's loop visits the treated units in a given order and gives each
# the control with the closest propensity score; without replacement that
# control then leaves the pool. Ties go to the control that comes first in
# the current sort order (`sort pscore_diff, stable`). The four orders are:
# by ascending score, by descending score, at random (`set seed 1213`: the
# random order is drawn in Python here and read by the do-file), and with
# replacement (order then does not matter, but the float `pscore_diff`
# makes ties). Callipers of 1e-5, 5e-5 and 1e-4 average all controls within
# the calliper, or take the nearest when there is none.

# %%
def nn_match(df, treat, order_t, order_c, replace=False, diff_float=False):
    """Indices of the control matched to each treated unit (in visiting order)."""
    t_idx = df.index[df[treat] == 1].to_numpy()
    c_idx = df.index[(df[treat] == 0) & df["pscore"].notna()].to_numpy()
    t_idx = t_idx[np.lexsort(order_t(df.loc[t_idx]))]
    c_idx = c_idx[np.lexsort(order_c(df.loc[c_idx]))]
    pc = df.loc[c_idx, "pscore"].to_numpy()
    alive = np.ones(len(c_idx), bool)
    matches = []
    for i in t_idx:
        d = np.abs(pc - df.at[i, "pscore"])
        if diff_float:
            d = f32(d)
        d = np.where(alive, d, np.inf)
        j = int(np.argmin(d))   # first minimum in the current order: the stable sort
        matches.append(c_idx[j])
        if not replace:
            alive[j] = False
    return t_idx, np.array(matches)


def matched_frame(df, t_idx, c_idx, cols):
    out = pd.concat([df.loc[t_idx, cols], df.loc[c_idx, cols]])
    return out.astype(float).apply(f32)   # the frames store floats


cols = ["re78", "pscore", "treat"] + xvars
rng = np.random.default_rng(1213)
dw["random"] = rng.standard_normal(len(dw))
cl_sim.save("ch03_random", dw[["random"]])

orig = lambda d: (np.arange(len(d)),)
frames = {
    "NN": nn_match(dw, "treat", lambda d: (np.arange(len(d)), d.pscore.to_numpy()),
                   lambda d: (np.arange(len(d)), d.pscore.to_numpy())),
    "NN_a": nn_match(dw, "treat", lambda d: (np.arange(len(d)), -d.pscore.to_numpy()),
                     lambda d: (np.arange(len(d)), -d.pscore.to_numpy())),
    "NN_r": nn_match(dw, "treat", lambda d: (d.random.to_numpy(),), lambda d: (d.random.to_numpy(),)),
    "NN_rep": nn_match(dw, "treat", orig, orig, replace=True, diff_float=True),
}
matched = {k: matched_frame(dw, t, c, cols) for k, (t, c) in frames.items()}


def caliper_frame(df, cal):
    t_idx = df.index[df.treat == 1].to_numpy()
    c = df[(df.treat == 0) & df.pscore.notna()]
    pc = c["pscore"].to_numpy()
    rows = []
    for i in t_idx:
        d = f32(np.abs(pc - df.at[i, "pscore"]))
        inside = d <= cal
        sel = c[inside] if inside.any() else c.iloc[[int(np.argmin(d))]]
        rows.append(sel[cols].mean())
    ctrl = pd.DataFrame(rows).apply(f32)
    return pd.concat([df.loc[t_idx, cols].astype(float), ctrl], ignore_index=True)


for cal in (1, 5, 10):
    matched[f"caliper_{cal}"] = caliper_frame(dw, cal / 100000)

# %% [markdown]
# The effect in each matched sample is the regression of `re78` on `treat`
# (a difference in means), and the table lists the mean characteristics of
# the matched controls.
# ```stata
# qui regress re78 treat
# collapse pscore age education black hispanic nodegree married re74 re75 u74 u75 effect if treat==0
# ```

# %%
tab_vars = ["pscore", "age", "education", "black", "hispanic", "nodegree", "married", "re74", "re75", "u74", "u75"]
rows = {}
for name, m in matched.items():
    fit = sp.regress("re78 ~ treat", data=m)
    rows[name] = list(m.loc[m.treat == 0, tab_vars].mean()) + [fit.params["treat"]]
    globals()[f"ex3_2_{name.lower()}"] = fit
table = pd.DataFrame(rows, index=tab_vars + ["effect"]).T
ex3_2_table = vec(table.to_numpy(), "t")

nsw = dw[(dw.treat == 1) & (dw.experimental == 1)][["re78", "pscore"] + xvars].mean()
cps = dw[(dw.observational == 1) & (dw.treat == 0)][["re78", "pscore"] + xvars].mean()
ex3_2_nsw = sp.regress("re78 ~ treat", data=dw[dw.experimental == 1])
ex3_2_cps = sp.regress("re78 ~ treat", data=dw[dw.observational == 1])
ex3_2_means = vec(np.r_[nsw.to_numpy(), cps.to_numpy()], "m")
print(table.round(2))

# %% [markdown]
# ## Maternal smoking and birth weight: the propensity score
#
# ```stata
# gen mmarried_num = mmarried=="Married" ...
# logit mbsmoke_num `covariates'
# predict pscore, pr
# ```

# %%
al = cl_data.read("Almond_et_al_2005.dta")
al["mmarried_num"] = (al.mmarried == "Married").astype(float)
al["mbsmoke_num"] = (al.mbsmoke == "Smoker").astype(float)
al["fbaby_num"] = (al.fbaby == "Yes").astype(float)
covariates = ["mmarried_num", "mage", "fage", "mrace", "frace", "medu", "fbaby_num", "monthslb", "fhisp",
              "foreign", "order", "prenatal", "deadkids", "lbweight"]
ex3_3_logit = sp.logit("mbsmoke_num ~ " + " + ".join(covariates), data=al)
print(ex3_3_logit.summary())
al["pscore"] = f32(ex3_3_logit.predict(al))

# %% [markdown]
# Nearest-neighbour matching without replacement on the 864 smokers, in the
# order of ascending score. The do-file sorts with `sort pscore, stable`
# where the book has `sort pscore`: Stata's unstable sort orders tied scores
# arbitrarily, and the matched controls (and their birth weights) would
# depend on it.

# %%
al = al.sort_values("pscore", kind="stable").reset_index(drop=True)
asc = lambda d: (np.arange(len(d)), d.pscore.to_numpy())
acols = ["mbsmoke_num", "bweight", "pscore"] + covariates
t_i, c_i = nn_match(al, "mbsmoke_num", asc, asc)
matched_al = matched_frame(al, t_i, c_i, acols)
ex3_3_matched = scalars(n_treated=(matched_al.mbsmoke_num == 1).sum(),
                        n_control=(matched_al.mbsmoke_num == 0).sum(),
                        bweight_t=matched_al.loc[matched_al.mbsmoke_num == 1, "bweight"].mean(),
                        bweight_c=matched_al.loc[matched_al.mbsmoke_num == 0, "bweight"].mean())

# %% [markdown]
# ## Common support and trimming
#
# Minima and maxima of the score by group; then Smith and Todd's rule: keep
# units where both groups' kernel densities (Gaussian, Stata's default
# bandwidth, evaluated at every unit's score and stored as floats) exceed a
# threshold, raised by 0.0001 until 2% of the data are dropped.
# ```stata
# kdensity pscore if mbsmoke_num==0, at(pscore) gen(pscorefit0 density0) kernel(gaussian)
# kdensity pscore if mbsmoke_num==1, at(pscore) gen(pscorefit1 density1) kernel(gaussian)
# ```

# %%
t1, t0 = al.mbsmoke_num == 1, al.mbsmoke_num == 0
mins = (al.loc[t1, "pscore"].min(), al.loc[t1, "pscore"].max(), al.loc[t0, "pscore"].min(), al.loc[t0, "pscore"].max())
cs_min, cs_max = max(mins[0], mins[2]), min(mins[1], mins[3])
al["in_support"] = ((al.pscore >= cs_min) & (al.pscore <= cs_max)).astype(float)
ex3_4_support = scalars(min_t=mins[0], max_t=mins[1], min_c=mins[2], max_c=mins[3],
                        kept=al.in_support.sum(), kept_t=(al.in_support * al.mbsmoke_num).sum(),
                        kept_c=(al.in_support * (1 - al.mbsmoke_num)).sum())
PARITY_NOTES = {
    "ex3_4_support": "kept and kept_t differ by one treated birth, the one at the treated minimum of the "
                     "score: the book stores the minimum in a macro (local min_treat = r(min)), which keeps it "
                     "to 15 significant digits (.0247430689632893), above the float score itself, so "
                     "pscore >= `cs_min' excludes that birth in Stata. The minima and maxima are equal.",
}

grid = al["pscore"].to_numpy()
dens = {}
for g in (0, 1):
    kd = sp.kdensity(al[al.mbsmoke_num == g], "pscore", kernel="gaussian", bw_method="stata", grid=grid)
    dens[g] = f32(kd.density)
ntotal = len(al)
keep = lambda cq: (dens[1] > cq) & (dens[0] > cq)
cq, pkeep = 0.0, 100.0
while pkeep > 98:
    cq = cq + 0.0001
    pkeep = keep(cq).sum() / ntotal * 100
al["smith_todd_keep"] = keep(cq).astype(float)
ex3_4_trim = scalars(pkeep_05=keep(0.05).sum() / ntotal * 100, pkeep_25=keep(0.25).sum() / ntotal * 100,
                     cq=cq, nkeep=keep(cq).sum(),
                     kept_t=(al.smith_todd_keep * al.mbsmoke_num).sum())
print(f"trim value {cq:.8f}: {keep(cq).sum()} observations, {pkeep:.3f}% of the data")

# %%
fig, ax = plt.subplots(figsize=(6, 4))
for g, lab in ((0, "Mother did not smoke"), (1, "Mother smoked")):
    ax.hist(al.loc[(al.mbsmoke_num == g) & (al.smith_todd_keep == 1), "pscore"], bins=30, alpha=0.4,
            label=lab, density=True)
ax.set_xlabel("Propensity score")
ax.legend()
plt.show()

# %% [markdown]
# ## Covariate balance
#
# t-tests with unequal variances before and after matching, and
# standardised mean differences (the pooled standard deviation of the two
# groups) before and after matching, and after matching on the trimmed
# sample.
# ```stata
# ttest `var', by(mbsmoke_num) unequal
# ```

# %%
def ttests(df):
    out = []
    for v in covariates:
        r = sp.ttest(df, v, by="mbsmoke_num", unequal=True)
        out.append([r.statistic, r.pvalue])
    return np.array(out)


def smd(df):
    a, b = df[df.mbsmoke_num == 1], df[df.mbsmoke_num == 0]
    return np.array([(a[v].mean() - b[v].mean()) / np.sqrt((a[v].var() + b[v].var()) / 2) for v in covariates])


ex3_5_ttest_before = vec(ttests(al), "t")
ex3_5_ttest_after = vec(ttests(matched_al), "t")
ex3_5_smd = vec(np.column_stack([smd(al), smd(matched_al)]), "s")

trim = al[al.smith_todd_keep == 1].reset_index(drop=True)
t_i, c_i = nn_match(trim, "mbsmoke_num", asc, asc)
matched_trim = matched_frame(trim, t_i, c_i, acols)
ex3_5_smd_trimmed = vec(np.column_stack([smd(trim), smd(matched_trim)]), "s")
print(pd.DataFrame({"unadjusted": smd(al), "matched": smd(matched_al), "trimmed+matched": smd(matched_trim)},
                   index=covariates).round(4))

# %%
fig, ax = plt.subplots(figsize=(6, 5))
y = np.arange(len(covariates))
ax.scatter(smd(al), y, label="Unadjusted")
ax.scatter(smd(matched_al), y, color="red", label="Adjusted")
ax.axvline(0, color="grey", ls="--")
ax.set_yticks(y, covariates)
ax.set_xlabel("Standardized mean differences")
ax.legend()
plt.show()

# %% [markdown]
# ## GATT/WTO membership and CO2 emissions: `teffects psmatch`
#
# ```stata
# replace rgdpch = rgdpch / 1000
# gen rgdpchXareap = rgdpch * areap ...
# logit gattwto `covariates'
# predict pscore, pr
# keep if pscore >= 0.05 & pscore <= 0.95
# teffects psmatch (co2perc) (gattwto `covariates')
# teffects psmatch (co2perc) (gattwto `covariates'), atet
# ```

# %%
mt = cl_data.read("Millimet_Tchernis_2009.dta")
mt["rgdpch"] = mt.rgdpch / 1000
mt["rgdpchXareap"] = f32(mt.rgdpch * mt.areap)
mt["rgdpchXpolity"] = f32(mt.rgdpch * mt.polity)
mt["areapXpolity"] = f32(mt.areap * mt.polity)
mcov = ["rgdpch", "polity", "areap", "rgdpchXareap", "rgdpchXpolity", "areapXpolity"]
ex3_6_logit = sp.logit("gattwto ~ " + " + ".join(mcov), data=mt)
mt["pscore"] = f32(ex3_6_logit.predict(mt))
mt = mt[(mt.pscore >= 0.05) & (mt.pscore <= 0.95)].reset_index(drop=True)


def psm(estimand):
    r = sp.match(mt, y="co2perc", treat="gattwto", covariates=mcov, method="psm", n_matches=1,
                 estimand=estimand, se_method="abadie_imbens_2016")
    return Fit(pd.Series({"effect": r.estimate}), pd.Series({"effect": r.se}), len(mt))


ex3_6_psm_ate = psm("ATE")
ex3_6_psm_att = psm("ATT")
print(f"ATE {ex3_6_psm_ate.params['effect']:.4f} ({ex3_6_psm_ate.std_errors['effect']:.4f}); "
      f"ATT {ex3_6_psm_att.params['effect']:.4f} ({ex3_6_psm_att.std_errors['effect']:.4f})")

# %% [markdown]
# ## Regression adjustment
#
# Covariates centred (stored as floats except `rgdpch`, a double after the
# division), interacted with treatment; then separate regressions for the
# two groups and the average of the imputed individual effects.

# %%
for v in mcov:
    c = mt[v] - mt[v].mean()
    mt[v] = c if v == "rgdpch" else f32(c)
inter = []
for v in mcov:
    mt[f"{v}_T"] = f32(mt[v] * mt.gattwto)
    inter.append(f"{v}_T")
ex3_7_ra = sp.regress("co2perc ~ " + " + ".join(mcov + inter + ["gattwto"]), data=mt)
r0 = sp.regress("co2perc ~ " + " + ".join(mcov), data=mt[mt.gattwto == 0])
r1 = sp.regress("co2perc ~ " + " + ".join(mcov), data=mt[mt.gattwto == 1])
ex3_7_r0, ex3_7_r1 = r0, r1
mt["Y0hat"] = f32(r0.predict(mt))
mt["Y1hat"] = f32(r1.predict(mt))
mt["tau_i"] = f32(mt.Y1hat - mt.Y0hat)
mt["tau_ii"] = f32(mt.gattwto * (mt.co2perc - mt.Y0hat) + (1 - mt.gattwto) * (mt.Y1hat - mt.co2perc))
ex3_7_tau = scalars(ate=mt.tau_i.mean(), mean_tau_ii=mt.tau_ii.mean(), att=mt.loc[mt.gattwto == 1, "tau_i"].mean())

# %% [markdown]
# ## Inverse probability weighting
#
# The weights `1/p` and `1/(1-p)`; the normalised (Hájek) ATE from the
# weighted sums equals the weighted regression of the outcome on treatment.
# The ATT weights are 1 and `p/(1-p)`.
# ```stata
# reg co2perc gattwto [aw = weights]
# reg co2perc gattwto [aw = weightsATT]
# ```

# %%
g, p, y = mt.gattwto, mt.pscore, mt.co2perc
mt["weights"] = f32(np.where(g == 1, 1 / p, 1 / (1 - p)))
mt["Y_w"] = f32(np.where(g == 1, y / p, y / (1 - p)))
mt["W_w"] = f32(np.where(g == 1, 1 / p, 1 / (1 - p)))
ate = mt.loc[g == 1, "Y_w"].sum() / mt.loc[g == 1, "W_w"].sum() - mt.loc[g == 0, "Y_w"].sum() / mt.loc[g == 0, "W_w"].sum()
ex3_8_ipw = sp.regress("co2perc ~ gattwto", data=mt, weights="weights")
mt["weightsATT"] = f32(np.where(g == 1, 1, p / (1 - p)))
mt["Y_w_ATT"] = f32(np.where(g == 1, y, y * p / (1 - p)))
att = mt.loc[g == 1, "Y_w_ATT"].sum() / mt.loc[g == 1, "weightsATT"].sum() \
    - mt.loc[g == 0, "Y_w_ATT"].sum() / mt.loc[g == 0, "weightsATT"].sum()
ex3_8_ipw_att = sp.regress("co2perc ~ gattwto", data=mt, weights="weightsATT")
ex3_8_manual = scalars(ate=ate, att=att)
print(f"IPW ATE {ate:.5f} (regression {ex3_8_ipw.params['gattwto']:.5f}); "
      f"ATT {att:.5f} (regression {ex3_8_ipw_att.params['gattwto']:.5f})")

# %% [markdown]
# # Chapter 7 — Power, multiple hypotheses and indices
#
# Damian Clarke, *Applied Microeconometrics* (MIT Press, 2026), Chapter 7,
# re-done with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch07.do`](stata/ch07.do).
#
# Power of a clustered trial; seven health outcomes of paying students to
# go to the gym (Charness and Gneezy 2009) with Bonferroni, Holm and
# Romano-Wolf corrections; simulations of over-rejection; and summary
# indices (Anderson's index, the first principal component, the sum).
#
# Random draws: the bootstrap samples of the Romano-Wolf correction and the
# data of the two single-draw examples are drawn here and read by the
# do-file. The Monte Carlo experiments (5,000 and 500 replications) are run
# by each program with its own draws, and their rejection rates are
# compared within Monte Carlo error.
#
# Original code for this chapter: [`ch07.do`](original/ch07.do),
# [`ch07.py`](original/ch07.py) and [`ch07.R`](original/ch07.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm

import cl_data
import cl_sim
from clfit import Fit, scalars, vec, f32

warnings.filterwarnings("ignore")
Z975 = norm.ppf(0.975)

# %% [markdown]
# ## Power in a clustered trial
#
# 65 schools of 350 pupils (32 treated), an outcome with standard
# deviation 2.456 and intra-cluster correlation 0.109: the standard error
# of the difference in means, the power to detect 0.571, and the minimum
# detectable effect at 80% power.
# ```stata
# local s1=(1+(350-1)*0.109)/(32*350)
# local s0=(1+(350-1)*0.109)/(33*350)
# local SE = sqrt(2.456^2*(`s0'+`s1'))
# dis normal(0.571/`SE'-invnormal(0.975))
# ```

# %%
def cluster_se(sd, icc):
    return np.sqrt(sd ** 2 * ((1 + 349 * icc) / (33 * 350) + (1 + 349 * icc) / (32 * 350)))


SE = cluster_se(2.456, 0.109)
ex7_1_power = scalars(se=SE, power=norm.cdf(0.571 / SE - Z975), mde=(norm.ppf(0.8) + Z975) * SE)
print(ex7_1_power.params)

effect = f32(np.arange(51) / 50)
SDs = [2.456, 2.372, 0.499, 0.500, 0.881, 0.542, 0.570, 0.659, 0.524, 0.660, 0.581, 2.613]
ICC = [0.109, 0.103, 0.016, 0.015, 0.021, 0.035, 0.005, 0.049, 0.015, 0.019, 0.014, 0.033]
power_y = np.column_stack([f32(norm.cdf(effect / cluster_se(s, r) - Z975)) for s, r in zip(SDs, ICC)])
ex7_1_power_curves = vec(power_y[::5], "p")

# %% [markdown]
# Without clustering, and the sample size needed for 80% power at effects
# of 0.4, 0.3, 0.2 and 0.1.

# %%
power_nc = f32(norm.cdf(effect / np.sqrt(2.456 ** 2 / 22750) - Z975))
n_req = [4 * (norm.ppf(0.8) + Z975) ** 2 / (t ** 2 / 2.456 ** 2) for t in (0.4, 0.3, 0.2, 0.1)]
ex7_1_sample_size = vec(n_req, "n")
power_n = np.column_stack([f32(norm.cdf(effect / np.sqrt(2.456 ** 2 / n) - Z975)) for n in (1184, 2104, 4734, 18938)])
ex7_1_power_n = vec(np.column_stack([power_nc, power_n])[::5], "p")

fig, axes = plt.subplots(1, 2, figsize=(10, 4))
for j in range(12):
    axes[0].plot(effect, power_y[:, j])
for j, t in enumerate((0.4, 0.3, 0.2, 0.1)):
    axes[1].plot(effect, power_n[:, j], label=f"N for {t}")
axes[1].plot(effect, power_nc, "k--", label="no clustering")
axes[1].legend()
for ax in axes:
    ax.axhline(0.8, color="red", ls=":")
plt.show()

# %% [markdown]
# ## Seven outcomes: paying students to exercise
#
# Changes in seven health measures (first minus third measurement),
# students paid for eight gym visits against controls. Robust regressions;
# the uncorrected p-values, then Bonferroni's and Holm's corrections. (The
# book applies Holm's multipliers 7, 6, ..., 1 in the listed order of the
# outcomes, which is the order of their p-values.)
# ```stata
# replace bmi2 = . if bmi2==0
# drop if one==1
# gen `var'_diff = `var'1-`var'3
# reg `var'_diff eight, robust
# ```

# %%
cg = cl_data.read("Charness_Gneezy_2009.dta")
cg.loc[cg.bmi2 == 0, "bmi2"] = np.nan
cg = cg[cg.one != 1].reset_index(drop=True)
outcomes = ["bodyfat", "pulse", "waist", "bmi", "weight", "sbp", "dbp"]
for v in outcomes:
    cg[f"{v}_diff"] = f32(cg[f"{v}1"] - cg[f"{v}3"])
fits = {v: sp.regress(f"{v}_diff ~ eight", data=cg, robust="hc1") for v in outcomes}
for v in outcomes:
    globals()[f"ex7_2_{v}"] = fits[v]
p_raw = np.array([fits[v].pvalues["eight"] for v in outcomes])
p_bonf = np.minimum(p_raw * 7, 1)
p_holm = np.minimum(p_raw * np.arange(7, 0, -1), 1)
p_holm = np.maximum.accumulate(p_holm)
ex7_2_pvalues = vec(np.column_stack([p_raw, p_bonf, p_holm]), "p")
print(pd.DataFrame({"uncorrected": p_raw, "Bonferroni": p_bonf, "Holm": p_holm}, index=outcomes).round(5))
print("sp.bonferroni / sp.holm:", sp.bonferroni(p_raw).round(5), sp.holm(p_raw).round(5))

# %% [markdown]
# Romano and Wolf's step-down correction by hand: 5,000 bootstrap samples;
# in each, every outcome's |t| for the null centred at the sample estimate;
# then the maximum over the outcome and those after it, and the share of
# maxima above the sample |t|. With a single binary regressor the robust
# (HC1) regression is a difference in means, so the 35,000 bootstrap
# regressions are computed in closed form, all samples at once. The
# samples (how often each student is drawn) are shared with the do-file,
# which runs them as frequency weights.

# %%
B = 5000
counts = cl_sim.boot_counts(len(cg), B, seed=1213)
cl_sim.save("ch07_rw_boot", pd.DataFrame(counts, columns=[f"bs{b}" for b in range(1, B + 1)]))


def diff_means_hc1(y, d, w):
    """Slope and HC1 s.e. of y on (1, d) with frequency weights w (n x B)."""
    n1, n0 = (w * d[:, None]).sum(0), (w * (1 - d)[:, None]).sum(0)
    m1 = (w * (y * d)[:, None]).sum(0) / n1
    m0 = (w * (y * (1 - d))[:, None]).sum(0) / n0
    ss1 = (w * (y ** 2 * d)[:, None]).sum(0) - n1 * m1 ** 2
    ss0 = (w * (y ** 2 * (1 - d))[:, None]).sum(0) - n0 * m0 ** 2
    N = n1 + n0
    return m1 - m0, np.sqrt((ss1 / n1 ** 2 + ss0 / n0 ** 2) * N / (N - 2))


tnull = {}
for v in outcomes:
    ok = cg[f"{v}_diff"].notna().to_numpy()
    y, d = cg.loc[ok, f"{v}_diff"].to_numpy(float), cg.loc[ok, "eight"].to_numpy(float)
    bb, se = diff_means_hc1(y, d, counts[ok].astype(float))
    tnull[v] = f32(np.abs((bb - fits[v].params["eight"]) / se))      # frame variables are floats
t_obs = {v: fits[v].params["eight"] / fits[v].std_errors["eight"] for v in outcomes}
p_rw, prev = [], 0.0
for j, v in enumerate(outcomes):
    null = np.max(np.column_stack([tnull[u] for u in outcomes[j:]]), axis=1)
    p = max(np.mean(np.abs(null) > abs(t_obs[v])), prev)
    p_rw.append(p)
    prev = p
ex7_2_romano_wolf = vec(p_rw, "p")
print(pd.Series(p_rw, index=outcomes, name="Romano-Wolf").round(4))

# %% [markdown]
# `rwolf2` is `sp.romano_wolf`; each draws its own 5,000 samples, so the
# adjusted p-values agree within Monte Carlo error.
# ```stata
# rwolf2 (reg bodyfat_diff eight, r) ... (reg dbp_diff eight, r), ///
#        indepvars(eight, ..., eight) holm reps(5000) nodots
# ```

# %%
rw = sp.romano_wolf(cg, y=[f"{v}_diff" for v in outcomes], x="eight", n_boot=B, seed=121316)
print(rw.summary())
PARITY_MC = {}
for v, p in zip(outcomes, rw.table["p_rw"]):
    globals()[f"ex7_2_rwolf_{v}"] = float(p)
    PARITY_MC[f"ex7_2_rwolf_{v}"] = B

# %% [markdown]
# ## Over-rejection with many outcomes
#
# Ten outcomes with no treatment effect in 100 observations: the p-values
# (the book prints Φ(|t|), one minus half the two-sided p-value).

# %%
rng = np.random.default_rng(121316)
one = pd.DataFrame({"treat": (rng.uniform(size=100) > 0.5).astype(float)})
for k in range(1, 11):
    one[f"e{k}"] = rng.standard_normal(100)
cl_sim.save("ch07_ten_outcomes", one)
phis = []
for k in range(1, 11):
    one[f"y{k}"] = f32(2 + one[f"e{k}"])
    r = sp.regress(f"y{k} ~ treat", data=one)
    phis.append(norm.cdf(abs(r.params["treat"] / r.std_errors["treat"])))
ex7_3_pvalues = vec(phis, "p")

# %% [markdown]
# 5,000 replications with K = 10 outcomes: the share of the 50,000 tests
# rejected at 5%, and the share of replications with at least one and at
# least two rejections. Each program draws its own data. The t statistics
# of y on (1, treat) are computed in closed form for all replications.

# %%
def sim_tstats(rng, S, K, n=100):
    treat = (rng.uniform(size=(S, n)) > 0.5).astype(float)
    y = f32(2 + rng.standard_normal((S, n, K)))
    n1 = treat.sum(1)[:, None]
    n0 = n - n1
    m1 = (y * treat[:, :, None]).sum(1) / n1
    m0 = (y * (1 - treat)[:, :, None]).sum(1) / n0
    ssr = ((y - np.where(treat[:, :, None] == 1, m1[:, None, :], m0[:, None, :])) ** 2).sum(1)
    se = np.sqrt(ssr / (n - 2) * (1 / n1 + 1 / n0))
    return (m1 - m0) / se


rng = np.random.default_rng(1213)
t10 = sim_tstats(rng, 5000, 10)
rej = np.abs(t10) > Z975
ex7_3_mean_reject = rej.mean()
ex7_3_any_reject = (rej.sum(1) > 0).mean()
ex7_3_two_reject = (rej.sum(1) > 1).mean()
PARITY_MC.update({"ex7_3_mean_reject": 50_000, "ex7_3_any_reject": 5000, "ex7_3_two_reject": 5000})
print(f"mean {ex7_3_mean_reject:.3f}; at least one {ex7_3_any_reject:.3f}; at least two {ex7_3_two_reject:.3f}")

# %% [markdown]
# The same for K = 1, ..., 20 (shown, not compared: the book's loop runs
# a million regressions in Stata).

# %%
rng = np.random.default_rng(1213)
curve = []
for K in range(1, 21):
    r = np.abs(sim_tstats(rng, 5000, K)) > Z975
    curve.append((K, r.mean(), (r.sum(1) > 0).mean()))
curve = pd.DataFrame(curve, columns=["K", "share rejected", "at least one"])
fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(curve.K, curve["share rejected"], "o-", label="Proportion rejected")
ax.plot(curve.K, curve["at least one"], "s-", label="Proportion at least 1 rejection")
ax.plot(curve.K, 1 - 0.95 ** curve.K, "k:")
ax.legend()
plt.show()

# %% [markdown]
# ## Indices
#
# Ten outcomes with correlation 0.9; no effect on the first nine, 0.5 on
# the tenth; an eleventh, independent outcome with effect 0.5. Three
# indices of the ten: Anderson's inverse-covariance weighted index
# (`swindex`; `sp.summary_index(method="anderson")`), the first principal
# component (`sp.pca`) and the sum. `swindex` keeps its means, standard
# deviations, z-scores and weights in float variables; StatsPAI works in
# double, so the two indices differ by up to 7e-7.

# %%
rng = np.random.default_rng(1213)
corr = np.full((10, 10), 0.9) + 0.1 * np.eye(10)
# Correlated normals from the Cholesky factor, not rng.multivariate_normal():
# that factors the covariance by an SVD whose signs and rounding depend on the
# platform's LAPACK, so it draws other numbers on Linux than on macOS.
idx = pd.DataFrame(rng.standard_normal((1000, 10)) @ np.linalg.cholesky(corr).T,
                   columns=[f"u{k}" for k in range(1, 11)])
idx["Treat"] = (rng.uniform(size=1000) > 0.5).astype(float)
idx["e11"] = rng.standard_normal(1000)
cl_sim.save("ch07_index", idx)
for k in range(1, 11):
    idx[f"u{k}"] = f32(idx[f"u{k}"])
for k in range(1, 10):
    idx[f"y{k}"] = f32(0 * idx.Treat + idx[f"u{k}"])
idx["y10"] = f32(0.5 * idx.Treat + idx.u10)
idx["y11"] = f32(0.5 * idx.Treat + idx.e11)


def anderson_index(df, cols, treat):
    """Anderson (2008): outcomes standardised by the control group, weighted
    by the row sums of the inverse of their covariance matrix, and the index
    standardised by the control group again (``swindex, normby()``)."""
    return sp.summary_index(df, cols, treat, method="anderson").index.to_numpy()


def pc1(df, cols):
    p = sp.pca(df, cols, n_components=1)
    return p.scores(df).iloc[:, 0].to_numpy()


set_a = [f"y{k}" for k in range(1, 11)]
set_b = [f"y{k}" for k in range(1, 10)] + ["y11"]
for tag, cols in (("", set_a), ("2", set_b)):
    idx[f"AndersonIndex{tag}"] = anderson_index(idx, cols, "Treat")
    idx[f"PCIndex{tag}"] = f32(pc1(idx, cols))
    idx[f"SumIndex{tag}"] = f32(idx[cols].sum(axis=1))
ex7_4_anderson = sp.regress("AndersonIndex ~ Treat", data=idx, robust="hc1")
ex7_4_sum = sp.regress("SumIndex ~ Treat", data=idx, robust="hc1")
ex7_4_pc = sp.regress("PCIndex ~ Treat", data=idx, robust="hc1")
ex7_4_anderson2 = sp.regress("AndersonIndex2 ~ Treat", data=idx)
ex7_4_sum2 = sp.regress("SumIndex2 ~ Treat", data=idx)
ex7_4_pc2 = sp.regress("PCIndex2 ~ Treat", data=idx)
for nm in ("anderson", "sum", "pc", "anderson2", "sum2", "pc2"):
    r = globals()[f"ex7_4_{nm}"]
    print(f"{nm:10s} {r.params['Treat']: .4f} (t = {r.params['Treat'] / r.std_errors['Treat']:.2f})")

# %% [markdown]
# 500 replications of four designs: (A) no effect on any outcome, (B) an
# effect on one correlated outcome, (C) on one independent outcome, (D) on
# all ten. For each index, the share of replications whose |t| exceeds
# 1.96 (the book plots the t statistics), compared within Monte Carlo
# error.

# %%
def ols_t(y, d):
    X = np.column_stack([np.ones(len(d)), d])
    b, res, *_ = np.linalg.lstsq(X, y, rcond=None)
    e = y - X @ b
    V = e @ e / (len(y) - 2) * np.linalg.inv(X.T @ X)
    return b[1] / np.sqrt(V[1, 1])


rng = np.random.default_rng(121316)
tstats = {f"{i}{s}": [] for i in ("Anderson", "PC", "Sum") for s in "ABCD"}
for s in range(500):
    u = f32(rng.multivariate_normal(np.zeros(10), corr, size=1000))
    treat = (rng.uniform(size=1000) < 0.5).astype(float)
    e11 = f32(rng.standard_normal(1000))
    d = pd.DataFrame({f"y{k}": f32(1 + u[:, k - 1]) for k in range(1, 11)})
    for k in range(1, 11):
        d[f"yr{k}"] = f32(1 + 0.5 * treat + u[:, k - 1])
    d["yr11"] = f32(1 + 0.5 * treat + e11)
    d["treat"] = treat
    sets = {"A": [f"y{k}" for k in range(1, 11)], "B": [f"y{k}" for k in range(1, 10)] + ["yr10"],
            "C": [f"y{k}" for k in range(1, 10)] + ["yr11"], "D": [f"yr{k}" for k in range(1, 11)]}
    for key, cols in sets.items():
        tstats[f"Anderson{key}"].append(ols_t(anderson_index(d, cols, "treat"), treat))
        tstats[f"PC{key}"].append(ols_t(f32(pc1(d, cols)), treat))
        tstats[f"Sum{key}"].append(ols_t(f32(d[cols].sum(axis=1)), treat))
for k, v in tstats.items():
    globals()[f"ex7_5_reject_{k}"] = float(np.mean(np.abs(v) > 1.96))
    PARITY_MC[f"ex7_5_reject_{k}"] = 500
print(pd.Series({k: np.mean(np.abs(v) > 1.96) for k, v in tstats.items()}).round(3))

# %%
fig, axes = plt.subplots(3, 4, figsize=(12, 8), sharex=True)
for i, nm in enumerate(("Anderson", "PC", "Sum")):
    for j, s in enumerate("ABCD"):
        axes[i, j].hist(tstats[f"{nm}{s}"], bins=30, density=True)
        axes[i, j].set_title(f"{nm} {s}")
plt.tight_layout()
plt.show()

# %%
PARITY_ZERO = {k: {"_cons": "se"} for k in ("ex7_4_anderson", "ex7_4_anderson2")}
PARITY_NOTES = {k: ("the constant is the control-group mean of an index standardised to control-group mean 0, so "
                    "it is zero by construction (Stata 3e-16 / 2e-15, here 3e-17 / 6e-17): its difference is "
                    "divided by its standard error. The other terms agree to 7e-7: swindex builds the "
                    "index from float intermediates, sp.summary_index in double") for k in ("ex7_4_anderson", "ex7_4_anderson2")}

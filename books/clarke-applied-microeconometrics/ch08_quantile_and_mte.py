# %% [markdown]
# # Chapter 8 — Distributional effects and marginal treatment effects
#
# Damian Clarke, *Applied Microeconometrics* (MIT Press, 2026), Chapter 8,
# re-done with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch08.do`](stata/ch08.do).
#
# Quantile treatment effects in the NSW experiment and against CPS
# controls (Dehejia and Wahba 2002): differences in quantiles, quantile
# regression, and Firpo's (2007) unconditional QTE. Scholarship
# eligibility cut-offs in Colombia (Londoño-Vélez et al. 2020). Marginal
# treatment effects of upper-secondary school in Indonesia (Carneiro et al.
# 2017): the propensity score, common support, a parametric MTE and a
# policy-relevant treatment effect.
#
# The extrapolation of the RD effect away from the cut-off uses
# `sp.lprobust`, nprobust's `lprobust` (local polynomial estimates with
# robust bias-corrected standard errors and their covariance across
# evaluation points).
#
# Not ported: the `mtefe` estimates. `sp.mte` fits Brinch, Mogstad and
# Wiswall's model (every covariate interacted with the polynomial in u,
# each treatment state fitted separately); `mtefe, polynomial(3)` fits
# the covariates once and the polynomial by local IV, and its
# semiparametric model has no StatsPAI counterpart either.
#
# Original code for this chapter: [`ch08.do`](original/ch08.do),
# [`ch08.py`](original/ch08.py) and [`ch08.R`](original/ch08.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy.special import expit
from scipy.stats import norm

import cl_data
from clfit import Fit, scalars, vec, bse, coefs, f32, stata_pctile

warnings.filterwarnings("ignore")


def stata_centile(x, p):
    """Stata ``centile``: the (n + 1) p / 100-th order statistic, interpolated."""
    s = np.sort(np.asarray(pd.Series(x).dropna(), float))
    n = len(s)
    r = (n + 1) * p / 100
    if r < 1:
        return s[0]
    if r >= n:
        return s[-1]
    k = int(np.floor(r))
    return s[k - 1] + (r - k) * (s[k] - s[k - 1])


# %% [markdown]
# ## Quantile treatment effects in an experiment
#
# The NSW experimental sample: the 80th percentile of earnings in 1978
# among the treated and the controls, and their difference; the same at
# the quartiles; and the difference in means.
# ```stata
# keep if data_id == "Dehejia-Wahba Sample"
# _pctile re78 if treat == 1, p(80)
# ```

# %%
dw = cl_data.read("Dehejia_Wahba_2002.dta")
nsw = dw[dw.data_id == "Dehejia-Wahba Sample"].reset_index(drop=True)
y1, y0 = nsw.loc[nsw.treat == 1, "re78"], nsw.loc[nsw.treat == 0, "re78"]
q = {p: (stata_pctile(y1, p), stata_pctile(y0, p)) for p in (25, 50, 75, 80)}
ex8_1_qte = scalars(q80_t=q[80][0], q80_c=q[80][1], qte80=q[80][0] - q[80][1],
                    qte25=q[25][0] - q[25][1], qte50=q[50][0] - q[50][1], qte75=q[75][0] - q[75][1],
                    ate=y1.mean() - y0.mean())
print(ex8_1_qte.params.round(2))

# %% [markdown]
# Each group's percentiles 1 to 99 (`centile`) and their difference.

# %%
FY1 = np.array([stata_centile(y1, p) for p in range(1, 100)])
FY0 = np.array([stata_centile(y0, p) for p in range(1, 100)])
ex8_1_centiles = vec(np.column_stack([f32(FY1), f32(FY0)]), "c")
fig, axes = plt.subplots(1, 2, figsize=(10, 4))
axes[0].plot(range(1, 100), FY1, label="Treated")
axes[0].plot(range(1, 100), FY0, label="Control")
axes[0].legend()
axes[1].plot(range(1, 100), FY1 - FY0)
axes[1].axhline(0, color="red")
plt.show()

# %% [markdown]
# Quantile regression of earnings on treatment at the 80th percentile, then
# at 25, 50 and 70 after dropping one control with zero earnings (the book
# shows that with an odd group size the regression and the difference in
# percentiles then coincide).
# ```stata
# qreg re78 treat, quantile(0.8)
# sort treat re78
# drop in 1
# qreg re78 treat, quantile(`p')
# ```

# %%
# A quantile regression is a linear program and need not have a unique
# solution. Where Stata and StatsPAI stop at different solutions, the check
# function at each program's own coefficients is compared as well (`*_obj`).
def check_function(u, tau):
    """Koenker and Bassett's objective, the sum of u (tau - 1[u < 0])."""
    return float((u * (tau - (u < 0))).sum())


ex8_1_qreg80 = sp.qreg(nsw, "re78 ~ treat", quantile=0.8)
ex8_1_qreg80_obj = check_function(nsw.re78 - ex8_1_qreg80.params["Intercept"]
                                  - ex8_1_qreg80.params["treat"] * nsw.treat, 0.8)
nsw2 = nsw.sort_values(["treat", "re78"], kind="stable").iloc[1:]
for p in (25, 50, 70):
    globals()[f"ex8_1_qreg{p}"] = sp.qreg(nsw2, "re78 ~ treat", quantile=p / 100)
    globals()[f"ex8_1_pct{p}"] = scalars(
        treat=stata_pctile(nsw2.loc[nsw2.treat == 1, "re78"], p), control=stata_pctile(nsw2.loc[nsw2.treat == 0, "re78"], p))

# %% [markdown]
# ## Against observational controls
#
# The NSW treated and the CPS controls, with Dehejia and Wahba's
# covariates. Conditional QTEs by simultaneous quantile regression (the
# coefficients; the book's bootstrap standard errors are random), then the
# coefficient on treatment for quantiles 0.20 to 0.95.
# ```stata
# sqreg re78 treat `xvars', quantile(0.25 0.5 0.75 0.8) reps(100)
# forvalues q=20/95 { qreg re78 treat `xvars', quantile(0.`q') }
# ```

# %%
obs = dw[(dw.data_id == "CPS1") | (dw.treat == 1)].reset_index(drop=True)
obs["age2"] = f32(obs.age * obs.age)
obs["age3"] = f32(obs.age * obs.age * obs.age)
obs["educ2"] = f32(obs.education * obs.education)
obs["u74"] = (obs.re74 == 0).astype(float)
obs["u75"] = (obs.re75 == 0).astype(float)
obs["edure74"] = f32(obs.education * obs.re74)
xvars = ["age", "age2", "age3", "education", "educ2", "black", "hispanic", "married", "re74", "re75", "u74", "u75", "edure74"]
rhs = "treat + " + " + ".join(xvars)
sq = {t: sp.qreg(obs, f"re78 ~ {rhs}", quantile=t) for t in (0.25, 0.5, 0.75, 0.8)}
ex8_2_sqreg = vec(np.concatenate([sq[t].params[["treat"] + xvars + ["Intercept"]].to_numpy() for t in sq]), "b")

X_obs = obs[["treat"] + xvars].to_numpy(float)


def qreg_objective(r, tau):
    fit = X_obs @ r.params[["treat"] + xvars].to_numpy(float) + r.params["Intercept"]
    return check_function(obs.re78.to_numpy(float) - fit, tau)


ex8_2_sqreg_obj = scalars(**{f"q{int(round(100 * t))}": qreg_objective(sq[t], t) for t in sq})
rows, obj = [], []
for qq in range(20, 96):
    r = sp.qreg(obs, f"re78 ~ {rhs}", quantile=qq / 100)
    rows.append((qq / 100, r.params["treat"], r.std_errors["treat"]))
    obj.append(qreg_objective(r, qq / 100))
cqte = pd.DataFrame(rows, columns=["quantile", "qte", "se"])
ex8_2_cqte = bse(cqte.qte, cqte.se, [f"q{int(round(t * 100))}" for t in cqte["quantile"]])
ex8_2_cqte_obj = scalars(**{f"q{int(round(t * 100))}": v for t, v in zip(cqte["quantile"], obj)})
fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(cqte["quantile"], cqte.qte, color="black")
ax.plot(cqte["quantile"], cqte.qte + 1.96 * cqte.se, "k--")
ax.plot(cqte["quantile"], cqte.qte - 1.96 * cqte.se, "k--")
plt.show()

# %% [markdown]
# `ivqte` with the covariates in the main equation is Koenker and
# Bassett's conditional QTE (the quantile regression coefficient), with an
# analytic variance of its own; `qreg` gives the coefficient.
# ```stata
# ivqte re78 `xvars' (treat), quantiles(0.25) variance
# ```

# %%
for t in (25, 50, 75):
    globals()[f"ex8_2_ivqte_cond{t}"] = scalars(treat=sq[t / 100].params["treat"])

# %% [markdown]
# Firpo's unconditional QTE (`sp.qte(method="firpo_qte")`): each group's
# quantile of earnings reweighted by the inverse of a logit propensity
# score on the covariates. `ivqte`'s default `trim(0.001)` drops the
# observations whose score lies outside [0.001, 0.999] and shifts the
# weights before it takes the weighted quantile. `parity="stata"` does the
# same; the default of `sp.qte` is Firpo's weights without the shift.
# ```stata
# ivqte re78 (treat), quantiles(0.25 0.5 0.75 0.8) continuous(...) dummy(...) variance
# ```

# %%
fq = sp.qte(obs, y="re78", treatment="treat", quantiles=[0.25, 0.5, 0.75, 0.8], method="firpo_qte",
            controls=xvars, se="analytic", trim=0.001, parity="stata")
print(fq.summary())
print(pd.DataFrame({"quantile": fq.quantiles, "QTE": fq.effects, "se": fq.se}))
ex8_2_firpo = vec(np.asarray(fq.effects, float), "q")

# %% [markdown]
# ## Scholarship eligibility in Colombia
#
# The share of beneficiaries by bins of width 2 of the running variable,
# among 2014 test takers eligible on test scores.
# ```stata
# egen cut = cut(running_sisben), at(-50(2)50)
# bysort cut: egen bin = mean(beneficiary_spp)
# ```

# %%
lv = cl_data.read("LondonoVelez_et_al_2020.dta")
lv = lv[(lv.icfes_per == 20142) & (lv.eligible_saber11 == 1)].copy()
# `egen cut` copies the variable into a float before cutting (`gen x = exp`
# with the default type), so a score stored as 43.99999996 counts as 44.
edges = np.arange(-50, 52, 2)
rs = f32(lv.running_sisben)
inb = (rs >= -50) & (rs < 50)
lv["cut"] = np.where(inb, edges[np.searchsorted(edges, rs, side="right") - 1], np.nan)
bins = lv.groupby("cut")["beneficiary_spp"].mean()
ex8_3_bins = vec(f32(bins.to_numpy()), "b")
fig, ax = plt.subplots(figsize=(6, 4))
ax.scatter(bins.index + 1, bins, color="black")
ax.axvline(0, color="red")
plt.show()

# %% [markdown]
# ## Extrapolating the effect away from the cut-off
#
# Rural students (`sisben_area==3`) are eligible below 40.75, urban ones
# (`sisben_area==1`) below 57.21. Among urban students below 57.21 (none
# of them treated by the rural cut-off) the outcome's change between 40.75
# and a point x stands in for the untreated rural outcome's change. The
# effect at x is the rural treated outcome at x minus the rural untreated
# outcome at 40.75 shifted by that urban change. Each piece is an
# `lprobust` local linear estimate (MSE-optimal bandwidth per point); the
# variance adds the robust variances and subtracts twice the covariance of
# the two urban estimates (`covgrid`). The evaluation points are float
# variables in Stata (`gen c1 = 50`), hence `f32`.
# ```stata
# gen c0 = 40.75 in 1
# lprobust spadies_any sisben_score if sisben_area==3&sisben_score < 40.75, eval(c0)
# gen c1 = 50 in 1
# lprobust spadies_any sisben_score if sisben_area==3&sisben_score >= 40.75, eval(c1)
# generate c2 = 40.75 in 1
# replace  c2 = 50    in 2
# lprobust spadies_any sisben_score if sisben_area==1&sisben_score < 57.21, eval(c2) covgrid bwselect("mse-dpi")
# local effect = `mu_1_l_x'-(`mu_0_h_x'+`mu_0_l_l'-`mu_0_h_l')
# local variance = `v_0_l_l'+`v_1_l_x'+`v_0_h_l'+`v_0_h_x'-2*`cov'
# ```

# %%
rural_below = lv[(lv.sisben_area == 3) & (lv.sisben_score < 40.75)]
rural_above = lv[(lv.sisben_area == 3) & (lv.sisben_score >= 40.75)]
urban_below = lv[(lv.sisben_area == 1) & (lv.sisben_score < 57.21)]


def extrapolate(x):
    """lprobust pieces of the effect at x: (effect, variance, the three fits)."""
    r0 = sp.lprobust(rural_below, "spadies_any", "sisben_score", eval_points=40.75)
    r1 = sp.lprobust(rural_above, "spadies_any", "sisben_score", eval_points=float(f32(x)))
    r2 = sp.lprobust(urban_below, "spadies_any", "sisben_score", eval_points=[40.75, float(f32(x))],
                     covgrid=True, bwselect="mse-dpi")
    mu0, mu1, mu2 = r0.table.tau_us.to_numpy(), r1.table.tau_us.to_numpy(), r2.table.tau_us.to_numpy()
    v0, v1, v2 = r0.table.se_rb.to_numpy() ** 2, r1.table.se_rb.to_numpy() ** 2, r2.table.se_rb.to_numpy() ** 2
    effect = mu1[0] - (mu2[1] + mu0[0] - mu2[0])
    variance = v0[0] + v1[0] + v2[0] + v2[1] - 2 * r2.cov_rb.to_numpy()[1, 0]
    return effect, variance, (r0, r1, r2)


eff50, var50, (lp0, lp1, lp2) = extrapolate(50)
print(lp0.table, lp1.table, lp2.table, sep="\n")
ex8_3_lprobust = vec(np.concatenate([np.column_stack([r.table.h, r.table.N, r.table.tau_us, r.table.tau_bc,
                                                      r.table.se_us, r.table.se_rb]).ravel()
                                     for r in (lp0, lp1, lp2)]), "r")
ex8_3_extrap50 = scalars(effect=eff50, variance=var50)
print(f"Effect at 50: {eff50:.4f} (s.e. {np.sqrt(var50):.4f})")

# %% [markdown]
# The same at x = 41, 41.8, ..., 57 (`foreach num of numlist 41(0.8)57.2`).

# %%
grid = 41 + 0.8 * np.arange(21)
ext = np.array([extrapolate(x)[:2] for x in grid])
ex8_3_extrap = bse(ext[:, 0], np.sqrt(ext[:, 1]), [f"x{j}" for j in range(1, 22)])
fig, ax = plt.subplots(figsize=(6, 4))
ax.fill_between(grid, ext[:, 0] + norm.ppf(0.025) * np.sqrt(ext[:, 1]),
                ext[:, 0] + norm.ppf(0.975) * np.sqrt(ext[:, 1]), color="grey", alpha=0.3)
ax.scatter(grid, ext[:, 0], color="black")
ax.axhline(0, color="black", linestyle="--")
ax.set_xlabel("Running variable")
ax.set_ylabel("Extrapolated ATT")
plt.show()

# %% [markdown]
# ## Marginal treatment effects: secondary school in Indonesia
#
# Hours of learning in 2000, upper-secondary attendance instrumented by
# distance to the nearest school (`kmsmp`) and its interactions. The
# propensity score from a logit on the instruments and covariates.
# ```stata
# egen nmiss = rowmiss(`X' learnhr00 dschool kmsmp)
# keep if nmiss == 0
# logit dschool kmsmp INT_* `X'
# predict ps_manual
# ```

# %%
cn = cl_data.read("Carneiro_et_al_2017.dta")
prov = [c for c in cn.columns if c.startswith("prov_")]
X = ["age", "age2", "r_protest", "r_cathol", "r_other", "elem_f", "jsec_f", "edumiss_f", "elem_m", "jsec_m",
     "edumiss_m", "rural", "kmsd"] + prov
INT = [c for c in cn.columns if c.startswith("INT_")]
cn = cn[cn[X + ["learnhr00", "dschool", "kmsmp"]].notna().all(axis=1)].reset_index(drop=True)
ex8_4_logit = sp.logit("dschool ~ " + " + ".join(["kmsmp"] + INT + X), data=cn)
cn["ps_manual"] = f32(ex8_4_logit.predict(cn))

fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
for ax, d in zip(axes, (0, 1)):
    ax.hist(cn.loc[cn.dschool == d, "ps_manual"], bins=30, range=(0, 1),
            weights=np.full((cn.dschool == d).sum(), 1 / (cn.dschool == d).sum()))
    ax.set_title("Treated" if d else "Untreated")
plt.show()

# %% [markdown]
# Common support: scores between the larger of the two groups' minima and
# the smaller of their maxima.

# %%
mn = (cn.loc[cn.dschool == 1, "ps_manual"].min(), cn.loc[cn.dschool == 0, "ps_manual"].min())
mx = (cn.loc[cn.dschool == 1, "ps_manual"].max(), cn.loc[cn.dschool == 0, "ps_manual"].max())
cs = (cn.ps_manual >= max(mn)) & (cn.ps_manual <= min(mx))
ex8_4_support = scalars(cs_min=max(mn), cs_max=min(mx), n_in=cs.sum(), n_out=(~cs).sum())
cn = cn[cs].reset_index(drop=True)

# %% [markdown]
# A parametric MTE: learning hours on the covariates, their interactions
# with the score and a quartic in the score (robust s.e.); the MTE is the
# derivative of the quartic in the score, evaluated at p = 0, 0.01, ...,
# 1 with delta-method standard errors (`margins, dydx(ps_manual)`; the
# interactions are fixed variables to `margins`, so they do not enter the
# derivative).

# %%
for v in X:
    cn[f"PX_{v}"] = f32(cn.ps_manual * cn[v])
for k in (2, 3, 4):
    cn[f"ps{k}"] = cn.ps_manual.astype(float) ** k
PX = [f"PX_{v}" for v in X]
mte_fit = sp.regress("learnhr00 ~ " + " + ".join(X + PX + ["ps_manual", "ps2", "ps3", "ps4"]), data=cn, robust="hc1")
names = ["ps_manual", "ps2", "ps3", "ps4"]
bq = mte_fit.params[names].to_numpy()
Vq = mte_fit.vcov().loc[names, names].to_numpy()
P = np.round(np.arange(101) / 100, 2)
G = np.column_stack([np.ones_like(P), 2 * P, 3 * P ** 2, 4 * P ** 3])
mte = G @ bq
mte_se = np.sqrt(np.einsum("ij,jk,ik->i", G, Vq, G))
ex8_5_mte = bse(mte[::5], mte_se[::5], [f"p{j}" for j in range(0, 101, 5)])
fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(P, mte, color="black")
ax.plot(P, mte + norm.ppf(0.05) * mte_se, "k--")
ax.plot(P, mte + norm.ppf(0.95) * mte_se, "k--")
ax.axhline(0, color="red")
plt.show()

# %% [markdown]
# ## A policy-relevant treatment effect
#
# Each person's MTE at their own score (rounded to the grid), averaged
# among untreated people with low and with high scores; then a policy
# that brings everyone 0.1 km closer to a school, the people it moves
# (untreated, with a higher counterfactual score), and the average MTE
# among them. The logit is re-estimated on the common-support sample, as in
# the book.

# %%
cn["_margin"] = mte[np.round(cn.ps_manual.to_numpy(float) * 100).astype(int)]
untreated = cn.dschool == 0
low = untreated & (cn.ps_manual >= f32(0.05)) & (cn.ps_manual < f32(0.2))
high = untreated & (cn.ps_manual >= f32(0.55)) & (cn.ps_manual < f32(0.7))
lg2 = sp.logit("dschool ~ " + " + ".join(["kmsmp"] + INT + X), data=cn)
lcols = ["kmsmp"] + INT + X
xb = f32(lg2.params["Intercept"] + cn[lcols].to_numpy(float) @ lg2.params[lcols].to_numpy())    # predict, xb
cn["kmsmp_policy"] = f32(np.maximum(cn.kmsmp - 0.1, 0))
xb_policy = f32(xb - lg2.params["kmsmp"] * cn.kmsmp + lg2.params["kmsmp"] * cn.kmsmp_policy)
cn["ps_policy"] = f32(expit(xb_policy))
shifted = untreated & (cn.ps_policy > cn.ps_manual)
ex8_5_prte = scalars(mte_low=cn.loc[low, "_margin"].mean(), mte_high=cn.loc[high, "_margin"].mean(),
                     n_shifted=shifted.sum(), prte=cn.loc[shifted, "_margin"].mean())
print(ex8_5_prte.params)

# %%
NONUNIQUE = ("the quantile-regression linear program has more than one solution here and the two solvers return "
             "different ones; the check function at each program's own solution is compared")
PARITY_NOTES = {
    "ex8_1_qreg80": NONUNIQUE + " (ex8_1_qreg80_obj); the book itself drops one observation so the percentiles "
                    "are unique",
    "ex8_2_sqreg": NONUNIQUE + " (ex8_2_sqreg_obj)", "ex8_2_cqte": NONUNIQUE + " (ex8_2_cqte_obj)",
    "ex8_2_ivqte_cond75": NONUNIQUE + " (q75 of ex8_2_sqreg_obj)",
}
PARITY_OBJECTIVE = {k: f"{k}_obj" for k in ("ex8_1_qreg80", "ex8_2_sqreg", "ex8_2_cqte")}

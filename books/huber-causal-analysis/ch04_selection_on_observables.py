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
# # Chapter 4 — Selection on Observables
#
# Martin Huber, *Causal Analysis* (MIT Press, 2023), Chapter 4, R examples
# 7–24, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch04.do`](stata/ch04.do) is the author's Stata version
# of the examples, adjusted where it computes something other than the R
# code (see its header); [`parity/PARITY.md`](parity/PARITY.md) compares the
# two.
#
# | Book (R) | StatsPAI | Stata reference |
# |---|---|---|
# | `lm(Y ~ D + X + D*demean(X))`, `vcovHC` | `sp.regress(..., robust="hc3")` | `regress ..., vce(hc3)` |
# | `Match(Y, Tr, X)` (ATT, inverse-variance weights) | `sp.match(..., method="nnmatch", metric="ivariance", vce="iid")` | `teffects nnmatch ..., atet metric(ivariance) vce(iid)` |
# | `Match(..., M = 3, BiasAdjust = TRUE)` | `sp.match(..., n_matches=3, bias_adjust=X)` | `..., nneighbor(3) biasadj(X)` |
# | `glm(D ~ X, family = binomial)$fitted` | `sp.logit(...).predict()` | `logit`, `predict` |
# | `boot(..., R = 999)` | `sp.bootstrap(..., indices=)` | loop over the same resamples |
# | `treatweight(y, d, x, trim, boot)` | `sp.probit` score, `sp.ipw(..., propensity=)` on the units inside `[trim, 1 - trim]` | `probit`, weighted means |
# | `CBPS(D ~ X, ATT = 0)`, weighted `lm` | `sp.cbps(..., variant="over")`, `sp.regress(..., weights=)` | `psweight cbpsoid ..., ate`, `regress [aw=]` |
# | `drgee(oformula, eformula, elink = "logit")` | `sp.g_estimation(..., propensity_model="logit")` | `drglm Y D, outcome(X) exposure(X) elink(logit)` |
# | `matchit(D ~ X)` (nearest, no replacement), `summary` | `sp.psmatch2(..., replace=False, descending=True)`, `.pstest()` | `psmatch2 ..., noreplacement descending`, `pstest` |
# | `Match(Y, Tr, X = ps, CommonSupport = TRUE)` | `sp.match(..., covariates=["ps"])` on the common support | `teffects nnmatch (Y ps) (D) if inrange(ps, lo, hi)` |
# | `ctseff(y, a, x)` (npcausal) | `sp.dose_response(..., method="dr")` | — |
# | `ci.qte(Y ~ D, x = X)` (qte) | `sp.qte(..., method="firpo_qte", trim_method="drop")` | `ivqte Y X (D)` |
#
# **How the numbers compare with the book's.** The bootstraps use NumPy
# resamples shared with the do-file, so their standard errors differ from the
# book's in the second digit. `Matching::Match` treats distances within
# 1e-5 as ties and StatsPAI within 1e-8 (`dtol`); `teffects nnmatch` does
# not count distances 1e-9 apart as ties. This matters in a few bootstrap
# resamples (see the notes at the end).
#
# **Not covered.**
# - Example 20: `npcausal::ctseff` fits its nuisances with SuperLearner and
#   Stata has no counterpart. `sp.dose_response(method="dr")` computes the
#   same estimator with other learners, but on these data it stops with
#   `NumericalInstability` (the normal treatment density is numerically zero
#   for 8 games); see the problem report.
# - Examples 22–23 (`causalweight::dyntreatDML`, doubly robust effects of
#   sequences of treatments) and 24 (`medDML`, double machine learning
#   mediation with several mediators): StatsPAI has neither estimator.
# - Example 21's standard errors (`ci.qte` bootstraps, `ivqte` is analytic);
#   the quantile treatment effects are compared.
# - Pictures (`plot(output, type = "hist")`, `ggqte`) are drawn with
#   matplotlib where they help.
#
# Original code for this chapter: R
# [`causal_analysis_R_examples.R`](original/causal_analysis_R_examples.R#L74-L264),
# Stata [`causal_analysis_stata_code.do`](original/causal_analysis_stata_code.do#L63-L281)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm
from hca_data import read
from hcafit import boot_indices, est, nums

# %% [markdown]
# ## Example 7 — Linear regression with interactions
#
# The NSW training experiment (`lalonde`, 445 men): earnings in 1978 on
# training, ten covariates and the interactions of training with the
# demeaned covariates. The coefficient on training is then the ATE.

# %%
ll = read("lalonde")
X = ["age", "educ", "nodegr", "married", "black", "hisp", "re74", "re75", "u74", "u75"]
for v in X:
    ll[f"D_dm_{v}"] = ll["treat"] * (ll[v] - ll[v].mean())
ex4_7 = sp.regress("re78 ~ treat + " + " + ".join(X) + " + " + " + ".join(f"D_dm_{v}" for v in X),
                   data=ll, robust="hc3")
print(ex4_7.params[["treat"]].round(2), ex4_7.std_errors[["treat"]].round(2))

# %% [markdown]
# ## Example 8 — Pair matching on the covariates
#
# `Match` estimates the ATT by default, matches with replacement, keeps
# ties, scales the covariates by their variances (`Weight = 1`) and reports
# the Abadie–Imbens standard error under homoskedasticity (`Var.calc = 0`).

# %%
m8 = sp.match(ll, y="re78", treat="treat", covariates=X, method="nnmatch", estimand="ATT",
              metric="ivariance", vce="iid")
ex4_8 = est(m8.estimate, m8.se, len(ll))
print(f"ATT {m8.estimate:.2f} (SE {m8.se:.2f})")

# %% [markdown]
# ## Example 9 — 1:3 matching with bias adjustment

# %%
m9 = sp.match(ll, y="re78", treat="treat", covariates=X, method="nnmatch", estimand="ATT",
              metric="ivariance", vce="iid", n_matches=3, bias_adjust=X)
ex4_9 = est(m9.estimate, m9.se, len(ll))
print(f"ATT {m9.estimate:.2f} (SE {m9.se:.2f})")

# %% [markdown]
# ## Example 10 — Propensity score matching
#
# Match on the logit propensity score, with the bias adjustment on the score.


# %%
def ps_match(d: pd.DataFrame) -> float:
    d = d.reset_index(drop=True)
    d["ps"] = sp.logit("treat ~ " + " + ".join(X), data=d).predict(d)
    return sp.match(d, y="re78", treat="treat", covariates=["ps"], method="nnmatch",
                    estimand="ATT", metric="ivariance", vce="iid", bias_adjust=["ps"])


m10 = ps_match(ll)
ex4_10 = est(m10.estimate, m10.se, len(ll))
print(f"ATT {m10.estimate:.2f} (SE {m10.se:.2f}, ignoring the estimated score)")

# %% [markdown]
# ## Example 11 — Bootstrapping propensity score matching
#
# The Abadie–Imbens standard error treats the score as known; the bootstrap
# re-estimates the score in each of 999 resamples.

# %%
idx = boot_indices("lalonde_999", len(ll), 999, seed=11)
boot11 = sp.bootstrap(ll, lambda d: ps_match(d).estimate, n_boot=999, indices=idx)
ex4_11 = est(boot11.estimate, boot11.se, len(ll))
ex4_11_p = float(2 * norm.cdf(-abs(boot11.estimate / boot11.se)))
print(f"ATT {boot11.estimate:.2f}, bootstrap SE {boot11.se:.2f}, p {ex4_11_p:.4f}")

# %% [markdown]
# ## Example 12 — Inverse probability weighting
#
# Mothers' smoking and birth weight (`lbw`, 189 births). `treatweight`
# estimates a probit score, drops the units whose score lies outside
# $[0.05, 0.95]$ and compares the normalized weighted means; its standard
# error is the standard deviation over 999 bootstrap samples, in each of
# which the whole procedure is repeated.

# %%
lbw = read("lbw")
lbw["white"] = (lbw["race"] == 1).astype(float)
XL = ["white", "age", "lwt", "ptl", "ht", "ui", "ftv"]


def treatweight(d: pd.DataFrame, y: str, trim: float = 0.05) -> tuple[float, int]:
    """causalweight::treatweight's point estimate and the number of units trimmed."""
    d = d.reset_index(drop=True)
    d["ps"] = sp.probit("smoke ~ " + " + ".join(XL), data=d).predict(d)
    keep = d[(d["ps"] >= trim) & (d["ps"] <= 1 - trim)]
    r = sp.ipw(keep, y=y, treat="smoke", covariates=XL, propensity="ps", n_bootstrap=0)
    return r.estimate, len(d) - len(keep)


idx_lbw = boot_indices("lbw_999", len(lbw), 999, seed=12)


def treatweight_boot(y: str, trim: float):
    b, ntrim = treatweight(lbw, y, trim)
    boot = sp.bootstrap(lbw, lambda d: treatweight(d, y, trim)[0], n_boot=999, indices=idx_lbw)
    return b, boot.se, ntrim


b12, se12, _ = treatweight_boot("bwt", 0.05)
ex4_12 = est(b12, se12)
print(f"ATE {b12:.2f} (bootstrap SE {se12:.2f}), p {2 * norm.cdf(-abs(b12 / se12)):.4f}")

# %% [markdown]
# ## Example 13 — Covariate balancing propensity score
#
# The over-identified CBPS for the ATE (`CBPS`' default), then a weighted
# regression of birth weight on smoking with HC3 standard errors. The
# coefficient is the weighted (Hájek) mean difference `sp.cbps` reports.

# %%
cb = sp.cbps(lbw, y="bwt", treat="smoke", covariates=XL, estimand="ATE", variant="over",
             n_bootstrap=0)
Z = np.column_stack([np.ones(len(lbw)), lbw[XL].to_numpy()])
ps_cb = 1 / (1 + np.exp(-Z @ np.asarray(cb.model_info["beta"])))
lbw["w_cbps"] = np.where(lbw["smoke"] == 1, 1 / ps_cb, 1 / (1 - ps_cb))
ex4_13 = sp.regress("bwt ~ smoke", data=lbw, weights="w_cbps", robust="hc3")
print(f"CBPS estimate {cb.estimate:.2f}; weighted OLS {ex4_13.params['smoke']:.2f} "
      f"(HC3 SE {ex4_13.std_errors['smoke']:.2f})")

# %% [markdown]
# The just-identified CBPS (exact mean balance, `variant="exact"`; Stata
# `psweight cbps`), for comparison with the over-identified one.

# %%
cbx = sp.cbps(lbw, y="bwt", treat="smoke", covariates=XL, estimand="ATE", variant="exact",
              n_bootstrap=0)
ps_x = 1 / (1 + np.exp(-Z @ np.asarray(cbx.model_info["beta"])))
lbw["w_cbps_x"] = np.where(lbw["smoke"] == 1, 1 / ps_x, 1 / (1 - ps_x))
ex4_13_exact = sp.regress("bwt ~ smoke", data=lbw, weights="w_cbps_x", robust="hc3")
print(f"just-identified CBPS: {cbx.estimate:.2f} (HC3 SE {ex4_13_exact.std_errors['smoke']:.2f})")

# %% [markdown]
# ## Example 14 — Doubly robust estimation
#
# `drgee` estimates the constant effect $\beta$ in
# $E[Y \mid D, X] = \beta D + X'\gamma$ from the g-estimating equation
# $\sum_i (D_i - p(X_i))(Y_i - \beta D_i - X_i'\gamma) = 0$ with a logit
# score; it is consistent if either the outcome model or the score is right.
# Only the point estimate is compared: `sp.g_estimation` bootstraps its
# standard error, `drgee` and `drglm` use the sandwich. (With 999 resamples
# the bootstrap stops with a `LinAlgError` when a resample makes the logit
# design singular; 200 resamples with this seed run through. See the
# problem report.)

# %%
ge = sp.g_estimation(lbw, y="bwt", treatments=["smoke"], covariates_by_stage=[XL],
                     propensity_model="logit", n_bootstrap=200, random_state=1)
ex4_14 = float(ge.estimate)
print(f"DR estimate {ge.estimate:.2f} (bootstrap SE {ge.se:.2f})")

# %% [markdown]
# ## Example 15 — Common support: the propensity score by treatment group

# %%
lbw["ps"] = sp.logit("smoke ~ " + " + ".join(XL), data=lbw).predict(lbw)
ps1, ps0 = lbw.loc[lbw["smoke"] == 1, "ps"], lbw.loc[lbw["smoke"] == 0, "ps"]
ex4_15_d1 = nums(min=ps1.min(), p50=ps1.median(), mean=ps1.mean(), max=ps1.max())
ex4_15_d0 = nums(min=ps0.min(), p50=ps0.median(), mean=ps0.mean(), max=ps0.max())
print(pd.DataFrame({"smokers": ps1.describe(), "non-smokers": ps0.describe()}).round(4))
fig, axes = plt.subplots(2, 2, figsize=(8, 6))
for j, (s, lab) in enumerate([(ps1, "treated"), (ps0, "non-treated")]):
    kd = sp.kdensity(pd.DataFrame({"ps": s}), x="ps")
    axes[0, j].plot(kd.grid, kd.density)
    axes[0, j].set_title(f"density, {lab}")
    axes[1, j].hist(s, bins=np.arange(0, 1.01, 0.1))
    axes[1, j].set_title(f"histogram, {lab}")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Example 16 — Matching without replacement and balance
#
# `matchit(D ~ X)` matches each treated unit, in descending order of the
# logit score, to the nearest unused control (`psmatch2 ..., noreplacement
# descending`). The balance summary after matching is compared with
# `pstest`'s: pseudo-$R^2$ of the score model on the matched sample, mean
# and median absolute standardized bias, Rubin's B and R.

# %%
p16 = sp.psmatch2(lbw, treat="smoke", covariates=XL, outcome="bwt", replace=False,
                  descending=True, ps_model="logit")
ex4_16 = est(p16.att, p16.se)
bal = p16.pstest().summary_stats["matched"]
ex4_16_bal = nums(r2=bal["ps_r2"], meanbias=bal["mean_bias"], medbias=bal["median_bias"],
                  B=bal["rubin_b"], R=bal["rubin_r"])
print(p16.pstest().table.round(3))

# %% [markdown]
# ## Example 17 — Pair matching on the score, with and without common support
#
# `CommonSupport = TRUE` keeps the units whose score lies inside both
# groups' ranges.

# %%
m17 = sp.match(lbw, y="bwt", treat="smoke", covariates=["ps"], method="nnmatch",
               estimand="ATT", vce="iid")
ex4_17 = est(m17.estimate, m17.se, len(lbw))
lo, hi = max(ps1.min(), ps0.min()), min(ps1.max(), ps0.max())
cs = lbw[(lbw["ps"] >= lo) & (lbw["ps"] <= hi)]
m17cs = sp.match(cs, y="bwt", treat="smoke", covariates=["ps"], method="nnmatch",
                 estimand="ATT", vce="iid")
ex4_17_cs = est(m17cs.estimate, m17cs.se, len(cs))
print(f"ATT {m17.estimate:.2f} ({m17.se:.2f}); on the common support [{lo:.3f}, {hi:.3f}] "
      f"({len(cs)} births): {m17cs.estimate:.2f} ({m17cs.se:.2f})")
print(m17.detail)

# %% [markdown]
# ## Examples 18–19 — Balance after weighting
#
# The IPW "effect" of smoking on a covariate (premature labours, `ptl`)
# should be zero if the weights balance it; with trimming at 0.05 and at 0.1.

# %%
b18, se18, _ = treatweight_boot("ptl", 0.05)
ex4_18 = est(b18, se18)
b19, se19, ntrim19 = treatweight_boot("ptl", 0.1)
ex4_19 = est(b19, se19)
ex4_19_ntrimmed = float(ntrim19)
print(f"trim 0.05: {b18:.4f} (p {2 * norm.cdf(-abs(b18 / se18)):.3f}); "
      f"trim 0.1: {b19:.4f} (p {2 * norm.cdf(-abs(b19 / se19)):.3f}), {ntrim19} units trimmed")

# %% [markdown]
# ## Example 20 — A continuous treatment: the dose-response curve
#
# Video game sales against the critics' score (`games`, complete cases),
# with the year, the users' score and an action-genre dummy as covariates:
# the doubly robust curve of Kennedy et al. (2017). Not compared (see the
# first cell).

# %%
games = read("games").dropna().reset_index(drop=True)
games["action"] = (games["genre"] == "Action").astype(float)
try:
    dr = sp.dose_response(games, y="sales", treat="metascore",
                          covariates=["year", "userscore", "action"], method="dr", random_state=1)
except sp.exceptions.NumericalInstability as err:  # see the problem report
    dr = None
    print(f"sp.dose_response refuses the book's data: {err}")
if dr is not None:
    curve = dr.detail
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(curve["dose"], curve["response"], color="black")
    ax.fill_between(curve["dose"], curve["ci_lower"], curve["ci_upper"], alpha=0.2)
    ax.set_xlabel("metascore (D)")
    ax.set_ylabel("E[Y(d)]")
    plt.show()

# %% [markdown]
# ## Example 21 — Quantile treatment effects
#
# A binary treatment, a critics' score above 75; Firpo's (2007) estimator
# reweights by the logit score and compares the quantiles of the two
# reweighted outcome distributions. Scores outside $[0.001, 0.999]$ are
# dropped, as `ivqte` does.

# %%
games["D"] = (games["metascore"] > 75).astype(float)
taus = [round(0.05 * i, 2) for i in range(1, 20)]
q21 = sp.qte(games, y="sales", treatment="D", quantiles=taus, method="firpo_qte",
             controls=["year", "userscore", "action"], trim_method="drop", n_boot=200, seed=1)
ex4_21 = nums(**{f"q{int(round(100 * t))}": e for t, e in zip(taus, q21.effects)})
print(pd.DataFrame({"tau": taus, "QTE": q21.effects, "se": q21.se}).round(3).to_string(index=False))
fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(taus, q21.effects, "o-", color="black")
ax.plot(taus, q21.ci_lower, "--", color="black")
ax.plot(taus, q21.ci_upper, "--", color="black")
ax.set_xlabel("tau")
ax.set_ylabel("QTE")
plt.show()

# %% [markdown]
# ## Examples 22–24 — Dynamic treatments and causal mechanisms
#
# `dyntreatDML` (the effect of training in both of the first two years, and
# of training in the first year only, on earnings in year four) and
# `medDML` (the direct and indirect effects of gender on expected wages
# through the field of study) are double machine learning estimators that
# StatsPAI does not have; see the first cell.

# %% [markdown]
# ## Notes on the comparison

# %%
PARITY_NOTES = {
    "ex4_13": "Over-identified CBPS: StatsPAI -332.02 agrees with R CBPS (the book's code; "
              "-332.04 with CBPS 0.23), Stata psweight cbpsoid gives -337.93. The two "
              "programs minimise different GMM objectives for the over-identified model; the "
              "just-identified CBPS, where the objective plays no role, is identical "
              "(ex4_13_exact, -341.16 in both).",
    "ex4_21": "Quantile treatment effects match to two digits or differ by 0.01-0.03 at the "
              "upper quantiles (q60-q95). StatsPAI is the weighted quantile with normalized "
              "inverse logit-score weights (Firpo 2007); ivqte's weights equal these plus a "
              "constant shift of 0.0716, and R's qte::ci.qte (the book's code) gives a third "
              "set (q70 0.98, Stata 1.00, StatsPAI 0.99). Sales are rounded to 0.01, so the "
              "quantiles jump between neighbouring values; a weighting convention, not an "
              "error.",
    "ex4_12": "Bootstrap SE: a few of the 999 shared resamples have a covariate that predicts "
              "treatment perfectly. Stata's probit drops that covariate and the units "
              "it predicts; StatsPAI (like R's glm in the book) keeps them with a large "
              "coefficient. The replicates of those resamples differ, the SE by < 0.2%.",
}
PARITY_NOTES["ex4_18"] = PARITY_NOTES["ex4_19"] = PARITY_NOTES["ex4_12"]
PARITY_NOTES["ex4_11_p"] = (
    "The bootstrap SE (ex4_11) agrees to 5e-5; the p-value magnifies that difference. In 16 of "
    "the 999 resamples two controls lie within about 1e-9 of the same distance from a treated "
    "unit: sp.match counts them as tied (dtol=1e-8; R's Match, with tolerance 1e-5, does too), "
    "teffects nnmatch does not. With dtol=0 StatsPAI gives Stata's estimate in all 16.")

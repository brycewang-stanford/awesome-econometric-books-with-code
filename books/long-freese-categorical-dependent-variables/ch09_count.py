# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 9 — Models for count outcomes
#
# Long and Freese (2014), `rm3ch9-count.do`, redone with StatsPAI. Stata
# reference run: [`stata/ch09.do`](stata/ch09.do).
#
# Articles published by biochemists in the last three years of their PhD
# (`couart4`): `sp.poisson`, `sp.nbreg`, `sp.zip_model`, `sp.zinb` and
# `sp.hurdle`. StatsPAI's `margins` gives rates but not count probabilities
# (`predict(pr(k))`), and `predict` fails after the zero-inflated and hurdle
# models, so rates and Pr(y = k) are computed by `lffit.Count` from the
# StatsPAI estimates (delta-method standard errors where the fit stores a
# covariance matrix: Poisson and NB2).
#
# Original code for this chapter:
# [`rm3ch9-count.do`](original/rm3ch9-count.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats

import lf_data
from lffit import Count, Fit, order, scalars, tst

art = lf_data.load("couart4")
X = ["female", "married", "kid5", "phd", "mentor"]
F = "art ~ " + " + ".join(X)
K = range(10)


def mfit(est, se=None):
    est = np.asarray(est, float)
    idx = [f"m{j}" for j in range(1, len(est) + 1)]
    return Fit(pd.Series(est, index=idx), pd.Series(np.zeros(len(est)) if se is None else se, index=idx))


def meanpred(C, frame=art):
    """Average predicted Pr(y = k), k = 0..9 (``mgen, pr(0/9) meanpred``)."""
    return scalars(**{f"p{k}": C.pr(frame, k).mean() for k in K})


# %% [markdown]
# ## 9.1 The Poisson distribution
#
# An intercept-only Poisson model: the observed distribution of articles and
# the Poisson probabilities at the mean, 1.69. Too few zeros and too few
# large counts are predicted.

# %%
null = sp.poisson("art ~ 1", data=art)
sec9_1_null = null
observed = art["art"].value_counts(normalize=True).reindex(K, fill_value=0)
sec9_1_observed = Fit(pd.Series(observed.to_numpy(), index=[f"v{k + 1}" for k in K]),
                      pd.Series(0.0, index=[f"v{k + 1}" for k in K]))
sec9_1_predicted = meanpred(Count(null, [], "poisson"))
dist = pd.DataFrame({"observed": observed, "Poisson": sec9_1_predicted.params.to_numpy()})
dist.round(3)

# %%
import matplotlib.pyplot as plt

fig, ax = plt.subplots(figsize=(6, 3.5))
ax.plot(K, dist["observed"], "ko-", label="Observed")
ax.plot(K, dist["Poisson"], "o--", color="0.5", label="Poisson prediction")
ax.set_xlabel("Number of articles")
ax.set_ylabel("Probability")
ax.legend(frameon=False)
plt.show()

# %% [markdown]
# ## 9.2 The Poisson regression model

# %%
prm = sp.poisson(F, data=art)
sec9_2_prm = order(prm, X)
P = Count(prm, X, "poisson")
b = prm.params[X]
sec9_2_irr = mfit(np.exp(b))
sec9_2_irr_sdx = mfit(np.exp(b * art[X].std()))
sec9_2_pct = mfit(100 * (np.exp(b) - 1))
pd.DataFrame({"b": b, "exp(b)": np.exp(b), "exp(b*SD)": np.exp(b * art[X].std()),
              "%": 100 * (np.exp(b) - 1)}).round(3)

# %% [markdown]
# `mchange`: average changes in the expected number of articles
# (`sp.avg_comparisons`, uncentered) and average marginal effects
# (`sp.margins`).

# %%
def ame_rows(model, var):
    sd = float(art[var].std())
    rows = [sp.avg_comparisons(model, {var: a}).iloc[0] for a in (1.0, sd)]
    m = sp.margins(model, art, variables=[var]).iloc[0]
    return [(r["estimate"], r["std_error"]) for r in rows] + [(m["dy/dx"], m["se"])]


def factor_row(model, var):
    r = sp.avg_comparisons(model, {var: (0.0, 1.0)}).iloc[0]
    return [(r["estimate"], r["std_error"])]


rows = factor_row(prm, "female") + factor_row(prm, "married") + ame_rows(prm, "kid5") \
    + ame_rows(prm, "phd") + ame_rows(prm, "mentor")
sec9_2_mchange = mfit([r[0] for r in rows], [r[1] for r in rows])
pd.DataFrame(rows, columns=["change", "se"],
             index=["female", "married"] + [f"{v} {a}" for v in ("kid5", "phd", "mentor")
                                            for a in ("+1", "+SD", "Marginal")]).round(4)

# %% [markdown]
# Predicted rate and Pr(y = 0), ..., Pr(y = 5) for married and unmarried
# women without young children, the other variables at their means.

# %%
MEANS = art[X].mean()
at_rows = lambda specs, means=MEANS: pd.DataFrame([{**means.to_dict(), **s} for s in specs])
R = at_rows([{"married": 0, "female": 1, "kid5": 0}, {"married": 1, "female": 1, "kid5": 0}])
e, s = P.delta(lambda t: P.rate(R, t))
sec9_2_mu_married = mfit(e, s)
tab = {"rate": e}
for k in range(6):
    e, s = P.delta(lambda t, k=k: P.pr(R, k, t))
    globals()[f"sec9_2_pr{k}_married"] = mfit(e, s)
    tab[f"Pr({k})"] = e
pd.DataFrame(tab, index=["not married", "married"]).round(3)

# %%
for k in (0, 1, 2):
    p = pd.Series(P.pr(art, k))
    globals()[f"sec9_2_prob{k}"] = scalars(mean=p.mean(), sd=p.std(), min=p.min(), max=p.max())
sec9_2_meanpred = meanpred(P)
women = art[(art["married"] == 1) & (art["female"] == 1)]
RW = at_rows([{"kid5": k} for k in range(4)], women[X].mean())
e, s = P.delta(lambda t: P.pr(RW, 0, t))
sec9_2_pr0_women = mfit(e, s)
pd.DataFrame({"observed": observed, "PRM": sec9_2_meanpred.params.to_numpy()}).round(3)

# %% [markdown]
# ## 9.3 Exposure time
#
# Articles over a whole career (`couexposure4`) depend on its length:
# `exposure(profage)` and `offset(lnprofage)` constrain the coefficient of
# log career length to 1.

# %%
cexp = lf_data.load("couexposure4")
sec9_3_noexp = order(sp.poisson("totalarts ~ kid5 + mentor", data=cexp), ["kid5", "mentor"])
sec9_3_exposure = order(sp.poisson("totalarts ~ kid5 + mentor", data=cexp, exposure="profage"), ["kid5", "mentor"])
sec9_3_offset = order(sp.poisson("totalarts ~ kid5 + mentor", data=cexp, offset="lnprofage"), ["kid5", "mentor"])
pd.DataFrame({"no exposure": np.exp(sec9_3_noexp.params), "exposure": np.exp(sec9_3_exposure.params),
              "offset": np.exp(sec9_3_offset.params)}).round(4)

# %% [markdown]
# ## 9.4 The negative binomial regression model

# %%
nb = sp.nbreg(F, data=art)
sec9_4_nbreg = order(nb, X)
alpha = nb.model_info["dispersion"]
sec9_4_alpha = scalars(disp=alpha, lndisp=np.log(alpha), lr_disp=2 * (nb.model_info["ll"] - prm.model_info["ll"]))
sec9_4_prm_robust = order(sp.poisson(F, data=art, robust="robust"), X)
sec9_4_nbreg_robust = order(sp.nbreg(F, data=art, robust="robust"), X)
sec9_4_nb_pct = mfit(100 * (np.exp(nb.params[X]) - 1))
pd.DataFrame({"PRM": np.exp(prm.params[X]), "PRM robust z": prm.params[X] / sec9_4_prm_robust.std_errors[X],
              "NBRM": np.exp(nb.params[X]), "NBRM robust z": nb.params[X] / sec9_4_nbreg_robust.std_errors[X]}).round(3)

# %%
N = Count(nb, X, "nbreg")
RM = at_rows([{"mentor": m, "female": 1, "phd": 4} for m in range(0, 21, 5)])
sec9_4_prm_mentor = mfit(*P.delta(lambda t: P.rate(RM, t)))
sec9_4_nb_mentor = mfit(*N.delta(lambda t: N.rate(RM, t)))
r = sp.avg_comparisons(nb, {"kid5": 1.0}).iloc[0]
sec9_4_nb_kid5 = mfit([r["estimate"]], [r["std_error"]])
RMEAN = at_rows([{}])
sec9_4_prm_pr07 = scalars(**{f"p{k}": P.pr(RMEAN, k)[0] for k in range(8)})
sec9_4_nb_pr07 = scalars(**{f"p{k}": N.pr(RMEAN, k)[0] for k in range(8)})
RM50 = at_rows([{"mentor": m} for m in range(0, 51, 5)])
sec9_4_prm_pr0_mentor = mfit(*P.delta(lambda t: P.pr(RM50, 0, t)))
sec9_4_nb_pr0_mentor = mfit(*N.delta(lambda t: N.pr(RM50, 0, t)))
sec9_4_nb_meanpred = meanpred(N)
pd.DataFrame({"PRM": sec9_4_prm_pr07.params, "NBRM": sec9_4_nb_pr07.params}).round(3)

# %%
fig, ax = plt.subplots(figsize=(6, 3.5))
ax.plot(range(0, 51, 5), sec9_4_prm_pr0_mentor.params, "k-", label="PRM")
ax.plot(range(0, 51, 5), sec9_4_nb_pr0_mentor.params, "k--", label="NBRM")
ax.set_xlabel("Mentor's publications")
ax.set_ylabel("Pr(y = 0)")
ax.legend(frameon=False)
plt.show()

# %% [markdown]
# ## 9.5 and 9.6 Zero-truncated and hurdle models
#
# StatsPAI has no `tnbreg`; `sp.hurdle(count_model="negbin")` fits a logit
# for having any articles and a zero-truncated negative binomial for the
# number of articles among those with at least one, which are Stata's
# `logit` on all observations and `tnbreg` on the positive counts (the
# likelihood separates).

# %%
hur = sp.hurdle(F, data=art, count_model="negbin")
pick = lambda prefix: Fit(hur.params[[f"{prefix}_{c}" for c in X] + [f"{prefix}_const"]]
                          .set_axis(X + ["Intercept"]),
                          hur.std_errors[[f"{prefix}_{c}" for c in X] + [f"{prefix}_const"]]
                          .set_axis(X + ["Intercept"]), int((art["art"] > 0).sum()))
sec9_5_ztnb = pick("count")
sec9_6_hurdle_ztnb = sec9_5_ztnb
sec9_6_hurdle_logit = Fit(*[s.set_axis(X + ["Intercept"]) for s in
                            (hur.params[[f"hurdle_{c}" for c in X] + ["hurdle_const"]],
                             hur.std_errors[[f"hurdle_{c}" for c in X] + ["hurdle_const"]])], len(art))
ll_ztnb = sp.hurdle(F, data=art, count_model="negbin").model_info["ll"] - sp.logit(
    "any ~ " + " + ".join(X), data=art.assign(any=(art["art"] > 0).astype(float))).model_info["ll"]
sec9_5_ztnb_alpha = scalars(disp=np.exp(hur.params["ln_alpha"]), lndisp=hur.params["ln_alpha"], ll=ll_ztnb)
H = Count(hur, X, "hurdle")
sec9_6_hurdle_pred = scalars(prob0=H.pr(art, 0).mean(), rate=H.rate(art).mean())
pd.DataFrame({"logit": sec9_6_hurdle_logit.params, "ZTNB": sec9_5_ztnb.params}).round(3)

# %% [markdown]
# ## 9.7 Zero-inflated models
#
# ZIP and ZINB: a logit for being in the always-zero group (`inflate`) and a
# Poisson or negative binomial for the others.

# %%
zip_ = sp.zip_model(F, data=art, inflate=X)
zinb = sp.zinb(F, data=art, inflate=X)
ZN = X + ["const"] + [f"inflate_{c}" for c in X] + ["inflate_const"]
zfit = lambda m, names: mfit(m.params[names].to_numpy(), m.std_errors[names].to_numpy())
sec9_7_zip = zfit(zip_, ZN)
sec9_7_zinb = zfit(zinb, ZN + ["ln_alpha"])
sec9_7_zip_ll, sec9_7_zinb_ll = zip_.model_info["ll"], zinb.model_info["ll"]
ZP, ZB = Count(zip_, X, "zip"), Count(zinb, X, "zinb")
sec9_7_zip_meanpred, sec9_7_zinb_meanpred = meanpred(ZP), meanpred(ZB)
# `lrtest zip zinb, force`: `sp.lrtest` refuses two different model families
# (as Stata does without `force`), so the statistic is computed from the
# two log likelihoods; the same holds for the NB-versus-Poisson LR in 9.4.
sec9_7_lr_zip_zinb = scalars(stat=2 * (sec9_7_zinb_ll - sec9_7_zip_ll), df=1)
sec9_7_zinb_robust = zfit(sp.zinb(F, data=art, inflate=X, robust="robust"), ZN + ["ln_alpha"])
sec9_7_prm_meanpred = sec9_2_meanpred
pd.DataFrame({"count": zinb.params[X + ["const"]].to_numpy(),
              "inflate": zinb.params[[f"inflate_{c}" for c in X] + ["inflate_const"]].to_numpy()},
             index=X + ["_cons"]).round(3)

# %% [markdown]
# Two ideal types: a married man with three young children from a strong
# program with an active mentor, and a married woman with three young
# children from a weak program whose mentor did not publish. `sp.zinb`
# stores no covariance matrix, so these predictions have no standard errors.

# %%
RI = pd.DataFrame([dict(female=0, married=1, kid5=3, phd=3, mentor=10),
                   dict(female=1, married=1, kid5=3, phd=1, mentor=0)])
for k in range(6):
    v = ZB.pr(RI, k)
    globals()[f"sec9_7_zinb_ideal_pr{k}"] = Fit(pd.Series(v, index=["v1", "v2"]), pd.Series(0.0, index=["v1", "v2"]))
sec9_7_zinb_ideal_inflate = Fit(pd.Series(ZB.inflate_pr(RI), index=["v1", "v2"]), pd.Series(0.0, index=["v1", "v2"]))
pd.DataFrame({f"Pr({k})": globals()[f"sec9_7_zinb_ideal_pr{k}"].params.to_numpy() for k in range(6)},
             index=["man, strong program", "woman, weak program"]).assign(
    **{"Pr(always 0)": sec9_7_zinb_ideal_inflate.params.to_numpy()}).round(3)

# %% [markdown]
# Observed minus predicted probabilities for the four models.

# %%
comp = pd.DataFrame({"observed": observed.to_numpy(), "PRM": sec9_2_meanpred.params.to_numpy(),
                     "NBRM": sec9_4_nb_meanpred.params.to_numpy(), "ZIP": sec9_7_zip_meanpred.params.to_numpy(),
                     "ZINB": sec9_7_zinb_meanpred.params.to_numpy()}, index=K)
fig, ax = plt.subplots(figsize=(6, 3.5))
for c, st in zip(["PRM", "NBRM", "ZIP", "ZINB"], ["o-", "s--", "^-", "d:"]):
    ax.plot(K, comp["observed"] - comp[c], st, label=c, color="k" if c in ("PRM", "ZIP") else "0.5")
ax.axhline(0, color="k", lw=0.5)
ax.set_xlabel("Number of articles")
ax.set_ylabel("Observed - predicted")
ax.legend(frameon=False)
plt.show()

# %% [markdown]
# Vuong tests, computed as the book does: m_i = ln[Pr_1(y_i) / Pr_2(y_i)],
# V = √N · mean(m) / sd(m). `sp.vuong` gives the same statistic.

# %%
yv = art["art"].to_numpy()


def obs_prob(C):
    return np.array([C.pr(art.iloc[[i]], int(y))[0] for i, y in enumerate(yv)])


p_zinb, p_nb, p_zip = obs_prob(ZB), obs_prob(N), obs_prob(ZP)
vu = lambda m: float(np.sqrt(len(m)) * m.mean() / m.std(ddof=1))
sec9_7_vuong_zinb_nbrm = vu(np.log(p_zinb / p_nb))
sec9_7_vuong_zinb_zip = vu(np.log(p_zinb / p_zip))
print({"ZINB vs NBRM": sec9_7_vuong_zinb_nbrm, "ZINB vs ZIP": sec9_7_vuong_zinb_zip})
sp.vuong(zinb, nb)

# %%
PARITY_NOTES = {
    "sec9_4_nb_pr0_mentor": "estimates agree to 5e-8. sp.nbreg stores the covariance of the coefficients only "
                            "(and the standard error of ln alpha); the delta method here takes the "
                            "covariance between the coefficients and ln alpha as zero, which Stata's full "
                            "covariance matrix does not, so the standard errors of Pr(0) differ by up to 2%.",
    "sec9_7_zip": "the coefficient of phd in the inflation equation is 0.00127 (z = 0.01): StatsPAI and "
                  "Stata stop 2e-6 apart; every other estimate and standard error agrees to 1e-5 and the "
                  "log likelihoods agree.",
}

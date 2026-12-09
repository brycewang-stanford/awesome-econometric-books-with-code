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
# # Chapter 8 — Models for nominal outcomes
#
# Long and Freese (2014), `rm3ch8-nominal.do`, redone with StatsPAI. Stata
# reference run: [`stata/ch08.do`](stata/ch08.do).
#
# Party identification (strong Democrat, Democrat, independent, Republican,
# strong Republican) by age, income, race, sex and education: `sp.mlogit`.
# As after `ologit` (chapter 7), SPost's predictions and changes are
# computed from the StatsPAI estimates with delta-method standard errors
# (`lffit.Multinomial`, written when `sp.predictions` and
# `sp.avg_comparisons` refused `mlogit`; StatsPAI 1.48.0 runs them).
# Alternative-specific models: `sp.clogit` (Stata's `asclogit`) and
# `sp.mprobit` (`mprobit`, `asmprobit`).
#
# Not ported: `mlogtest, lrcombine` and the constrained `mlogit` (StatsPAI's
# `mlogit` takes no constraints), the IIA tests `mlogtest, hausman` and
# `smhsiao` (which the book advises against using), `slogit` and `rologit`
# (no StatsPAI estimator), and `estat mfx` after `asclogit` (marginal
# effects at the means or at given values; `sp.margins` after
# `sp.clogit(alt=)` gives average effects only).
#
# Original code for this chapter:
# [`rm3ch8-nominal.do`](original/rm3ch8-nominal.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import lf_data
from lffit import (Fit, Multinomial, Ordinal, by_outcome, cuts, eq_fit, lr, main_eq,
                   mchange_matrix, order, scalars, test_dict)

party = lf_data.load("partyid4")
party["party"] = party["party"].astype(int)
for k in (2, 3):
    party[f"educ{k}"] = (party["educ"] == k).astype(float)
X = ["age", "income", "black", "female", "educ2", "educ3"]
est = party.dropna(subset=X + ["party"]).copy()
LAB = ["StrDem", "Dem", "Indep", "Rep", "StrRep"]
print(est["party"].value_counts().sort_index().set_axis(LAB))

# %% [markdown]
# ## 8.2 The multinomial logit model
#
# `mlogit party age income i.black i.female i.educ, base(5)`: strong
# Republicans are the base outcome (`base_value=5`; `base=` would take the
# position of the base outcome among the sorted outcomes).

# %%
F = "party ~ " + " + ".join(X)
mnlm = sp.mlogit(F, data=est, base_value=5)
sec8_2_mlogit = eq_fit(mnlm, [1, 2, 3, 4], X + ["_cons"])
pd.DataFrame({LAB[k - 1]: mnlm.params[[f"[{k}]{t}" for t in X + ["_cons"]]].to_numpy() for k in (1, 2, 3, 4)},
             index=X + ["_cons"]).round(3)

# %% [markdown]
# ## 8.4 Hypothesis tests
#
# LR tests that a variable's coefficients are zero in every equation
# (`mlogtest, lr`), the joint test for age and income, Wald tests (`mlogtest,
# wald`), and the Wald tests that two outcomes can be combined (`mlogtest,
# combine`: every coefficient but the constant equal in the two equations,
# or zero when one outcome is the base).

# %%
groups = {"age": ["age"], "income": ["income"], "black": ["black"], "female": ["female"],
          "educ": ["educ2", "educ3"]}
for v, cols in groups.items():
    rest = [c for c in X if c not in cols]
    globals()[f"sec8_4_lr_{v}"] = lr(sp.lrtest(sp.mlogit("party ~ " + " + ".join(rest), data=est, base_value=5), mnlm))
sec8_4_lr_ageinc = lr(sp.lrtest(sp.mlogit("party ~ black + female + educ2 + educ3", data=est, base_value=5), mnlm))
for v, cols in groups.items():
    globals()[f"sec8_4_wald_{v}"] = test_dict(sp.test(mnlm, [f"[{k}]{c}" for c in cols for k in (1, 2, 3, 4)]))
for i in range(1, 5):
    for j in range(i + 1, 6):
        h = [f"[{i}]{c}" for c in X] if j == 5 else [f"[{i}]{c} = [{j}]{c}" for c in X]
        globals()[f"sec8_4_combine_{i}{j}"] = test_dict(sp.test(mnlm, h))
pd.DataFrame({v: {"LR": globals()[f"sec8_4_lr_{v}"].params["stat"],
                  "Wald": globals()[f"sec8_4_wald_{v}"].params["stat"]} for v in groups}).T.round(3)

# %%
pd.DataFrame([[f"{LAB[i - 1]} & {LAB[j - 1]}", *globals()[f"sec8_4_combine_{i}{j}"].params.to_numpy()]
              for i in range(1, 5) for j in range(i + 1, 6)], columns=["pair", "chi2", "df", "p"]).round(4)

# %% [markdown]
# ## 8.5 Predicted probabilities: mlogit and ologit

# %%
M = Multinomial(mnlm, X, outcomes=[1, 2, 3, 4, 5], base=5)
olm = sp.ologit(F, data=est)
sec8_5_ologit, sec8_5_ologit_cuts = main_eq(olm), cuts(olm)
O = Ordinal(olm, X)
pm, po = M.prob(est), O.prob(est)
for j, s in enumerate(["SD", "D", "I", "R", "SR"]):
    for name, p in (("mnlm", pm[:, j]), ("olm", po[:, j])):
        p = pd.Series(p)
        globals()[f"sec8_5_{name}{s}"] = scalars(mean=p.mean(), sd=p.std(), min=p.min(), max=p.max())
sec8_5_corr_indep = float(np.corrcoef(po[:, 2], pm[:, 2])[0, 1])
pd.DataFrame({"mlogit": pm.mean(0), "ologit": po.mean(0)}, index=LAB).round(3)

# %%
import matplotlib.pyplot as plt

fig, ax = plt.subplots(figsize=(4, 4))
ax.scatter(pm[:, 2], po[:, 2], s=6, facecolors="none", edgecolors="k")
ax.plot([0, .4], [0, .4], color="0.6")
ax.set_xlabel("mlogit: Pr(Independent)")
ax.set_ylabel("ologit: Pr(Independent)")
plt.show()

# %% [markdown]
# ## 8.6 Marginal effects and predictions
#
# `mchange, amount(sd)`: average changes over the sample for a standard
# deviation increase in age and income and for the factor contrasts; a row
# of estimates and a row of standard errors per change.

# %%
def ch(f0, f1):
    return M.delta(M.change(f0, f1))


E = [{"educ2": 0, "educ3": 0}, {"educ2": 1, "educ3": 0}, {"educ2": 0, "educ3": 1}]
changes = [ch(est, est.assign(age=est["age"] + est["age"].std())),
           ch(est, est.assign(income=est["income"].astype(float) + est["income"].std())),
           ch(est.assign(black=0), est.assign(black=1)), ch(est.assign(female=0), est.assign(female=1))]
changes += [ch(est.assign(**E[i]), est.assign(**E[j])) for i, j in [(0, 1), (0, 2), (1, 2)]]
sec8_6_mchange_sd = mchange_matrix(changes)
pd.DataFrame([c[0] for c in changes], columns=LAB,
             index=["age +SD", "income +SD", "black", "female", "hs vs not", "college vs not", "college vs hs"]).round(3)

# %% [markdown]
# Predictions for white and black women and men, the other variables at
# their means; the effect of race for women and for men; and the second
# difference — whether the effect of race differs by sex — for each outcome.

# %%
MEANS = est[X].mean()
rows = lambda specs, means=MEANS: pd.DataFrame([{**means.to_dict(), **s} for s in specs])
RS = rows([{"black": 0, "female": 1}, {"black": 1, "female": 1}, {"black": 0, "female": 0}, {"black": 1, "female": 0}])
e, s = M.delta(lambda t: M.prob(RS, t).ravel())
sec8_6_race_sex = by_outcome(e.reshape(4, 5), s.reshape(4, 5))
sec8_6_black_women = mchange_matrix([ch(RS.iloc[[0]], RS.iloc[[1]])])
sec8_6_black_men = mchange_matrix([ch(RS.iloc[[2]], RS.iloc[[3]])])
d2, d2se = M.delta(lambda t: (M.prob(RS.iloc[[1]], t) - M.prob(RS.iloc[[0]], t)
                              - M.prob(RS.iloc[[3]], t) + M.prob(RS.iloc[[2]], t))[0])
for j in range(5):
    globals()[f"sec8_6_second_diff{j + 1}"] = Fit(pd.Series({"est": d2[j]}), pd.Series({"est": d2se[j]}))
pd.DataFrame({"white women": e.reshape(4, 5)[0], "black women": e.reshape(4, 5)[1],
              "white men": e.reshape(4, 5)[2], "black men": e.reshape(4, 5)[3],
              "second difference": d2, "se": d2se}, index=LAB).round(3)

# %% [markdown]
# Local means (`margins, over(female black) atmeans`): each group at its
# own means.

# %%
loc = [rows([{}], est.loc[(est["female"] == f) & (est["black"] == b), X].mean())
       for f in (0, 1) for b in (0, 1)]
L = pd.concat(loc, ignore_index=True)
e, s = M.delta(lambda t: M.prob(L, t).ravel())
sec8_6_local_means = by_outcome(e.reshape(4, 5), s.reshape(4, 5))

# %% [markdown]
# Predictions over income (mlogit) and over age (ologit), the others at
# their means: the numbers behind the book's plots.

# %%
INC = list(range(0, 101, 10))
RI = rows([{"income": i} for i in INC])
e, s = M.delta(lambda t: M.prob(RI, t).ravel())
sec8_6_mgen_income = by_outcome(e.reshape(len(INC), 5), s.reshape(len(INC), 5))
AGE = list(range(20, 86, 5))
RA = rows([{"age": a} for a in AGE])
eo, so = O.delta(lambda t: O.prob(RA, t).ravel())
sec8_6_ologit_age = by_outcome(eo.reshape(len(AGE), 5), so.reshape(len(AGE), 5))

fig, axes = plt.subplots(1, 2, figsize=(10, 3.5))
for j, c in enumerate(LAB):
    axes[0].plot(INC, e.reshape(len(INC), 5)[:, j], label=c)
    axes[1].plot(AGE, eo.reshape(len(AGE), 5)[:, j], label=c)
axes[0].set_xlabel("Income (mlogit)")
axes[1].set_xlabel("Age (ologit)")
axes[0].set_ylabel("Pr(party)")
axes[0].legend(frameon=False, fontsize=8)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## 8.9 Alternative-specific conditional logit
#
# Travel mode (train, bus, car) by travel time, an alternative-specific
# variable, in long form: Stata's `asclogit` is a conditional logit with
# alternative-specific constants (train is the base), and case-specific
# variables enter interacted with the alternative indicators.

# %%
trav = lf_data.load("travel4")
for alt in ("bus", "car"):
    for v in ("hinc", "psize"):
        trav[f"{alt}_{v}"] = trav[alt] * trav[v]
acl = sp.clogit("choice ~ time + bus + car", data=trav, group="id")
sec8_9_asclogit = order(acl, ["time", "bus", "car"])
TC = ["time", "bus_hinc", "bus_psize", "bus", "car_hinc", "car_psize", "car"]
acl_cv = sp.clogit("choice ~ " + " + ".join(TC), data=trav, group="id")
sec8_9_asclogit_cv = order(acl_cv, TC)
pd.DataFrame({"b": acl_cv.params[TC], "se": acl_cv.std_errors[TC], "odds ratio": np.exp(acl_cv.params[TC])}).round(4)

# %% [markdown]
# The multinomial logit is the conditional logit with only case-specific
# variables: `mlogit ..., base(1)` and `asclogit` on the party data expanded
# to one row per person and party give the same estimates.

# %%
sec8_9_mlogit_base1 = eq_fit(sp.mlogit(F, data=est, base=0), [2, 3, 4, 5], X + ["_cons"])
long = est.merge(pd.DataFrame({"partyalt": [1, 2, 3, 4, 5]}), how="cross")
long["choice"] = (long["party"] == long["partyalt"]).astype(float)
terms = []
for k in (2, 3, 4, 5):
    long[f"a{k}"] = (long["partyalt"] == k).astype(float)
    for c in X:
        long[f"a{k}_{c}"] = long[f"a{k}"] * long[c]
    terms += [f"a{k}_{c}" for c in X] + [f"a{k}"]
acl_party = sp.clogit("choice ~ " + " + ".join(terms), data=long, group="caseid")
sec8_9_asclogit_party = order(acl_party, terms)
pd.DataFrame({"mlogit": sec8_9_mlogit_base1.params.to_numpy(), "clogit": sec8_9_asclogit_party.params[terms].to_numpy()},
             index=terms).head(7).round(4)

# %% [markdown]
# ## 8.10 Multinomial probit
#
# `sp.mprobit` fits the multinomial probit on data in long form. With
# independent, homoskedastic errors it is Stata's `mprobit` (case-specific
# variables only). With two outcomes it is the binary probit (StatsPAI
# 1.48.0 fits two alternatives). Stata's `mprobit` normalizes the variance
# of each outcome's error to 1, so the variance of their difference is 2 and
# its coefficients are √2 times the probit's; `probitparam` normalizes the
# difference to variance 1 and reproduces the probit (`sp.probit`).

# %%
lfp = lf_data.load("binlfp4")
XB = ["k5", "k618", "age", "wc", "hc", "lwg", "inc"]
pb = sp.probit("lfp ~ " + " + ".join(XB), data=lfp)
sec8_10_probit = order(pb, XB)
TB = XB + ["Intercept"]
sec8_10_mprobit_bin_pp = Fit(pb.params[TB].set_axis([f"m{j}" for j in range(1, 9)]),
                             pb.std_errors[TB].set_axis([f"m{j}" for j in range(1, 9)]))
lfp["caseid"] = np.arange(len(lfp))
lb = lfp[["caseid", "lfp"] + XB].merge(pd.DataFrame({"alt": [0, 1]}), how="cross")
lb["choice"] = (lb["lfp"] == lb["alt"]).astype(float)
mpb = sp.mprobit(lb, y="choice", case_vars=XB, chid="caseid", alt="alt", base=0,
                 correlation="independent", stddev="homoskedastic")
NB = [f"1:{c}" for c in XB + ["_cons"]]
sec8_10_mprobit_bin = Fit(mpb.params[NB].set_axis([f"m{j}" for j in range(1, 9)]),
                          mpb.std_errors[NB].set_axis([f"m{j}" for j in range(1, 9)]))
pd.DataFrame({"probit": pb.params[TB].to_numpy(), "mprobit": sec8_10_mprobit_bin.params.to_numpy(),
              "mprobit / probit": sec8_10_mprobit_bin.params.to_numpy() / pb.params[TB].to_numpy()},
             index=TB).round(4)

# %%
lp = est[["caseid", "party"] + X].merge(pd.DataFrame({"alt": [1, 2, 3, 4, 5]}), how="cross")
lp["choice"] = (lp["party"] == lp["alt"]).astype(float)
mpp = sp.mprobit(lp, y="choice", case_vars=X, chid="caseid", alt="alt", base=1,
                 correlation="independent", stddev="homoskedastic")
NP = [f"{k}:{c}" for k in (2, 3, 4, 5) for c in X + ["_cons"]]
sec8_10_mprobit_party = Fit(mpp.params[NP].set_axis([f"m{j}" for j in range(1, len(NP) + 1)]),
                            mpp.std_errors[NP].set_axis([f"m{j}" for j in range(1, len(NP) + 1)]))
sec8_10_mprobit_party_ll = float(mpp.model_info["log_likelihood"])
sec8_10_mprobit_party_ll

# %% [markdown]
# The alternative-specific multinomial probit (`asmprobit`) with independent
# homoskedastic errors for the travel data. Stata maximizes a simulated
# likelihood (Hammersley points); `sp.mprobit` integrates by quadrature.

# %%
amp = sp.mprobit(trav.astype({"mode": int}), y="choice", x=["time"], case_vars=["hinc", "psize"], chid="id",
                 alt="mode", base=1, correlation="independent", stddev="homoskedastic")
TA = ["time", "2:hinc", "2:psize", "2:_cons", "3:hinc", "3:psize", "3:_cons"]
sec8_10_asmprobit_ind = Fit(amp.params[TA].set_axis([f"m{j}" for j in range(1, 8)]),
                            amp.std_errors[TA].set_axis([f"m{j}" for j in range(1, 8)]))
sec8_10_asmprobit_ind_ll = float(amp.model_info["log_likelihood"])
pd.DataFrame({"b": amp.params[TA], "se": amp.std_errors[TA]}).round(4)

# %% [markdown]
# Without `correlation()` and `stddev()`: `asmprobit`'s default unstructured
# correlation and heteroskedastic standard deviations, differenced with the
# base alternative (train) and scaled by bus. The covariance is estimated as
# its Cholesky factor, `/lnl2_2` and `/l2_1`, as in Stata.

# %%
ampu = sp.mprobit(trav.astype({"mode": int}), y="choice", x=["time"], case_vars=["hinc", "psize"], chid="id",
                  alt="mode", base=1, scale=2)
TU = TA + ["lnl2_2", "l2_1"]
sec8_10_asmprobit = Fit(ampu.params[TU].set_axis([f"m{j}" for j in range(1, 10)]),
                        ampu.std_errors[TU].set_axis([f"m{j}" for j in range(1, 10)]))
sec8_10_asmprobit_ll = float(ampu.model_info["log_likelihood"])
print(ampu.model_info["covariance"])
pd.DataFrame({"b": ampu.params[TU], "se": ampu.std_errors[TU]}).round(4)

# %% [markdown]
# A check: with three alternatives each probability is a bivariate normal
# probability of the differenced errors, which SciPy computes directly.
# The exact log likelihood is −79.90538 at StatsPAI's estimates and
# −79.90540 at Stata's (`stata_asmprobit`, from the reference run), so
# StatsPAI's quadrature reaches the maximum and Stata's simulated
# likelihood (−79.9023) stops nearby.

# %%
from scipy.stats import multivariate_normal

tw = trav.astype({"mode": int}).sort_values(["id", "mode"])
nc = tw["id"].nunique()
Tt, ch3 = tw["time"].to_numpy().reshape(nc, 3), tw["choice"].to_numpy().reshape(nc, 3).argmax(1)
Hc, Pc = tw["hinc"].to_numpy().reshape(nc, 3)[:, 0], tw["psize"].to_numpy().reshape(nc, 3)[:, 0]
DIFF = {0: np.array([[1., 0], [0, 1]]), 1: np.array([[-1., 0], [-1, 1]]), 2: np.array([[0, -1.], [1, -1]])}


def asmprobit_exact_ll(th):
    b, h2, p2, c2, h3, p3, c3, lnl22, l21 = th
    V = np.column_stack([b * Tt[:, 0], b * Tt[:, 1] + h2 * Hc + p2 * Pc + c2, b * Tt[:, 2] + h3 * Hc + p3 * Pc + c3])
    L = np.array([[np.sqrt(2), 0], [l21, np.exp(lnl22)]])
    total = 0.0
    for j in range(3):
        rows = ch3 == j
        up = np.column_stack([V[rows, j] - V[rows, k] for k in range(3) if k != j])
        cov = DIFF[j] @ L @ L.T @ DIFF[j].T
        total += sum(np.log(multivariate_normal(mean=[0, 0], cov=cov).cdf(u)) for u in up)
    return float(total)


# Stata's estimates, read from the reference run (stata/ch08.do), not typed in
ref = pd.read_csv("parity/stata_results/ch08.csv", skipinitialspace=True)
stata_asmprobit = ref.loc[ref["id"] == "sec8_10_asmprobit", "b"].astype(float).to_numpy()
{"StatsPAI": asmprobit_exact_ll(ampu.params[TU].to_numpy()), "Stata": asmprobit_exact_ll(stata_asmprobit)}

# %% [markdown]
# A check of the five-alternative fit: with independent errors each
# probability is a one-dimensional integral, Pr(j) = ∫ φ(z) Π_{k≠j}
# Φ(z + v_j − v_k) dz. Evaluated with 80-point Gauss–Hermite quadrature at
# StatsPAI's estimates it gives −1962.0988, the log likelihood that
# `sp.mprobit` (quadrature in StatsPAI 1.48.0) and Stata report.

# %%
from scipy import stats as st

xq, wq = np.polynomial.hermite_e.hermegauss(80)
wq = wq / np.sqrt(2 * np.pi)
Zp = np.column_stack([est[X].to_numpy(float), np.ones(len(est))])
yp = est["party"].to_numpy() - 1


def mnp_exact_ll(b):
    U = Zp @ np.column_stack([np.zeros(len(X) + 1), np.asarray(b).reshape(4, len(X) + 1).T])
    uj = U[np.arange(len(yp)), yp]
    pr = sum(w * np.prod([np.where(k != yp, st.norm.cdf(z + uj - U[:, k]), 1.0) for k in range(5)], axis=0)
             for z, w in zip(xq, wq))
    return float(np.log(pr).sum())


mnp_exact_ll(mpp.params[NP].to_numpy())

# %%
PARITY_NOTES = {
    "sec8_10_asmprobit_ind": "Stata's asmprobit maximizes a simulated likelihood (Hammersley points); "
                             "sp.mprobit integrates by quadrature (32 points). Log likelihoods -94.0427 "
                             "(Stata) and -94.0405 (StatsPAI 1.48.0); estimates differ by up to 1.8e-4.",
    "sec8_10_asmprobit_ind_ll": "see sec8_10_asmprobit_ind.",
    "sec8_10_asmprobit": "Stata's asmprobit maximizes a simulated likelihood (Hammersley points, ll -79.9023); "
                         "sp.mprobit integrates by quadrature (ll -79.9054). The exact likelihood is -79.90538 at "
                         "StatsPAI's estimates and -79.90540 at Stata's (asmprobit_exact_ll): StatsPAI is at the "
                         "maximum. The covariance parameter l2_1 differs most (-1.454 against -1.466).",
    "sec8_10_asmprobit_ll": "see sec8_10_asmprobit.",
}

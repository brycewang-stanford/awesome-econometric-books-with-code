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
# # Chapter 7 — Models for ordinal outcomes
#
# Long and Freese (2014), `rm3ch7-ordinal.do`, redone with StatsPAI. Stata
# reference run: [`stata/ch07.do`](stata/ch07.do).
#
# The models are fitted with `sp.ologit`, `sp.oprobit` and `sp.gologit`.
# StatsPAI's `margins_at` cannot rebuild an ordered model whose formula has
# `I()` or `C()` terms, and `sp.predictions` / `sp.avg_comparisons` are not
# available after ordered models, so SPost's predictions (`mtable`, `mgen`)
# and changes (`mchange`) are computed by `lffit.Ordinal` from the StatsPAI
# estimates: Pr(y = j | x) from the fitted coefficients and cut points, with
# delta-method standard errors from the fit's covariance matrix (what
# `margins` does). Factor variables are numeric indicators; `agesq` is
# rebuilt from `age` whenever age changes (`c.age##c.age`).
#
# Original code for this chapter:
# [`rm3ch7-ordinal.do`](original/rm3ch7-ordinal.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import lf_data
from lffit import (Fit, Ordinal, by_outcome, cuts, lr, main_eq, mchange_matrix, order,
                   scalars, test_dict, tst)

OUT = ["lower", "working", "middle", "upper"]

# %% [markdown]
# ## 7.2 A binary outcome as an ordinal one
#
# The book fits `ologit` to the binary labor-force outcome to show that it
# reproduces the logit: same slopes, one cut point equal to minus the
# logit's intercept. `sp.ologit` refuses an outcome with two categories
# (`Ordered model requires J >= 3 categories`), so only the logit is fitted
# here; the Stata run exports the `ologit` estimates (`sec7_2_ologit`,
# `sec7_2_ologit_cut`), which equal the logit's to every printed digit.

# %%
lfp = lf_data.load("binlfp4")
lfp["a2"] = (lfp["agecat"] == 2).astype(float)
lfp["a3"] = (lfp["agecat"] == 3).astype(float)
XB = ["k5", "k618", "a2", "a3", "wc", "hc", "lwg", "inc"]
sec7_2_logit = order(sp.logit("lfp ~ " + " + ".join(XB), data=lfp), XB)
try:
    sp.ologit("lfp ~ " + " + ".join(XB), data=lfp)
except ValueError as err:
    print("sp.ologit:", err)
logit_as_ologit = pd.DataFrame({"b": sec7_2_logit.params})
logit_as_ologit.loc["/cut1 = -Intercept"] = -sec7_2_logit.params["Intercept"]
logit_as_ologit.round(3)

# %% [markdown]
# ## 7.3 Ordered logit and ordered probit
#
# Subjective class identification (lower, working, middle, upper) in the
# GSS: `ologit class i.female i.white i.year i.educ c.age##c.age income`.

# %%
gss = lf_data.load("gssclass4")
for v in ("year", "educ"):
    for k in (2, 3):
        gss[f"{v}{k}"] = (gss[v] == k).astype(float)
gss["agesq"] = gss["age"] ** 2


def prep(f):
    f["agesq"] = f["age"] ** 2
    return f


X = ["female", "white", "year2", "year3", "educ2", "educ3", "age", "agesq", "income"]
FO = "class ~ " + " + ".join(X)
olm = sp.ologit(FO, data=gss)
opm = sp.oprobit(FO, data=gss)
sec7_3_ologit, sec7_3_ologit_cuts = main_eq(olm), cuts(olm)
sec7_3_oprobit, sec7_3_oprobit_cuts = main_eq(opm), cuts(opm)
print(gss["class"].value_counts().sort_index())
pd.DataFrame({"ologit": olm.params, "oprobit": opm.params, "ratio": olm.params / opm.params}).round(3)

# %% [markdown]
# Perfect prediction: an indicator that is 1 only for college graduates in
# the upper class. There is no finite maximum likelihood estimate of its
# coefficient: Stata stops at 35.5 with a standard error of 731,118, and
# the other estimates are those of the model with these observations set
# aside.

# %%
gss["college"] = ((gss["educ"] == 3) & (gss["class"] == 4)).astype(float)
XC = ["female", "white", "year2", "year3", "college", "age", "agesq", "income"]
colm = sp.ologit("class ~ " + " + ".join(XC), data=gss)
sec7_3_college = main_eq(colm)
print(pd.crosstab(gss["class"], gss["college"]))
sec7_3_college.params.round(3)

# %% [markdown]
# ## 7.4 Hypothesis tests

# %%
sec7_4_white = test_dict(sp.test(olm, "white"))
sec7_4_lr_white = lr(sp.lrtest(sp.ologit(FO.replace("white + ", ""), data=gss), olm))
sec7_4_demog = test_dict(sp.test(olm, "white female age agesq"))
sec7_4_lr_demog = lr(sp.lrtest(sp.ologit("class ~ year2 + year3 + educ2 + educ3 + income", data=gss), olm))
sec7_4_educ = test_dict(sp.test(olm, "educ2 educ3"))
pd.DataFrame({k: v.params for k, v in {"Wald white": sec7_4_white, "LR white": sec7_4_lr_white,
                                         "Wald demographics": sec7_4_demog, "LR demographics": sec7_4_lr_demog,
                                         "Wald educ": sec7_4_educ}.items()}).T

# %% [markdown]
# ## 7.5 Measures of fit
#
# SPost's `fitstat` after `ologit`, from the StatsPAI fit: the count R²
# predicts the most probable category; `Vystar` is var(xb) + π²/3.


# %%
def fitstat_ordinal(model, o, frame, y):
    ll, ll0 = model.model_info["log_likelihood"], model.model_info["log_likelihood_0"]
    n, k = len(frame), len(model.params)
    xb = o.X(frame) @ o.theta[:len(o.cols)]
    vxb = np.var(xb, ddof=1)
    pred = o.prob(frame).argmax(axis=1) + 1
    correct = np.mean(pred == y)
    nmax = pd.Series(y).value_counts().max()
    r2_ml = 1 - np.exp(2 * (ll0 - ll) / n)
    return scalars(ll=ll, ll_0=ll0, lrx2=2 * (ll - ll0), r2_mf=1 - ll / ll0, r2_mfadj=1 - (ll - k) / ll0,
                   r2_ml=r2_ml, r2_cu=r2_ml / (1 - np.exp(2 * ll0 / n)), r2_mz=vxb / (vxb + np.pi ** 2 / 3),
                   r2_ct=correct, r2_ctadj=(correct * n - nmax) / (n - nmax), aic=-2 * ll + 2 * k,
                   bic=-2 * ll + k * np.log(n), Vystar=vxb + np.pi ** 2 / 3)


XL = [c for c in X if c != "agesq"]
linm = sp.ologit("class ~ " + " + ".join(XL), data=gss)
O = Ordinal(olm, X, prep=prep)
sec7_5_fit_linage = fitstat_ordinal(linm, Ordinal(linm, XL), gss, gss["class"].to_numpy())
sec7_5_fit_quadage = fitstat_ordinal(olm, O, gss, gss["class"].to_numpy())
fits = pd.DataFrame({"linear age": sec7_5_fit_linage.params, "quadratic age": sec7_5_fit_quadage.params})
fits["difference"] = fits["quadratic age"] - fits["linear age"]
fits.round(4)

# %% [markdown]
# ## 7.6 The parallel regression assumption
#
# The cut points as intercepts (`lincom`), and the Brant test (StatsPAI
# runs it with the fit: `result.brant_test`), variable by variable and
# overall.

# %%
cut = {c: olm.params[f"/cut{c}"] for c in (1, 2, 3)}
V = olm.vcov().loc[["/cut1", "/cut2", "/cut3"], ["/cut1", "/cut2", "/cut3"]].to_numpy()
sec7_6_intercept = Fit(pd.Series({"est": -cut[1]}), pd.Series({"est": np.sqrt(V[0, 0])}))
sec7_6_cut2 = Fit(pd.Series({"est": cut[2] - cut[1]}), pd.Series({"est": np.sqrt(V[1, 1] + V[0, 0] - 2 * V[0, 1])}))
sec7_6_cut3 = Fit(pd.Series({"est": cut[3] - cut[1]}), pd.Series({"est": np.sqrt(V[2, 2] + V[0, 0] - 2 * V[0, 2])}))
brant = olm.brant_test
sec7_6_brant = Fit(pd.Series({f"m{j}": brant[v]["chi2"] for j, v in enumerate(X, 1)}),
                   pd.Series(0.0, index=[f"m{j}" for j in range(1, len(X) + 1)]))
sec7_6_brant_all = brant["_omnibus"]["chi2"]
pd.DataFrame(brant).T

# %% [markdown]
# These are not Brant's statistics. StatsPAI 1.47 sums, for each variable,
# the squared deviations of the three binary-logit slopes from their
# unweighted mean, each divided by its own variance, ignoring that the
# three binary logits are fitted to the same observations (their estimates
# are correlated), and adds these up for the omnibus test. Brant (1990)
# tests the equality of the slopes with the full covariance of the stacked
# binary-logit estimates; computed from three `sp.logit` fits it
# reproduces Stata's `brant` exactly (243.39 overall, 125.59 for income).

# %%
Z = np.column_stack([np.ones(len(gss)), gss[X].to_numpy(float)])
bin_b, bin_p = [], []
for j in (1, 2, 3):
    fit_j = sp.logit("above ~ " + " + ".join(X), data=gss.assign(above=(gss["class"] > j).astype(float)))
    bj = fit_j.params[["Intercept"] + X].to_numpy()
    bin_b.append(bj)
    bin_p.append(1 / (1 + np.exp(-Z @ bj)))
k, J = len(X), 3
inv = [np.linalg.inv(Z.T @ (Z * (p * (1 - p))[:, None])) for p in bin_p]
Vb = np.block([[inv[a] @ (Z.T @ (Z * (bin_p[max(a, c)] * (1 - bin_p[min(a, c)]))[:, None])) @ inv[c]
                for c in range(J)] for a in range(J)])
slopes = [a * (k + 1) + 1 + i for a in range(J) for i in range(k)]
bs, Vs = np.concatenate(bin_b)[slopes], Vb[np.ix_(slopes, slopes)]
D = np.hstack([np.vstack([np.eye(k)] * (J - 1)), -np.kron(np.eye(J - 1), np.eye(k))])
d, VD = D @ bs, D @ Vs @ D.T
brant_by_hand = {"All": float(d @ np.linalg.solve(VD, d))}
for i, v in enumerate(X):
    r = [a * k + i for a in range(J - 1)]
    brant_by_hand[v] = float(d[r] @ np.linalg.solve(VD[np.ix_(r, r)], d[r]))
pd.DataFrame({"Brant (by hand)": brant_by_hand,
              "StatsPAI brant_test": {**{v: brant[v]["chi2"] for v in X}, "All": brant["_omnibus"]["chi2"]}}).round(2)

# %% [markdown]
# ## 7.7 Standardized coefficients and odds ratios (`listcoef`)

# %%
b = olm.params[X]
sdx = gss[X].std()
xb = O.X(gss) @ O.theta[:len(X)]
sdy = np.sqrt(np.var(xb, ddof=1) + np.pi ** 2 / 3)
mk = lambda v: Fit(pd.Series(v.to_numpy(), index=[f"m{j}" for j in range(1, len(v) + 1)]),
                   pd.Series(0.0, index=[f"m{j}" for j in range(1, len(v) + 1)]))
sec7_7_bstdx, sec7_7_bstdy, sec7_7_bstdxy = mk(b * sdx), mk(b / sdy), mk(b * sdx / sdy)
sec7_7_or, sec7_7_or_sdx = mk(np.exp(b)), mk(np.exp(b * sdx))
pd.DataFrame({"b": b, "bStdX": b * sdx, "bStdY": b / sdy, "bStdXY": b * sdx / sdy, "e^b": np.exp(b),
              "e^bStdX": np.exp(b * sdx), "SDofX": sdx}).round(3)

# %% [markdown]
# ## 7.8 Predicted probabilities

# %%
P = pd.DataFrame(O.prob(gss), columns=OUT)
for j, name in enumerate(["prlower", "prworking", "prmiddle", "prupper"]):
    p = P.iloc[:, j]
    globals()[f"sec7_8_{name}"] = scalars(mean=p.mean(), sd=p.std(), min=p.min(), max=p.max())
P.describe().round(3)

# %%
import matplotlib.pyplot as plt

fig, ax = plt.subplots(figsize=(7, 3))
for j, c in enumerate(OUT):
    ax.scatter(P[c], np.full(len(P), j) + np.random.default_rng(1).uniform(-.25, .25, len(P)), s=1, color="k")
ax.set_yticks(range(4), OUT)
ax.set_xlabel("Predicted probability")
plt.show()

# %% [markdown]
# ## 7.9 Marginal effects (`mchange`)
#
# Average changes over the sample, uncentered (from the observed value to
# the observed value plus the amount); `Marginal` is the average
# derivative. Each change gives a row of estimates and a row of standard
# errors, one column per outcome.

# %%
est = gss.astype({"income": "float64", "age": "float64"})


def shift(var, amount=None, to=None):
    f = est.copy()
    f[var] = f[var] + amount if to is None else to
    return f


def ch(f0, f1):
    return O.delta(O.change(f0, f1))


def contrast(spec0, spec1):
    return ch(est.assign(**spec0), est.assign(**spec1))


sd_inc, sd_age = est["income"].std(), est["age"].std()
# the average marginal effect: sp.margins works after this ologit (numeric
# columns only), one outcome at a time
mg_inc = [sp.margins(olm, gss, variables=["income"], category=c).iloc[0] for c in (1, 2, 3, 4)]
marg_inc = (np.array([r["dy/dx"] for r in mg_inc]), np.array([r["se"] for r in mg_inc]))
sec7_9_income_marg = mchange_matrix([marg_inc])
sec7_9_income = mchange_matrix([ch(est, shift("income", 1)), ch(est, shift("income", sd_inc)), marg_inc])
sec7_9_income_d25 = mchange_matrix([ch(est, shift("income", 25))])
sec7_9_income_range = mchange_matrix([ch(shift("income", to=est["income"].min()), shift("income", to=est["income"].max()))])
q5, q95 = np.percentile(est["income"], [5, 95], method="weibull")
sec7_9_income_trim = mchange_matrix([ch(shift("income", to=q5), shift("income", to=q95))])
Y = [{"year2": 0, "year3": 0}, {"year2": 1, "year3": 0}, {"year2": 0, "year3": 1}]
E = [{"educ2": 0, "educ3": 0}, {"educ2": 1, "educ3": 0}, {"educ2": 0, "educ3": 1}]
pairs = [(0, 1), (0, 2), (1, 2)]
female = contrast({"female": 0}, {"female": 1})
white = contrast({"white": 0}, {"white": 1})
year = [contrast(Y[i], Y[j]) for i, j in pairs]
educ = [contrast(E[i], E[j]) for i, j in pairs]
sec7_9_all_sd = mchange_matrix([female, white, *year, *educ, ch(est, shift("age", sd_age)),
                                ch(est, shift("income", sd_inc))])
sec7_9_female_white = mchange_matrix([female, white])
sec7_9_educ_year = mchange_matrix([*educ, *year])
labels = ["female vs male", "white vs nonwhite", "1996 vs 1980", "2012 vs 1980", "2012 vs 1996",
          "hs only vs not hs grad", "college vs not hs grad", "college vs hs only", "age +SD", "income +SD"]
pd.DataFrame([r[0] for r in [female, white, *year, *educ, ch(est, shift("age", sd_age)),
                             ch(est, shift("income", sd_inc))]], index=labels, columns=OUT).round(3)

# %% [markdown]
# ## 7.10 Ideal types
#
# A young, nonwhite, poorly educated woman with a low income in 2012, and an
# older, white, college-educated man with a high income; the difference in
# each outcome's probability, with its delta-method standard error (`mtable,
# post` and `mlincom 1 - 2`).

# %%
I1 = dict(female=0, white=0, year2=0, year3=1, educ2=0, educ3=0, age=25, income=30)
I2 = dict(female=1, white=1, year2=0, year3=1, educ2=0, educ3=1, age=60, income=150)
rows = prep(pd.DataFrame([I1, I2]))
e, s = O.delta(lambda t: O.prob(rows, t).ravel())
e, s = e.reshape(2, 4), s.reshape(2, 4)
sec7_10_ideal1 = by_outcome(e[:1], s[:1])
sec7_10_ideal12 = by_outcome(e, s)
de, dse = O.delta(lambda t: O.prob(rows.iloc[[0]], t)[0] - O.prob(rows.iloc[[1]], t)[0])
for j in range(4):
    globals()[f"sec7_10_diff{j + 1}"] = Fit(pd.Series({"est": de[j]}), pd.Series({"est": dse[j]}))
pd.DataFrame({"ideal 1": e[0], "ideal 2": e[1], "difference": de, "se": dse}, index=OUT).round(3)

# %% [markdown]
# ## 7.11 Tables of predictions
#
# By survey year, the other variables at their means (age at its mean and
# its square the square of the mean, as `margins` holds `c.age##c.age`); by
# year and race (Stata lists the combinations with `white`, entered first in
# the model, varying slowest); and at the means within each year-by-race
# group (`over(year white)`, local means).

# %%
MEANS = gss[X].mean()


def at_rows(specs, means=MEANS):
    return prep(pd.DataFrame([{**means.to_dict(), **s} for s in specs]))


def table(specs, **kw):
    r = at_rows(specs, **kw)
    e, s = O.delta(lambda t: O.prob(r, t).ravel())
    return e.reshape(len(r), -1), s.reshape(len(r), -1)


ty = table(Y)
sec7_11_year = by_outcome(*ty)
sec7_11_year_white = by_outcome(*table([{"white": w, **y} for w in (0, 1) for y in Y]))
groups = [(yr, w) for yr in (1, 2, 3) for w in (0, 1)]
loc = [table([{}], means=gss.loc[(gss["year"] == yr) & (gss["white"] == w), X].mean()) for yr, w in groups]
sec7_11_over_year_white = by_outcome(np.vstack([l[0] for l in loc]), np.vstack([l[1] for l in loc]))
pd.DataFrame(ty[0], index=[1980, 1996, 2012], columns=OUT).round(3)

# %% [markdown]
# ## 7.12 Plots of predictions
#
# Predicted probabilities over income (`mgen, at(income=(0(25)250))
# atmeans`), and the marginal effect of income at the means and at an
# income of 250.

# %%
INC = list(range(0, 251, 25))
ti = table([{"income": i} for i in INC])
sec7_12_income = by_outcome(*ti)
mrow = at_rows([{}])
sec7_12_marg_atmeans = mchange_matrix([O.delta(O.marginal(mrow, "income"))])
sec7_12_marg_250 = mchange_matrix([O.delta(O.marginal(at_rows([{"income": 250}]), "income"))])

fig, axes = plt.subplots(1, 2, figsize=(10, 3.5))
for j, c in enumerate(OUT):
    axes[0].plot(INC, ti[0][:, j], label=c)
axes[0].set_xlabel("Household income (1000s of 2012 dollars)")
axes[0].set_ylabel("Pr(class)")
axes[0].legend(frameon=False, fontsize=8)
axes[1].stackplot(INC, ti[0].T.cumsum(axis=0) - np.vstack([np.zeros(len(INC)), ti[0].T.cumsum(axis=0)[:-1]]),
                  labels=OUT, colors=["0.85", "0.65", "0.45", "0.25"])
axes[1].set_xlabel("Household income (1000s of 2012 dollars)")
axes[1].set_ylabel("Cumulative probability")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## 7.13 Party identification: the effect of income at different incomes
#
# `ologit partystrong age income i.black i.female i.educ`; predictions over
# income and the change for a standard deviation increase from incomes of
# 0, 68 and 200, the others at their means.

# %%
party = lf_data.load("partyid4")
for k in (2, 3):
    party[f"educ{k}"] = (party["educ"] == k).astype(float)
XP = ["age", "income", "black", "female", "educ2", "educ3"]
pm = sp.ologit("partystrong ~ " + " + ".join(XP), data=party)
sec7_13_party, sec7_13_party_cuts = main_eq(pm), cuts(pm)
OP = Ordinal(pm, XP)
pest = party.dropna(subset=XP + ["partystrong"])
PMEANS = pest[XP].mean()
prow = lambda **kw: pd.DataFrame([{**PMEANS.to_dict(), **kw}])
r = pd.concat([prow(income=i) for i in range(0, 201, 20)])
e, s = OP.delta(lambda t: OP.prob(r, t).ravel())
sec7_13_party_income = by_outcome(e.reshape(len(r), -1), s.reshape(len(r), -1))
sd_pinc = pest["income"].std()
for i in (0, 68, 200):
    est0, _ = OP.delta(OP.change(prow(income=i), prow(income=i + sd_pinc)))
    s_ = pd.Series(est0, index=[f"r1c{j}" for j in range(1, 4)])
    globals()[f"sec7_13_sd_at{i}"] = Fit(s_, pd.Series(0.0, index=s_.index))
pd.DataFrame({i: globals()[f"sec7_13_sd_at{i}"].params.to_numpy() for i in (0, 68, 200)},
             index=["weak", "moderate", "strong"]).T.round(3)

# %% [markdown]
# ## 7.14 The generalized ordered logit
#
# `gologit2 class female white year1996 year2012 educ_hs educ_col age agesq
# income`: a separate coefficient vector for each cumulative split
# (`sp.gologit`, no parallel-lines constraint). With `agesq` entered as its
# own variable, `atmeans` would put it at the mean of the squares; the book
# sets it to the square of mean age (2039).

# %%
g = gss.rename(columns={"year2": "year1996", "year3": "year2012", "educ2": "educ_hs", "educ3": "educ_col"})
XG = ["female", "white", "year1996", "year2012", "educ_hs", "educ_col", "age", "agesq", "income"]
golm = sp.gologit(g, y="class", x=XG)
sec7_14_gologit = golm
OG = Ordinal(golm, XG, kind="gologit")
G1 = dict(female=0, white=0, year1996=0, year2012=1, educ_hs=0, educ_col=0, age=25, agesq=625, income=30)
G2 = dict(female=1, white=1, year1996=0, year2012=1, educ_hs=0, educ_col=1, age=60, agesq=3600, income=150)
grows = pd.DataFrame([G1, G2])
e, s = OG.delta(lambda t: OG.prob(grows, t).ravel())
sec7_14_ideal12 = by_outcome(e.reshape(2, -1), s.reshape(2, -1))
GMEANS = g[XG].mean()
grow = lambda **kw: pd.DataFrame([{**GMEANS.to_dict(), **kw}])
mnagesq = g["age"].mean() ** 2
sec7_14_white = mchange_matrix([OG.delta(OG.change(grow(agesq=mnagesq, white=0), grow(agesq=mnagesq, white=1)))])
sec7_14_y1996 = mchange_matrix([OG.delta(OG.change(grow(year2012=0, agesq=2039, year1996=0),
                                                   grow(year2012=0, agesq=2039, year1996=1)))])
sec7_14_y2012 = mchange_matrix([OG.delta(OG.change(grow(year1996=0, agesq=2039, year2012=0),
                                                   grow(year1996=0, agesq=2039, year2012=1)))])
y96, y12 = grow(year1996=1, year2012=0, agesq=2039), grow(year1996=0, year2012=1, agesq=2039)
de, dse = OG.delta(lambda t: OG.prob(y96, t)[0] - OG.prob(y12, t)[0])
for j in range(4):
    globals()[f"sec7_14_ydiff{j + 1}"] = Fit(pd.Series({"est": de[j]}), pd.Series({"est": dse[j]}))
pd.DataFrame({"1996 - 2012": de, "se": dse}, index=OUT).round(4)

# %%
PARITY_NOTES = {
    "sec7_2_ologit": "sp.ologit refuses an outcome with two categories (J >= 3 required); "
                     "Stata's ologit fits it and reproduces the logit.",
    "sec7_2_ologit_cut": "see sec7_2_ologit: no StatsPAI fit.",
    "sec7_3_college": "college predicts the upper class perfectly: no finite MLE for its coefficient; "
                      "both programs stop at a large value (StatsPAI 34.9, Stata 35.5, s.e. 10^5-10^6). "
                      "The other seven coefficients and standard errors agree to 1e-6.",
    "sec7_6_brant": "StatsPAI's result.brant_test is not Brant's test: it ignores the covariance between "
                    "the binary-logit estimates. Brant's statistic computed by hand from three sp.logit "
                    "fits (brant_by_hand) reproduces Stata exactly.",
    "sec7_6_brant_all": "see sec7_6_brant; the omnibus is the sum of the per-variable statistics.",
    "sec7_9_income_marg": "estimates agree to 1e-7; the standard errors from sp.margins after ologit "
                          "differ by up to 6e-4 (relative). The delta method on the same vcov "
                          "(lffit.Ordinal) gives Stata's standard errors.",
    "sec7_9_income": "the Marginal row: see sec7_9_income_marg; the +1 and +SD rows agree.",
    "sec7_14_gologit": "coefficients agree to 1e-7; standard errors of age, agesq and the constants differ "
                       "by up to 2.7e-3. With agesq rescaled (agesq/100) sp.gologit gives Stata's standard "
                       "errors exactly: its Hessian is inaccurate for a badly scaled regressor.",
    "sec7_14_ideal12": "standard errors inherit the sp.gologit covariance (see sec7_14_gologit).",
}

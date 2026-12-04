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
# # Chapter 4 — Prediction
#
# Imai, *Quantitative Social Science* (2017), Chapter 4, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The book's R
# code is `PREDICTION/prediction.R`; Stata reference:
# [`stata/ch04.do`](stata/ch04.do).
#
# Poll-based prediction of the 2008 election, then linear regression:
# facial competence and vote share, regression towards the mean, model fit
# (the Florida butterfly ballot), regression and causation (women
# politicians in India, the social-pressure experiment), heterogeneous
# effects and a regression discontinuity design (the wealth of British
# MPs). The book's `lm()` becomes `sp.regress` (Stata `regress`), its
# `predict(fit, newdata)` `fit.predict(newdata=...)` or `sp.lincom`. The R
# tutorial on loops and `if` statements prints text only and is left out.
#
# Original code for this chapter: [`PREDICTION/`](original/PREDICTION/)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from qss_data import qss
from qssfit import Fit, q7, scalars, series

# %% [markdown]
# ## 4.1.3 Poll predictions
#
# R: for each state the mean of the latest polls, the prediction error
# against the result, its mean and root-mean-square, the electoral votes
# the polls give Obama, and the national polls of the last 90 days
# averaged over a moving 7-day window.

# %%
pres08 = qss("PREDICTION", "pres08.csv")
polls08 = qss("PREDICTION", "polls08.csv")
polls08["margin"] = polls08.Obama - polls08.McCain
pres08["margin"] = pres08.Obama - pres08.McCain
polls08["DaysToElection"] = (pd.Timestamp("2008-11-04") - pd.to_datetime(polls08.middate)).dt.days
latest = polls08[polls08.DaysToElection == polls08.groupby("state").DaysToElection.transform("min")]
poll_pred = latest.groupby("state", sort=False).margin.mean().reindex(polls08.state.unique())
errors = pres08.margin.to_numpy() - poll_pred.to_numpy()
sec4_1_poll_pred = series(poll_pred, "s")
sec4_1_errors = scalars(mean=errors.mean(), rmse=np.sqrt(np.mean(errors ** 2)),
                        n_wrong=(np.sign(poll_pred.to_numpy()) != np.sign(pres08.margin.to_numpy())).sum(),
                        ev_actual=pres08.EV[pres08.margin > 0].sum(),
                        ev_pred=pres08.EV[poll_pred.to_numpy() > 0].sum())
print(sec4_1_errors.params)
print("called wrong:", list(pres08.state[np.sign(poll_pred.to_numpy()) != np.sign(pres08.margin)]))

pollsUS08 = qss("PREDICTION", "pollsUS08.csv")
pollsUS08["DaysToElection"] = (pd.Timestamp("2008-11-04") - pd.to_datetime(pollsUS08.middate)).dt.days
obama_pred, mccain_pred = [], []
for i in range(1, 91):
    week = pollsUS08[(pollsUS08.DaysToElection <= 90 - i + 7) & (pollsUS08.DaysToElection > 90 - i)]
    obama_pred.append(week.Obama.mean())
    mccain_pred.append(week.McCain.mean())
sec4_1_obama_pred = series(obama_pred, "d")
sec4_1_mccain_pred = series(mccain_pred, "d")
fig, ax = plt.subplots(figsize=(6, 3.5))
ax.plot(range(90, 0, -1), obama_pred, "b.-", range(90, 0, -1), mccain_pred, "r.-")
ax.invert_xaxis()
ax.set_xlabel("Days to the election")
plt.show()

# %% [markdown]
# ## 4.2.1–4.2.3 Facial competence and vote share; least squares
#
# R: `cor(d.comp, diff.share)`, `lm(diff.share ~ d.comp)` and the
# root-mean-square of its residuals.

# %%
face = qss("PREDICTION", "face.csv")
face["d.share"] = face["d.votes"] / (face["d.votes"] + face["r.votes"])
face["r.share"] = face["r.votes"] / (face["d.votes"] + face["r.votes"])
face["diff.share"] = face["d.share"] - face["r.share"]
face = face.rename(columns={"d.comp": "d_comp", "diff.share": "diff_share"})
sec4_2_cor = scalars(cor=np.corrcoef(face.d_comp, face.diff_share)[0, 1])
sec4_2_fit = sp.regress("diff_share ~ d_comp", data=face)
sec4_2_rmse = scalars(rmse=np.sqrt(np.mean(np.asarray(sec4_2_fit.residuals()) ** 2)))
print(sp.pwcorr(face, ["d_comp", "diff_share"]))
print(sec4_2_fit.summary())

# %% [markdown]
# ## 4.2.4–4.2.5 Regression towards the mean; merging data sets
#
# R: `merge(pres08, pres12, by = "state")`, Obama's standardized vote
# shares (`scale()`, divisor n − 1) and the regression of 2012 on 2008,
# with and without an intercept (the intercept is zero up to rounding, so
# the slope and its standard error are compared), then the share of states
# in the bottom and top quartiles of 2008 where Obama's standardized share
# rose.

# %%
pres12 = qss("PREDICTION", "pres12.csv")
pres = pres08.merge(pres12, on="state", suffixes=(".x", ".y")).sort_values("state").reset_index(drop=True)
z = lambda x: (x - x.mean()) / x.std()
pres["z08"] = z(pres["Obama.x"])
pres["z12"] = z(pres["Obama.y"])
fit1 = sp.regress("z12 ~ z08", data=pres)
sec4_2_fit1 = scalars(slope=fit1.params["z08"], se_slope=fit1.std_errors["z08"])
sec4_2_fit1_noint = sp.regress("z12 ~ z08 - 1", data=pres)
up = pres.z12 > pres.z08
sec4_2_towards = scalars(bottom=up[pres.z08 <= q7(pres.z08, 0.25)].mean(), top=up[pres.z08 >= q7(pres.z08, 0.75)].mean())
print(sec4_2_fit1_noint.summary())
print(sec4_2_towards.params)

# %% [markdown]
# ## 4.2.6 Model fit
#
# R: Buchanan's 2000 votes on Perot's 1996 votes in Florida's counties,
# R² by hand and from `summary()`, the county with the largest residual
# (Palm Beach), and the regression without it.

# %%
florida = qss("PREDICTION", "florida.csv")
sec4_2_fit2 = sp.regress("Buchanan00 ~ Perot96", data=florida)
resid = florida.Buchanan00 - np.asarray(sec4_2_fit2.fitted_values())
tss = ((florida.Buchanan00 - florida.Buchanan00.mean()) ** 2).sum()
sec4_2_r2 = scalars(by_hand=(tss - (resid ** 2).sum()) / tss, r2=sec4_2_fit2.r2)
print("largest residual:", florida.county[resid.idxmax()])
florida_pb = florida[florida.county != "PalmBeach"]
sec4_2_fit3 = sp.regress("Buchanan00 ~ Perot96", data=florida_pb)
sec4_2_r2_nopb = scalars(r2=sec4_2_fit3.r2)
print(sec4_2_fit2.r2, sec4_2_fit3.r2)

# %% [markdown]
# ## 4.3.1 Randomized experiments: women politicians in India
#
# R: the share of female heads in reserved and unreserved village councils,
# the difference in drinking-water and irrigation facilities, and the same
# differences as regressions on `reserved`.

# %%
women = qss("PREDICTION", "women.csv")
m = women.groupby("reserved")[["female", "water", "irrigation"]].mean()
sec4_3_women = scalars(female_res=m.loc[1, "female"], female_unres=m.loc[0, "female"],
                       water=m.loc[1, "water"] - m.loc[0, "water"],
                       irrigation=m.loc[1, "irrigation"] - m.loc[0, "irrigation"])
sec4_3_water = sp.regress("water ~ reserved", data=women)
sec4_3_irrigation = sp.regress("irrigation ~ reserved", data=women)
print(sec4_3_women.params)

# %% [markdown]
# ## 4.3.2 Regression with multiple predictors
#
# R: `lm(primary2006 ~ messages)` (base level Civic Duty), its predictions
# for the four messages (the group means), the regression without an
# intercept, the Neighbors effect against the control group (a difference
# of two coefficients, `sp.lincom`, Stata `lincom`) and the adjusted R².

# %%
social = qss("PREDICTION", "social.csv")
fit = sp.regress("primary2006 ~ C(messages)", data=social)
sec4_3_messages = fit
levels = sorted(social.messages.unique())
sec4_3_predict = series(fit.predict(newdata=pd.DataFrame({"messages": levels})), "m")
sec4_3_noint = sp.regress("primary2006 ~ C(messages) - 1", data=social)
lc = sp.lincom(fit, "C(messages)[T.Neighbors] - C(messages)[T.Control]")
sec4_3_neighbors = Fit(pd.Series({"est": lc["estimate"]}), pd.Series({"est": lc["se"]}))
sec4_3_adjr2 = scalars(r2=fit.r2, adj_r2=fit.r2_adj)
print(fit.summary())
print(lc)

# %% [markdown]
# ## 4.3.3 Heterogeneous treatment effects
#
# R: the Neighbors effect among those who voted in the 2004 primary and
# among those who did not, the interaction model `primary2006 ~
# primary2004 * messages` on the Neighbors and control groups, the
# interaction with age, the effect at ages 25, 45, 65 and 85 (`sp.lincom`
# of the Neighbors coefficient plus age times the interaction), and the
# quadratic-in-age model with the effect at every age from 25 to 85.

# %%
def ate(d):
    return d.primary2006[d.messages == "Neighbors"].mean() - d.primary2006[d.messages == "Control"].mean()


ate_voter = ate(social[social.primary2004 == 1])
ate_nonvoter = ate(social[social.primary2004 == 0])
sec4_3_ate_groups = scalars(voter=ate_voter, nonvoter=ate_nonvoter, diff=ate_voter - ate_nonvoter)
nb = social[social.messages.isin(["Control", "Neighbors"])].copy()
nb["neighbors"] = (nb.messages == "Neighbors").astype(float)
nb["age"] = 2006 - nb.yearofbirth
nb["p04_n"] = nb.primary2004 * nb.neighbors
nb["age_n"] = nb.age * nb.neighbors
nb["age2"] = nb.age ** 2
nb["age2_n"] = nb.age2 * nb.neighbors
sec4_3_fit_int = sp.regress("primary2006 ~ primary2004 + neighbors + p04_n", data=nb)
sec4_3_age_summary = scalars(**{k: v for k, v in zip(["min", "q1", "med", "mean", "q3", "max"],
                                                    [nb.age.min(), q7(nb.age, .25), q7(nb.age, .5), nb.age.mean(),
                                                     q7(nb.age, .75), nb.age.max()])})
sec4_3_fit_age = sp.regress("primary2006 ~ age + neighbors + age_n", data=nb)
ate_age = [sp.lincom(sec4_3_fit_age, f"neighbors + {a}*age_n") for a in (25, 45, 65, 85)]
sec4_3_ate_age = Fit(pd.Series([r["estimate"] for r in ate_age], index=["a25", "a45", "a65", "a85"]),
                     pd.Series([r["se"] for r in ate_age], index=["a25", "a45", "a65", "a85"]))
print(sec4_3_fit_age.summary())
print(sec4_3_ate_age.params)
sec4_3_fit_age2 = sp.regress("primary2006 ~ age + age2 + neighbors + age_n + age2_n", data=nb)
ages = np.arange(25, 86, dtype=float)
grid = lambda n: pd.DataFrame({"age": ages, "age2": ages ** 2, "neighbors": n, "age_n": ages * n, "age2_n": ages ** 2 * n})
yT = sec4_3_fit_age2.predict(newdata=grid(1.0))
yC = sec4_3_fit_age2.predict(newdata=grid(0.0))
sec4_3_ate_age2 = series(np.asarray(yT) - np.asarray(yC), "a")
fig, ax = plt.subplots(1, 2, figsize=(9, 3.5))
ax[0].plot(ages, yT, "-", ages, yC, "--")
ax[0].set_ylabel("Predicted turnout rate")
ax[1].plot(ages, np.asarray(yT) - np.asarray(yC))
ax[1].set_ylabel("Estimated average treatment effect")
plt.show()

# %% [markdown]
# ## 4.3.4 Regression discontinuity design
#
# R: log net wealth at death on the margin of victory, separately for
# losers and winners of each party, the predictions at the ends of each
# range and at the threshold, the effect of office on Tory wealth in
# pounds, and the placebo test on the previous election's margin.

# %%
MPs = qss("PREDICTION", "MPs.csv").rename(columns={"ln.net": "ln_net", "margin.pre": "margin_pre"})
lab, tory = MPs[MPs.party == "labour"], MPs[MPs.party == "tory"]
sec4_3_labour1 = sp.regress("ln_net ~ margin", data=lab[lab.margin < 0])
sec4_3_labour2 = sp.regress("ln_net ~ margin", data=lab[lab.margin > 0])
sec4_3_tory1 = sp.regress("ln_net ~ margin", data=tory[tory.margin < 0])
sec4_3_tory2 = sp.regress("ln_net ~ margin", data=tory[tory.margin > 0])
ends = lambda fit, lo, hi: fit.predict(newdata=pd.DataFrame({"margin": [lo, hi]}))
y1l = ends(sec4_3_labour1, lab.margin.min(), 0)
y2l = ends(sec4_3_labour2, 0, lab.margin.max())
y1t = ends(sec4_3_tory1, tory.margin.min(), 0)
y2t = ends(sec4_3_tory2, 0, tory.margin.max())
sec4_3_rd_ends = series(np.concatenate([y1l, y2l, y1t, y2t]), "y")
tory_MP, tory_nonMP = np.exp(y2t[0]), np.exp(y1t[1])
sec4_3_rd_effect = scalars(tory_MP=tory_MP, tory_nonMP=tory_nonMP, effect=tory_MP - tory_nonMP)
print(sec4_3_rd_effect.params)
sec4_3_tory3 = sp.regress("margin_pre ~ margin", data=tory[tory.margin < 0])
sec4_3_tory4 = sp.regress("margin_pre ~ margin", data=tory[tory.margin > 0])
sec4_3_placebo = scalars(diff=sec4_3_tory4.params["Intercept"] - sec4_3_tory3.params["Intercept"])
print(sec4_3_placebo.params)
fig, ax = plt.subplots(1, 2, figsize=(9, 3.5))
for a, d, f1, f2, title in ((ax[0], lab, y1l, y2l, "Labour"), (ax[1], tory, y1t, y2t, "Tory")):
    a.scatter(d.margin, d.ln_net, s=6)
    a.plot([d.margin.min(), 0], f1, "b-", [0, d.margin.max()], f2, "b-")
    a.axvline(0, ls="--")
    a.set_title(title)
plt.show()

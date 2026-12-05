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
# # Chapter 7 — Uncertainty
#
# Imai, *Quantitative Social Science* (2017), Chapter 7, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The book's R
# code is `UNCERTAINTY/uncertainty.R`; Stata reference:
# [`stata/ch07.do`](stata/ch07.do).
#
# Sampling distributions, standard errors and confidence intervals by
# simulation; polls; the STAR class-size experiment; the lady tasting tea
# and Fisher's exact test; one- and two-sample tests; power; and inference
# in linear regression (minimum wage, women politicians, British MPs).
#
# **Simulations.** As in Chapter 6, the draws are made once here (NumPy,
# fixed seed) and written to `<cache>/sim/` for the do-file. The book runs
# its population-ATE simulation twice (Sections 7.1.1 and 7.1.2), with new
# draws each time; here both use one set. In the coverage simulation of
# Section 7.1.3 each sample of *n* Bernoulli draws is represented by its
# number of successes, a Binomial(*n*, 0.6) draw, which is all the sample
# proportion uses.
#
# Original code for this chapter: [`UNCERTAINTY/`](original/UNCERTAINTY/)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from qss_data import qss, sim_path
from qssfit import Fit, rsumm, scalars, series, test

rng = np.random.default_rng(20170701)
z975 = stats.norm.ppf(0.975)

# %% [markdown]
# ## 7.1.1 Unbiasedness: sample and population average treatment effects
#
# R: potential outcomes of 100 units, Y(0) ~ N(0, 1), Y(1) ~ N(1, 1), their
# SATE; 5,000 random assignments of half the units to treatment and the
# summary of the estimation error of the difference in means. Then 5,000
# new samples (PATE = 1): the summary of the error, the standard deviation
# of the estimates, and their root mean squared deviation from the SATE of
# the first sample (as the book computes it).

# %%
n = 100
y0 = rng.normal(0, 1, n)
y1 = rng.normal(1, 1, n)
treat = np.array([rng.permutation(np.repeat([1, 0], n // 2)) for _ in range(5000)])
pd.DataFrame({"y0": y0, "y1": y1}).to_csv(sim_path("ch07_sate_y.csv"), index=False, float_format="%.17g")
np.savetxt(sim_path("ch07_sate_treat.csv"), treat, fmt="%d", delimiter=",")
SATE = np.mean(y1 - y0)
diff = (treat * y1).sum(axis=1) / 50 - ((1 - treat) * y0).sum(axis=1) / 50
sec7_1_sate = scalars(SATE=SATE)
sec7_1_sate_error = rsumm(pd.DataFrame({"err": diff - SATE}), ["err"])

Y0 = rng.normal(0, 1, (5000, n))
Y1 = rng.normal(1, 1, (5000, n))
T = np.array([rng.permutation(np.repeat([1, 0], n // 2)) for _ in range(5000)])
for name, a, fmt in (("y0", Y0, "%.17g"), ("y1", Y1, "%.17g"), ("treat", T, "%d")):
    np.savetxt(sim_path(f"ch07_pate_{name}.csv"), a, fmt=fmt, delimiter=",")
m1 = (T * Y1).sum(axis=1) / 50
m0 = ((1 - T) * Y0).sum(axis=1) / 50
diff_means = m1 - m0
se = np.sqrt(((T * (Y1 - m1[:, None]) ** 2).sum(axis=1) / 49) / 50
             + (((1 - T) * (Y0 - m0[:, None]) ** 2).sum(axis=1) / 49) / 50)
sim = pd.DataFrame({"err": diff_means - 1, "diff": diff_means, "se": se})
sec7_1_pate_error = rsumm(sim, ["err"])
sec7_1_pate = scalars(sd=sim["diff"].std(), rmse=np.sqrt(np.mean((diff_means - SATE) ** 2)), mean_se=se.mean())
print(sec7_1_sate_error.params, sec7_1_pate.params, sep="\n")
fig, ax = plt.subplots(figsize=(5, 3.5))
ax.hist(diff_means, bins=30, density=True)
ax.axvline(SATE, color="red")
ax.set_xlabel("Difference-in-means estimator")
plt.show()

# %% [markdown]
# ## 7.1.3 Confidence intervals
#
# R: 99%, 95% and 90% intervals for a sample proportion of 0.6 out of
# 1,000; the coverage of the 95% and 90% intervals in the simulation above;
# and the coverage of the 95% interval for a proportion (p = 0.6) with
# samples of 50, 100 and 1,000, 5,000 samples each.

# %%
se6 = np.sqrt(0.6 * 0.4 / 1000)
sec7_1_ci = scalars(**{f"{lv}_{s}": 0.6 + sgn * stats.norm.ppf(q) * se6 for lv, q in (("99", .995), ("95", .975), ("90", .95))
                       for s, sgn in (("lo", -1), ("hi", 1))})
sec7_1_ci_coverage = scalars(ci95=np.mean((diff_means - z975 * se <= 1) & (diff_means + z975 * se >= 1)),
                             ci90=np.mean((diff_means - stats.norm.ppf(.95) * se <= 1)
                                          & (diff_means + stats.norm.ppf(.95) * se >= 1)))
sizes = [50, 100, 1000]
counts = np.column_stack([rng.binomial(s, 0.6, 5000) for s in sizes])
np.savetxt(sim_path("ch07_coverage.csv"), counts, fmt="%d", delimiter=",")
cover = {}
for j, s in enumerate(sizes):
    xbar = counts[:, j] / s
    sej = np.sqrt(xbar * (1 - xbar) / s)
    cover[f"n{s}"] = np.mean((0.6 >= xbar - z975 * sej) & (0.6 <= xbar + z975 * sej))
sec7_1_coverage = scalars(**cover)
print(sec7_1_ci.params, sec7_1_ci_coverage.params, sec7_1_coverage.params, sep="\n")

# %% [markdown]
# ## 7.1.4 Margin of error and sample size; polls
#
# R: the sample size 1.96² p(1 − p) / MoE² (here at p = 0.5); the 95%
# interval of each state's latest-poll prediction of Obama's share (n =
# 1,000), the share of intervals covering the result, the average bias and
# the coverage once the bias is removed.

# %%
sec7_1_moe = scalars(**{f"moe{int(m * 100)}": 1.96 ** 2 * 0.25 / m ** 2 for m in (0.01, 0.03, 0.05)})
pres08 = qss("UNCERTAINTY", "pres08.csv")
polls08 = qss("UNCERTAINTY", "polls08.csv")
polls08["days"] = (pd.Timestamp("2008-11-04") - pd.to_datetime(polls08.middate)).dt.days
latest = polls08[polls08.days == polls08.groupby("state").days.transform("min")]
pred = latest.groupby("state").Obama.mean().reindex(pres08.state).to_numpy() / 100
sep = np.sqrt(pred * (1 - pred) / 1000)
actual = pres08.Obama.to_numpy() / 100
bias = np.mean(pred - actual)
pb = pred - bias
seb = np.sqrt(pb * (1 - pb) / 1000)
sec7_1_poll_pred = series(pred, "s")
sec7_1_poll = scalars(coverage=np.mean((pred - z975 * sep <= actual) & (pred + z975 * sep >= actual)), bias=bias,
                      coverage_bias=np.mean((pb - z975 * seb <= actual) & (pb + z975 * seb >= actual)))
print(sec7_1_poll.params)

# %% [markdown]
# ## 7.1.5–7.1.6 The STAR experiment
#
# R: the mean fourth-grade reading score in small and regular classes, its
# standard error and 95% interval (normal and Student's t), the difference
# (ATE), its standard error and interval, and `t.test()` of the two groups
# (Welch; `sp.ttest(unequal=True)`, Stata `ttest, unequal`).

# %%
star = qss("UNCERTAINTY", "STAR.csv")
s12 = star[star.classtype.isin([1, 2])]
g = sp.sumstats(s12, vars=["g4reading"], by="classtype", stats=["n", "mean", "sd"], output="numeric").loc["g4reading"]
est, se_, nn = {}, {}, {}
for c, lab in (("1.0", "small"), ("2.0", "regular")):
    c = c if (c, "N") in g.index else float(c)  # a number after StatsPAI 1.47.0
    nn[lab], est[lab] = g[(c, "N")], g[(c, "Mean")]
    se_[lab] = g[(c, "Std. Dev.")] / np.sqrt(nn[lab])
ate = est["small"] - est["regular"]
ate_se = np.hypot(se_["small"], se_["regular"])
sec7_1_star = scalars(**{f"{k}_{lab}": v for lab in ("small", "regular") for k, v in (
    ("n", nn[lab]), ("est", est[lab]), ("se", se_[lab]), ("lo", est[lab] - z975 * se_[lab]),
    ("hi", est[lab] + z975 * se_[lab]), ("tlo", est[lab] - stats.t.ppf(.975, nn[lab] - 1) * se_[lab]),
    ("thi", est[lab] + stats.t.ppf(.975, nn[lab] - 1) * se_[lab]))})
sec7_1_star_ate = scalars(ate=ate, se=ate_se, lo=ate - z975 * ate_se, hi=ate + z975 * ate_se)
r = sp.ttest(s12, "g4reading", by="classtype", unequal=True)
sec7_1_star_welch = test(r)
print(sec7_1_star.params, r, sep="\n")

# %% [markdown]
# ## 7.2.1 The lady tasting tea
#
# R: the exact distribution of the number of correctly classified cups
# (0, 2, 4, 6, 8), 1,000 random arrangements of the cups (shared), the
# simulated distribution and its difference from the exact one; and
# `fisher.test()` of the two 2 × 2 tables (one-sided, all correct; two-
# sided, six correct). `sp.fisher_exact` is a randomization test of a
# treatment effect; Fisher's exact test of a table comes with `sp.tab`
# (`.attrs["test"]`, as Stata `tabulate, exact`; here `tabi ..., exact`).
# Stata's one-sided p-value is in the direction of the observed table,
# which for the all-correct table is R's `alternative = "greater"`.

# %%
from math import comb

true = np.array([comb(4, k) * comb(4, 4 - k) for k in range(5)], float)
true = true / true.sum()
guess = np.array([0, 1, 1, 0, 0, 1, 1, 0])  # T = 1: M T T M M T T M
cups = np.array([rng.permutation([1, 1, 1, 1, 0, 0, 0, 0]) for _ in range(1000)])
np.savetxt(sim_path("ch07_tea.csv"), cups, fmt="%d", delimiter=",")
correct = (cups == guess).sum(axis=1)
simp = np.array([np.mean(correct == c) for c in (0, 2, 4, 6, 8)])
sec7_2_tea_true = series(true, "c")
sec7_2_tea_sim = series(simp, "c")
sec7_2_tea_diff = series(simp - true, "c")


def cups_table(a, b, c, d):
    """Eight cups as data: (truth, guess) for the 2 x 2 table [[a, b], [c, d]]."""
    rows = [("M", "M")] * a + [("M", "T")] * b + [("T", "M")] * c + [("T", "T")] * d
    return pd.DataFrame(rows, columns=["truth", "guess"])


fx = sp.tab(cups_table(4, 0, 0, 4), "truth", "guess", output="dataframe").attrs["test"]
fy = sp.tab(cups_table(3, 1, 1, 3), "truth", "guess", output="dataframe").attrs["test"]
sec7_2_fisher = scalars(x_greater=fx["fisher_pvalue_1sided"], y_two=fy["fisher_pvalue"])
print(pd.DataFrame({"exact": true, "simulated": simp}, index=[0, 2, 4, 6, 8]), sec7_2_fisher.params, sep="\n")

# %% [markdown]
# ## 7.2.3 One-sample tests
#
# R: 550 of 1,018 respondents; the z test of p = 0.5 by hand (one- and
# two-sided p-values, 99% and 95% intervals); `prop.test()` without the
# continuity correction (`sp.prtest`: X² = z², Wilson interval from
# `sp.ci(stat="proportions", method="wilson")`, Stata `prtesti` and
# `cii proportions, wilson`); `prop.test()` with R's default continuity
# correction at 95% and 99%, which StatsPAI does not offer, by hand (R's
# formulas); and `t.test()` of the reading scores against 710.

# %%
nr, x = 1018, 550
xbar = x / nr
se5 = np.sqrt(0.25 / nr)
zs = (xbar - 0.5) / se5
sec7_2_ztest = scalars(upper=stats.norm.sf(xbar, 0.5, se5), two=stats.norm.sf(xbar, 0.5, se5)
                       + stats.norm.cdf(0.5 - (xbar - 0.5), 0.5, se5), z=zs, p_one=stats.norm.sf(zs),
                       p_two=2 * stats.norm.sf(zs), lo99=xbar - stats.norm.ppf(.995) * se5,
                       hi99=xbar + stats.norm.ppf(.995) * se5, lo95=xbar - z975 * se5, hi95=xbar + z975 * se5)
r = sp.prtest(n=nr, proportion=xbar, p=0.5)
d = pd.DataFrame({"y": np.r_[np.ones(x), np.zeros(nr - x)]})
wil = sp.ci(d, ["y"], stat="proportions", method="wilson")
print(wil)
sec7_2_proptest = scalars(chi2=r.statistic ** 2, p=r.pvalue, lo=wil.iloc[0]["ci_lower"], hi=wil.iloc[0]["ci_upper"])


def prop_test_cc(x, n, p, level):
    """R's prop.test(x, n, p) with the continuity correction: X², p, interval."""
    est, yates = x / n, min(0.5, abs(x - n * p))
    chi2 = (abs(x - n * p) - yates) ** 2 / (n * p * (1 - p))
    z = stats.norm.ppf(1 - (1 - level) / 2)
    z22n = z ** 2 / (2 * n)
    pc = est + yates / n
    hi = 1 if pc >= 1 else (pc + z22n + z * np.sqrt(pc * (1 - pc) / n + z22n / (2 * n))) / (1 + 2 * z22n)
    pc = est - yates / n
    lo = 0 if pc <= 0 else (pc + z22n - z * np.sqrt(pc * (1 - pc) / n + z22n / (2 * n))) / (1 + 2 * z22n)
    return scalars(chi2=chi2, p=stats.chi2.sf(chi2, 1), lo=lo, hi=hi)


sec7_2_proptest_cc = prop_test_cc(x, nr, 0.5, 0.95)
sec7_2_proptest_cc99 = prop_test_cc(x, nr, 0.5, 0.99)
sec7_2_ttest710 = test(sp.ttest(star, "g4reading", mu=710))
print(sec7_2_proptest.params, sec7_2_proptest_cc.params, sec7_2_proptest_cc99.params, sep="\n")

# %% [markdown]
# ## 7.2.4 Two-sample tests
#
# R: the p-values of the STAR difference by hand; the résumé experiment's
# `prop.test(table(race, call), alternative = "greater")` (the first column
# of the table, no callback, is R's "success": the test asks whether black
# applicants are more often not called back), with and without the
# continuity correction; and the z test by hand: white minus black callback
# rate, pooled standard error, z, one-sided p (`sp.prtest(by=)`, Stata
# `prtest, by()`; its z has the opposite sign, as it subtracts white from
# black).

# %%
sec7_2_star_p = scalars(one=stats.norm.cdf(-abs(ate), 0, ate_se), two=2 * stats.norm.cdf(-abs(ate), 0, ate_se))
resume = qss("UNCERTAINTY", "resume.csv")
r = sp.prtest(resume, "call", by="race")
zstat = -r.statistic
sec7_2_resume = scalars(est=-r.estimate, se=r.se_null, z=zstat, p=stats.norm.cdf(-abs(zstat)))
n0, n1 = (resume.race == "black").sum(), (resume.race == "white").sum()
nocall = np.array([((resume.race == g) & (resume.call == 0)).sum() for g in ("black", "white")])
tot = np.array([n0, n1])
delta = nocall[0] / n0 - nocall[1] / n1
obs = np.column_stack([nocall, tot - nocall]).astype(float)
E = np.outer(tot, obs.sum(axis=0)) / tot.sum()
yates = min(0.5, abs(delta) / np.sum(1 / tot))
chi2_cc = np.sum((np.abs(obs - E) - yates) ** 2 / E)
sec7_2_resume_cc = scalars(chi2=chi2_cc, p=stats.norm.sf(np.sign(delta) * np.sqrt(chi2_cc)))
sec7_2_resume_nocc = scalars(chi2=zstat ** 2, p=stats.norm.sf(zstat))
print(sec7_2_resume.params, sec7_2_resume_cc.params, sep="\n")

# %% [markdown]
# ## 7.2.6 Power analysis
#
# R: the power of the one-sample test of p = 0.5 when p = 0.48 (n = 250),
# and of the two-sample test of 0.05 against 0.1 (500 each), by hand; then
# `power.prop.test()` and `power.t.test()` (`sp.power_two_proportions`,
# `sp.power_ttest`; Stata `power twoproportions`, `power onemean`,
# `power twomeans`, with `nfractional` for the sample sizes). StatsPAI's
# and Stata's sample sizes are totals over both groups (R's are per group:
# 578.0 and 274.8); R's `power.prop.test()` with n = 500 per group is
# n = 1,000 here. Solving for n, `sp.power_two_proportions` returns 1,163,
# the fractional total 1,162.16 rounded up as a whole; Stata rounds each
# group up (582 + 582 = 1,164), which is what is compared (⚠️).

# %%
cr = z975
se_s, se_0 = np.sqrt(0.48 * 0.52 / 250), np.sqrt(0.25 / 250)
pw1 = stats.norm.cdf(0.5 - cr * se_0, 0.48, se_s) + stats.norm.sf(0.5 + cr * se_0, 0.48, se_s)
pbar = (500 * 0.05 + 500 * 0.1) / 1000
se_p = np.sqrt(pbar * (1 - pbar) * (1 / 500 + 1 / 500))
se_s2 = np.sqrt(0.05 * 0.95 / 500 + 0.1 * 0.9 / 500)
pw2 = stats.norm.cdf(-cr * se_p, -0.05, se_s2) + stats.norm.sf(cr * se_p, -0.05, se_s2)
sec7_2_power_hand = scalars(one=pw1, two=pw2)
pp = sp.power_two_proportions(p1=0.05, p2=0.1, power_target=0.9)
sec7_2_power_prop = scalars(power=sp.power_two_proportions(n=1000, p1=0.05, p2=0.1).power, n=pp.n)
p1 = sp.power_ttest(delta=0.25, sd=1, power=0.9, type="one-sample")
p2 = sp.power_ttest(delta=0.25, sd=1, power=0.9, type="two-sample", alternative="greater")
sec7_2_power_t = scalars(power=sp.power_ttest(n=100, delta=0.25, sd=1, type="one-sample").power,
                         n=p1.n, n_exact=p1.params["n_exact"], n2=p2.n, n2_exact=p2.params["n_exact"])
print(pp, p1, p2, sep="\n")
PARITY_NOTES = {
    "sec7_2_power_prop": "n: sp.power_two_proportions(power_target=0.9) rounds the fractional total sample size "
                         "1,162.16 up to 1,163, an odd total that cannot be split into two equal groups; Stata "
                         "`power twoproportions` rounds each group up (2 x 582 = 1,164; 1,162.16 with "
                         "nfractional). The power at n = 1,000 agrees (0.85228).",
}
print(sec7_2_power_hand.params, sec7_2_power_prop.params, sec7_2_power_t.params, sep="\n")

# %% [markdown]
# ## 7.3 Linear regression with uncertainty
#
# R: the minimum-wage regression without an intercept (one coefficient per
# chain) and with one, the prediction for the first restaurant from both,
# `summary()` and `confint()` of the women-politicians regression and the
# confidence interval of NJ; the RD design for Tory MPs: each side's fit at
# a margin of 0 (the intercept, `sp.lincom`; R `predict(interval =
# "confidence", se.fit = TRUE)`), the difference, its standard error, the
# normal interval and the two-sided p-value. Term order follows the
# formula's design matrix, where patsy puts the chain dummies first.

# %%
minwage = qss("UNCERTAINTY", "minwage.csv")
minwage["fullPropBefore"] = minwage.fullBefore / (minwage.fullBefore + minwage.partBefore)
minwage["fullPropAfter"] = minwage.fullAfter / (minwage.fullAfter + minwage.partAfter)
minwage["NJ"] = (minwage.location != "PA").astype(float)
sec7_3_minwage = sp.regress("fullPropAfter ~ -1 + NJ + fullPropBefore + wageBefore + C(chain)", data=minwage)
sec7_3_minwage1 = sp.regress("fullPropAfter ~ NJ + fullPropBefore + wageBefore + C(chain)", data=minwage)
print(sec7_3_minwage.params.index.tolist())
ci_nj = sec7_3_minwage.conf_int().loc["NJ"]
sec7_3_minwage_pred = scalars(noint=np.asarray(sec7_3_minwage.predict(newdata=minwage.iloc[[0]]))[0],
                              withint=np.asarray(sec7_3_minwage1.predict(newdata=minwage.iloc[[0]]))[0],
                              nj_lo=ci_nj.iloc[0], nj_hi=ci_nj.iloc[1])
women = qss("UNCERTAINTY", "women.csv")
sec7_3_women = sp.regress("water ~ reserved", data=women)
ci = sec7_3_women.conf_int()
sec7_3_women_ci = scalars(cons_lo=ci.iloc[0, 0], cons_hi=ci.iloc[0, 1], res_lo=ci.iloc[1, 0], res_hi=ci.iloc[1, 1])
print(sec7_3_women.summary())

mps = qss("UNCERTAINTY", "MPs.csv")
tory = mps[mps.party == "tory"].rename(columns={"ln.net": "lnnet"})
sec7_3_tory1 = sp.regress("lnnet ~ margin", data=tory[tory.margin < 0])
sec7_3_tory2 = sp.regress("lnnet ~ margin", data=tory[tory.margin > 0])
y0 = sp.lincom(sec7_3_tory1, "Intercept")
y1 = sp.lincom(sec7_3_tory2, "Intercept")
sec7_3_tory_y0 = scalars(fit=y0["estimate"], se=y0["se"], lwr=y0["ci"][0], upr=y0["ci"][1])
sec7_3_tory_y1 = scalars(fit=y1["estimate"], se=y1["se"], lwr=y1["ci"][0], upr=y1["ci"][1])
diff_est = y1["estimate"] - y0["estimate"]
se_diff = np.hypot(y0["se"], y1["se"])
sec7_3_rd = scalars(diff=diff_est, se=se_diff, lo=diff_est - z975 * se_diff, hi=diff_est + z975 * se_diff,
                    p=2 * stats.norm.sf(abs(diff_est / se_diff)))
print(sec7_3_tory_y0.params, sec7_3_rd.params, sep="\n")

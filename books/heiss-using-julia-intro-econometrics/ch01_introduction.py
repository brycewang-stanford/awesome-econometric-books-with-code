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
# # Chapter 1 — Introduction: distributions, descriptive statistics, simulation
#
# Heiss and Brunner, *Using Julia for Introductory Econometrics*,
# Chapter 1, Sections 1.5–1.9, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata reference:
# [`stata/ch01.do`](stata/ch01.do).
#
# The first sections of the chapter teach Julia itself (objects, arrays,
# data frames, graphs); they estimate nothing and are not repeated here.
# What follows are the scripts that compute numbers: probability
# distributions, descriptive statistics, the examples of Wooldridge's
# Appendices B and C, and the first Monte Carlo simulations. Each section is
# named after the book's Julia script.
#
# Probabilities and quantiles of the normal, *t* and binomial distributions
# are `scipy.stats`, the counterpart of the book's `Distributions.jl`
# (Stata: `normal()`, `invt()`, `binomialp()`); the statistics of data use
# StatsPAI.
#
# Original code for this chapter: [`01/`](original/JlSource/01/)
# ([sources and licence](original/README.md)).

# %%
import math

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from hj_data import data, save_draws
from hjfit import scalars, vector

# %% [markdown]
# ## 1.5 Descriptive statistics
#
# ### `Descr-Tables.jl` — frequency and contingency tables
#
# Marital happiness (`ratemarr`, 1–5) by whether the couple has kids.
#
# Stata: `tabulate ratemarr kids`.

# %%
affairs = data("affairs")
mlab = ["very unhappy", "unhappy", "average", "happy", "very happy"]
affairs["marriage"] = pd.Categorical.from_codes(affairs["ratemarr"] - 1, categories=mlab)
affairs["haskids"] = pd.Categorical.from_codes(affairs["kids"], categories=["no", "yes"])

ct = sp.tab(affairs, "marriage", "haskids", output="dataframe")
print(ct)
# counts by row (marriage) and column (no kids, kids)
sec1_6_descr_tables = scalars(**{f"n{i + 1}_{j}": ct.loc[m, k]
                                 for i, m in enumerate(mlab) for j, k in enumerate(["no", "yes"])})

# %%
# shares within the whole table, within rows and within columns (pandas, as in the book)
inner = ct.loc[mlab, ["no", "yes"]]
print(inner / inner.to_numpy().sum())
print(inner.div(inner.sum(axis=1), axis=0))
print(inner / inner.sum(axis=0))

# %% [markdown]
# ### `Descr-Stats.jl` — mean, median, standard deviation, correlation
#
# Stata: `summarize roe, detail`, `correlate roe salary`.

# %%
ceosal1 = data("ceosal1")
s = sp.sumstats(ceosal1, vars=["roe"], stats=["mean", "p50", "sd"], output="numeric",
                percentile_method="stata")
r = sp.pwcorr(ceosal1, vars=["roe", "salary"], output="dataframe")
print(s)
print(r)
sec1_7_descr_stats = scalars(roe_mean=s.loc["roe", "Mean"], roe_med=s.loc["roe", "Median"],
                             roe_s=s.loc["roe", "Std. Dev."], roe_corr=r.loc["roe", "salary"])

# %% [markdown]
# The book's figures of the same data (`Histogram.jl`, `KDensity.jl`,
# `Descr-ECDF.jl`, `Descr-Boxplot.jl`, `Descr-Figures.jl`):

# %%
fig, ax = plt.subplots(1, 3, figsize=(12, 3.5))
ax[0].hist(ceosal1["roe"], color="grey", bins=[0, 5, 10, 20, 30, 60], density=True)
ax[0].set_xlabel("roe")
xs = np.sort(ceosal1["roe"])
ax[1].step(xs, np.arange(1, xs.size + 1) / xs.size, color="black")
ax[1].set_xlabel("roe (ECDF)")
ax[2].boxplot([ceosal1.loc[ceosal1["consprod"] == 0, "roe"],
               ceosal1.loc[ceosal1["consprod"] == 1, "roe"]])
ax[2].set_ylabel("roe")
plt.show()

# %% [markdown]
# ## 1.6 Probability distributions
#
# ### `PMF-binom.jl` — binomial probability, by hand and with SciPy
#
# Stata: `display comb(10,2)*0.2^2*0.8^8`, `display binomialp(10,2,0.2)`.

# %%
c = math.factorial(10) / (math.factorial(2) * math.factorial(10 - 2))
p1 = c * (0.2 ** 2) * (0.8 ** 8)
p2 = stats.binom.pmf(2, 10, 0.2)
sec1_1_pmf_binom = scalars(p1=p1, p2=p2)
print(f"p1: {p1}\np2: {p2}")

# %% [markdown]
# ### `PMF-example.jl` — the binomial PMF for x = 0, …, 10

# %%
x = np.linspace(0, 10, num=11)
fx = stats.binom.pmf(x, 10, 0.2)
sec1_2_pmf = vector("fx", fx)
print(pd.DataFrame({"x": x, "fx": fx}))
plt.bar(x, fx, color="0.6")
plt.xlabel("x")
plt.ylabel("fx")
plt.show()

# %% [markdown]
# ### `CDF-example.jl`, `Quantile-example.jl` — distribution functions and quantiles
#
# Stata: `binomial(10,3,0.2)`, `normal(1.96)-normal(-1.96)`, `invnormal(0.975)`.

# %%
sec1_3_cdf = scalars(p1=stats.binom.cdf(3, 10, 0.2),
                     p2=stats.norm.cdf(1.96) - stats.norm.cdf(-1.96))
sec1_4_quantile = scalars(q_975=stats.norm.ppf(0.975))
print(sec1_3_cdf.params, sec1_4_quantile.params, sep="\n")

# %% [markdown]
# ### `Example-B-6.jl` — probabilities for a normal random variable
#
# $X \sim N(4, 9)$: $P(2 < X \le 6)$ and $P(|X| > 2)$.

# %%
p1_1 = stats.norm.cdf(2 / 3) - stats.norm.cdf(-2 / 3)
p1_2 = stats.norm.cdf(6, 4, 3) - stats.norm.cdf(2, 4, 3)
p2 = 1 - stats.norm.cdf(2, 4, 3) + stats.norm.cdf(-2, 4, 3)
sec1_5_example_b6 = scalars(p1_1=p1_1, p1_2=p1_2, p2=p2)
print(sec1_5_example_b6.params)

# %% [markdown]
# ## 1.7 Confidence intervals and statistical inference (Appendix C)
#
# ### `Critical-Values-t.jl` — critical values of the t distribution, 19 d.f.
#
# Stata: `invttail(19, alpha)`.

# %%
alpha_one_tailed = np.array([0.1, 0.05, 0.025, 0.01, 0.005, .001])
CV = stats.t.ppf(1 - alpha_one_tailed, 19)
sec1_8_crit_t = vector("cv", CV)
print(pd.DataFrame({"alpha_one_tailed": alpha_one_tailed,
                    "alpha_two_tailed": 2 * alpha_one_tailed, "CV": CV}))

# %% [markdown]
# ### `Example-C-2.jl` — effect of job training grants on worker productivity
#
# Scrap rates of 20 firms in 1987 and 1988 (Wooldridge, Table C.3). The
# 95% confidence interval for the mean change uses the *t* distribution,
# so it is the interval of a one-sample *t* test.
#
# Stata: `ttest Change == 0`, or `ci means Change`.

# %%
SR87 = np.array([10, 1, 6, .45, 1.25, 1.3, 1.06, 3, 8.18, 1.67,
                 .98, 1, .45, 5.03, 8, 9, 18, .28, 7, 3.97])
SR88 = np.array([3, 1, 5, .5, 1.54, 1.5, .8, 2, .67, 1.17, .51,
                 .5, .61, 6.7, 4, 7, 19, .2, 5, 3.83])
scrap = pd.DataFrame({"SR87": SR87, "SR88": SR88, "Change": SR88 - SR87})

ci_change = sp.ci(scrap, "Change")
print(ci_change)
n = len(scrap)
sec1_9_example_c2 = scalars(avgCh=ci_change.loc["Change", "mean"], se=ci_change.loc["Change", "se"],
                            c=stats.t.ppf(0.975, n - 1),
                            lowerCI=ci_change.loc["Change", "ci_lower"],
                            upperCI=ci_change.loc["Change", "ci_upper"])

# %% [markdown]
# ### `Example-C-3.jl` — race discrimination in hiring
#
# `audit`: `y` is the difference between the job offer rates of black and
# white applicants. The book builds the intervals with the *normal*
# critical values 1.96 and 2.58 (large sample), so the standard error
# comes from `sp.ci` and the end points are formed by hand.
#
# Stata: `ci means y`, then `r(mean) ± invnormal(0.975)*r(se)`.

# %%
audit = data("audit")
ci_y = sp.ci(audit, "y")
avgy, se = ci_y.loc["y", "mean"], ci_y.loc["y", "se"]
c95, c99 = stats.norm.ppf(0.975), stats.norm.ppf(0.995)
sec1_10_example_c3 = scalars(lowerCI95=avgy - c95 * se, upperCI95=avgy + c95 * se,
                             lowerCI99=avgy - c99 * se, upperCI99=avgy + c99 * se)
print(sec1_10_example_c3.params)

# %% [markdown]
# ### `Example-C-5.jl` — race discrimination in hiring: t test
#
# $H_0: \mu = 0$ against $H_1: \mu < 0$; the one-sided p-value is half the
# two-sided one.
#
# Stata: `ttest y == 0`.

# %%
tt_y = sp.ttest(audit, "y", mu=0)
print(tt_y)
CV240 = stats.t.ppf(1 - alpha_one_tailed, 240)
sec1_11_example_c5 = scalars(t_auto=tt_y.statistic, p_auto_half=tt_y.pvalue / 2,
                             t_manual=avgy / se, **{f"cv{j + 1}": v for j, v in enumerate(CV240)})
print(pd.DataFrame({"alpha_one_tailed": alpha_one_tailed, "CV": CV240}))

# %% [markdown]
# ### `Example-C-6.jl` — effect of job training grants: t test
#
# $H_0: \mu = 0$ against $H_1: \mu < 0$ for the change in scrap rates.

# %%
tt_ch = sp.ttest(scrap, "Change", mu=0)
print(tt_ch)
sec1_12_example_c6 = scalars(t_auto=tt_ch.statistic, p_auto_half=tt_ch.pvalue / 2,
                             p_manual=stats.t.cdf(tt_ch.statistic, n - 1),
                             p_less=tt_ch.pvalue_less)

# %% [markdown]
# ### `Example-C-7.jl` — race discrimination in hiring: p-value

# %%
sec1_13_example_c7 = scalars(t_auto=tt_y.statistic, p_auto_half=tt_y.pvalue / 2,
                             p_manual=stats.t.cdf(tt_y.statistic, len(audit) - 1),
                             p_less=tt_y.pvalue_less)
print(sec1_13_example_c7.params)

# %% [markdown]
# ## 1.9 Monte Carlo simulation
#
# Julia, NumPy and Stata draw different random numbers. The draws below use
# the seeds of the book's scripts with NumPy's generator, in the book's
# order, so the simulated numbers are close to, but not the same as, those
# printed in the book. They are saved for the Stata run (`save_draws`),
# which repeats the calculations on the same draws.
#
# ### `Simulate-Estimate.jl`, `Simulation-Repeated-Results.jl`
#
# 10,000 samples of size 100 from $N(10, 4)$; the sample average of each.
# `Simulate-Estimate.jl` draws the first three of the same samples.

# %%
np.random.seed(12345)
r, n = 10000, 100
samples = np.empty((r, n))
for j in range(r):
    samples[j] = stats.norm.rvs(10, 2, size=n)
save_draws("ch01_norm", samples)

ybar = samples.mean(axis=1)
sec1_14_simulate_estimate = vector("estimate", ybar[:3])
print("three estimates:", ybar[:3])
sec1_15_simulation_repeated = scalars(mean=np.mean(ybar), var=np.var(ybar, ddof=1))
print(f"mean of ybar: {np.mean(ybar)}, variance: {np.var(ybar, ddof=1)}")

# %% [markdown]
# The simulated sampling distribution of $\bar y$ is close to its
# theoretical $N(10, 0.04)$:

# %%
x_range = np.linspace(9, 11)
kde = stats.gaussian_kde(ybar)
plt.plot(x_range, kde(x_range), color="black", label="ybar")
plt.plot(x_range, stats.norm.pdf(x_range, 10, np.sqrt(0.04)), linestyle="--", color="black",
         label="normal distribution")
plt.ylabel("density")
plt.xlabel("ybar")
plt.legend()
plt.show()

# %% [markdown]
# ### `Simulation-Inference.jl` — confidence intervals and t tests in repeated samples
#
# For each of the same 10,000 samples: the 95% confidence interval and the
# t tests of the true $H_0: \mu = 10$ and the false $H_0: \mu = 9.5$. The
# first sample, with StatsPAI:

# %%
first = pd.DataFrame({"y": samples[0]})
print(sp.ttest(first, "y", mu=10))

# %% [markdown]
# The 10,000 replications, as in the book (`OneSampleTTest` of
# HypothesisTests.jl), with `scipy.stats.ttest_1samp`:

# %%
pvalue1 = stats.ttest_1samp(samples, popmean=10, axis=1).pvalue
pvalue2 = stats.ttest_1samp(samples, popmean=9.5, axis=1).pvalue
sd = samples.std(axis=1, ddof=1)
cv = stats.t.ppf(0.975, df=n - 1)
CIlower, CIupper = ybar - cv * sd / np.sqrt(n), ybar + cv * sd / np.sqrt(n)
count1_true = np.count_nonzero(pvalue1 <= 0.05)
count2_true = np.count_nonzero(pvalue2 <= 0.05)
sec1_16_simulation_inference = scalars(count1_true=count1_true, count1_false=r - count1_true,
                                       count2_true=count2_true, count2_false=r - count2_true)
print(sec1_16_simulation_inference.params)

# %%
fig, ax = plt.subplots(1, 2, figsize=(6, 5), sharey=True)
for a, mu0 in zip(ax, (10, 9.5)):
    for j in range(1, 101):
        cover = CIlower[j] < mu0 < CIupper[j]
        a.plot([CIlower[j], CIupper[j]], [j, j], color="grey" if cover else "black")
    a.axvline(mu0, linestyle="--", color="black", linewidth=0.5)
    a.set_xlim(9, 11)
ax[0].set_ylabel("Sample No.")
plt.show()

# %% [markdown]
# ### `MCSim-lln-clt-n.jl` — law of large numbers and central limit theorem
#
# The book's figures only: the density of $\bar y$ for growing $n$, from
# normal draws (law of large numbers) and from $\chi^2_1$ draws (central
# limit theorem). The figures need no estimator, so this is plain NumPy.

# %%
fig, ax = plt.subplots(2, 4, figsize=(14, 6))
np.random.seed(12345)
for a, size in zip(ax[0], [10, 50, 100, 1000]):
    yb = np.array([np.mean(stats.norm.rvs(10, 2, size=size)) for _ in range(r)])
    xr = np.linspace(8.5, 11.5)
    a.plot(xr, stats.gaussian_kde(yb)(xr), color="black")
    a.plot(xr, stats.norm.pdf(xr, 10, 2 / np.sqrt(size)), linestyle="--", color="black")
    a.set_title(f"normal, n = {size}")
np.random.seed(123456)
for a, size in zip(ax[1], [2, 10, 100, 10000]):
    yb = np.array([np.mean(stats.chi2.rvs(1, size=size)) for _ in range(r)])
    xr = np.linspace(yb.min(), yb.max())
    a.plot(xr, stats.gaussian_kde(yb)(xr), color="black")
    a.plot(xr, stats.norm.pdf(xr, 1, np.sqrt(2 / size)), linestyle="--", color="black")
    a.set_title(f"chi-squared(1), n = {size}")
plt.tight_layout()
plt.show()

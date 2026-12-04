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
# # Chapter 3 — A Review of Statistics using R
#
# Hanck, Arnold, Gerber and Schmelzer, *Introduction to Econometrics with R*
# ([online book](https://www.econometrics-with-r.org/3-arosur.html)), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# The book's `t.test()` becomes `sp.ttest` (Stata `ttest`), its
# `cov()`/`cor()` `sp.pwcorr` and `sp.stata("correlate ..., covariance")`,
# its `mean()`/`sd()` `sp.sumstats`. Simulated data are drawn once with
# NumPy and written to `<cache>/sim/` for the Stata run, so both programs see
# the same numbers; they are not R's draws, so the simulated results differ
# from the book's by sampling error. The gender-gap application uses the
# book's own CPS file and matches the book's table.
#
# Original code for this chapter: [`03-ch3.Rmd`](original/03-ch3.Rmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from hk_data import CACHE, book
from hkfit import scalars, summ

SIM = CACHE / "sim"
SIM.mkdir(parents=True, exist_ok=True)

# %% [markdown]
# ## 3.1 Estimation of the population mean
#
# R: a population of 10,000 draws from $N(10, 1)$, then 25,000 samples:
# the sample mean with $n = 5$ (`est1`) and $n = 25$ (`est2`), and the
# first observation of a sample (`fo`). All three are unbiased; the
# variance falls with $n$ (1, 1/5, 1/25).

# %%
rng = np.random.default_rng(1)
pop = rng.normal(10, 1, 10000)
reps = 25000
est = pd.DataFrame({
    "est1": [pop[rng.choice(10000, 5, replace=False)].mean() for _ in range(reps)],
    "est2": [pop[rng.choice(10000, 25, replace=False)].mean() for _ in range(reps)],
    "fo": [pop[rng.choice(10000, 5, replace=False)][0] for _ in range(reps)],
})
est.to_csv(SIM / "ch03_estimators.csv", index=False)
sec3_1_estimators = summ(est, ["est1", "est2", "fo"])
print(sp.sumstats(est, stats=["mean", "sd"]))

x = np.linspace(6, 14, 400)
for c, col in (("fo", "green"), ("est1", "steelblue"), ("est2", "red")):
    kde = stats.gaussian_kde(est[c])
    plt.plot(x, kde(x), color=col, lw=2, label=c)
plt.plot(x, stats.norm.pdf(x, 10), "k--", label="N(10,1)")
plt.axvline(10, ls="--", color="grey")
plt.ylim(0, 2)
plt.legend()
plt.title("Sampling Distributions of Unbiased Estimators")
plt.show()

# %% [markdown]
# ### The sample mean is the least squares estimator
#
# R: `sqm(m) = sum((y - m)^2)` is smallest at `mean(y)`. `scipy`'s
# minimiser finds the same number.

# %%
from scipy.optimize import minimize_scalar

y = pd.DataFrame({"y": rng.normal(10, 1, 100)})
y.to_csv(SIM / "ch03_y.csv", index=False)
m_star = minimize_scalar(lambda m: np.sum((y.y - m) ** 2)).x
sec3_1_ls = summ(y, ["y"])
print(f"mean(y) = {y.y.mean():.6f}, argmin sqm = {m_star:.6f}")

# %% [markdown]
# ## 3.2 Properties of the sample mean: a sample that is not i.i.d.
#
# R: the 2,500 smallest values of the population are drawn with weight 4,
# the rest with weight 1: the mean of 25,000 sample means ($n = 25$) is
# biased downwards. NumPy's `choice(p=...)` draws with these probabilities,
# without replacement as R's `sample()` does.

# %%
spop = np.sort(pop)
w = np.r_[np.full(2500, 4.0), np.full(7500, 1.0)]  # R: prob = c(rep(4, 2500), rep(1, 7500)) on sort(pop)
w = w / w.sum()
est3 = pd.DataFrame({"est3": [spop[rng.choice(10000, 25, replace=False, p=w)].mean() for _ in range(reps)]})
est3.to_csv(SIM / "ch03_est3.csv", index=False)
sec3_2_noniid = summ(est3, ["est3"])
print(f"mean(pop) = {pop.mean():.4f}, mean(est3) = {est3.est3.mean():.4f}")

# %% [markdown]
# ## 3.3 Hypothesis tests concerning the population mean
#
# ### The standard error of a sample proportion
#
# R: 10,000 samples of 100 draws from Bernoulli(0.1); the average of the
# estimated standard errors $\sqrt{\bar Y(1-\bar Y)/100}$ is close to the
# true $\sqrt{0.1 \times 0.9/100} = 0.03$.

# %%
draws = rng.binomial(1, 0.1, size=(10000, 100))
prop = pd.DataFrame({"mean_est": draws.mean(axis=1)})
prop["se_est"] = np.sqrt(prop.mean_est * (1 - prop.mean_est) / 100)
prop.to_csv(SIM / "ch03_prop.csv", index=False)
sec3_3_se = summ(prop, ["mean_est", "se_est"])
print(sp.sumstats(prop, stats=["mean", "sd"]))

# %% [markdown]
# ### The $p$-value and the $t$-statistic of one sample
#
# R: one sample of 100 Bernoulli(0.1) draws; the $t$-statistic for
# $H_0: \mu = 0.1$ with the standard error above, its two-sided $p$-value
# `2 * pnorm(-abs(t))`, and `qnorm(0.975)`.

# %%
act = pd.DataFrame({"s": np.random.default_rng(31).binomial(1, 0.1, 100).astype(float)})
act.to_csv(SIM / "ch03_act.csv", index=False)
ybar = act.s.mean()
se = np.sqrt(ybar * (1 - ybar) / 100)
t = (ybar - 0.1) / se
sec3_3_ttest = scalars(mean=ybar, se=se, t=t, p=2 * stats.norm.cdf(-abs(t)), crit=stats.norm.ppf(0.975))
print(sec3_3_ttest.params.round(4))

# %% [markdown]
# ### The $t$-statistic is approximately normal
#
# R: 10,000 samples of $n = 300$; the $t$-statistic
# $(\bar Y - 0.1)/\sqrt{s^2_Y/n}$ with the sample variance.

# %%
d300 = rng.binomial(1, 0.1, size=(10000, 300))
tstats = pd.DataFrame({"t": (d300.mean(axis=1) - 0.1) / np.sqrt(d300.var(axis=1, ddof=1) / 300)})
tstats.to_csv(SIM / "ch03_tstats.csv", index=False)
sec3_3_tdist = summ(tstats, ["t"])
x = np.linspace(-4, 4, 300)
plt.plot(x, stats.gaussian_kde(tstats.t)(x), color="steelblue", lw=2, label="t-statistics")
plt.plot(x, stats.norm.pdf(x), "r--", label="N(0,1)")
plt.legend()
plt.show()

# %% [markdown]
# ## 3.4 Confidence intervals for the population mean
#
# R: `t.test(sampledata)` for 100 draws from $N(10, 10^2)$: the one-sample
# $t$-test of $\mu = 0$ and its 95% interval. Stata: `ttest x == 0`.

# %%
sampledata = pd.DataFrame({"x": rng.normal(10, 10, 100)})
sampledata.to_csv(SIM / "ch03_sampledata.csv", index=False)
tt = sp.ttest(sampledata, "x")
print(tt.summary())
sec3_4_ttest = scalars(mean=tt.estimate, se=tt.se, t=tt.statistic, df=tt.df, p=tt.pvalue,
                       lo=tt.ci[0], hi=tt.ci[1])

# %% [markdown]
# ## 3.5 Comparing means from different populations
#
# R: `t.test(sample_pop1, sample_pop2)` — R's default is Welch's test with
# Satterthwaite's degrees of freedom. Stata:
# `ttest x1 == x2, unpaired unequal`.

# %%
two = pd.DataFrame({"x1": rng.normal(10, 10, 100), "x2": rng.normal(10, 20, 100)})
two.to_csv(SIM / "ch03_two.csv", index=False)
tt2 = sp.ttest(two, "x1", other="x2", paired=False, unequal=True)
print(tt2.summary())
sec3_5_welch = scalars(diff=tt2.estimate, se=tt2.se, t=tt2.statistic, df=tt2.df, p=tt2.pvalue,
                       lo=tt2.ci[0], hi=tt2.ci[1])

# %% [markdown]
# ## 3.6 An application to the gender gap of earnings
#
# R: `cps %>% group_by(a_sex, year) %>% summarise(mean(ahe08), sd(ahe08), n())`,
# then the gap (men minus women), its standard error
# $\sqrt{s_m^2/n_m + s_f^2/n_f}$ and a 95% interval with 1.96. Stata:
# `ttest ahe08 if year == y, by(a_sex) unequal`. The numbers are the
# book's (`a_sex` 1 is men, 2 women).

# %%
cps = book("cps_ch3.xlsx")
print(sp.collapse(cps, {"mean": ("mean", "ahe08"), "sd": ("sd", "ahe08"), "n": ("count", "ahe08")},
                  by=["a_sex", "year"]))
rows = []
for year in (1992, 1996, 2000, 2004, 2008):
    tt = sp.ttest(cps[cps.year == year], "ahe08", by="a_sex", unequal=True)
    gm, gf = tt.groups.iloc[0], tt.groups.iloc[1]
    gap, gse = tt.estimate, tt.se
    globals()[f"sec3_6_gap_{year}"] = scalars(
        Y_bar_m=gm["mean"], s_m=gm["sd"], n_m=gm["n"], Y_bar_f=gf["mean"], s_f=gf["sd"], n_f=gf["n"],
        gap=gap, gap_se=gse, ci_l=gap - 1.96 * gse, ci_u=gap + 1.96 * gse)
    rows.append([year, gm["mean"], gm["sd"], gm["n"], gf["mean"], gf["sd"], gf["n"], gap, gse,
                 gap - 1.96 * gse, gap + 1.96 * gse])
print(pd.DataFrame(rows, columns=["Year", "Y_bar_m", "s_m", "n_m", "Y_bar_f", "s_f", "n_f", "gap",
                                  "gap_se", "gap_ci_l", "gap_ci_u"]).round(3).to_string(index=False))

# %% [markdown]
# ## 3.7 Scatterplots, sample covariance and sample correlation
#
# R: `X <- runif(100, 18, 70); Y <- X + rnorm(100, 50, 15)`; `cov(X, Y)`,
# `cor(X, Y)`. Stata: `correlate x y, covariance` and `correlate x y`.

# %%
xy = pd.DataFrame({"x": rng.uniform(18, 70, 100)})
xy["y"] = xy.x + rng.normal(50, 15, 100)
xy.to_csv(SIM / "ch03_xy.csv", index=False)
cov_xy = sp.stata("correlate x y, covariance", data=xy).loc["x", "y"]
cor_xy = sp.pwcorr(xy, vars=["x", "y"], output="dataframe").loc["x", "y"]
sec3_7_cov = scalars(cov=cov_xy, cor=cor_xy, cor2=cov_xy / (xy.x.std() * xy.y.std()))
print(f"cov = {cov_xy:.4f}, cor = {cor_xy:.4f}")
plt.scatter(xy.x, xy.y, color="steelblue", s=15)
plt.xlabel("Age")
plt.ylabel("Earnings")
plt.title("A Scatterplot of X and Y")
plt.show()


# %% [markdown]
# ### Four data sets with known correlation
#
# R: `mvrnorm(100, mu, Sigma, empirical = TRUE)` draws a sample whose
# sample covariance matrix is exactly `Sigma`, so the correlations are
# exactly $2/\sqrt 6 = 0.816$, $-0.816$ and 0. `empirical_mvn` below does
# the same (centre, whiten, then colour the sample). The fourth set,
# $Y = -X^2 + u$, has a correlation near zero although $Y$ depends on $X$.

# %%
def empirical_mvn(n, sigma, rng):
    z = rng.standard_normal((n, 2))
    z = z - z.mean(axis=0)
    z = z @ np.linalg.inv(np.linalg.cholesky(np.cov(z, rowvar=False)).T)  # sample cov = I
    return z @ np.linalg.cholesky(np.asarray(sigma, float)).T


ex = []
for k, sig in enumerate(([[2, 2], [2, 3]], [[2, -2], [-2, 3]], [[1, 0], [0, 1]]), 1):
    e = empirical_mvn(100, sig, rng)
    ex.append(pd.DataFrame({"set": k, "x": e[:, 0], "y": e[:, 1]}))
X4 = np.arange(-300, 301) / 100
ex.append(pd.DataFrame({"set": 4, "x": X4, "y": -X4**2 + rng.standard_normal(len(X4))}))
four = pd.concat(ex, ignore_index=True)
four.to_csv(SIM / "ch03_four.csv", index=False)
sec3_7_four = scalars(**{f"cor{k}": sp.pwcorr(four[four.set == k], vars=["x", "y"],
                                              output="dataframe").loc["x", "y"] for k in range(1, 5)})
print(sec3_7_four.params.round(4))

fig, axs = plt.subplots(2, 2, figsize=(8, 6))
for ax, k, title in zip(axs.flat, range(1, 5), ("0.81", "-0.81", "0", "0")):
    s = four[four.set == k]
    ax.scatter(s.x, s.y, color="steelblue", s=8)
    ax.set_title(f"Correlation = {title}")
plt.tight_layout()
plt.show()

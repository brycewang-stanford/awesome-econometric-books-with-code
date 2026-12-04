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
# # Chapter 2 — Probability Theory
#
# Hanck, Arnold, Gerber and Schmelzer, *Introduction to Econometrics with R*
# ([online book](https://www.econometrics-with-r.org/2-pt.html)), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch02.do`](stata/ch02.do).
#
# The chapter is about distributions, not data. The book's `dbinom()`,
# `pnorm()`, `pf()` and `integrate()` become `scipy.stats` and
# `scipy.integrate` here (StatsPAI has no distribution functions of its
# own); Stata checks them with `binomialp()`, `normal()`, `Ftail()` and
# Mata's `Quadrature()`. The simulations draw their random numbers once in
# NumPy and write them to a CSV file that the Stata run reads, so both
# programs summarise the same draws (with `sp.sumstats` and `summarize`).
# R's random numbers cannot be reproduced in NumPy, so the simulated
# numbers differ from the book's printed ones by sampling error.
#
# Original code for this chapter: [`02-ch2.Rmd`](original/02-ch2.Rmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.stats as stats
from scipy.integrate import quad
import statspai as sp
from hk_data import CACHE
from hkfit import scalars, summ

SIM = CACHE / "sim"
SIM.mkdir(parents=True, exist_ok=True)

# %% [markdown]
# ## 2.1 Random variables and probability distributions
#
# ### Discrete random variables: rolling a die
#
# R: `probability <- rep(1/6, 6); cumsum(probability)`; `mean(1:6)`,
# `var(1:6)` (the sample variance of the six numbers, divisor 5).

# %%
probability = np.full(6, 1 / 6)
cum_probability = np.cumsum(probability)
fig, axs = plt.subplots(1, 2, figsize=(9, 3.5))
axs[0].plot(range(1, 7), probability, "o")
axs[0].set(xlabel="Outcomes", ylabel="Probability", title="Probability Distribution")
axs[1].plot(range(1, 7), cum_probability, "o")
axs[1].set(xlabel="Outcomes", ylabel="Cumulative Probability", title="Cumulative Probability Distribution")
plt.tight_layout()
plt.show()

die = pd.DataFrame({"d": np.arange(1.0, 7.0)})
sec2_1_die = summ(die, ["d"])
print(sp.sumstats(die, vars=["d"], stats=["mean", "sd"]), f"\nvar(1:6) = {die.d.var():.4f}")

# %% [markdown]
# ### Bernoulli trials: $k$ heads in 10 coin tosses
#
# R: `dbinom(x = 5, size = 10, prob = 0.5)`,
# `sum(dbinom(x = 4:7, size = 10, prob = 0.5))`,
# `pbinom(7, 10, 0.5) - pbinom(3, 10, 0.5)`, and the whole p.d.f. and
# c.d.f. for $k = 0, \dots, 10$. Stata: `binomialp(10, k, 0.5)`,
# `binomial(10, k, 0.5)`.

# %%
k = np.arange(11)
pdf = stats.binom.pmf(k, 10, 0.5)
cdf = stats.binom.cdf(k, 10, 0.5)
sec2_1_binom = scalars(p5=stats.binom.pmf(5, 10, 0.5), p4to7=pdf[4:8].sum(),
                       p4to7_cdf=stats.binom.cdf(7, 10, 0.5) - stats.binom.cdf(3, 10, 0.5),
                       **{f"pdf{j}": pdf[j] for j in k}, **{f"cdf{j}": cdf[j] for j in k})
print(pd.DataFrame({"k": k, "P(K = k)": pdf, "P(K <= k)": cdf}).round(6))

fig, axs = plt.subplots(1, 2, figsize=(9, 3.5))
axs[0].plot(k, pdf, "o")
axs[0].set(ylabel="Probability", title="Probability Distribution Function")
axs[1].plot(k, cdf, "o")
axs[1].set(ylabel="Probability", title="Cumulative Distribution Function")
plt.tight_layout()
plt.show()

# %% [markdown]
# ### Expected value: 10,000 rolls of a die
#
# R: `set.seed(1); mean(sample(1:6, 10000, replace = T))`. The draws are
# NumPy's (seed 1), saved for the Stata run.

# %%
rng = np.random.default_rng(1)
rolls = pd.DataFrame({"roll": rng.integers(1, 7, size=10000).astype(float)})
rolls.to_csv(SIM / "ch02_rolls.csv", index=False)
sec2_1_rolls = summ(rolls, ["roll"])
print(f"mean of 10,000 rolls: {rolls.roll.mean():.4f}")

# %% [markdown]
# ### Continuous random variables: $f(x) = 3/x^4$, $x > 1$
#
# R: `integrate(f, lower = 1, upper = Inf)` for the area under the density,
# $E(X)$ and $\text{Var}(X) = E(X^2) - E(X)^2$. Stata: Mata's
# `Quadrature()`.

# %%
f = lambda x: 3 / x**4
area = quad(f, 1, np.inf)[0]
EX = quad(lambda x: x * f(x), 1, np.inf)[0]
VarX = quad(lambda x: x**2 * f(x), 1, np.inf)[0] - EX**2
sec2_1_cont = scalars(area=area, EX=EX, VarX=VarX)
print(f"area = {area:.6f}, E(X) = {EX:.6f}, Var(X) = {VarX:.6f}")

# %% [markdown]
# ### The normal distribution
#
# R: `dnorm(c(-1.96, 0, 1.96))`; `integrate(f, -Inf, 1.337)` and
# `pnorm(1.337)`; `1 - 2 * pnorm(-1.96)`;
# `pnorm(4, mean = 5, sd = 5) - pnorm(3, mean = 5, sd = 5)`.

# %%
quants = np.array([-1.96, 0, 1.96])
phi = lambda x: 1 / np.sqrt(2 * np.pi) * np.exp(-0.5 * x**2)
sec2_1_normal = scalars(d_m196=stats.norm.pdf(-1.96), d_0=stats.norm.pdf(0), d_196=stats.norm.pdf(1.96),
                        int_1337=quad(phi, -np.inf, 1.337)[0], p_1337=stats.norm.cdf(1.337),
                        p_within196=1 - 2 * stats.norm.cdf(-1.96),
                        p_3to4=stats.norm.cdf(4, 5, 5) - stats.norm.cdf(3, 5, 5))
print(sec2_1_normal.params.round(6))

x = np.linspace(-3.5, 3.5, 300)
fig, axs = plt.subplots(1, 2, figsize=(9, 3.5))
axs[0].plot(x, stats.norm.pdf(x))
axs[0].set(ylabel="Density", title="Standard Normal Density Function")
axs[1].plot(x, stats.norm.cdf(x))
axs[1].set(ylabel="Probability", title="Standard Normal Cumulative Distribution Function")
plt.tight_layout()
plt.show()

# %% [markdown]
# ### The chi-squared, Student $t$ and $F$ distributions
#
# The book draws the densities; the one number is
# `pf(2, df1 = 3, df2 = 14, lower.tail = F)` (Stata `Ftail(3, 14, 2)`).

# %%
sec2_1_F = scalars(p=stats.f.sf(2, 3, 14))
print(f"P(F(3,14) > 2) = {sec2_1_F.params['p']:.6f}")

fig, axs = plt.subplots(1, 3, figsize=(12, 3.5))
x = np.linspace(0.01, 15, 300)
for m in range(1, 8):
    axs[0].plot(x, stats.chi2.pdf(x, m), label=str(m))
axs[0].set(ylim=(0, 1), title="Chi-Square Distributed Random Variables")
axs[0].legend(title="D.F.")
x = np.linspace(-4, 4, 300)
axs[1].plot(x, stats.norm.pdf(x), "--", label="N(0, 1)")
for m in (2, 4, 25):
    axs[1].plot(x, stats.t.pdf(x, m), label=f"M={m}")
axs[1].set(title="Densities of t Distributions")
axs[1].legend()
x = np.linspace(0, 10, 300)
axs[2].plot(x, stats.f.pdf(x, 3, 14))
xs = np.linspace(2, 10, 200)
axs[2].fill_between(xs, stats.f.pdf(xs, 3, 14), color="orange")
axs[2].set(ylim=(0, 0.8), title="Density Function")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## 2.2 Random sampling and the distribution of sample averages
#
# ### The sum of two dice
#
# R: `S <- 2:12; PS <- c(1:6, 5:1) / 36; ES <- sum(S * PS);
# VarS <- sum((S - c(ES))^2 * PS)`.

# %%
S = np.arange(2, 13)
PS = np.r_[np.arange(1, 7), np.arange(5, 0, -1)] / 36
ES = np.sum(S * PS)
VarS = np.sum((S - ES) ** 2 * PS)
sec2_2_dice = scalars(ES=ES, VarS=VarS)
print(f"E(S) = {ES:.4f}, Var(S) = {VarS:.4f}")

# %% [markdown]
# ### Mean and variance of the sample mean
#
# R: 10,000 samples of 10 standard normal draws, `colMeans(samples)`. The
# sample averages should have mean 0 and variance $1/10$.

# %%
rng = np.random.default_rng(2)
n, reps = 10, 10000
avgs = pd.DataFrame({"avg": rng.standard_normal((reps, n)).mean(axis=1)})
avgs.to_csv(SIM / "ch02_avgs.csv", index=False)
sec2_2_avgs = summ(avgs, ["avg"])
print(f"mean {avgs.avg.mean():.5f}, variance {avgs.avg.var():.5f} (theory 0.1)")

plt.hist(avgs.avg, bins=20, density=True, color="steelblue")
x = np.linspace(-1.5, 1.5, 300)
plt.plot(x, stats.norm.pdf(x, scale=1 / np.sqrt(n)), color="red", lw=2)
plt.title("Histogram of Sample Averages")
plt.show()

# %% [markdown]
# ### A chi-squared variable as a sum of squared normals
#
# R: `Z <- replicate(reps, rnorm(DF)); X <- colSums(Z^2)` with three degrees
# of freedom: mean 3, variance 6.

# %%
rng = np.random.default_rng(3)
chisq = pd.DataFrame({"X": (rng.standard_normal((10000, 3)) ** 2).sum(axis=1)})
chisq.to_csv(SIM / "ch02_chisq.csv", index=False)
sec2_2_chisq = summ(chisq, ["X"])
print(f"mean {chisq.X.mean():.4f}, variance {chisq.X.var():.4f} (theory 3 and 6)")

# %% [markdown]
# ### The law of large numbers: 30,000 coin tosses
#
# R: `Y <- sample(0:1, N, replace = T); R <- cumsum(Y) / (1:N)`. The share
# of heads after 30,000 tosses is the mean of the tosses.

# %%
rng = np.random.default_rng(4)
coins = pd.DataFrame({"y": rng.integers(0, 2, size=30000).astype(float)})
coins.to_csv(SIM / "ch02_coins.csv", index=False)
sec2_2_lln = summ(coins, ["y"])
R = coins.y.cumsum() / np.arange(1, 30001)
plt.plot(R, color="steelblue")
plt.axhline(0.5, color="darkred", ls="--")
plt.ylim(0.3, 0.7)
plt.title("Converging Share of Heads in Repeated Coin Tossing")
plt.show()

# %% [markdown]
# ### The central limit theorem
#
# R: 10,000 samples of size $n = 5, 20, 75, 100$ from Bernoulli(0.5);
# the standardised sample mean $\sqrt{n}(\bar Y - 0.5)/0.5$ approaches
# $N(0, 1)$.

# %%
rng = np.random.default_rng(123)
clt = pd.DataFrame({f"z{n}": np.sqrt(n) * (rng.binomial(1, 0.5, size=(10000, n)).mean(axis=1) - 0.5) / 0.5
                    for n in (5, 20, 75, 100)})
clt.to_csv(SIM / "ch02_clt.csv", index=False)
sec2_2_clt = summ(clt, list(clt.columns))
print(sp.sumstats(clt, stats=["mean", "sd", "min", "max"]))

fig, axs = plt.subplots(2, 2, figsize=(9, 6))
x = np.linspace(-3, 3, 300)
for ax, c in zip(axs.flat, clt.columns):
    ax.hist(clt[c], bins=40, density=True, color="steelblue")
    ax.plot(x, stats.norm.pdf(x), color="darkred", lw=2)
    ax.set(xlim=(-3, 3), ylim=(0, 0.8), xlabel=f"n = {c[1:]}")
plt.tight_layout()
plt.show()

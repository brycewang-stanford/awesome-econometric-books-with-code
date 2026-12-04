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
# # Chapter 12 — Review of Probability
#
# Doğan and Taşpınar, *Introduction to Econometrics with Python*
# ([online book](https://osmdogan.github.io/Python_Book/Chapter2-ReviewProbability.html)),
# the companion to Chapter 2 of Stock and Watson, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch12.do`](stata/ch12.do).
#
# This chapter is about probability distributions, not about data, so most of
# its numbers come from `scipy.stats` (distribution functions) and
# `scipy.integrate` (numerical integrals), as in the book: StatsPAI is an
# estimation library and has no distribution functions of its own. The Stata
# run checks each number with Stata's own functions (`normal()`,
# `invnormal()`, `chi2()`, `ttail()`, `F()`) and Mata's `Quadrature()`.
# The simulated sampling distributions at the end are summarised with
# `sp.sumstats`; their random draws are made here once (with the book's
# seeds) and written to a CSV file that the Stata run reads.
#
# Original code for this chapter:
# [`Chapter2-ReviewProbability.qmd`](original/Chapter2-ReviewProbability.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.stats as stats
from scipy.integrate import dblquad, quad
from scipy.optimize import brentq
import statspai as sp
from dg_data import CACHE
from dgfit import scalars, summ

SIM = CACHE / "sim"
SIM.mkdir(parents=True, exist_ok=True)

# %% [markdown]
# ## Probability distribution of a discrete random variable — Table 12.1
#
# $M$ is the number of times a wireless network connection fails while you
# write a term paper. Examples 12.6, 12.13 and 12.17: the probability of one
# or two failures, the cumulative distribution, the mean and the variance.

# %%
outcomes = np.array([0, 1, 2, 3, 4])
p = np.array([0.80, 0.10, 0.06, 0.03, 0.01])
cp = np.cumsum(p)
print(pd.DataFrame([outcomes, p, cp],
                   index=["Outcome", "Probability distribution", "Cumulative probability distribution"]))
EM = np.sum(outcomes * p)
VM = np.sum((outcomes - EM) ** 2 * p)
sec12_1_M = scalars(P12=p[1] + p[2], F0=cp[0], F1=cp[1], F2=cp[2], F3=cp[3], F4=cp[4],
                    mean=EM, var=VM, sd=np.sqrt(VM))
print(f"P(M = 1 or 2) = {p[1] + p[2]:.2f}, E(M) = {EM:.2f}, var(M) = {VM:.4f}")

# %%
fig, axs = plt.subplots(1, 2, figsize=(9, 3.5))
axs[0].bar(outcomes, p, width=0.5, color="steelblue")
axs[0].set_xlabel("Number of failures")
axs[0].set_ylabel("Probability")
grid = np.arange(-1, 6)
yn = np.insert(cp, 0, 0)
axs[1].hlines(y=yn, xmin=grid[:-1], xmax=grid[1:], color="steelblue")
axs[1].scatter(grid[1:-1], cp, color="steelblue", s=20)
axs[1].set_xlabel("m")
axs[1].set_ylabel("F(m)")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Continuous random variables — Examples 12.12 and 12.15
#
# $f_Y(y) = 3/y^4$ for $y > 1$ is a density (it integrates to one) and
# $E(Y) = 3/2$.

# %%
integral, _ = quad(lambda z: 3 / z**4, 1, np.inf)
EY, _ = quad(lambda y: y * 3 / y**4, 1, np.inf)
sec12_2_quad = scalars(integral=integral, EY=EY)
print("Integration result:", integral, " E(Y):", EY)

# %% [markdown]
# ## Skewness and kurtosis of a Bernoulli variable — Example 12.18
#
# With $p = 0.7$ the skewness is $-0.872$ and the kurtosis $1.762$. The book
# then draws 1,000 Bernoulli(0.7) variables without a seed; here the seed is
# fixed, and the sample shares, skewness and kurtosis of the draws come from
# `sp.sumstats` (Stata: `summarize g, detail`).

# %%
pb = 0.7
skew = pb * (1 - pb) * (1 - 2 * pb) / (pb * (1 - pb)) ** 1.5
kurt = ((-pb) ** 4 * (1 - pb) + (1 - pb) ** 4 * pb) / (pb * (1 - pb)) ** 2
sec12_3_bernoulli = scalars(skewness=skew, kurtosis=kurt)

np.random.seed(123)
g = pd.DataFrame({"g": np.random.binomial(1, 0.7, 1000)})
g.to_csv(SIM / "ch12_bernoulli.csv", index=False)
draws = sp.sumstats(g, vars=["g"], stats=["n", "mean", "sd", "skewness", "kurtosis"], output="numeric")
print(draws)
sec12_3_draws = scalars(mean=draws.loc["g", "Mean"], sd=draws.loc["g", "Std. Dev."],
                        skewness=draws.loc["g", "Skewness"], kurtosis=draws.loc["g", "Kurtosis"])

# %%
values, counts = np.unique(g.g, return_counts=True)
fig, ax = plt.subplots(figsize=(5, 3))
ax.stem(values, counts / len(g), linefmt="steelblue", markerfmt="o", basefmt=" ")
ax.set_xticks([0, 1])
ax.set_xlabel("Value")
ax.set_ylabel("Probability")
plt.show()

# %% [markdown]
# ## Quantiles — Example 12.19
#
# The median of $Y$ with CDF $1 - (4.5 / (4.5 + y))^3$ solves
# $F(q_{0.5}) = 0.5$: $q_{0.5} \approx 1.17$.

# %%
F = lambda y: 1 - (4.5 / (4.5 + y)) ** 3
median = brentq(lambda y: F(y) - 0.5, 0, 10, xtol=1e-14)
sec12_4_median = median
print(f"median = {median:.4f}")

# %% [markdown]
# ## Joint, marginal and conditional distributions — Table 12.2
#
# $X$ = 0 on a rainy day, $Y$ = 0 for a long commute. Examples 12.20–12.22
# and 12.9: marginal probabilities, the joint CDF at (0, 1), the conditional
# probabilities and the conditional mean and variance of $Y$ given $X = 1$;
# then the covariance and correlation of Key Concept 12.4.

# %%
joint = pd.DataFrame([[0.15, 0.07], [0.15, 0.63]], index=["Y=0", "Y=1"], columns=["X=0", "X=1"])
print(joint.assign(Total=joint.sum(axis=1)))
PX = joint.sum(axis=0).to_numpy()  # P(X = 0), P(X = 1)
PY = joint.sum(axis=1).to_numpy()  # P(Y = 0), P(Y = 1)
J = joint.to_numpy()               # J[y, x]
EY_X1 = 1 * J[1, 1] / PX[1]
VY_X1 = (1 - EY_X1) ** 2 * J[1, 1] / PX[1] + (0 - EY_X1) ** 2 * J[0, 1] / PX[1]
EX_, EY_ = PX[1], PY[1]
cov = sum(x * y * J[y, x] for x in (0, 1) for y in (0, 1)) - EX_ * EY_
corr = cov / np.sqrt(EX_ * (1 - EX_) * EY_ * (1 - EY_))
sec12_5_joint = scalars(PX0=PX[0], PY0=PY[0], F01=J[0, 0] + J[1, 0], PY1_X0=J[1, 0] / PX[0],
                        PX1_Y1=J[1, 1] / PY[1], EY_X1=EY_X1, VY_X1=VY_X1, cov=cov, corr=corr)
print(f"P(Y=1|X=0) = {J[1, 0] / PX[0]:.2f}, P(X=1|Y=1) = {J[1, 1] / PY[1]:.2f}, "
      f"E(Y|X=1) = {EY_X1:.2f}, var(Y|X=1) = {VY_X1:.2f}")

# %% [markdown]
# ## A joint CDF by double integration — Example 12.23
#
# $f(x, y) = 30 x y^2$ on $x - 1 \le y \le 1 - x$, $0 \le x \le 1$;
# $F_{X,Y}(0.5, 0.5) = 9/16$.

# %%
F55, _ = dblquad(lambda y, x: 30 * x * y**2, 0, 0.5, lambda x: x - 1, lambda x: 0.5)
sec12_6_dblquad = F55
print("Joint CDF F_{X,Y}(0.5, 0.5):", F55)

# %% [markdown]
# ## Commonly used distributions — Examples 12.26–12.29
#
# Note: the book says $P(Y \ge 2)$ for $Y \sim N(0, 1)$ is larger than
# $P(X \ge 2)$ for $X \sim t_5$; the numbers show the opposite (0.0228 <
# 0.0510): the $t$ distribution has more mass in its tails.

# %%
# Stata: normal((0.75-0.35)/1.5) - normal((-0.5-0.35)/1.5); invnormal(0.025); invnormal(0.975);
#        chi2(3, 5); 1 - normal(2); ttail(5, 2); F(2, 10, 3)
sec12_7_dist = scalars(
    normal_interval=stats.norm.cdf(0.75, loc=0.35, scale=1.5) - stats.norm.cdf(-0.5, loc=0.35, scale=1.5),
    z025=stats.norm.ppf(0.025), z975=stats.norm.ppf(0.975),
    chi2_3_5=stats.chi2.cdf(5, df=3),
    norm_sf2=stats.norm.sf(2), t5_sf2=stats.t.sf(2, df=5),
    F_2_10_3=stats.f.cdf(3, dfn=2, dfd=10))
print(sec12_7_dist.params.round(4))

# %%
fig, axs = plt.subplots(1, 3, figsize=(12, 3))
y = np.arange(-5, 5, 0.01)
axs[0].plot(y, stats.norm.pdf(y, 0.35, 1.5), color="steelblue")
x = np.arange(-0.5, 0.75, 0.001)
axs[0].fill_between(x, stats.norm.pdf(x, 0.35, 1.5), color="lightblue")
axs[0].set_title("N(0.35, 2.25): P(-0.5 < Y ≤ 0.75)")
t = np.arange(-4, 4, 0.01)
for lab, dens in (("N(0,1)", stats.norm.pdf(t)), ("$t_1$", stats.t.pdf(t, 1)), ("$t_{10}$", stats.t.pdf(t, 10))):
    axs[1].plot(t, dens, label=lab)
axs[1].legend(frameon=False)
u = np.arange(0, 8, 0.01)
axs[2].plot(u, stats.f.pdf(u, 2, 10), color="steelblue")
axs[2].fill_between(np.arange(0, 3, 0.001), stats.f.pdf(np.arange(0, 3, 0.001), 2, 10), color="lightblue")
axs[2].set_title("F(2, 10): P(Y ≤ 3)")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## The law of large numbers — Figure 12.20
#
# 5,000 samples of $n \in \{2, 5, 25, 100\}$ Bernoulli(0.78) draws, with the
# book's seed (123). The number of successes in each sample is written to a
# CSV file for the Stata run; the sample average is that count over $n$.

# %%
P_SUCC, REPS = 0.78, 5000


def bernoulli_counts(sizes, seed):
    np.random.seed(seed)
    out = {}
    for n in sizes:
        out[f"k{n}"] = [stats.bernoulli.rvs(P_SUCC, size=n).sum() for _ in range(REPS)]
    return pd.DataFrame(out)


lln = bernoulli_counts([2, 5, 25, 100], 123)
lln.to_csv(SIM / "ch12_lln.csv", index=False)
for n in (2, 5, 25, 100):
    lln[f"ybar{n}"] = lln[f"k{n}"] / n
# Stata: summarize ybar2 ybar5 ybar25 ybar100, detail
sec12_8_lln = summ(lln, ["ybar2", "ybar5", "ybar25", "ybar100"])
print(sp.sumstats(lln, vars=["ybar2", "ybar5", "ybar25", "ybar100"], percentile_method="stata"))

# %%
fig, axs = plt.subplots(2, 2)
for ax, n in zip(axs.flatten(), (2, 5, 25, 100)):
    ax.hist(lln[f"ybar{n}"], density=True, color="steelblue")
    ax.axvline(P_SUCC, color="red", linestyle="--", linewidth=1.5)
    ax.set_xlim(0, 1)
    ax.set_xlabel(f"n = {n}")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## The central limit theorem — Figure 12.21
#
# The standardized sample average $\sqrt{n}(\bar Y - p)/\sqrt{p(1-p)}$ for
# $n \in \{50, 100, 500, 1000\}$, again from the book's seed.

# %%
clt = bernoulli_counts([50, 100, 500, 1000], 123)
clt.to_csv(SIM / "ch12_clt.csv", index=False)
for n in (50, 100, 500, 1000):
    clt[f"z{n}"] = np.sqrt(n) * (clt[f"k{n}"] / n - P_SUCC) / np.sqrt(P_SUCC * (1 - P_SUCC))
# Stata: summarize z50 z100 z500 z1000, detail
sec12_9_clt = summ(clt, ["z50", "z100", "z500", "z1000"])

# %%
fig, axs = plt.subplots(2, 2)
grid = np.linspace(-3, 3, 100)
for ax, n in zip(axs.flatten(), (50, 100, 500, 1000)):
    ax.hist(clt[f"z{n}"], bins=100, density=True, color="steelblue")
    ax.plot(grid, stats.norm.pdf(grid), "k", linewidth=1.5)
    ax.set_xlim(-3, 3)
    ax.set_ylim(0, 1)
    ax.set_xlabel(f"n = {n}")
plt.tight_layout()
plt.show()

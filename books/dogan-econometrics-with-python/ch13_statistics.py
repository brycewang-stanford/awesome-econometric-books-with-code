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
# # Chapter 13 — Review of Statistics
#
# Doğan and Taşpınar, *Introduction to Econometrics with Python*
# ([online book](https://osmdogan.github.io/Python_Book/Chapter3-ReviewStatistics.html)),
# the companion to Chapter 3 of Stock and Watson, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch13.do`](stata/ch13.do).
#
# Simulations draw their random numbers here, with the book's seeds, and
# write them to a CSV file that the Stata run reads, so both sides summarise
# the same samples. The exception is the coverage of confidence intervals
# (Table 13.1): 9 × 5,000 samples of up to 500 draws are too many to share,
# so Stata draws its own and the two coverage rates are compared within
# Monte Carlo error (🎲).
#
# Original code for this chapter:
# [`Chapter3-ReviewStatistics.qmd`](original/Chapter3-ReviewStatistics.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from dg_data import CACHE, read
from dgfit import scalars, summ

SIM = CACHE / "sim"
SIM.mkdir(parents=True, exist_ok=True)

# %% [markdown]
# ## Estimators and their properties — Example 13.3 and Figure 13.1
#
# Four unbiased estimators of $m$ from three $\chi^2_3$ draws: $\hat m_1 =
# Y_1$, $\hat m_2 = (Y_1 + Y_2)/2$, $\hat m_3 = (Y_1 + 2Y_2)/3$ and $\hat
# m_4 = \bar Y$, with variances $2m$, $m$, $10m/9$ and $6m/9$ (6, 3, 3.33
# and 2 for $m = 3$).

# %%
np.random.seed(12345)
R, m = 1000, 3
est = pd.DataFrame([np.random.chisquare(df=m, size=3) for _ in range(R)], columns=["y1", "y2", "y3"])
est.to_csv(SIM / "ch13_estimators.csv", index=False)
est["m1"] = est.y1
est["m2"] = (est.y1 + est.y2) / 2
est["m3"] = (est.y1 + 2 * est.y2) / 3
est["m4"] = (est.y1 + est.y2 + est.y3) / 3
# Stata: summarize m1 m2 m3 m4, detail
sec13_1_estimators = summ(est, ["m1", "m2", "m3", "m4"])
print(sp.sumstats(est, vars=["m1", "m2", "m3", "m4"], stats=["n", "mean", "variance"]))

# %%
fig, axs = plt.subplots(2, 2)
for ax, k in zip(axs.flatten(), ("m1", "m2", "m3", "m4")):
    ax.hist(est[k], bins=30, color="steelblue", edgecolor="black")
    ax.axvline(est[k].mean(), color="red", linestyle="--", linewidth=1.5, label=f"Mean = {est[k].mean():.2f}")
    ax.set_xlim(0, 18)
    ax.legend(frameon=False)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## The sample variance — Example 13.4 and Figure 13.2
#
# 1,000 sample variances of $n \in \{30, 100, 200, 500\}$ draws from
# $\chi^2_4$ (population variance 8), seed 45 as in the book. The sample
# standard deviation of each sample comes from `sp.collapse` (Stata:
# `collapse (sd) s = y, by(n rep)`).

# %%
np.random.seed(45)
rows = []
for n in (30, 100, 200, 500):
    for rep in range(1, 1001):
        rows.append(pd.DataFrame({"n": n, "rep": rep, "y": stats.chi2.rvs(df=4, size=n)}))
var_draws = pd.concat(rows, ignore_index=True)
var_draws.to_csv(SIM / "ch13_variance.csv", index=False)

s = sp.collapse(var_draws, "(sd) s=y", by=["n", "rep"])
s["v"] = s.s ** 2
sv = s.pivot(index="rep", columns="n", values="v")
sv.columns = [f"v{n}" for n in sv.columns]
# Stata: reshape wide v, i(rep) j(n); summarize v30 v100 v200 v500, detail
sec13_2_variance = summ(sv, ["v30", "v100", "v200", "v500"])
print(sv.mean().round(3))

# %%
fig, axs = plt.subplots(2, 2)
for ax, n in zip(axs.flatten(), (30, 100, 200, 500)):
    v = sv[f"v{n}"]
    ax.hist(v, bins=30, color="steelblue", edgecolor="black")
    ax.axvline(v.mean(), color="red", linestyle="--", linewidth=1.5, label=f"Mean = {v.mean():.2f}")
    ax.set_xlim(0, 18)
    ax.set_xlabel(f"n = {n}")
    ax.legend(frameon=False)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Hypothesis tests — Examples 13.6 and 13.7
#
# The two-sided 5% critical values and the p-value of $t = 2$.

# %%
# Stata: invnormal(0.025), invnormal(0.975), 2*normal(-2)
sec13_3_tests = scalars(left_critical=stats.norm.ppf(0.025), right_critical=stats.norm.ppf(0.975),
                        p_value=2 * stats.norm.cdf(-2))
print(sec13_3_tests.params.round(4))

# %% [markdown]
# ## Coverage of confidence intervals — Table 13.1
#
# The book's function, unchanged: the share of 5,000 intervals
# $\bar Y \pm 1.96\, s_Y/\sqrt{n}$ that contain $\mu_Y$.

# %%
def confidence_int(rvgen, n, nsim=5000, alpha=0.05, mu=None, seed=None, **kwargs):
    if seed is not None:
        np.random.seed(seed)
    results = np.zeros(len(n))
    for i in range(len(n)):
        CP = np.zeros(nsim)
        for j in range(nsim):
            x = rvgen(size=n[i], **kwargs)
            xbar = np.mean(x)
            s = np.std(x, ddof=1)
            lower = xbar - 1.96 * (s / np.sqrt(n[i]))
            upper = xbar + 1.96 * (s / np.sqrt(n[i]))
            CP[j] = 1 if (lower < mu < upper) else 0
        results[i] = np.mean(CP)
    return results


p1 = confidence_int(np.random.normal, n=[30, 100, 500], mu=0, loc=0, scale=1, seed=42)
p2 = confidence_int(np.random.chisquare, n=[30, 100, 500], mu=3, df=3, seed=42)
p3 = confidence_int(np.random.uniform, n=[30, 100, 500], mu=0.5, low=0, high=1, seed=42)
coverage = pd.DataFrame([p1, p2, p3], index=["Normal", "Chi-squared", "Uniform"],
                        columns=["n=30", "n=100", "n=500"])
print(coverage)

PARITY_MC = {}
for dist, row in zip(("normal", "chi2", "uniform"), (p1, p2, p3)):
    for n, value in zip((30, 100, 500), row):
        globals()[f"sec13_4_cover_{dist}_{n}"] = float(value)
        PARITY_MC[f"sec13_4_cover_{dist}_{n}"] = 5000

# %% [markdown]
# ## Comparing means — Table 13.2: the gender gap in earnings
#
# Average hourly earnings of college graduates by sex, 1996 and 2015, with
# `sp.ttest(..., by="female", unequal=True)` (Stata: `ttest ahe, by(female)
# unequal`). The standard error of the gap is
# $\sqrt{s_m^2/n_m + s_w^2/n_w}$; the book's interval uses 1.96, the
# Welch test uses Satterthwaite's degrees of freedom.
#
# Note: the book's text gives the 1996 and 2015 gaps as \$2.05 and \$4.19,
# which are the lower ends of the intervals; the gaps are \$2.57 and \$5.02,
# as its Table 13.2 shows.

# %%
cps = read("CPS96_15.xlsx")
cps = cps[cps.bachelor == 1]
rows = []
for year in (1996, 2015):
    tt = sp.ttest(cps[cps.year == year], "ahe", by="female", unequal=True)
    gm, gw = tt.groups.iloc[0], tt.groups.iloc[1]  # female = 0, 1
    gap, se = tt.estimate, tt.se
    globals()[f"sec13_5_gap_{year}"] = scalars(
        Y_bar_m=gm["mean"], s_m=gm["sd"], n_m=gm["n"], Y_bar_w=gw["mean"], s_w=gw["sd"], n_w=gw["n"],
        gap=gap, se=se, ci_l=gap - 1.96 * se, ci_u=gap + 1.96 * se,
        t=tt.statistic, df=tt.df, p=tt.pvalue)
    rows.append([year, gm["mean"], gm["sd"], gm["n"], gw["mean"], gw["sd"], gw["n"], gap, se,
                 gap - 1.96 * se, gap + 1.96 * se])
print(pd.DataFrame(rows, columns=["Year", "Y_bar_m", "s_m", "n_m", "Y_bar_w", "s_w", "n_w", "Gap",
                                  "SE(GAP)", "CI_Lower", "CI_Upper"]).round(3).to_string(index=False))

# %% [markdown]
# ## Scatterplots, sample covariance and correlation — Figure 13.5, Example 13.8

# %%
CAschool = read("caschool.csv")
fig, ax = plt.subplots(figsize=(5.5, 3.5))
ax.scatter(CAschool.str, CAschool.testscr, color="steelblue", s=15)
ax.set_xlabel("Student–teacher ratio")
ax.set_ylabel("Test score")
plt.show()

# %%
# X = 1.5 + 0.5 Z: cov(X, Z) = 0.5 and corr(X, Z) = 1.
np.random.seed(42)
Z = np.random.normal(loc=0, scale=1, size=500)
xz = pd.DataFrame({"z": Z})
xz.to_csv(SIM / "ch13_xz.csv", index=False)
xz["x"] = 1.5 + 0.5 * xz.z
# Stata: correlate x z, covariance; correlate x z
# sp.pwcorr has no covariance option; sp.stata runs Stata's own syntax.
s_XZ = sp.stata("correlate x z, covariance", data=xz).loc["x", "z"]
r_XZ = sp.pwcorr(xz, vars=["x", "z"], output="dataframe").loc["x", "z"]
sec13_6_xz = scalars(cov=s_XZ, corr=r_XZ)
print("Sample covariance between X and Z:", np.round(s_XZ, 4))
print("Sample correlation coefficient between X and Z:", np.round(r_XZ, 4))

# %% [markdown]
# ## Four hypothetical data sets — Figure 13.6
#
# The book plots them; here their sample correlations are also computed
# (population correlations 0.8, -0.8, 0 and 0).

# %%
np.random.seed(45)
data1 = np.random.multivariate_normal([0, 0], [[2, 2], [2, 3]], 100)
data2 = np.random.multivariate_normal([0, 0], [[2, -2], [-2, 3]], 100)
data3 = np.random.multivariate_normal([0, 0], [[1, 0], [0, 1]], 100)
X = np.arange(-3, 3, 0.01)
Y = -X**2 + np.random.normal(size=len(X))
data4 = np.column_stack((X, Y))
four = pd.concat([pd.DataFrame(d, columns=["x", "y"]).assign(set=k)
                  for k, d in enumerate((data1, data2, data3, data4), start=1)], ignore_index=True)
four.to_csv(SIM / "ch13_four.csv", index=False)
# Stata: correlate x y if set == k
sec13_7_corr = scalars(**{f"corr{k}": sp.pwcorr(four[four.set == k], vars=["x", "y"],
                                                 output="dataframe").loc["x", "y"] for k in range(1, 5)})
print(sec13_7_corr.params.round(3))

fig, axs = plt.subplots(2, 2)
for ax, k, title in zip(axs.flatten(), range(1, 5), ("0.8", "-0.8", "0", "0")):
    d = four[four.set == k]
    ax.scatter(d.x, d.y, color="steelblue", s=15)
    ax.set_title(f"Correlation = {title}")
plt.tight_layout()
plt.show()

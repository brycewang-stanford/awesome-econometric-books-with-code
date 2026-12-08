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
# # Chapter 1 — Uncertainty
#
# Matt Taddy, *Business Data Science* (McGraw-Hill, 2019), Chapter 1,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch01.do`](stata/ch01.do) is the Stata reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata reference |
# |---|---|---|
# | `mean(spend)`, `var(spend)/n` | pandas | `summarize` |
# | `glm(log(spend) ~ broadband + anychildren)` | `sp.regress` | `regress` |
# | `glm(log(spend) ~ . - id)` | `sp.regress` with `C(race) + C(region)` | `regress ... i.race i.region` |
# | nonparametric bootstrap (`sample.int(n, replace=TRUE)` in a loop) | `sp.bootstrap` | – (random draws) |
# | `fdr_cut(pvals, q)` (Benjamini–Hochberg) | `sp.adjust_pvalues(method="bh")` | the step-up rule written out in the do-file |
#
# **How the numbers compare with the book's.** The data are the book's, so
# the regressions and the false-discovery cut-offs reproduce the printed
# numbers. The bootstraps draw their own random resamples (NumPy here, R's
# generator in the book): their standard errors are close to the book's,
# not equal, and are not compared with Stata, whose `bootstrap` draws
# others.
#
# **Not covered:** the Beta–binomial updating picture (`betabayes.R`, a
# simulation drawn for a figure).
#
# Original code for this chapter:
# [`web-browsers.R`](original/examples/web-browsers.R),
# [`lipids.R`](original/examples/lipids.R),
# [`betabayes.R`](original/examples/betabayes.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bds_data import read
from bdsfit import nums

# %% [markdown]
# ## 1.1 Online spending: the sampling distribution of a mean
#
# Total online spending of 10,000 households (comScore). The book's first
# numbers are the sample size, the mean and the variance of the mean.

# %%
browser = read("web-browsers.csv")
browser["lspend"] = np.log(browser["spend"])
n = len(browser)
xbar = browser["spend"].mean()
xbse = browser["spend"].std() / np.sqrt(n)
sec1_1_mean = nums(n=n, mean=xbar, var_mean=browser["spend"].var() / n)
print(f"n = {n}, mean = {xbar:.2f}, var(mean) = {browser['spend'].var() / n:.2f}, se = {xbse:.2f}")

plt.hist(browser["lspend"], bins=30, density=True, color="gray")
plt.xlabel("log total online spend")
plt.show()

# %% [markdown]
# The nonparametric bootstrap: resample the households with replacement
# 10,000 times and look at the spread of the resampled means. The book's
# loop is `sp.bootstrap`; its standard error is close to the analytic one
# (`xbse`). Random resamples: not compared with Stata.

# %%
boot_mean = sp.bootstrap(browser, lambda d: d["spend"].mean(), n_boot=10_000, seed=1)
print(f"bootstrap se {boot_mean.se:.2f} vs analytic {xbse:.2f}")
xx = np.linspace(1650, 2250, 1000)
plt.hist(boot_mean.boot_distribution, bins=40, density=True, color="gray")
plt.plot(xx, np.exp(-0.5 * ((xx - xbar) / xbse) ** 2) / (xbse * np.sqrt(2 * np.pi)), color="royalblue")
plt.xlabel("average total online spend")
plt.show()

# %% [markdown]
# The parametric bootstrap draws new samples from the fitted normal
# distribution, and a small subsample shows that the sample standard
# deviation is biased; the bootstrap estimates that bias. These are
# simulations (shown, not compared).

# %%
rng = np.random.default_rng(2)
sig2 = browser["spend"].var()
mus = np.array([rng.normal(xbar, np.sqrt(sig2), 10_000).mean() for _ in range(10_000)])
print(f"parametric bootstrap se {mus.std(ddof=1):.2f} vs sqrt(sig2/1e4) {np.sqrt(sig2 / 1e4):.2f}")
smallsamp = browser["spend"].to_numpy()[rng.choice(n, 100, replace=False)]
s = smallsamp.std(ddof=1)
boot_sd = sp.bootstrap(pd.DataFrame({"x": smallsamp}), lambda d: d["x"].std(ddof=1), n_boot=10_000, seed=3)
eb = boot_sd.boot_distribution - s
print(f"s = {s:.1f}, sd(spend) = {browser['spend'].std():.1f}, mean bootstrap error {eb.mean():.1f}, "
      f"90% error interval {np.quantile(eb, [0.05, 0.95]).round(1)}")

# %% [markdown]
# ## 1.2 Uncertainty about regression coefficients
#
# `glm(log(spend) ~ broadband + anychildren)` is least squares; its standard
# errors are the usual ones.

# %%
sec1_2_reg = sp.regress("lspend ~ broadband + anychildren", data=browser)
print(sec1_2_reg.summary())

# %% [markdown]
# The bootstrap of the two coefficients (1,000 resamples), their correlation
# and the distribution of the broadband multiplier `exp(b)`. Shown, not
# compared.

# %%
boot_reg = sp.bootstrap(browser, lambda d: sp.regress("lspend ~ broadband + anychildren", data=d),
                        n_boot=1000, seed=4)
betas = pd.DataFrame(boot_reg.model_info["boot_distribution"], columns=boot_reg.params.index)
print(pd.DataFrame({"estimate": sec1_2_reg.params, "OLS se": sec1_2_reg.std_errors,
                    "bootstrap se": boot_reg.std_errors}))
print(f"corr(broadband, anychildren) over the resamples: "
      f"{betas['broadband'].corr(betas['anychildren']):.3f}")
plt.hist(np.exp(betas["broadband"]), bins=30, density=True, color="gray")
plt.xlabel("broadband multiplier")
plt.show()

# %% [markdown]
# ## 1.3 False discovery rate control
#
# Regress log spending on every household characteristic (`. - id`): nine
# coefficients. R codes `race` and `region` as factors with the first level
# (alphabetical) as the base, as `C()` and Stata's `i.` do.

# %%
sec1_3_spendy = sp.regress("lspend ~ C(race) + C(region) + anychildren + broadband + hispanic",
                           data=browser)
pval = sec1_3_spendy.pvalues.drop("Intercept")
print(sec1_3_spendy.params.round(2))

# %% [markdown]
# The book plots the ordered p-values against the line `q k / N` with
# `q = 0.1`: the Benjamini–Hochberg rule rejects every hypothesis up to the
# largest `k` whose p-value lies under the line. `sp.adjust_pvalues` gives
# the BH-adjusted p-values; the discoveries at FDR `q` are those with an
# adjusted p-value of at most `q`, and the cut-off is the largest p-value
# among them.


# %%
def bh_cut(p, q):
    """Number of discoveries and the p-value cut-off at FDR q (BH, from sp.adjust_pvalues)."""
    p = np.asarray(p, float)
    p = p[~np.isnan(p)]
    disc = sp.adjust_pvalues(p, method="bh") <= q
    return int(disc.sum()), float(p[disc].max()) if disc.any() else 0.0


k, alpha = bh_cut(pval, 0.1)
sec1_3_bh = nums(discoveries=k, cutoff=alpha)
print(f"{k} discoveries at FDR 0.1 (p-value cut-off {alpha:.4g})")
ps = np.sort(pval.to_numpy())
plt.scatter(np.arange(1, 10), ps, color=["red" if p <= alpha else "black" for p in ps])
plt.plot([0, 9], [0, 0.1], color="gray")
plt.xlabel("rank")
plt.ylabel("p-value")
plt.show()

# %% [markdown]
# ## 1.3 The genetic example: 2.4 million tests
#
# `lipids.R` reads the p-values of the Global Lipids Genetics Consortium's
# genome-wide association study of LDL cholesterol (Willer et al. 2013, the
# file `jointGwasMc_LDL.txt`, downloaded from the consortium's page). The
# book's `fdr_cut` is the BH rule with `q k / N`. Cut-offs at FDR 10%, 1%
# and 0.1%.

# %%
lipids = read("lipids")
pv = lipids["P-value"].to_numpy(dtype=float)
out = {}
for q, tag in [(0.1, "10"), (0.01, "1"), (0.001, "01")]:
    k, alpha = bh_cut(pv, q)
    out[f"n{tag}"], out[f"cut{tag}"] = k, alpha
    print(f"FDR {q:g}: cut-off {alpha:.4g}, {k} discoveries")
sec1_3_lipids = nums(**out)
plt.hist(pv[~np.isnan(pv)], bins=50, density=True, color="gray")
plt.xlabel("p-values")
plt.show()

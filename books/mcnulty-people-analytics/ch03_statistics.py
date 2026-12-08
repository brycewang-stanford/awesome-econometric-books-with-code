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
# # Chapter 3 — Statistics foundations
#
# McNulty, *Handbook of Regression Modeling in People Analytics* (2nd ed.),
# Chapter 3, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch03.do`](stata/ch03.do).
#
# | Book's code (R) | StatsPAI | Stata |
# |---|---|---|
# | `mean`, `var`, `sd` with `na.rm = TRUE` | `sp.sumstats(..., output="numeric")` | `summarize` |
# | `cov(..., use = "complete.obs")` | pandas | `correlate, covariance` |
# | `cor(...)`, `cor(..., method = "spearman" / "kendall")` | `sp.pwcorr(output="dataframe")`, `sp.spearman`, `sp.ktau` | `pwcorr`, `spearman`, `ktau` (τ-b) |
# | `sample(custrate, 100)`; `mean ± qt(0.975, n-1) * se` | `sp.ttest(sample, "customer_rate")` | `ttest customer_rate == 0` |
# | `t.test(perf4$sales, perf1$sales)` (Welch) | `sp.ttest(d, "sales", by="performance", unequal=True)` | `ttest sales, by(performance) unequal` |
# | `cor.test(sales, customer_rate)` | r from `sp.pwcorr`; t, p and the Fisher-z interval from r | `pwcorr, sig`; Fisher z |
# | `chisq.test(table(promoted, performance))` | `sp.tab(d, "promoted", "performance")` | `tabulate promoted performance, chi2` |
#
# **The random sample.** The confidence interval for the mean customer
# rating uses a sample of 100 of the 350 ratings (`set.seed(123);
# sample(custrate, 100)`). R's random numbers cannot be drawn in NumPy, so
# the sample is drawn once with a fixed NumPy seed (`draws("custrate100")`
# in [`hrpa_data.py`](hrpa_data.py)) and Stata reads the same 100 rows;
# the interval therefore differs from the book's printed one, while
# StatsPAI and Stata agree on it.
#
# **Not covered.** The simulated sampling distributions of the mean
# (a figure of 9 histograms) and the plots.
#
# Original code for this chapter:
# [`primer_stats.qmd`, lines 15–531](original/primer_stats.qmd#L15-L531)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
from scipy import stats

import statspai as sp
from hrpa_data import draws, read
from mpfit import scalars

salespeople = read("salespeople")      # 351 rows, 3 missing values

# %% [markdown]
# ## Means, variances and standard deviations (`na.rm = TRUE`)
#
# ```r
# mean(salespeople$sales, na.rm = TRUE); var(salespeople$sales, na.rm = TRUE)
# ```
#
# The population variance and standard deviation multiply by (n−1)/n.
# Stata: `summarize sales` (`r(mean)`, `r(Var)`, `r(sd)`).

# %%
s = sp.sumstats(salespeople, vars=["sales", "promoted", "performance"],
                stats=["mean", "variance", "sd", "n"], output="numeric")
print(s)
n = s.loc["sales", "N"]
ex3_1 = scalars(mean_sales=s.loc["sales", "Mean"], mean_promoted=s.loc["promoted", "Mean"],
                mean_performance=s.loc["performance", "Mean"],
                var_sales=s.loc["sales", "Variance"], sd_sales=s.loc["sales", "Std. Dev."],
                popvar_sales=(n - 1) / n * s.loc["sales", "Variance"],
                popsd_sales=np.sqrt((n - 1) / n) * s.loc["sales", "Std. Dev."])
ex3_1

# %% [markdown]
# ## Covariance and correlation
#
# ```r
# cov(salespeople$sales, salespeople$customer_rate, use = "complete.obs")
# cor(salespeople$sales, salespeople$customer_rate, use = "complete.obs")
# cor(salespeople$sales, salespeople$promoted, use = "complete.obs")
# cor(salespeople$sales, salespeople$performance, method = "spearman" / "kendall", use = "complete.obs")
# ```
#
# Stata: `correlate sales customer_rate, covariance`; `pwcorr`;
# `spearman sales performance`; `ktau sales performance` (R's `kendall` is τ-b).

# %%
pair = salespeople[["sales", "customer_rate"]].dropna()
cov = pair.cov().iloc[0, 1]
r = sp.pwcorr(salespeople, ["sales", "customer_rate", "promoted"], output="dataframe")
print(r)
cc = salespeople.dropna()
rho = sp.spearman(cc, "sales", "performance")
tau = sp.ktau(cc, "sales", "performance")
print(rho, tau, sep="\n")
ex3_2 = scalars(cov=cov, popcov=(len(pair) - 1) / len(pair) * cov,
                r_sales_custrate=r.loc["sales", "customer_rate"],
                r_sales_promoted=r.loc["sales", "promoted"],
                spearman=rho.statistic, kendall_b=tau.statistic)    # the statistic is τ-b; `estimates` holds only τ-a
ex3_2

# %% [markdown]
# ## Confidence interval for a mean, from a sample of 100 ratings
#
# ```r
# set.seed(123); custrate <- na.omit(salespeople$customer_rate)
# sample_custrate <- sample(custrate, 100)
# sample_mean ± qt(0.975, 99) * sd(sample_custrate) / sqrt(100)
# ```
#
# Stata: `ttest customer_rate == 0` on the same 100 rows (`r(mu_1)`,
# `r(se)`, `r(lb)`, `r(ub)`).

# %%
sample = draws("custrate100")
t1 = sp.ttest(sample, "customer_rate")
print(t1)
ex3_3 = scalars(mean=t1.estimate, se=t1.se, lower=t1.ci[0], upper=t1.ci[1])
ex3_3

# %% [markdown]
# ## Welch t test: sales of performance group 4 against group 1
#
# ```r
# t.test(perf4$sales, perf1$sales)      # t = 4.6295, df = 100.98
# ```
#
# Stata: `ttest sales if inlist(performance, 1, 4), by(performance) unequal`
# (Satterthwaite degrees of freedom; the difference is group 1 minus group 4).

# %%
d14 = salespeople[salespeople.performance.isin([1, 4])]
tw = sp.ttest(d14, "sales", by="performance", unequal=True)
print(tw)
ex3_4 = scalars(diff=tw.estimate, se=tw.se, t=tw.statistic, df=tw.df, p=tw.pvalue)
ex3_4

# %% [markdown]
# ## Testing a correlation: `cor.test(sales, customer_rate)`
#
# After dropping incomplete rows (n = 350): t = r √(n−2) / √(1−r²) on n − 2
# degrees of freedom, and the 95% interval by Fisher's z, as `cor.test`
# computes them. StatsPAI's `pwcorr` returns r but neither the test nor
# the interval, so these are computed from its r.

# %%
cc = salespeople.dropna()
r_cc = sp.pwcorr(cc, ["sales", "customer_rate"], output="dataframe").loc["sales", "customer_rate"]
n = len(cc)
t_star = r_cc * np.sqrt(n - 2) / np.sqrt(1 - r_cc**2)
z, h = np.arctanh(r_cc), stats.norm.ppf(0.975) / np.sqrt(n - 3)
ex3_5 = scalars(r=r_cc, t=t_star, p=2 * stats.t.sf(abs(t_star), n - 2),
                lower=np.tanh(z - h), upper=np.tanh(z + h))
ex3_5

# %% [markdown]
# ## χ² test of independence of promotion and performance
#
# ```r
# contingency <- table(salespeople$promoted, salespeople$performance)
# pchisq(chi_sq_stat, df = 3, lower.tail = FALSE)
# ```
#
# Stata: `tabulate promoted performance, chi2` (`r(chi2)`, `r(p)`).
# `sp.tab` prints Pearson's χ² but returns it only as text, so the
# statistic is read from its printed table.

# %%
import re

text = sp.tab(cc, "promoted", "performance")
print(text)
chi2 = float(re.search(r"chi2\((\d+)\) = ([0-9.]+)", text).group(2))
ex3_6 = scalars(chi2=chi2, p=stats.chi2.sf(chi2, 3))
ex3_6

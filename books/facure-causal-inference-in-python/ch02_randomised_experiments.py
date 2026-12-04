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
# # Chapter 2 — Randomized Experiments and Stats Review
#
# Facure, *Causal Inference in Python* (O'Reilly, 2023), Chapter 2, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch02.do`](stata/ch02.do).
#
# A cross-sell e-mail experiment: 323 customers were randomly sent a short
# e-mail, a long e-mail or none. The book checks balance, then builds
# standard errors, confidence intervals and a test of the difference by
# hand; `sp.ttest` gives the same numbers.
#
# Original code for this chapter:
# [`02-Randomised-Experiments-and-Stats-Review.ipynb`](original/causal-inference-in-python/02-Randomised-Experiments-and-Stats-Review.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from cip_data import read, save_sim
from cipfit import scalars

# %%
data = read("cross_sell_email.csv")
print(data.groupby(["cross_sell_email"]).mean())

# %% [markdown]
# ## An A/B testing example: balance
#
# Means by group and the normalised differences against the group without
# e-mail, `(mu - mu_no_email) / sqrt((var + var_no_email) / 2)`.
#
# ```stata
# summarize gender age conversion if cross_sell_email == "long"   // and so on
# ```

# %%
X = ["gender", "age"]
mu = data.groupby("cross_sell_email")[X + ["conversion"]].mean()
var = data.groupby("cross_sell_email")[X].var()
norm_diff = ((mu[X] - mu.loc["no_email", X]) / np.sqrt((var + var.loc["no_email"]) / 2))
print(norm_diff)
ex2_1 = scalars(**{f"{c}_{g}": mu.loc[g, c] for g in mu.index for c in mu.columns})
ex2_2 = scalars(**{f"{c}_{g}": norm_diff.loc[g, c] for g in ["long", "short"] for c in X})

# %% [markdown]
# ## The standard error of the estimates
#
# The standard error of a mean is the one-sample `ttest` standard error.
#
# ```stata
# ttest conversion == 0 if cross_sell_email == "short"
# ```

# %%
groups = {g: data.query(f"cross_sell_email=='{g}'") for g in ["short", "long", "no_email"]}
one = {g: sp.ttest(d, "conversion") for g, d in groups.items()}
for g, r in one.items():
    print(f"SE for {g}:", r.se)
ex2_3 = scalars(**{f"mean_{g}": r.estimate for g, r in one.items()},
                **{f"se_{g}": r.se for g, r in one.items()})

# %% [markdown]
# ## Confidence intervals
#
# The book's intervals are mean ± 2 SE (95%) and mean ± 2.576 SE (99%).
# A simulation of 10,000 experiments with n = 100 and a conversion rate of
# 8% shows the sampling distribution of the mean; its draws are NumPy's and
# are not compared.

# %%
z99 = np.abs(stats.norm.ppf((1 - .99) / 2))
short = one["short"]
ex2_4 = scalars(**{f"lo95_{g}": r.estimate - 2 * r.se for g, r in one.items()},
                **{f"hi95_{g}": r.estimate + 2 * r.se for g, r in one.items()},
                lo99_short=short.estimate - z99 * short.se, hi99_short=short.estimate + z99 * short.se,
                z99=z99)
print(ex2_4.params)

np.random.seed(42)
experiments = [np.random.binomial(1, 0.08, size=100).mean() for _ in range(10000)]
plt.figure(figsize=(10, 4))
freq, bins, img = plt.hist(experiments, bins=20, label="Experiment Means", color="0.6")
plt.vlines(0.08, ymin=0, ymax=freq.max(), linestyles="dashed", label="True Mean", color="0.3")
plt.legend()
plt.show()

# %% [markdown]
# ## Hypothesis testing
#
# The difference in conversion between the short e-mail and no e-mail, with
# the standard error `sqrt(se_1² + se_0²)`: the two-sample test with
# unequal variances. The book's p-value uses the normal distribution.
#
# ```stata
# ttest conversion if cross_sell_email != "long", by(cross_sell_email) unequal
# ```

# %%
diff = sp.ttest(data.query("cross_sell_email != 'long'"), "conversion", by="cross_sell_email",
                unequal=True, reverse=True)
print(diff)
diff_mu, diff_se = diff.estimate, diff.se
t_stat = diff_mu / diff_se
ex2_5 = scalars(diff=diff_mu, se=diff_se, lo95=diff_mu - 1.96 * diff_se, hi95=diff_mu + 1.96 * diff_se,
                lo95_shifted=diff_mu - 0.01 - 1.96 * diff_se, t=t_stat,
                p_normal=(1 - stats.norm.cdf(t_stat)) * 2, p_welch=diff.pvalue)
print(ex2_5.params)

# %% [markdown]
# ## Power and sample size
#
# Power of a test at 80% needs the effect to be 2.8 standard errors away
# from zero (`norm.cdf(0.84)`); the sample size for a detectable difference
# of 0.08 is `16 σ² / δ²`, with σ the standard deviation of conversion
# without e-mail.

# %%
ex2_6 = scalars(power=stats.norm.cdf(0.84),
                n=np.ceil(16 * (groups["no_email"]["conversion"].std() / 0.08) ** 2))
print(ex2_6.params)

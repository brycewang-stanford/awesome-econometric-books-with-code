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
# # Chapter 3 — Stats Review: The Most Dangerous Equation
#
# Facure, *Causal Inference for the Brave and True*,
# [Chapter 3](https://matheusfacure.github.io/python-causality-handbook/03-Stats-Review-The-Most-Dangerous-Equation.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# Standard errors, confidence intervals, z statistics and p-values for the
# online-classroom experiment. The book writes each formula out; here
# `sp.ttest` does the work (Stata `ttest`, `mean`). The book's intervals use
# the normal critical values (2, 1.96, `norm.ppf`), so they are rebuilt from
# the estimate and the standard error that `sp.ttest` reports.
#
# Original code for this chapter:
# [`03-Stats-Review-The-Most-Dangerous-Equation.ipynb`](original/causal-inference-for-the-brave-and-true/03-Stats-Review-The-Most-Dangerous-Equation.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from fb_data import read, save_sim
from fbfit import scalars

# %% [markdown]
# ## The ENEM schools
#
# The best and the worst schools are small: their averages are noisy.

# %%
df = read("enem_scores.csv")
print(df.sort_values(by="avg_score", ascending=False).head(10))

q_99 = np.quantile(df["avg_score"], .99)
q_01 = np.quantile(df["avg_score"], .01)
plot_data = (df.sample(10000, random_state=1)
             .assign(Group=lambda d: np.select([d["avg_score"] > q_99, d["avg_score"] < q_01],
                                               ["Top", "Bottom"], "Middle")))
plt.figure(figsize=(10, 5))
for g, c in (("Middle", "C0"), ("Top", "C1"), ("Bottom", "C2")):
    sub = plot_data[plot_data["Group"] == g]
    plt.scatter(sub["number_of_students"], sub["avg_score"], s=8, c=c, label=g)
plt.legend()
plt.title("ENEM Score by Number of Students in the School")
plt.show()

# %% [markdown]
# ## The standard error of a mean
#
# ```stata
# mean falsexam if format_ol == 1
# mean falsexam if format_ol == 0 & format_blended == 0
# ```

# %%
data = read("online_classroom.csv")
two_formats = data.query("format_blended==0")
online = sp.ttest(two_formats.query("format_ol==1"), "falsexam")
face_to_face = sp.ttest(two_formats.query("format_ol==0"), "falsexam")
print("SE for Online:", online.se)
print("SE for Face to Face:", face_to_face.se)
ex3_1 = scalars(mean_online=online.estimate, se_online=online.se,
                mean_f2f=face_to_face.estimate, se_f2f=face_to_face.se)

# %% [markdown]
# ## Confidence intervals
#
# The book simulates 10,000 experiments of 500 draws from N(74, 2²) to show
# the sampling distribution of the mean, then builds a 95% and a 99%
# interval from one experiment. NumPy's `std()` divides by n, so the book's
# standard error does too.

# %%
true_std, true_mean = 2, 74


def run_experiment():
    return np.random.normal(true_mean, true_std, 500)


np.random.seed(42)
plt.figure(figsize=(8, 5))
freq, bins, img = plt.hist([run_experiment().mean() for _ in range(10000)], bins=40,
                           label="Experiment Means")
plt.vlines(true_mean, ymin=0, ymax=freq.max(), linestyles="dashed", label="True Mean", color="orange")
plt.legend()
plt.show()

np.random.seed(321)
exp_data = run_experiment()
save_sim(pd.DataFrame({"x": exp_data}), "ch03_experiment.csv")
exp_se = exp_data.std() / np.sqrt(len(exp_data))   # ddof = 0, as in the book
exp_mu = exp_data.mean()
z99 = stats.norm.ppf(.995)
ex3_2 = scalars(mu=exp_mu, se=exp_se, lo95=exp_mu - 2 * exp_se, hi95=exp_mu + 2 * exp_se,
                lo99=exp_mu - z99 * exp_se, hi99=exp_mu + z99 * exp_se)
print(ex3_2.params)

# %%
# the book's ci(): mean +- 2 se
ex3_3 = scalars(lo_online=online.estimate - 2 * online.se, hi_online=online.estimate + 2 * online.se,
                lo_f2f=face_to_face.estimate - 2 * face_to_face.se,
                hi_f2f=face_to_face.estimate + 2 * face_to_face.se)
print(ex3_3.params)

# %% [markdown]
# ## Hypothesis testing: the difference in means
#
# The standard error of a difference of two independent means is
# $\sqrt{s_1^2/n_1 + s_2^2/n_2}$, the unequal-variance two-sample test.
# `reverse=True` makes the difference online minus face to face, as in the
# book.
#
# ```stata
# ttest falsexam if format_blended == 0, by(format_ol) unequal reverse
# ```

# %%
diff = sp.ttest(two_formats, "falsexam", by="format_ol", unequal=True, reverse=True)
print(diff.summary())
diff_mu, diff_se = diff.estimate, diff.se
z = diff_mu / diff_se
ex3_4 = scalars(diff=diff_mu, se=diff_se, z=diff.statistic,
                lo=diff_mu - 1.96 * diff_se, hi=diff_mu + 1.96 * diff_se,
                p_normal=stats.norm.cdf(z))
print("95% CI:", (diff_mu - 1.96 * diff_se, diff_mu + 1.96 * diff_se))
print("z:", z, " P-value (book: one-sided normal):", stats.norm.cdf(z))
print("Welch t-test p-value (two-sided, Satterthwaite df):", diff.pvalue)

# %%
ex3_5 = scalars(**{f"{lab}_{side}": diff_mu + sgn * stats.norm.ppf(q) * diff_se
                   for lab, q in (("ci95", .975), ("ci99", .995), ("ci999", .9995))
                   for side, sgn in (("lo", -1), ("hi", 1))})
print(ex3_5.params)

# %% [markdown]
# ## The A/B test function
#
# `AB_test(online, face_to_face, h0=-1)` tests whether the difference is -1.
# `sp.ttest(mu=-1)` takes the null difference.

# %%
h1 = sp.ttest(two_formats, "falsexam", by="format_ol", unequal=True, reverse=True, mu=-1)
ex3_6 = scalars(z_h0_0=diff.statistic, p_h0_0=stats.norm.cdf(diff.statistic),
                z_h0_m1=h1.statistic, p_h0_m1=stats.norm.cdf(h1.statistic))
print(ex3_6.params)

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
# # Chapter 2 — Judea Pearl and the ladder of causation
#
# Molak, *Causal Inference and Discovery in Python* (Packt, 2023), Chapter 2,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch02.do`](stata/ch02.do).
#
# | Book (Python) | StatsPAI | Stata |
# |---|---|---|
# | probabilities as means of 0/1 arrays | `sp.sumstats(..., output="numeric")` (means) | `summarize` |
# | `b.mean()`, `b.var()` | `sp.sumstats(..., stats=["mean", "variance"], output="numeric")` (variance with divisor n − 1; the book's NumPy `var` divides by n, so it is rescaled) | `summarize` (`r(Var)`, rescaled the same way) |
# | `stats.pearsonr(a, b)` | `sp.pwcorr(..., output="dataframe")` and the slope's p-value in `sp.regress` | `correlate`, `regress` |
# | `stats.spearmanr(x, y)` | `sp.spearman(df, "x", "y")` | `spearman x y` |
#
# **The book's numbers.** All draws come from NumPy's legacy global generator
# (`stats.uniform().rvs` and `stats.norm().rvs` draw from it too): with the
# notebook's seeds and the same calls in the same order the data are the
# book's, and so are the numbers of Examples 2.1 and 2.2 (P(A) = 0.390,
# P(B | A) = 0.949, mean of B −0.620, ...). Example 2.3 continues the same
# stream, but the notebook's saved Spearman output (ρ = −0.000867) comes
# from another run state of the notebook (its cells were run more than
# once); here ρ = −0.0176 (p = 0.21) and 0.0075 (p = 0.91): near zero, as
# the book's point is.
#
# **Not covered.** The counterfactual "coffee" example (c9–c12) is two
# lines of arithmetic on a single unit (u = 1, prediction 0); the plots.
#
# Original code for this chapter:
# [`Chapter_02.ipynb`](original/Chapter_02.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from cdfit import scalars, write_sim


def pearson(df, x, y):
    """Pearson r and its two-sided p-value (the slope t test of y on x)."""
    r = sp.pwcorr(df, [x, y], output="dataframe").loc[x, y]
    p = sp.regress(f"{y} ~ {x}", data=df).pvalues[x]
    return r, p


# %% [markdown]
# ## Example 2.1 — Observational probabilities from the book-buying SCM (c3–c7)
#
# Stata: `summarize a`, `summarize b`, `summarize a if b`, `summarize b if a`.

# %%
np.random.seed(45)
u_0 = stats.uniform().rvs(100)
u_1 = stats.norm().rvs(100)
book_a = u_0 > .61
book_b = (book_a + .5 * u_1) > .2
df21 = write_sim("ch02_books", pd.DataFrame({"a": book_a.astype(int), "b": book_b.astype(int)}))
m = sp.sumstats(df21, vars=["a", "b"], stats=["mean"], output="numeric")
ma_b = sp.sumstats(df21[df21.b == 1], vars=["a"], stats=["mean"], output="numeric")
mb_a = sp.sumstats(df21[df21.a == 1], vars=["b"], stats=["mean"], output="numeric")
ex2_1 = scalars(pa=m.loc["a", "Mean"], pb=m.loc["b", "Mean"],
                pa_b=ma_b.loc["a", "Mean"], pb_a=mb_a.loc["b", "Mean"])
print(ex2_1)
print("book: 0.390, 0.580, 0.638, 0.949")

# %% [markdown]
# ## Example 2.2 — Interventions on A and on B (c8)
#
# B = 5A + U₁; then do(A = 1.5); then B replaced by fresh noise (do(B)).
# Means, variances (divisor n, as NumPy's `var`) and correlations. Stata:
# `summarize`, `correlate`, `regress`.

# %%
np.random.seed(45)
N = 100
u_0 = np.random.randn(N)
u_1 = np.random.randn(N)
a = u_0
b_obs = 5 * a + u_1
b_doa = 5 * 1.5 + u_1
b_dob = np.random.randn(N)
df22 = write_sim("ch02_interv", pd.DataFrame({"a": a, "b_obs": b_obs, "b_doa": b_doa, "b_dob": b_dob}))


def mean_var_n(s):
    """Mean and variance with divisor n (NumPy's default), from sp.sumstats."""
    t = sp.sumstats(df22, vars=[s], stats=["mean", "variance"], output="numeric")
    n = len(df22)
    return t.loc[s, "Mean"], t.loc[s, "Variance"] * (n - 1) / n


r_obs, p_obs = pearson(df22, "a", "b_obs")
r_dob, p_dob = pearson(df22, "a", "b_dob")
mo, vo = mean_var_n("b_obs")
ma, va = mean_var_n("b_doa")
mb, vb = mean_var_n("b_dob")
ex2_2 = scalars(mean_obs=mo, var_obs=vo, r_obs=r_obs, mean_doa=ma, var_doa=va,
                mean_dob=mb, var_dob=vb, r_dob=r_dob, p_dob=p_dob)
print(ex2_2)
print("book: -0.620 22.667 0.978 | 7.575 1.003 | 0.186 0.995 -0.023 (p 0.821)")

# %% [markdown]
# ## Example 2.3 — Spearman correlation of X and X² (c13–c18)
#
# The draws continue the stream of Example 2.2 (the cells in between draw
# nothing). First on X ~ U(−2, 2), then only on |X| > 1.9. Stata: `spearman y x`.

# %%
x = np.random.uniform(-2, 2, 5000)
y = x ** 2 + 0.2 * np.random.randn(len(x))
df23a = write_sim("ch02_spear_a", pd.DataFrame({"x": x, "y": y}))
x = np.random.uniform(-2, 2, 5000)
x = x[np.where((x < -1.9) | (x > 1.9), True, False)]
y = x ** 2 + 0.2 * np.random.randn(len(x))
df23b = write_sim("ch02_spear_b", pd.DataFrame({"x": x, "y": y}))

s_a = sp.spearman(df23a, "x", "y")
s_b = sp.spearman(df23b, "x", "y")
ex2_3 = scalars(rho_all=s_a.statistic, p_all=s_a.pvalue)
ex2_3b = scalars(rho_tails=s_b.statistic, p_tails=s_b.pvalue)
print(s_a.summary(), s_b.summary(), sep="\n")
print("book: rho -0.000867 (p 0.956); tails rho 0.0110 (p 0.862)")

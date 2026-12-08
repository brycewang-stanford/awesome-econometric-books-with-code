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
# # Chapter 4 — Statistical inference for the mean
#
# Cameron, *Analysis of Economics Data* (2022), Chapter 4, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI): the standard
# error of the mean, confidence intervals at 90, 95 and 99 percent, two- and
# one-sided t tests on earnings, gasoline prices, male earnings and GDP
# growth, and inference on a proportion. The Stata reference run is
# [`stata/ch04.do`](stata/ch04.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `mean x [, level(90)]` | `sp.ci(d, ["x"], stat="means", alpha=0.10)` |
# | `ttest x = 40000` | `sp.ttest(d, "x", mu=40000)` (`.pvalue`, `.pvalue_greater`) |
# | `summarize x, detail` | `sp.sumstats(..., percentile_method="stata")` |
# | proportion, normal approximation | `sp.prtest(n=921, proportion=480/921, p=0.5)` ↔ `prtesti` |
#
# The numbers are the book's: mean earnings 41,412.69 with standard error
# 1,952.10, 95% interval (38,184.17, 44,641.21), t = 0.724 and p = 0.470
# for H₀: μ = 40,000.
#
# **Not covered.** The density plots of the t distribution and the
# critical values `invttail(170, .025)` that go with them (plain
# distribution functions, not estimates). The book's proportion example
# computes its interval with the critical value 1.964; `prtesti` and
# `sp.prtest` use the normal 1.960.
#
# Original code for this chapter: [`aed_ch04.do`](original/stata/aed_ch04.do)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd
import statspai as sp
from aed_data import read
from aedfit import detail, mean_ci, scalars, summ, tt

# %% [markdown]
# ## 4.1–4.3 Mean earnings, standard error and confidence intervals

# %%
earn = read("earnings")
sec4_1_summ = summ(earn, ["earnings", "education", "age", "gender"])
for level in (95, 90, 99):
    ci = sp.ci(earn, ["earnings"], stat="means", alpha=1 - level / 100)
    globals()[f"sec4_3_mean{level}"] = mean_ci(ci, "earnings")
    print(level, ci.round(2).to_dict("records"))

# %% [markdown]
# ## 4.4–4.5 Two-sided test of H₀: μ = 40,000

# %%
t = sp.ttest(earn, "earnings", mu=40000)
print(t.summary())
sec4_5_earnings = tt(t)

# %% [markdown]
# ## 4.6 Examples: gasoline prices, male earnings, GDP growth

# %%
gas = read("gasprice")
sec4_6_gas_summ = summ(gas, ["price"])
sec4_6_gas = tt(sp.ttest(gas, "price", mu=3.81))

male = read("earningsmale")
sec4_6_male_summ = summ(male, ["earnings", "education", "age", "gender"])
sec4_6_male_detail = scalars(**detail(male, "earnings"))
sec4_6_male = tt(sp.ttest(male, "earnings", mu=50000))

gdp = read("realgdppc")
sec4_6_growth = tt(sp.ttest(gdp, "growth", mu=2.0))
print(pd.DataFrame({k: [v.params["t"], v.params["p"]] for k, v in
                    {"gas": sec4_6_gas, "male": sec4_6_male, "growth": sec4_6_growth}.items()},
                   index=["t", "p"]).round(4))

# %% [markdown]
# ## 4.7 One-sided test: H₀: μ ≤ 40,000
#
# The upper one-sided p-value of the same test (`ttail(170, t)`), stored
# in `sec4_5_earnings` as `p_u`.

# %%
print(f"one-sided p = {t.pvalue_greater:.4f}")

# %% [markdown]
# ## 4.8 Proportions
#
# 480 of 921 voters favour one candidate: the proportion, its standard
# error and the test of H₀: p = 0.5 (normal approximation, standard error
# under H₀).

# %%
pr = sp.prtest(n=921, proportion=480 / 921, p=0.5)
print(pr.summary())
sec4_8_prop = scalars(z=pr.statistic, p=pr.pvalue, est=pr.estimate, se=pr.se)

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
# # Chapter 16 — pandas: the examples of §16.6
#
# Sheppard, *Introduction to Python for Econometrics, Statistics and Data
# Analysis*, 5th ed. (2021), §16.6, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch16.do`](stata/ch16.do).
#
# | Notes (pandas) | StatsPAI | Stata |
# |---|---|---|
# | `subset.mean()`, `groupby('region').mean()` / `.std()` | `sp.sumstats(..., by=, stats=["mean", "sd"])` | `summarize` by group |
# | `DataFrame.describe()` | `sp.sumstats(stats=["n", "mean", "sd", "min", "p25", "median", "p75", "max"])` | `summarize` and the type-7 quantile in Mata |
# | `pivot_table(index=...)` (group means) | `sp.sumstats(..., by=, stats=["mean"])` | `summarize ... if` |
# | the t-statistic of the change in income, treated against controls | `sp.ttest(..., unequal=True)` | `ttest ..., by() unequal` |
#
# `describe()` reports the quartiles by linear interpolation (R's type 7);
# `sp.sumstats` does the same by default (`percentile_method="linear"`), and
# the do-file computes them in Mata, since Stata's `summarize, detail` uses
# another definition.
#
# **The notes' t-statistic.** §16.6 computes
# `(t.mean() - nt.mean()) / sqrt(t.var()/t.count() - nt.var()/nt.count())`:
# the variances of the two group means must be added, not subtracted, so the
# printed statistic is too large. The Welch statistic below adds them, as
# `ttest, unequal` does; the notes' number is printed for comparison only.
#
# **Not covered.** §16.1–16.5 (data structures, selection, time-series
# indexing, input and output, plots): pandas itself, with nothing to
# estimate; the FRED download of §16.6 (`fred-md` and the recession dates,
# plots only); the density plots.
#
# Original code for this chapter:
# [`pandas_basic.py`](original/code_from_notes/pandas_basic.py)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from pye_data import NSW_NAMES, read
from pyefit import scalars

STATS = ["n", "mean", "sd", "min", "p25", "median", "p75", "max"]
COLS = {"N": "n", "Mean": "mean", "Std. Dev.": "sd", "Min": "min", "P25": "p25",
        "Median": "p50", "P75": "p75", "Max": "max"}


def flat(table: pd.DataFrame) -> dict:
    """``{stat_variable: value}`` from a ``sumstats(output="numeric")`` table."""
    return {f"{COLS[c]}_{v}": table.loc[v, c] for v in table.index for c in table.columns}


state_gdp = read("state_gdp")
state_gdp.head()

# %% [markdown]
# ## 16.6 — Mean GDP growth of the states, 2009–2011
#
# ```python
# cols = ['gdp_growth_2009', 'gdp_growth_2010', 'gdp_growth_2011']
# subset = state_gdp[cols]
# subset.apply(mean)  # Same as subset.mean()
# ```

# %%
cols = ["gdp_growth_2009", "gdp_growth_2010", "gdp_growth_2011"]
m = sp.sumstats(state_gdp, vars=cols, stats=["mean"], output="numeric")["Mean"]
sec16_6_gdp_mean = scalars(**{f"mean_{v}": m[v] for v in cols})
sec16_6_gdp_mean

# %% [markdown]
# ## 16.6 — Growth by region: means and standard deviations
#
# ```python
# subset = state_gdp[['gdp_growth_2009','gdp_growth_2010','region']]
# grouped_data = subset.groupby('region')
# grouped_data.mean()
# grouped_data.std()
# ```

# %%
g = sp.sumstats(state_gdp, vars=["gdp_growth_2009", "gdp_growth_2010"], by="region",
                stats=["mean", "sd"], output="numeric")
vals = {}
for region, stat in g.columns:
    for v in g.index:
        vals[f"{'mean' if stat == 'Mean' else 'sd'}_{v[-4:]}_{region}"] = g.loc[v, (region, stat)]
sec16_6_gdp_region = scalars(**vals)
g

# %% [markdown]
# ## 16.6 — `state_gdp.describe()`
#
# Count, mean, standard deviation, minimum, quartiles and maximum of the
# eight numeric columns.

# %%
num = state_gdp.select_dtypes("number").columns.tolist()
d = sp.sumstats(state_gdp, vars=num, stats=STATS, output="numeric")
sec16_6_gdp_describe = scalars(**flat(d))
d

# %% [markdown]
# ## 16.6 — The NSW training experiment: `NSW.describe()`
#
# ```python
# NSW = read_excel('NSW.xls','NSW')
# print(NSW.describe())
# NSW = NSW.rename(columns={'Real income After ($)':'Income_after',
#                           'Real income Before ($)':'Income_before',
#                           'Education (years)':'Education'})
# NSW['Minority'] = NSW['Black']+NSW['Hispanic']
# ```

# %%
NSW = read("nsw").rename(columns=NSW_NAMES)
d = sp.sumstats(NSW, vars=list(NSW.columns), stats=STATS, output="numeric")
sec16_6_nsw_describe = scalars(**flat(d))
NSW["Minority"] = NSW["Black"] + NSW["Hispanic"]
d

# %% [markdown]
# ## 16.6 — Group means: `pivot_table` by treatment, by minority status, and by minority and marital status
#
# ```python
# print(NSW.pivot_table(index='Treated'))
# print(NSW.pivot_table(index='Minority'))
# print(NSW.pivot_table(index=['Minority','Married']))
# ```

# %%
def group_means(by: str, label) -> dict:
    other = [c for c in NSW.columns if c not in by.split("_") and c != by]
    # by_labels: without them a 0/1 grouping variable is labelled Control/Treated
    groups = sorted(NSW[by].unique())
    t = sp.sumstats(NSW, vars=other, by=by, stats=["mean"], output="numeric",
                    by_labels={g: str(g) for g in groups})
    return {f"{v}_{label(grp)}": t.loc[v, (grp, "Mean")] for grp, _ in t.columns for v in t.index}


sec16_6_nsw_by_treated = scalars(**group_means("Treated", lambda g: f"t{g}"))
sec16_6_nsw_by_minority = scalars(**group_means("Minority", lambda g: f"m{g}"))
NSW["Minority_Married"] = NSW["Minority"].astype(str) + NSW["Married"].astype(str)
sec16_6_nsw_by_min_mar = scalars(**group_means("Minority_Married", lambda g: f"mm{g}"))
NSW.drop(columns="Minority_Married", inplace=True)
NSW.pivot_table(index=["Minority", "Married"])

# %% [markdown]
# ## 16.6 — Did the training raise income? A two-sample t-test
#
# ```python
# income_diff = NSW['Income_after']-NSW['Income_before']
# t = income_diff[NSW['Treated']==1]
# nt = income_diff[NSW['Treated']==0]
# tstat = (t.mean() - nt.mean())/sqrt(t.var()/t.count() - nt.var()/nt.count())
# pval = 1 - stats.norm.cdf(tstat)
# ```
#
# Stata: `ttest income_diff, by(Treated) unequal reverse` (treated minus
# controls, Satterthwaite's degrees of freedom). The one-sided p-value is for
# the alternative that training raises the change in income.

# %%
NSW["income_diff"] = NSW["Income_after"] - NSW["Income_before"]
tt = sp.ttest(NSW, y="income_diff", by="Treated", unequal=True, reverse=True)
sec16_6_nsw_ttest = scalars(diff=tt.estimate, se=tt.se, t=tt.statistic, df=tt.df,
                            p=tt.pvalue, p_greater=tt.pvalue_greater)
t = NSW.loc[NSW["Treated"] == 1, "income_diff"]
nt = NSW.loc[NSW["Treated"] == 0, "income_diff"]
book_t = (t.mean() - nt.mean()) / np.sqrt(t.var() / t.count() - nt.var() / nt.count())
print(f"the notes' formula (variances subtracted): t = {book_t:.4f}; Welch: t = {tt.statistic:.4f}")
tt

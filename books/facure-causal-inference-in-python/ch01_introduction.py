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
# # Chapter 1 — Introduction to Causal Inference
#
# Facure, *Causal Inference in Python* (O'Reilly, 2023), Chapter 1, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch01.do`](stata/ch01.do).
#
# Weekly sales of 1,000 stores in the four weeks before Christmas: stores
# on sale sell more, but they are also the stores that are larger. The
# chapter has two figures of these data and two small tables of potential
# outcomes; the numbers behind them are below.
#
# Original code for this chapter:
# [`01-Introduction-To-Causal-Inference.ipynb`](original/causal-inference-in-python/01-Introduction-To-Causal-Inference.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from cip_data import read
from cipfit import scalars

# %%
data = read("xmas_sales.csv")
print(data.head(6))

# %% [markdown]
# ## The treatment and the outcome
#
# The book's box plot compares weekly sales of stores on sale and not on
# sale. The difference in means is the regression on the sale dummy.
#
# ```stata
# regress weekly_amount_sold is_on_sale
# ```

# %%
ex1_1 = sp.regress("weekly_amount_sold ~ is_on_sale", data=data)
print(ex1_1.summary())
data.boxplot(column="weekly_amount_sold", by="is_on_sale", figsize=(10, 5))
plt.show()

# %% [markdown]
# ## Causal quantities: an example
#
# Six stores with both potential outcomes. ATE is the mean of `te`, ATT
# the mean among the treated; the naive comparison of observed means mixes
# the effect with bias.

# %%
toy = pd.DataFrame(dict(
    i=[1, 2, 3, 4, 5, 6],
    y0=[200, 120, 300, 450, 600, 600],
    y1=[220, 140, 400, 500, 600, 800],
    t=[0, 0, 0, 1, 1, 1],
    x=[0, 0, 1, 0, 0, 1],
)).assign(y=lambda d: (d["t"] * d["y1"] + (1 - d["t"]) * d["y0"]).astype(int),
          te=lambda d: d["y1"] - d["y0"])
print(toy)
naive = sp.regress("y ~ t", data=toy)
ex1_2 = scalars(ate=toy["te"].mean(), att=toy.query("t==1")["te"].mean(),
                naive=naive.params["t"], bias=toy.query("t==1")["y0"].mean() - toy.query("t==0")["y0"].mean())
print(ex1_2.params)

# %% [markdown]
# ## Bias
#
# The book's figure: weekly sales against average weekly sales, with the
# regression line. Larger stores are more often on sale.
#
# ```stata
# regress weekly_amount_sold avg_week_sales
# ```

# %%
ex1_3 = sp.regress("weekly_amount_sold ~ avg_week_sales", data=data)
print(ex1_3.summary())
fig, ax = plt.subplots(figsize=(8, 4))
for v, m in [(1, "o"), (0, "v")]:
    d = data.query(f"is_on_sale=={v}")
    ax.scatter(d["avg_week_sales"], d["weekly_amount_sold"], marker=m, alpha=.6,
               label="on sale" if v else "not on sale")
xs = np.linspace(data["avg_week_sales"].min(), data["avg_week_sales"].max())
ax.plot(xs, ex1_3.params["Intercept"] + ex1_3.params["avg_week_sales"] * xs, color="black")
ax.legend()
plt.show()

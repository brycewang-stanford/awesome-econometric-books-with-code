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
# # Chapter 23 — Challenges with Effect Heterogeneity and Nonlinearity
#
# Facure, *Causal Inference for the Brave and True*,
# [Chapter 23](https://matheusfacure.github.io/python-causality-handbook/23-Challenges-with-Effect-Heterogeneity-and-Nonlinearity.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch23.do`](stata/ch23.do).
#
# A simulated nudge (100,000 customers, `np.random.seed(123)`) raises a
# latent propensity to convert by more for older customers; conversion is
# the latent variable above a threshold. Ranked by age, the effect on the
# latent variable grows; the effect on conversion also depends on where the
# customer sits relative to the threshold, so ranking by income can look
# better or worse depending on the threshold. The draws are written to the
# data cache, and the do-file reads them.
#
# The book's `avg_treatment_effect` (difference in means) is the coefficient
# of `sp.regress(outcome ~ nudge)`; its `cumulative_effect_curve` (the
# effect among the top `k` customers by a score) is
# `sp.cate_gain_curve(...).curve["cumulative_effect"]`, evaluated at 100
# equal steps, and `stata/gaincurve.ado` does the same.
#
# Original code for this chapter:
# [`23-Challenges-with-Effect-Heterogeneity-and-Nonlinearity.ipynb`](original/causal-inference-for-the-brave-and-true/23-Challenges-with-Effect-Heterogeneity-and-Nonlinearity.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from fb_data import save_sim
from fbfit import gain, scalars

PARITY_NOTES = {
    "ex23_8_inc": "the 1,000-5,000 richest customers all convert, so the effect among them is 0: "
                  "Stata's regress gives 0 exactly, sp.cate_gain_curve's closed-form slope about -1e-16; "
                  "the other 95 steps agree to 1e-11",
}

# %%
np.random.seed(123)
n = 100000
nudge = np.random.binomial(1, 0.5, n)
age = np.random.gamma(10, 4, n)
estimated_income = np.random.gamma(20, 2, n) * 100
latent_outcome = np.random.normal(-4.5 + estimated_income * 0.001 + nudge + nudge * age * 0.01)
conversion = (latent_outcome > .1).astype(int)

df = pd.DataFrame(dict(conversion=conversion, nudge=nudge, age=age,
                       estimated_income=estimated_income, latent_outcome=latent_outcome))
save_sim(df, "ch23_nudge.csv")
print(df.mean())
ex23_1 = scalars(**df.mean().to_dict())

# %%
print(df.groupby("nudge")[["latent_outcome", "conversion"]].mean())

# %% [markdown]
# ## Average effects
#
# ```stata
# regress latent_outcome nudge
# regress conversion nudge
# ```

# %%
ex23_2 = sp.regress("latent_outcome ~ nudge", data=df)
ex23_3 = sp.regress("conversion ~ nudge", data=df)
print(sp.regtable(ex23_2, ex23_3))


# %% [markdown]
# ## Cumulative effect curves
#
# ```stata
# gaincurve ex23_4_age latent_outcome nudge age
# ```

# %%
def effect_curves(outcome, title):
    res = {score: sp.cate_gain_curve(df, score, y=outcome, treat="nudge", normalize=False)
           for score in ["age", "estimated_income"]}
    for score, label in [("age", "age"), ("estimated_income", "est. income")]:
        plt.plot(100 * res[score].curve["share"], res[score].curve["cumulative_effect"], label=label)
    plt.legend()
    plt.xlabel("Percentile")
    plt.ylabel(title)
    plt.show()
    return res


latent = effect_curves("latent_outcome", "Effect on Latent Outcome")
ex23_4_age, ex23_4_age_q = gain(latent["age"])
ex23_4_inc, ex23_4_inc_q = gain(latent["estimated_income"])

conv = effect_curves("conversion", "Effect on Conversion")
ex23_5_age, ex23_5_age_q = gain(conv["age"])
ex23_5_inc, ex23_5_inc_q = gain(conv["estimated_income"])

# %%
(df.assign(estimated_income_bins=(df["estimated_income"] / 100).astype(int) * 100)
 .groupby("estimated_income_bins")[["conversion"]].mean().plot())
plt.show()

# %% [markdown]
# ## Other thresholds
#
# A rarer conversion (latent > 2) and a commoner one (latent > −2).

# %%
df["conversion_low"] = (latent_outcome > 2).astype(int)
df["conversion_high"] = (latent_outcome > -2).astype(int)
print("Avg. Low Conversion: ", df["conversion_low"].mean())
print("Avg. High Conversion: ", df["conversion_high"].mean())
ex23_6 = scalars(low=df["conversion_low"].mean(), high=df["conversion_high"].mean())

low = effect_curves("conversion_low", "Effect on Conversion (latent > 2)")
ex23_7_age, ex23_7_age_q = gain(low["age"])
ex23_7_inc, ex23_7_inc_q = gain(low["estimated_income"])

high = effect_curves("conversion_high", "Effect on Conversion (latent > -2)")
ex23_8_age, ex23_8_age_q = gain(high["age"])
ex23_8_inc, ex23_8_inc_q = gain(high["estimated_income"])

# %% [markdown]
# ## Nonlinearity and the ordering of effects
#
# Two segments' sales at four prices: which segment is more price
# sensitive depends on the price range, and on the scale the effect is
# measured in. Plots only.

# %%
data = pd.DataFrame(dict(
    segment=["b", "b", "b", "b", "a", "a", "a", "a"],
    price=[5, 10, 15, 20] * 2,
    sales=[5100, 5000, 4500, 3000, 5350, 5300, 5000, 4500],
))

fig, axs = plt.subplots(1, 3, figsize=(15, 4))
for seg, g in data.groupby("segment"):
    axs[0].plot(g["price"], g["sales"], label=seg)
    keep = g if seg == "a" else g[g["price"] < 12]
    axs[1].plot(keep["price"], keep["sales"], label=seg)
    axs[2].plot(-1 * (-g["price"] ** 4), g["sales"], label=seg)
axs[0].set_title("Avg. Sales by Price (%) by Customer Segment")
axs[1].set_title("Only the observed price range")
axs[2].set_title("Avg. Sales by -(-price^4)")
for ax in axs:
    ax.legend()
plt.show()

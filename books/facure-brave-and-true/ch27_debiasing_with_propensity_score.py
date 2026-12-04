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
# # Appendix 2 (chapter 27 here) — Debiasing with Propensity Score
#
# Facure, *Causal Inference for the Brave and True*,
# [Debiasing with Propensity Score](https://matheusfacure.github.io/python-causality-handbook/Debiasing-with-Propensity-Score.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch27.do`](stata/ch27.do).
#
# Investment emails were sent with known propensity scores (`em1_ps`,
# `em3_ps`). Resampling the data with inverse-propensity weights makes the
# treatment look random: its correlation with the confounders disappears.
#
# **What is compared with Stata.** The book's resamples are random draws
# (`np.random.seed(123)`) and are shown, not compared. What they estimate —
# the correlations in the inverse-propensity-weighted data — is compared:
# the weighted Pearson correlation (`np.cov(aweights=...)`) is Stata's
# `correlate [aweight=...]`. The book estimates the score with a calibrated
# random forest (not compared); the deterministic counterpart compared here
# is a logit, `sp.logit` (Stata `logit`).
#
# Original code for this chapter:
# [`Debiasing-with-Propensity-Score.ipynb`](original/causal-inference-for-the-brave-and-true/Debiasing-with-Propensity-Score.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from sklearn.calibration import CalibratedClassifierCV, calibration_curve
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import cross_val_predict
from fb_data import read
from fbfit import Fit, scalars

# %%
email = read("invest_email.csv")
print(email.head())
print(email.query("em1 == 0").query("em1_ps > 0.9"))
ex27_1 = scalars(n_untreated_high_ps=len(email.query("em1 == 0").query("em1_ps > 0.9")))

confounders = ["age", "income", "insurance", "invested"]


def wcorr(df, cols, target, weights=None):
    """Correlation of each column with ``target``, weighted (Stata
    ``correlate ... [aweight=w]``) when ``weights`` is given."""
    c = np.cov(df[cols + [target]].to_numpy().T, aweights=weights)
    d = np.sqrt(np.diag(c))
    corr = c / np.outer(d, d)
    return pd.Series(corr[:-1, -1], index=cols)


def corr_fit(df, cols, target, weights=None):
    s = wcorr(df, cols, target, weights)
    return Fit(s, pd.Series(0.0, index=s.index))


# %% [markdown]
# ## Confounding
#
# ```stata
# correlate age income insurance invested em1
# ```

# %%
ex27_2_em1 = corr_fit(email, confounders + ["converted"], "em1")
ex27_2_conv = corr_fit(email, confounders + ["em1"], "converted")
print(email[confounders + ["em1", "converted"]].corr()[["em1", "converted"]])


def kde_grid(df, t):
    fig, axs = plt.subplots(1, 4, figsize=(16, 3))
    for ax, c in zip(axs, confounders):
        for v, g in df.groupby(t):
            g[c].plot.kde(ax=ax, label=f"{t}={v}")
        ax.set_xlabel(c)
    axs[0].legend()
    plt.show()


kde_grid(email, "em1")

# %% [markdown]
# ## Inverse-propensity resampling
#
# The book's resample (random, shown only), and the weighted correlations
# it approximates.
#
# ```stata
# gen double w = em1/em1_ps + (1 - em1)/(1 - em1_ps)
# correlate age income insurance invested converted em1 [aweight=w]
# ```

# %%
email["em1_w"] = email["em1"] / email["em1_ps"] + (1 - email["em1"]) / (1 - email["em1_ps"])
np.random.seed(123)
em1_rnd = email.sample(10000, replace=True, weights="em1_w")
print(em1_rnd[confounders + ["em1", "converted"]].corr()[["em1", "converted"]])
ex27_3 = corr_fit(email, confounders + ["converted"], "em1", email["em1_w"])
print(ex27_3.params)
kde_grid(em1_rnd, "em1")

# %% [markdown]
# ## Estimating the propensity score
#
# The book's calibrated random forest with 5-fold cross prediction (not
# compared), and a logit (compared).
#
# ```stata
# logit em1 age income insurance invested
# predict double ps, pr
# gen double w_logit = em1/ps + (1 - em1)/(1 - ps)
# correlate age income insurance invested em1 [aweight=w_logit]
# ```

# %%
m_t = CalibratedClassifierCV(RandomForestClassifier(n_estimators=100, min_samples_leaf=40, max_depth=3,
                                                    random_state=123), cv=3)
ps_rf = cross_val_predict(m_t, email[confounders], email["em1"], cv=5, method="predict_proba")[:, 1]
prob_true, prob_pred = calibration_curve(email["em1"], ps_rf, n_bins=3)
plt.plot(prob_pred, prob_true, label="Calibrated RF")
plt.plot([.1, .8], [.1, .8], color="grey", linestyle="dashed", label="Perfectly Calibrated")
plt.ylabel("Fraction of Positives")
plt.xlabel("Average Prediction")
plt.legend()
plt.show()
w_rf = email["em1"] / ps_rf + (1 - email["em1"]) / (1 - ps_rf)
print("weighted correlations with the random-forest score (not compared):")
print(wcorr(email, confounders, "em1", w_rf))

ex27_4 = sp.logit("em1 ~ age + income + insurance + invested", data=email)
print(ex27_4.summary())
ps_logit = np.asarray(ex27_4.predict(email))
w_logit = email["em1"] / ps_logit + (1 - email["em1"]) / (1 - ps_logit)
ex27_5 = corr_fit(email, confounders, "em1", w_logit)
print(ex27_5.params)

# %% [markdown]
# ## Positivity
#
# Customers with a score near 0 or 1 get huge weights and are replicated
# many times in the resample.

# %%
counts = em1_rnd.assign(count=1).groupby(em1_rnd.index).agg({"count": "count", "em1_ps": "mean", "em1": "mean"})
plt.figure(figsize=(10, 5))
plt.scatter(counts["em1_ps"], counts["count"], c=counts["em1"], alpha=0.2)
plt.title("Replications on Debiased Data")
plt.show()

fig, axs = plt.subplots(1, 2, figsize=(12, 4))
for ax, t in zip(axs, ["em1", "em3"]):
    for v, g in email.groupby(t):
        ax.hist(g[f"{t}_ps"], bins=40, alpha=0.5, label=f"{t}={v}")
    ax.set_title(f"Positivity Check: {t}")
    ax.legend()
plt.show()

# %% [markdown]
# The third email was sent only to customers above 40: below 40 its score is
# zero, and weighting cannot remove the correlation with age there. Above
# 40 it can.
#
# ```stata
# gen double w3 = cond(em3, 1/em3_ps, 1/(1 - em3_ps))
# correlate age income insurance invested em3 [aweight=w3]
# correlate age income insurance invested em3 [aweight=w3] if age > 40
# ```

# %%
email["em3_w"] = np.where(email["em3"].astype(bool), 1 / email["em3_ps"], 1 / (1 - email["em3_ps"]))
em3_weight = email.sample(10000, replace=True, weights="em3_w", random_state=123)  # the book sets no seed
print(em3_weight[confounders + ["em3"]].corr()["em3"])
ex27_6 = corr_fit(email, confounders, "em3", email["em3_w"])
older = email.query("age > 40")
ex27_7 = corr_fit(older, confounders, "em3", older["em3_w"])
print(pd.DataFrame({"all": ex27_6.params, "age > 40": ex27_7.params}))

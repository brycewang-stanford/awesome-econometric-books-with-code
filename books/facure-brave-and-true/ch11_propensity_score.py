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
# # Chapter 11 — Propensity Score
#
# Facure, *Causal Inference for the Brave and True*,
# [Chapter 11](https://matheusfacure.github.io/python-causality-handbook/11-Propensity-Score.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch11.do`](stata/ch11.do).
#
# The growth-mindset experiment (the National Study of Learning Mindsets
# data): students chose whether to take the seminar, so the treatment is
# confounded. The book fits the propensity score with scikit-learn's
# `LogisticRegression(C=1e6)`, an almost unpenalised logit on a full set of
# dummies; here `sp.logit` fits the maximum-likelihood logit (one dummy
# dropped per categorical variable, the same fitted probabilities), and
# `sp.ipw` does the weighting.
#
# Original code for this chapter:
# [`11-Propensity-Score.ipynb`](original/causal-inference-for-the-brave-and-true/11-Propensity-Score.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from fb_data import read, save_sim
from fbfit import effect, scalars

# %%
data = read("learning_mindset.csv")
print(data.sample(5, random_state=5))
print(data.groupby("success_expect")["intervention"].mean())

# %% [markdown]
# The naive difference in means.
#
# ```stata
# regress achievement_score intervention
# ```

# %%
ex11_1 = sp.regress("achievement_score ~ intervention", data=data)
print(ex11_1.summary())

# %% [markdown]
# ## Propensity score estimation
#
# ```stata
# logit intervention i.ethnicity i.gender i.school_urbanicity success_expect frst_in_family ///
#     school_mindset school_achievement school_ethnic_minority school_poverty school_size
# predict propensity_score, pr
# ```

# %%
categ = ["ethnicity", "gender", "school_urbanicity"]
cont = ["success_expect", "frst_in_family", "school_mindset", "school_achievement",
        "school_ethnic_minority", "school_poverty", "school_size"]
T, Y = "intervention", "achievement_score"
ps_model = sp.logit(f"{T} ~ " + " + ".join(cont + [f"C({c})" for c in categ]), data=data)
ex11_2 = ps_model
data_ps = data.assign(propensity_score=np.asarray(ps_model.predict(data)))
print(data_ps[["intervention", "achievement_score", "propensity_score"]].head())

# %% [markdown]
# ## Propensity score weighting
#
# The book's estimator is Horvitz–Thompson: the weighted sums divided by
# n. `sp.ipw(normalize=False)` computes it; `normalize=True` divides by the
# sum of the weights instead (Hájek), which is what Stata's `teffects ipw`
# does.

# %%
dummies = pd.get_dummies(data[categ].astype(int), columns=categ, drop_first=True).astype(float)
data_with_categ = pd.concat([data.drop(columns=categ), dummies], axis=1)
X = cont + list(dummies.columns)

weight_t = 1 / data_ps.query("intervention==1")["propensity_score"]
weight_nt = 1 / (1 - data_ps.query("intervention==0")["propensity_score"])
print("Original Sample Size", data.shape[0])
print("Treated Population Sample Size", sum(weight_t))
print("Untreated Population Sample Size", sum(weight_nt))

y1 = sum(data_ps.query("intervention==1")["achievement_score"] * weight_t) / len(data)
y0 = sum(data_ps.query("intervention==0")["achievement_score"] * weight_nt) / len(data)
ht = sp.ipw(data_with_categ, Y, T, X, normalize=False, se_method="sandwich")
print("Y1:", y1)
print("Y0:", y0)
print("ATE", ht.estimate)
ex11_3 = scalars(sum_w_treated=sum(weight_t), sum_w_untreated=sum(weight_nt), y1=y1, y0=y0,
                 ate=ht.estimate)

# %%
fig, ax = plt.subplots(1, 2, figsize=(12, 4))
data_ps.boxplot(column="propensity_score", by="success_expect", ax=ax[0])
ax[0].set_title("Confounding Evidence")
ax[1].hist(data_ps.query("intervention==0")["propensity_score"], bins=30, alpha=.5, label="Non Treated")
ax[1].hist(data_ps.query("intervention==1")["propensity_score"], bins=30, alpha=.5, label="Treated")
ax[1].set_title("Positivity Check")
ax[1].legend()
plt.suptitle("")
plt.show()

# %% [markdown]
# `teffects ipw`: the normalised weights, with the standard error that
# accounts for the estimated propensity score.
#
# ```stata
# teffects ipw (achievement_score) (intervention success_expect ... i.school_urbanicity, logit), ate
# ```

# %%
hajek = sp.ipw(data_with_categ, Y, T, X, normalize=True, se_method="sandwich")
print(hajek.summary())
ex11_4 = effect(hajek)

# %% [markdown]
# ## Standard error: the bootstrap
#
# The book bootstraps the Horvitz–Thompson estimate 1,000 times. Stata and
# NumPy draw different resamples, so the bootstrap interval is not
# compared.

# %%
boot = sp.ipw(data_with_categ, Y, T, X, normalize=False, se_method="bootstrap",
              n_bootstrap=1000, seed=88)
print(f"ATE: {boot.estimate}")
print(f"bootstrap se: {boot.se}; 95% C.I.: {boot.ci}")

# %% [markdown]
# ## Common issues with propensity score
#
# Two schools, one almost always treated and one almost never: including the
# school in the propensity score model gives an unbiased but very noisy
# estimate. The simulated data are written to the cache for the do-file; the
# estimates below use the whole sample (the book's bootstrap draws are not
# compared).

# %%
np.random.seed(42)
school_a = pd.DataFrame(dict(T=np.random.binomial(1, .99, 400), school=0, intercept=1))
school_b = pd.DataFrame(dict(T=np.random.binomial(1, .01, 400), school=1, intercept=1))
ex_data = pd.concat([school_a, school_b]).assign(y=lambda d: np.random.normal(1 + 0.1 * d["T"]))
save_sim(ex_data, "ch11_schools.csv")

with_school = sp.ipw(ex_data, "y", "T", ["school"], normalize=False, se_method="sandwich")
ps0 = ex_data["T"].mean()   # a model with only an intercept
without_school = np.mean((ex_data["T"] - ps0) / (ps0 * (1 - ps0)) * ex_data["y"])
ex11_5 = scalars(ate_with_school=with_school.estimate, ate_without_school=without_school)
print(ex11_5.params)

# %% [markdown]
# ## Propensity score as a control, and propensity score matching
#
# ```stata
# regress achievement_score intervention propensity_score
# teffects nnmatch (achievement_score propensity_score) (intervention), ate nneighbor(1) ///
#     biasadj(propensity_score)
# ```

# %%
ex11_6 = sp.regress("achievement_score ~ intervention + propensity_score", data=data_ps)
print(ex11_6.summary())

psm = sp.match(data_ps, Y, T, ["propensity_score"], method="nnmatch", estimand="ATE",
               bias_adjust=True)
print(psm.summary())
ex11_7 = effect(psm)

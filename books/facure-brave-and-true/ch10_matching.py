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
# # Chapter 10 — Matching
#
# Facure, *Causal Inference for the Brave and True*,
# [Chapter 10](https://matheusfacure.github.io/python-causality-handbook/10-Matching.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch10.do`](stata/ch10.do).
#
# The book matches with scikit-learn's `KNeighborsRegressor` and corrects
# the bias by hand, then calls `causalinference`'s `est_via_matching`.
# `sp.match(method="nnmatch")` is Abadie–Imbens matching as in Stata's
# `teffects nnmatch`, with the bias adjustment and the Abadie–Imbens
# standard error.
#
# Original code for this chapter:
# [`10-Matching.ipynb`](original/causal-inference-for-the-brave-and-true/10-Matching.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from fb_data import read
from fbfit import effect, scalars

# %% [markdown]
# ## What is regression doing after all?
#
# ```stata
# regress days i.sex drug
# ```

# %%
drug_example = pd.DataFrame(dict(
    sex=["M", "M", "M", "M", "M", "M", "W", "W", "W", "W"],
    drug=[1, 1, 1, 1, 1, 0, 1, 0, 1, 0],
    days=[5, 5, 5, 5, 5, 8, 2, 4, 2, 4],
))
print(drug_example.query("drug==1")["days"].mean() - drug_example.query("drug==0")["days"].mean())
ex10_1 = sp.regress("days ~ drug + C(sex)", data=drug_example)
print(ex10_1.summary())

# %% [markdown]
# ## Subclassification estimator: trainees
#
# The book matches each trainee with the first non-trainee of the same age
# (`drop_duplicates("age")` keeps the first row) and averages the
# differences.

# %%
trainee = read("trainees.csv")
print(trainee.query("trainees==1"))
naive = trainee.query("trainees==1")["earnings"].mean() - trainee.query("trainees==0")["earnings"].mean()

unique_on_age = trainee.query("trainees==0").drop_duplicates("age")
matches = (trainee.query("trainees==1")
           .merge(unique_on_age, on="age", how="left", suffixes=("_t_1", "_t_0"))
           .assign(t1_minuts_t0=lambda d: d["earnings_t_1"] - d["earnings_t_0"]))
print(matches.head(7))
ex10_2 = scalars(naive=naive, att_first_match=matches["t1_minuts_t0"].mean())
print(ex10_2.params)

# %% [markdown]
# `teffects nnmatch` matches each trainee with the non-trainees of the
# nearest age and averages over ties, instead of taking the first one. (With
# `ematch(age)` Stata refuses the data: one non-trainee has no trainee of the
# same age, and the variance estimator needs a match for every unit.)
#
# ```stata
# teffects nnmatch (earnings age) (trainees), atet nneighbor(1)
# ```

# %%
nn_age = sp.match(trainee, "earnings", "trainees", ["age"], method="nnmatch", estimand="ATT")
print(nn_age.summary())
ex10_3 = effect(nn_age, "ATT")

# %% [markdown]
# ## Matching estimator: medicine and recovery
#
# The features are standardised (pandas' `std`, n − 1), so that the
# Euclidean distance of scikit-learn's nearest neighbours weighs them
# equally.
#
# ```stata
# foreach v in severity age sex {
#     summarize `v'
#     replace `v' = (`v' - r(mean))/r(sd)
# }
# teffects nnmatch (recovery severity age sex) (medication), ate nneighbor(1) metric(euclidean)
# ```

# %%
med = read("medicine_impact_recovery.csv")
print(med.query("medication==1")["recovery"].mean() - med.query("medication==0")["recovery"].mean())
X = ["severity", "age", "sex"]
y = "recovery"
med = med.assign(**{f: (med[f] - med[f].mean()) / med[f].std() for f in X})

ex10_4 = sp.match(med, y, "medication", X, method="nnmatch", metric="euclidean", estimand="ATE")
print(ex10_4.summary())
ex10_4 = effect(ex10_4)

# %% [markdown]
# ## Bias correction
#
# The book's correction: fit $\hat\mu_0(x)$ and $\hat\mu_1(x)$ by OLS on the
# untreated and the treated, and subtract
# $\hat\mu(X_i) - \hat\mu(X_{j(i)})$ from each matched difference.
# `sp.regress` fits the two regressions; the matches are those of the
# nearest-neighbour search (scikit-learn, as in the book).

# %%
from sklearn.neighbors import NearestNeighbors

treated = med.query("medication==1")
untreated = med.query("medication==0")
mu0 = sp.regress("recovery ~ severity + age + sex", data=untreated)
mu1 = sp.regress("recovery ~ severity + age + sex", data=treated)
j_for_treated = NearestNeighbors(n_neighbors=1).fit(untreated[X]).kneighbors(treated[X])[1].ravel()
j_for_untreated = NearestNeighbors(n_neighbors=1).fit(treated[X]).kneighbors(untreated[X])[1].ravel()

match_t = untreated[y].to_numpy()[j_for_treated]
bias_t = np.asarray(mu0.predict(treated)) - np.asarray(mu0.predict(untreated.iloc[j_for_treated]))
match_u = treated[y].to_numpy()[j_for_untreated]
bias_u = np.asarray(mu1.predict(untreated)) - np.asarray(mu1.predict(treated.iloc[j_for_untreated]))
diffs = np.concatenate([(treated[y].to_numpy() - match_t) - bias_t,
                        -((untreated[y].to_numpy() - match_u) - bias_u)])
ex10_5 = scalars(ate_bias_corrected=diffs.mean())
print("bias-corrected ATE (by hand):", diffs.mean())

# %% [markdown]
# The same estimator in one call, with its standard error. The book's
# `est_via_matching(matches=1, bias_adj=True)` gives the same estimate;
# `teffects nnmatch` with `biasadj()` fits the correction regressions in each
# treatment group, as above.
#
# ```stata
# teffects nnmatch (recovery severity age sex) (medication), ate nneighbor(1) ///
#     metric(euclidean) biasadj(severity age sex)
# ```

# %%
bc = sp.match(med, y, "medication", X, method="nnmatch", metric="euclidean", estimand="ATE",
              bias_adjust=True)
print(bc.summary())
ex10_6 = effect(bc)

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
# # Chapter 4 — Classification (lab 4.7)
#
# ISLP, lab of Chapter 4, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch04.do`](stata/ch04.do).
#
# Logistic, linear and Poisson regressions are StatsPAI fits, and so are
# LDA, QDA, naive Bayes and k-nearest neighbours: `sp.discrim` (StatsPAI
# 1.48.0), checked against Stata's `discrim`.
#
# Original code for this chapter:
# [`Ch04-classification-lab.ipynb`](original/Ch04-classification-lab.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis as LDA
from sklearn.discriminant_analysis import QuadraticDiscriminantAnalysis as QDA
from sklearn.model_selection import train_test_split
from sklearn.neighbors import KNeighborsClassifier
from sklearn.preprocessing import StandardScaler
from isl_data import data, save_csv
from islfit import scalars, vector


def confusion(pred_up, true_up, prefix=""):
    """The lab's confusion_table as four counts plus the accuracy."""
    pred_up, true_up = np.asarray(pred_up, bool), np.asarray(true_up, bool)
    return {f"{prefix}down_down": np.sum(~pred_up & ~true_up), f"{prefix}down_up": np.sum(~pred_up & true_up),
            f"{prefix}up_down": np.sum(pred_up & ~true_up), f"{prefix}up_up": np.sum(pred_up & true_up),
            f"{prefix}accuracy": np.mean(pred_up == true_up)}


# %% [markdown]
# ## 4.7.1 The stock market data
#
# Correlations of the numeric columns of `Smarket`. Stata: `correlate`.

# %%
Smarket = data("Smarket")
Smarket["up"] = (Smarket.Direction == "Up").astype(float)
num = ["Year", "Lag1", "Lag2", "Lag3", "Lag4", "Lag5", "Volume", "Today"]
corr = Smarket[num].corr()
print(corr)
sec4_7_1_corr = scalars(**{f"{a}_{b}": corr.loc[a, b] for i, a in enumerate(num) for b in num[i + 1:]})

# %% [markdown]
# ## 4.7.2 Logistic regression
#
# `Direction == 'Up'` on the five lags and `Volume` (statsmodels `GLM` with
# a binomial family in the lab). Stata: `logit up Lag1-Lag5 Volume`.

# %%
allvars = ["Lag1", "Lag2", "Lag3", "Lag4", "Lag5", "Volume"]
sec4_7_2_logit = sp.logit("up ~ " + " + ".join(allvars), data=Smarket)
print(sec4_7_2_logit.summary())
probs = sec4_7_2_logit.predict()
sec4_7_2_confusion = scalars(**confusion(probs > 0.5, Smarket.up == 1))
print(sec4_7_2_confusion.params)

# %% [markdown]
# Fit on 2001–2004, predict 2005 (252 days). Stata: `logit ... if Year < 2005`,
# `predict, pr`.

# %%
train = (Smarket.Year < 2005).to_numpy()
test = Smarket.loc[~train]
sec4_7_2_logit_train = sp.logit("up ~ " + " + ".join(allvars), data=Smarket.loc[train])
p = sec4_7_2_logit_train.predict(data=test)
sec4_7_2_confusion_test = scalars(**confusion(p > 0.5, test.up == 1))
print(sec4_7_2_confusion_test.params)

sec4_7_2_logit_lag12 = sp.logit("up ~ Lag1 + Lag2", data=Smarket.loc[train])
p = sec4_7_2_logit_lag12.predict(data=test)
sec4_7_2_confusion_lag12 = scalars(**confusion(p > 0.5, test.up == 1))
newdata = pd.DataFrame({"Lag1": [1.2, 1.5], "Lag2": [1.1, -0.8]})
sec4_7_2_newdata = vector("p", sec4_7_2_logit_lag12.predict(data=newdata))
print(sec4_7_2_confusion_lag12.params, sec4_7_2_newdata.params, sep="\n")

# %% [markdown]
# ## 4.7.3 Linear discriminant analysis
#
# LDA on `Lag1`, `Lag2` (priors = class shares). The book's output
# (`scalings_` = −0.64201904, −0.51352928) uses the pooled covariance with
# divisor n − K, as scikit-learn did then; scikit-learn 1.9 divides by n
# (−0.642663, −0.514045). `sp.discrim(method="lda")` keeps the book's
# estimator (`variance="unbiased"`, its default). Stata:
# `discrim lda Lag1 Lag2 if Year < 2005, group(up) priors(proportional)`.
# The scalings are the canonical discriminant coefficients (Stata:
# `estat loadings, unstandardized`); their sign is arbitrary, so both sides
# report them with the first one negative, as scikit-learn prints them.

# %%
X_train, X_test = Smarket.loc[train, ["Lag1", "Lag2"]], test[["Lag1", "Lag2"]]
L_train, L_test = Smarket.Direction[train], test.Direction
lda_fit = sp.discrim(Smarket.loc[train], "Direction", ["Lag1", "Lag2"], method="lda")
lda_prob = lda_fit.predict(test, type="posterior").to_numpy()   # columns Down, Up
means = lda_fit.means.to_numpy()
scal = lda_fit.loadings.loc[["Lag1", "Lag2"], "function1"].to_numpy()
scal = scal * -np.sign(scal[0])
sec4_7_3_lda = scalars(mean_down_Lag1=means[0, 0], mean_down_Lag2=means[0, 1],
                       mean_up_Lag1=means[1, 0], mean_up_Lag2=means[1, 1],
                       prior_up=lda_fit.priors["Up"], scaling_Lag1=scal[0], scaling_Lag2=scal[1])
print(LDA().fit(X_train, L_train).scalings_[:, 0])  # scikit-learn 1.9: divisor n
sec4_7_3_lda_test = scalars(**confusion(lda_prob[:, 1] >= 0.5, L_test == "Up"),
                            mean_prob_up=lda_prob[:, 1].mean(), n_down_gt_0_9=np.sum(lda_prob[:, 0] > 0.9),
                            max_prob_down=lda_prob[:, 0].max())
print(sec4_7_3_lda.params, sec4_7_3_lda_test.params, sep="\n")

# %% [markdown]
# ## 4.7.4 Quadratic discriminant analysis
#
# The book's output (`covariance_[0]` = 1.50662277, ...) is the class
# covariance with divisor n_k − 1, which scikit-learn used until recently;
# scikit-learn 1.9 divides by n_k. `sp.discrim(method="qda")` keeps the
# book's estimator. Stata: `discrim qda ... priors(proportional)`; the covariance of
# the `Down` class with `correlate, covariance`.

# %%
qda_fit = sp.discrim(Smarket.loc[train], "Direction", ["Lag1", "Lag2"], method="qda")
qda_prob = qda_fit.predict(test, type="posterior").to_numpy()
c0 = qda_fit.group_covariances["Down"].to_numpy()
print(QDA(store_covariance=True).fit(X_train, L_train).covariance_[0])  # scikit-learn 1.9: divisor n_k
sec4_7_4_qda = scalars(cov_down_11=c0[0, 0], cov_down_12=c0[0, 1], cov_down_22=c0[1, 1],
                       **confusion(qda_prob[:, 1] >= 0.5, L_test == "Up"),
                       mean_prob_up=qda_prob[:, 1].mean())
print(sec4_7_4_qda.params)

# %% [markdown]
# ## 4.7.5 Naive Bayes
#
# Gaussian naive Bayes: class means and variances (divisor n, as the lab's
# `GaussianNB`: `variance="ml"`), test predictions. Stata has no naive Bayes
# command; the do-file computes the class densities with `normalden()`.

# %%
nb_fit = sp.discrim(Smarket.loc[train], "Direction", ["Lag1", "Lag2"], method="naive_bayes", variance="ml")
nb_prob = nb_fit.predict(test, type="posterior").to_numpy()
th, va = nb_fit.means.to_numpy(), nb_fit.group_sd.to_numpy() ** 2
sec4_7_5_nb = scalars(theta_down_Lag1=th[0, 0], theta_down_Lag2=th[0, 1],
                      theta_up_Lag1=th[1, 0], theta_up_Lag2=th[1, 1],
                      var_down_Lag1=va[0, 0], var_down_Lag2=va[0, 1],
                      var_up_Lag1=va[1, 0], var_up_Lag2=va[1, 1],
                      **confusion(nb_prob[:, 1] >= 0.5, L_test == "Up"),
                      mean_prob_up=nb_prob[:, 1].mean())
print(sec4_7_5_nb.params)

# %% [markdown]
# ## 4.7.6 K-nearest neighbours
#
# Smarket with K = 1 and K = 3. Stata: `discrim knn ..., k(#) priors(proportional)`.

# %%
acc = {}
for K in (1, 3):
    pred = sp.discrim(Smarket.loc[train], "Direction", ["Lag1", "Lag2"], method="knn", k=K).predict(test)
    acc[f"k{K}"] = np.mean(pred == L_test)
sec4_7_6_knn_smarket = scalars(**acc)
print(acc)

# %% [markdown]
# Caravan: the 85 predictors standardized, 1000 test rows drawn by
# `train_test_split(..., random_state=0)`. K = 1..5: how many test
# customers are predicted to buy, and how many of those did.
#
# Not compared: the predictors are small integer codes, so 147 of the 1000
# test customers have two or more training customers at exactly the same
# smallest distance, 11 of them with different outcomes. Which one is "the"
# nearest neighbour is up to the implementation (scikit-learn 1.9 gives 64
# predicted buyers for K = 1, the book's version 62, Stata's
# `discrim knn` 58). `knn_caravan` is not an example id.

# %%
Caravan = data("Caravan")
feature_df = Caravan.drop(columns=["Purchase"])
X_std = StandardScaler().fit_transform(feature_df)
idx_train, idx_test = train_test_split(np.arange(len(Caravan)), test_size=1000, random_state=0)
is_test = np.zeros(len(Caravan), int)
is_test[idx_test] = 1
X_tr, X_te = X_std[idx_train], X_std[idx_test]
y_tr, y_te = Caravan.Purchase.to_numpy()[idx_train], Caravan.Purchase.to_numpy()[idx_test]
res = {}
for K in range(1, 6):
    pred = KNeighborsClassifier(n_neighbors=K).fit(X_tr, y_tr).predict(X_te)
    res[f"k{K}_pred_yes"] = np.sum(pred == "Yes")
    res[f"k{K}_did_rent"] = np.sum((pred == "Yes") & (y_te == "Yes"))
knn_caravan = res
print(knn_caravan)

# %% [markdown]
# The lab's logistic regression on the training rows uses scikit-learn with
# `C=1e10`, which is a (very lightly) penalized fit. Here it is `sp.logit`,
# which warns that the predictors separate the outcome quasi-completely: 95
# fitted probabilities are within 1e-6 of 0 or 1, so the maximum-likelihood
# estimates do not exist. Stata's `logit` stops with "convergence not
# achieved". The numbers depend on where each program stops iterating, so
# they are not compared (`caravan_logit` is not an example id).

# %%
car = pd.DataFrame(X_std, columns=feature_df.columns)
car["buy"] = (Caravan.Purchase == "Yes").astype(float).to_numpy()
caravan_logit = sp.logit("buy ~ " + " + ".join(feature_df.columns), data=car.iloc[idx_train],
                         perfect_prediction="keep")  # every row, as the lab
p = caravan_logit.predict(data=car.iloc[idx_test])
true = y_te == "Yes"
print(confusion(p > 0.5, true, "c50_"), confusion(p > 0.25, true, "c25_"), sep="\n")

# %% [markdown]
# ## 4.7.7 Linear and Poisson regression on the Bikeshare data
#
# `bikers` on month, hour, `workingday`, `temp` and `weathersit`, first with
# the first level of each factor dropped. StatsPAI lists the factors first.
# Stata: `regress bikers i.mnth i.hr i.weathersit workingday temp`.

# %%
Bike = data("Bikeshare")
sec4_7_7_lm = sp.regress("bikers ~ mnth + hr + workingday + temp + weathersit", data=Bike)
print(sec4_7_7_lm.summary())

# %% [markdown]
# Then with sum-to-zero coding of month and hour (`contrast('mnth', 'sum')`):
# the column of level j is 1 for level j, −1 for the last level (December,
# hour 23) and 0 otherwise. The December and hour-23 coefficients are minus
# the sum of the others. Stata builds the same columns.

# %%
B2 = Bike.copy()
sum_cols = []
for var, levels in (("mnth", list(Bike.mnth.cat.categories)), ("hr", list(Bike.hr.cat.categories))):
    for lev in levels[:-1]:
        name = f"{var}_{lev}"
        B2[name] = (Bike[var] == lev).astype(float) - (Bike[var] == levels[-1]).astype(float)
        sum_cols.append(name)
f2 = "bikers ~ " + " + ".join(sum_cols) + " + workingday + temp + weathersit"
sec4_7_7_lm_sum = sp.regress(f2, data=B2)
b = pd.Series(sec4_7_7_lm_sum.params)
sec4_7_7_lm_sum_last = scalars(mnth_Dec=-b.filter(like="mnth_").sum(), hr_23=-b.filter(like="hr_").sum())
print(b.head(), sec4_7_7_lm_sum_last.params, sep="\n")
print("same fitted values:", np.allclose(sec4_7_7_lm.fitted_values(), sec4_7_7_lm_sum.fitted_values()))

# %% [markdown]
# Poisson regression with the same columns (statsmodels `GLM`, Poisson
# family). Stata: `poisson`.

# %%
sec4_7_7_poisson = sp.poisson(f2, data=B2)
b = pd.Series(sec4_7_7_poisson.params)
sec4_7_7_poisson_last = scalars(mnth_Dec=-b.filter(like="mnth_").sum(), hr_23=-b.filter(like="hr_").sum())
print(sec4_7_7_poisson.summary())

PARITY_NOTES = {}

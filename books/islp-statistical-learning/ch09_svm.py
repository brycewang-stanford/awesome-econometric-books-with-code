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
# # Chapter 9 — Support vector machines (lab 9.6)
#
# ISLP, lab of Chapter 9. StatsPAI has no support vector machines and
# Stata has no built-in one, so the lab's scikit-learn code is run as it is
# and **nothing is compared**. The lab's ROC plots and decision-boundary
# plots (ISLP helpers) are left out.
#
# Original code for this chapter:
# [`Ch09-svm-lab.ipynb`](original/Ch09-svm-lab.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import sklearn.model_selection as skm
from sklearn.svm import SVC
from isl_data import data

# %% [markdown]
# ## 9.6.1 Support vector classifier

# %%
rng = np.random.default_rng(1)
X = rng.standard_normal((50, 2))
y = np.array([-1] * 25 + [1] * 25)
X[y == 1] += 1
svm_linear = SVC(C=10, kernel="linear").fit(X, y)
print(svm_linear.coef_, SVC(C=0.1, kernel="linear").fit(X, y).coef_)
kfold = skm.KFold(5, random_state=0, shuffle=True)
grid = skm.GridSearchCV(svm_linear, {"C": [0.001, 0.01, 0.1, 1, 5, 10, 100]}, refit=True, cv=kfold,
                        scoring="accuracy").fit(X, y)
print(grid.best_params_, grid.cv_results_["mean_test_score"])
X_test = rng.standard_normal((20, 2))
y_test = np.array([-1] * 10 + [1] * 10)
X_test[y_test == 1] += 1
print(np.mean(grid.best_estimator_.predict(X_test) == y_test))
X[y == 1] += 1.9
for C in (1e5, 0.1):
    print(C, np.mean(SVC(C=C, kernel="linear").fit(X, y).predict(X) == y))

# %% [markdown]
# ## 9.6.2 Support vector machine

# %%
X = rng.standard_normal((200, 2))
X[:100] += 2
X[100:150] -= 2
y = np.array([1] * 150 + [2] * 50)
X_train, X_test, y_train, y_test = skm.train_test_split(X, y, test_size=0.5, random_state=0)
grid = skm.GridSearchCV(SVC(kernel="rbf"), {"C": [0.1, 1, 10, 100, 1000], "gamma": [0.5, 1, 2, 3, 4]},
                        refit=True, cv=skm.KFold(5, random_state=0, shuffle=True),
                        scoring="accuracy").fit(X_train, y_train)
print(grid.best_params_, np.mean(grid.best_estimator_.predict(X_test) == y_test))

# %% [markdown]
# ## 9.6.5 Application to gene expression data

# %%
Khan = data("Khan")
khan_linear = SVC(kernel="linear", C=10).fit(Khan["xtrain"], Khan["ytrain"])
print(np.mean(khan_linear.predict(Khan["xtrain"]) == Khan["ytrain"]),
      np.mean(khan_linear.predict(Khan["xtest"]) == Khan["ytest"]))

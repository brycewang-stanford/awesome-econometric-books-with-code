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
# # Chapter 8 — Tree-based methods (lab 8.3)
#
# ISLP, lab of Chapter 8. StatsPAI has no decision trees, random forests or
# boosting for prediction, and Stata has no built-in counterpart, so the
# lab's scikit-learn code is run as it is and **nothing is compared**. The
# lab's BART comes from the ISLP package and is not ported.
#
# Original code for this chapter:
# [`Ch08-baggboost-lab.ipynb`](original/Ch08-baggboost-lab.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import sklearn.model_selection as skm
from sklearn.ensemble import GradientBoostingRegressor as GBR
from sklearn.ensemble import RandomForestRegressor as RF
from sklearn.metrics import accuracy_score, log_loss
from sklearn.tree import DecisionTreeClassifier as DTC
from sklearn.tree import DecisionTreeRegressor as DTR
from sklearn.tree import export_text
from isl_data import data

# %% [markdown]
# ## 8.3.1 Fitting classification trees

# %%
Carseats = data("Carseats")
High = np.where(Carseats.Sales > 8, "Yes", "No")
D = pd.get_dummies(Carseats.drop(columns="Sales"), drop_first=True, dtype=float)
feature_names = list(D.columns)
X = np.asarray(D)
clf = DTC(criterion="entropy", max_depth=3, random_state=0).fit(X, High)
print(accuracy_score(High, clf.predict(X)), log_loss(High, clf.predict_proba(X)))
print(export_text(clf, feature_names=feature_names, show_weights=True))
results = skm.cross_validate(clf, D, High, cv=skm.ShuffleSplit(n_splits=1, test_size=200, random_state=0))
print(results["test_score"])

X_train, X_test, High_train, High_test = skm.train_test_split(X, High, test_size=0.5, random_state=0)
clf = DTC(criterion="entropy", random_state=0).fit(X_train, High_train)
print(accuracy_score(High_test, clf.predict(X_test)))
ccp_path = clf.cost_complexity_pruning_path(X_train, High_train)
grid = skm.GridSearchCV(clf, {"ccp_alpha": ccp_path.ccp_alphas}, refit=True,
                        cv=skm.KFold(10, random_state=1, shuffle=True), scoring="accuracy").fit(X_train, High_train)
best_ = grid.best_estimator_
print(grid.best_score_, best_.tree_.n_leaves, accuracy_score(High_test, best_.predict(X_test)))

# %% [markdown]
# ## 8.3.2 Fitting regression trees

# %%
Boston = data("Boston")
D = Boston.drop(columns="medv")
feature_names = list(D.columns)
X = np.asarray(D)
X_train, X_test, y_train, y_test = skm.train_test_split(X, Boston["medv"], test_size=0.3, random_state=0)
reg = DTR(max_depth=3).fit(X_train, y_train)
print(export_text(reg, feature_names=feature_names))
ccp_path = reg.cost_complexity_pruning_path(X_train, y_train)
grid = skm.GridSearchCV(reg, {"ccp_alpha": ccp_path.ccp_alphas}, refit=True,
                        cv=skm.KFold(5, shuffle=True, random_state=10),
                        scoring="neg_mean_squared_error").fit(X_train, y_train)
print(np.mean((y_test - grid.best_estimator_.predict(X_test)) ** 2))

# %% [markdown]
# ## 8.3.3 Bagging and random forests

# %%
for kw in ({"max_features": X_train.shape[1]}, {"max_features": X_train.shape[1], "n_estimators": 500},
           {"max_features": 6}):
    rf = RF(random_state=0, **kw).fit(X_train, y_train)
    print(kw, np.mean((y_test - rf.predict(X_test)) ** 2))
print(pd.Series(rf.feature_importances_, index=feature_names).sort_values(ascending=False))

# %% [markdown]
# ## 8.3.4 Boosting

# %%
for rate in (0.001, 0.2):
    boost = GBR(n_estimators=5000, learning_rate=rate, max_depth=3, random_state=0).fit(X_train, y_train)
    print(rate, np.mean((y_test - boost.predict(X_test)) ** 2))

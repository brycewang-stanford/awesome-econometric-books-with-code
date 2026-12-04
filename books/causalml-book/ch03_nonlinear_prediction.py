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
# # Module PM3 — Nonlinear ML for wage prediction (the linear part)
#
# Chernozhukov et al., *Applied Causal Inference Powered by ML and AI*,
# notebook `python-nonlinear-ml-for-wage-prediction.ipynb` of module PM3
# (book Chapters 5–6) with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
#
# Out-of-sample MSE (with its standard error) and R² on the 25% test sample
# (`train_test_split(..., test_size=0.25, random_state=123)`) for least
# squares and the rigorous lasso / post-lasso on the basic and the flexible
# design. The notebook's cross-validated lasso, ridge and elastic net,
# trees, random forests, boosting, neural nets, AutoML and the stacking
# weights are tuned by CV or random draws and are not compared (some are run
# below and shown). `python-functional-approximation-by-nn-and-rf.ipynb`
# (trees, forests and neural nets on a simulated function) has no estimate
# with a Stata twin and is not ported.
#
# Stata reference: [`stata/ch03.do`](stata/ch03.do); run this script first, it
# writes the split and the designs to the data cache.
#
# Original code for this chapter: [`PM3/`](original/PM3/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import patsy
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import train_test_split
from cml_data import read, save
from cmfit import RLasso, scalars

data = read("wage2015_subsample_inference.csv")
y = np.log(data["wage"]).to_numpy()
Z = data.drop(columns=["wage", "lwage"])
tr, te = train_test_split(np.arange(len(y)), test_size=0.25, random_state=123)
Zbase = patsy.dmatrix("0 + sex + exp1 + shs + hsg + scl + clg + mw + so + we + C(occ2) + C(ind2)", Z,
                      return_type="dataframe")
Zflex = patsy.dmatrix("0 + sex + (exp1+exp2+exp3+exp4)*(shs+hsg+scl+clg+C(occ2)+C(ind2)+mw+so+we)", Z,
                      return_type="dataframe")
zb = Zbase.set_axis([f"b{j + 1}" for j in range(Zbase.shape[1])], axis=1)
zf = Zflex.set_axis([f"f{j + 1}" for j in range(Zflex.shape[1])], axis=1)
test = np.isin(np.arange(len(y)), te).astype(int)
save(pd.concat([pd.DataFrame({"y": y, "test": test}), zb, zf], axis=1), "ch03_wage")


def metrics(yhat):
    e2 = (y[te] - yhat) ** 2
    mse = e2.mean()
    return scalars(mse=mse, se_mse=e2.std() / np.sqrt(len(e2)), r2=1 - mse / np.var(y[te]))


# %% [markdown]
# Least squares, the rigorous lasso (`post=False`) and post-lasso
# (`post=True`), lassopack scheme (see Module PM2).

# %%
for name, Xm in [("base", zb.to_numpy(float)), ("flex", zf.to_numpy(float))]:
    globals()[f"sec3_1_ols_{name}"] = metrics(LinearRegression().fit(Xm[tr], y[tr]).predict(Xm[te]))
    globals()[f"sec3_1_lasso_{name}"] = metrics(RLasso().fit(Xm[tr], y[tr]).predict(Xm[te]))
    globals()[f"sec3_1_postlasso_{name}"] = metrics(RLasso(post=True).fit(Xm[tr], y[tr]).predict(Xm[te]))
pd.DataFrame({k: globals()[k].params for k in
              ["sec3_1_ols_base", "sec3_1_ols_flex", "sec3_1_lasso_base", "sec3_1_lasso_flex",
               "sec3_1_postlasso_base", "sec3_1_postlasso_flex"]}).T.round(4)

# %% [markdown]
# A random forest (shown; bootstrap draws have no Stata twin):

# %%
rf = RandomForestRegressor(n_estimators=200, min_samples_leaf=5, random_state=123).fit(zb.iloc[tr], y[tr])
metrics(rf.predict(zb.iloc[te])).params.round(4)
